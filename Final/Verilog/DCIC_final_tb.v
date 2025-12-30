// ============================================================
// Testbench: DCIC_final_tb M11307409
// ============================================================
`timescale 1ns/1ps

module DCIC_final_tb;

    // ------------------------------------------------------------
    // Parameter setup
    // ------------------------------------------------------------
    localparam WL_R   = 8;
    localparam WL_Z   = 10;
    localparam WL_T   = 12;
    localparam WL_PED = 16;

    localparam FL_R   = 4;
    localparam FL_Z   = 4;
    localparam FL_T   = 6;
    localparam FL_PED = 9;

    localparam L      = 6;

    // ============================================================
    // You ONLY need to edit these two numbers:
    //   N_PAT  : how many patterns exist in z/bits files (e.g., 501)
    //   N_PICK : how many patterns to run (e.g., 12/500/501)
    // ============================================================
    localparam integer N_PAT  = 501;
    localparam integer N_PICK = 13;

    //DUT is 6 kbest stages + 1 output reg => 7-cycle latency
    localparam EXPECT_LAT = 7;

    // ------------------------------------------------------------
    // Pattern file paths 
    // ------------------------------------------------------------
    localparam PAT_R_FILE    = "../00_TESTBED/pattern_R_fix_bin.txt";
    localparam PAT_Z_FILE    = "../00_TESTBED/pattern_z_fix_bin.txt";
    localparam PAT_BITS_FILE = "../00_TESTBED/pattern_bits_kbest_fix_bin.txt";

    localparam PAT_ED_FILE   = "../00_TESTBED/pattern_ED_kbest_fix_bin.txt";

    // ------------------------------------------------------------
    // DUT interface signals
    // ------------------------------------------------------------
    reg  clk;
    reg  RST;

    reg  flagChannelorData;   //1: load R, 0: load z
    reg  start;
    wire done;

    reg  signed [WL_Z-1:0] InData0;
    reg  signed [WL_Z-1:0] InData1;
    reg  signed [WL_Z-1:0] InData2;
    reg  signed [WL_Z-1:0] InData3;
    reg  signed [WL_Z-1:0] InData4;
    reg  signed [WL_Z-1:0] InData5;

    wire [11:0] OutData;

    // ------------------------------------------------------------
    // Pattern storage
    // ------------------------------------------------------------
    reg signed [WL_R-1:0] Rq_tb  [0:5][0:5];
    reg signed [WL_Z-1:0] z_flat [0:N_PAT*L-1];
    reg [11:0] bits_golden [0:N_PAT-1];

    //Optional golden ED per pattern (16-bit Q16.9)
    reg [WL_PED-1:0] ed_golden [0:N_PAT-1];
    reg              ed_golden_loaded;

    integer i, j, idx;

    // ------------------------------------------------------------
    // Pick list (0-based). Auto-generate 0..N_PICK-1
    // ------------------------------------------------------------
    integer PAT_LIST [0:N_PICK-1];
    integer k;

    initial begin
        if (N_PICK > N_PAT) begin
            $display("[TB] ERROR: N_PICK(%0d) > N_PAT(%0d). Please fix parameters.", N_PICK, N_PAT);
            $finish;
        end

        for (k = 0; k < N_PICK; k = k + 1) begin
            PAT_LIST[k] = k;   // run first N_PICK patterns
        end
    end

    // ------------------------------------------------------------
    // File I/O for reading tokenized files
    // ------------------------------------------------------------
    integer fdR, fdZ;
    integer ret;
    reg [WL_R-1:0] tmpR;
    reg [WL_Z-1:0] tmpZ;

    // ------------------------------------------------------------
    // Clock generation (10ns period)
    // ------------------------------------------------------------
    initial begin
        clk = 1'b0;
        forever #5 clk = ~clk;
    end

    // ------------------------------------------------------------
    // Fixed-point ED computation helpers
    // ------------------------------------------------------------
    function integer sat_int;
        input integer val;
        input integer WL;
        integer maxv, minv;
        begin
            maxv = (1<<(WL-1)) - 1;
            minv = -(1<<(WL-1));
            if (val > maxv)      sat_int = maxv;
            else if (val < minv) sat_int = minv;
            else                 sat_int = val;
        end
    endfunction

    function integer pam_map;
        input integer idx_pam; // 0..3
        begin
            case (idx_pam)
                0: pam_map = -3;
                1: pam_map = -1;
                2: pam_map =  1;
                3: pam_map =  3;
                default: pam_map = 0;
            endcase
        end
    endfunction

    function integer get_xj;
        input integer j2;
        input integer x0, x1, x2, x3, x4, x5;
        begin
            case (j2)
                0: get_xj = x0;
                1: get_xj = x1;
                2: get_xj = x2;
                3: get_xj = x3;
                4: get_xj = x4;
                5: get_xj = x5;
                default: get_xj = 0;
            endcase
        end
    endfunction

    function [WL_PED-1:0] calc_ED_q16_9;
        input integer pat_idx;
        input [11:0] bits12;

        integer sym0, sym1, sym2;
        integer re_pos, im_pos;

        integer x0, x1, x2, x3, x4, x5;
        integer i2, j2;

        integer z_sc, sum_sc, R_sc, xj;
        integer T_sc, T_sat;
        integer term_q9, ped_q9;

        integer SHIFT_Z, SHIFT_R;
        integer SHIFT_PED_TB;
        integer round_add;

        begin
            SHIFT_Z      = FL_T - FL_Z;
            SHIFT_R      = FL_T - FL_R;
            SHIFT_PED_TB = 2*FL_T - FL_PED;

            sym0 = bits12[11:8];
            sym1 = bits12[7:4];
            sym2 = bits12[3:0];

            re_pos = sym0 / 4; im_pos = sym0 % 4;  x0 = pam_map(re_pos);  x3 = pam_map(im_pos);
            re_pos = sym1 / 4; im_pos = sym1 % 4;  x1 = pam_map(re_pos);  x4 = pam_map(im_pos);
            re_pos = sym2 / 4; im_pos = sym2 % 4;  x2 = pam_map(re_pos);  x5 = pam_map(im_pos);

            ped_q9 = 0;

            for (i2 = 5; i2 >= 0; i2 = i2 - 1) begin
                //z aligned to FL_T
                if (SHIFT_Z >= 0) z_sc = $signed(z_flat[pat_idx*L + i2]) <<< SHIFT_Z;
                else              z_sc = $signed(z_flat[pat_idx*L + i2]) >>> (-SHIFT_Z);

                sum_sc = 0;
                for (j2 = i2; j2 < 6; j2 = j2 + 1) begin
                    //R aligned to FL_T
                    if (SHIFT_R >= 0) R_sc = $signed(Rq_tb[i2][j2]) <<< SHIFT_R;
                    else              R_sc = $signed(Rq_tb[i2][j2]) >>> (-SHIFT_R);

                    xj   = get_xj(j2, x0,x1,x2,x3,x4,x5);
                    sum_sc = sum_sc + (R_sc * xj);
                end

                T_sc  = z_sc - sum_sc;
                T_sat = sat_int(T_sc, WL_T);

                // term_q9 = round(T^2 / 2^(2FL_T-FL_PED))
                if (SHIFT_PED_TB > 0) begin
                    round_add = 1 << (SHIFT_PED_TB-1);
                    term_q9 = (T_sat*T_sat + round_add) >>> SHIFT_PED_TB;
                end else if (SHIFT_PED_TB == 0) begin
                    term_q9 = (T_sat*T_sat);
                end else begin
                    term_q9 = (T_sat*T_sat) <<< (-SHIFT_PED_TB);
                end

                term_q9 = sat_int(term_q9, WL_PED);

                ped_q9 = ped_q9 + term_q9;
                ped_q9 = sat_int(ped_q9, WL_PED);
            end

            calc_ED_q16_9 = ped_q9[WL_PED-1:0];
        end
    endfunction

    // ------------------------------------------------------------
    // Load patterns
    // ------------------------------------------------------------
    initial begin
        ed_golden_loaded = 1'b0;

        // bits golden (N_PAT lines)
        $readmemb(PAT_BITS_FILE, bits_golden);

        if ($test$plusargs("USE_GOLDEN_ED")) begin
            $readmemb(PAT_ED_FILE, ed_golden);
            ed_golden_loaded = 1'b1;
            $display("[TB] Loaded golden ED file (enabled): %s", PAT_ED_FILE);
        end else begin
            $display("[TB] NOTE: golden ED disabled (no +USE_GOLDEN_ED). Skip ED compare.");
        end

        // R file
        fdR = $fopen(PAT_R_FILE, "r");
        if (fdR == 0) begin
            $display("[TB] ERROR: cannot open R file: %s", PAT_R_FILE);
            $finish;
        end

        // z file
        fdZ = $fopen(PAT_Z_FILE, "r");
        if (fdZ == 0) begin
            $display("[TB] ERROR: cannot open z file: %s", PAT_Z_FILE);
            $finish;
        end

        //---- Read R: 36 tokens ----
        for (i = 0; i < 6; i = i + 1) begin
            for (j = 0; j < 6; j = j + 1) begin
                ret = $fscanf(fdR, "%b", tmpR);
                if (ret != 1) begin
                    $display("[TB] ERROR: fscanf R failed at (%0d,%0d).", i, j);
                    $finish;
                end
                Rq_tb[i][j] = $signed(tmpR);
            end
        end
        $fclose(fdR);

        //---- Read z: N_PAT*6 tokens ----
        idx = 0;
        for (i = 0; i < N_PAT; i = i + 1) begin
            for (j = 0; j < L; j = j + 1) begin
                ret = $fscanf(fdZ, "%b", tmpZ);
                if (ret != 1) begin
                    $display("[TB] ERROR: fscanf z failed at pat=%0d, dim=%0d. (N_PAT=%0d)", i, j, N_PAT);
                    $finish;
                end
                z_flat[idx] = $signed(tmpZ);
                idx = idx + 1;
            end
        end
        $fclose(fdZ);

        $display("[TB] Loaded patterns: N_PAT=%0d. Will run N_PICK=%0d patterns.", N_PAT, N_PICK);
    end

    // ------------------------------------------------------------
    // Reset
    // ------------------------------------------------------------
    initial begin
        RST  = 1'b1;
        start = 1'b0;
        flagChannelorData = 1'b0;

        InData0 = {WL_Z{1'b0}};
        InData1 = {WL_Z{1'b0}};
        InData2 = {WL_Z{1'b0}};
        InData3 = {WL_Z{1'b0}};
        InData4 = {WL_Z{1'b0}};
        InData5 = {WL_Z{1'b0}};

        #50;
        RST = 1'b0;
    end

    // ------------------------------------------------------------
    // DUT
    // ------------------------------------------------------------
    DCIC_final dut (
        .clk   (clk),
        .RST   (RST),
        .flagChannelorData(flagChannelorData),
        .start (start),
        .InData0(InData0),
        .InData1(InData1),
        .InData2(InData2),
        .InData3(InData3),
        .InData4(InData4),
        .InData5(InData5),
        .OutData(OutData),
        .done  (done)
    );

    // ------------------------------------------------------------
    // Wave dump
    // ------------------------------------------------------------
    initial begin
        $fsdbDumpfile("DCIC_final_tb.fsdb");
        $fsdbDumpvars(0, DCIC_final_tb);
    end

    // ============================================================
    // Cycle counter (for latency accounting)
    // ============================================================
    integer cyc;
    always @(posedge clk or posedge RST) begin
        if (RST) cyc <= 0;
        else     cyc <= cyc + 1;
    end

    // ------------------------------------------------------------
    // Run test (pipeline-friendly):
    //   - Load R once (4 cycles)
    //   - Send N_PICK patterns back-to-back (start asserted every cycle)
    //   - Sample outputs on NEGedge
    // ------------------------------------------------------------
    integer pat_send, pat_recv;
    integer send_cnt, recv_cnt;

    integer start_cycle [0:N_PICK-1];
    integer done_cycle  [0:N_PICK-1];

    reg [11:0] bits_hat;
    reg [11:0] bits_err;
    reg [WL_PED-1:0] ed_hat;

    integer err_cnt;
    integer lat;
    integer min_lat, max_lat;

    integer fd_bits, fd_err, fd_ed;

    initial begin
        err_cnt  = 0;
        send_cnt = 0;
        recv_cnt = 0;

        fd_bits = $fopen("hw_bits_hat_bin.txt", "w");
        fd_err  = $fopen("hw_bits_err_bin.txt", "w");
        fd_ed   = $fopen("hw_ED_bin.txt",       "w");
        if (fd_bits == 0 || fd_err == 0 || fd_ed == 0) begin
            $display("[TB] ERROR: cannot open dump output files.");
            $finish;
        end

        // wait reset release
        @(negedge RST);
        @(posedge clk);

        // --------------------------------------------------------
        // 1) Send R in 4 cycles
        // Cycle0: r00 r01 r02 r03 r04 r05
        // Cycle1: r11 r12 r13 r14 r15 r22
        // Cycle2: r23 r24 r25 r33 r34 r35
        // Cycle3: r44 r45 r55 0   0   0
        // --------------------------------------------------------
        flagChannelorData = 1'b1;

        //cycle0
        InData0 = Rq_tb[0][0];
        InData1 = Rq_tb[0][1];
        InData2 = Rq_tb[0][2];
        InData3 = Rq_tb[0][3];
        InData4 = Rq_tb[0][4];
        InData5 = Rq_tb[0][5];
        @(posedge clk);

        //cycle1
        InData0 = Rq_tb[1][1];
        InData1 = Rq_tb[1][2];
        InData2 = Rq_tb[1][3];
        InData3 = Rq_tb[1][4];
        InData4 = Rq_tb[1][5];
        InData5 = Rq_tb[2][2];
        @(posedge clk);

        //cycle2
        InData0 = Rq_tb[2][3];
        InData1 = Rq_tb[2][4];
        InData2 = Rq_tb[2][5];
        InData3 = Rq_tb[3][3];
        InData4 = Rq_tb[3][4];
        InData5 = Rq_tb[3][5];
        @(posedge clk);

        //cycle3
        InData0 = Rq_tb[4][4];
        InData1 = Rq_tb[4][5];
        InData2 = Rq_tb[5][5];
        InData3 = {WL_Z{1'b0}};
        InData4 = {WL_Z{1'b0}};
        InData5 = {WL_Z{1'b0}};
        @(posedge clk);

        flagChannelorData = 1'b0;

        //Give 1-cycle margin after loading R
        @(posedge clk);

        min_lat =  1<<30;
        max_lat = -1<<30;

        fork
            begin : SENDER
                for (send_cnt = 0; send_cnt < N_PICK; send_cnt = send_cnt + 1) begin
                    pat_send = PAT_LIST[send_cnt];

                    //Prepare input before posedge
                    @(negedge clk);
                    InData0 = z_flat[pat_send*L + 0];
                    InData1 = z_flat[pat_send*L + 1];
                    InData2 = z_flat[pat_send*L + 2];
                    InData3 = z_flat[pat_send*L + 3];
                    InData4 = z_flat[pat_send*L + 4];
                    InData5 = z_flat[pat_send*L + 5];

                    //Assert start so it is seen at upcoming posedge
                    start = 1'b1;

                    //record "posedge_index-1"
                    start_cycle[send_cnt] = cyc;

                    //After posedge, deassert
                    @(posedge clk);
                    start = 1'b0;
                end

                @(negedge clk);
                start = 1'b0;
            end

            begin : RECEIVER
                recv_cnt = 0;
                while (recv_cnt < N_PICK) begin
                    @(negedge clk);

                    if (done) begin
                        pat_recv = PAT_LIST[recv_cnt];

                        //done asserted for the previous posedge => cycle index = cyc-1
                        done_cycle[recv_cnt] = cyc - 1;

                        bits_hat = OutData;
                        bits_err = bits_hat ^ bits_golden[pat_recv];
                        ed_hat   = calc_ED_q16_9(pat_recv, bits_hat);

                        $fwrite(fd_bits, "%b\n", bits_hat);
                        $fwrite(fd_err,  "%b\n", bits_err);
                        $fwrite(fd_ed,   "%b\n", ed_hat);

                        if (bits_hat !== bits_golden[pat_recv]) begin
                            err_cnt = err_cnt + 1;
                            $display("[TB] Pattern %0d (pick #%0d) MISMATCH: got %b, expected %b",
                                     pat_recv, recv_cnt, bits_hat, bits_golden[pat_recv]);
                        end else begin
                            $display("[TB] Pattern %0d (pick #%0d) PASS: %b",
                                     pat_recv, recv_cnt, bits_hat);
                        end

                        if (ed_golden_loaded) begin
                            if (ed_hat !== ed_golden[pat_recv]) begin
                                $display("[TB]   ED mismatch: hwED=%b, goldenED=%b",
                                         ed_hat, ed_golden[pat_recv]);
                            end
                        end

                        // latency in cycles
                        lat = done_cycle[recv_cnt] - start_cycle[recv_cnt];
                        if (lat < min_lat) min_lat = lat;
                        if (lat > max_lat) max_lat = lat;

                        if (lat != EXPECT_LAT) begin
                            $display("[TB] WARNING: latency mismatch at pick #%0d: start_cyc=%0d done_cyc=%0d lat=%0d (expect %0d)",
                                     recv_cnt, start_cycle[recv_cnt], done_cycle[recv_cnt], lat, EXPECT_LAT);
                        end

                        recv_cnt = recv_cnt + 1;
                    end
                end
            end
        join

        $display("");
        $display("==============================================================");
        $display("[TB] PIPELINE TIMING SUMMARY");
        $display("[TB] Clock period = 10 ns. EXPECT_LAT = %0d cycles.", EXPECT_LAT);
        $display("[TB] N_PAT = %0d, N_PICK = %0d", N_PAT, N_PICK);
        $display("[TB] min latency = %0d, max latency = %0d", min_lat, max_lat);
        $display("[TB] Total bit-mismatch patterns = %0d / %0d picks", err_cnt, N_PICK);
        $display("--------------------------------------------------------------");
        $display("[TB] Per-detection latency:");
        for (k = 0; k < N_PICK; k = k + 1) begin
            $display("  pick[%0d] pat=%0d : start_cyc=%0d done_cyc=%0d latency=%0d",
                     k, PAT_LIST[k], start_cycle[k], done_cycle[k], (done_cycle[k]-start_cycle[k]));
        end
        $display("==============================================================");
        $display("");

        $display("[TB] Dumped:");
        $display("     hw_bits_hat_bin.txt");
        $display("     hw_bits_err_bin.txt");
        $display("     hw_ED_bin.txt");
        $display("==============================================================");

        $fclose(fd_bits);
        $fclose(fd_err);
        $fclose(fd_ed);

        $finish;
    end

endmodule
