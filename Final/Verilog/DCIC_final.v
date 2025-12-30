`timescale 1ns/1ps
// ============================================================================
// M11307409_Xizhu_Wang
// DCIC_final: 16-QAM MIMO Decoder
// Algorithm: K-Best
// ============================================================================

module DCIC_final #(
    parameter integer WL_R   = 8,
    parameter integer WL_Z   = 10,
    parameter integer WL_T   = 12,
    parameter integer WL_PED = 16,
    parameter integer FL_R   = 4,
    parameter integer FL_Z   = 4,
    parameter integer FL_T   = 6,
    parameter integer FL_PED = 9
)(
    input  wire                      clk,
    input  wire                      RST,
    input  wire                      flagChannelorData,
    input  wire                      start,
    input  wire signed [WL_Z-1:0]     InData0,
    input  wire signed [WL_Z-1:0]     InData1,
    input  wire signed [WL_Z-1:0]     InData2,
    input  wire signed [WL_Z-1:0]     InData3,
    input  wire signed [WL_Z-1:0]     InData4,
    input  wire signed [WL_Z-1:0]     InData5,
    output reg  [11:0]               OutData,
    output reg                       done
);

    localparam integer K = 4;
    localparam integer L = 6;
    localparam integer PATH_W = 2*L;

    // -------------------------
    // Store R (upper-triangular packed loading, 21 elems) 6x6
    // -------------------------
    reg signed [WL_R-1:0] Rq [0:L-1][0:L-1];
    reg  [4:0]            R_elem_cnt;
    reg                   R_loaded;

    integer i, j, e;

    wire signed [WL_R-1:0] Rin0 = InData0[WL_R-1:0];
    wire signed [WL_R-1:0] Rin1 = InData1[WL_R-1:0];
    wire signed [WL_R-1:0] Rin2 = InData2[WL_R-1:0];
    wire signed [WL_R-1:0] Rin3 = InData3[WL_R-1:0];
    wire signed [WL_R-1:0] Rin4 = InData4[WL_R-1:0];
    wire signed [WL_R-1:0] Rin5 = InData5[WL_R-1:0];

    // helper via case in always
    reg signed [WL_R-1:0] Rin_sel;

    always @(posedge clk or posedge RST) begin
        if (RST) begin
            R_elem_cnt <= 5'd0;
            R_loaded   <= 1'b0;
            for (i = 0; i < L; i = i + 1)
                for (j = 0; j < L; j = j + 1)
                    Rq[i][j] <= {WL_R{1'b0}};
        end else begin
            if (!R_loaded && (flagChannelorData == 1'b1)) begin
                for (e = 0; e < 6; e = e + 1) begin
                    case (e)
                        0: Rin_sel = Rin0;
                        1: Rin_sel = Rin1;
                        2: Rin_sel = Rin2;
                        3: Rin_sel = Rin3;
                        4: Rin_sel = Rin4;
                        default: Rin_sel = Rin5;
                    endcase

                    if ((R_elem_cnt + e) < 21) begin
                        case (R_elem_cnt + e)
                            0 :  Rq[0][0] <= Rin_sel;
                            1 :  Rq[0][1] <= Rin_sel;
                            2 :  Rq[0][2] <= Rin_sel;
                            3 :  Rq[0][3] <= Rin_sel;
                            4 :  Rq[0][4] <= Rin_sel;
                            5 :  Rq[0][5] <= Rin_sel;

                            6 :  Rq[1][1] <= Rin_sel;
                            7 :  Rq[1][2] <= Rin_sel;
                            8 :  Rq[1][3] <= Rin_sel;
                            9 :  Rq[1][4] <= Rin_sel;
                            10:  Rq[1][5] <= Rin_sel;

                            11:  Rq[2][2] <= Rin_sel;
                            12:  Rq[2][3] <= Rin_sel;
                            13:  Rq[2][4] <= Rin_sel;
                            14:  Rq[2][5] <= Rin_sel;

                            15:  Rq[3][3] <= Rin_sel;
                            16:  Rq[3][4] <= Rin_sel;
                            17:  Rq[3][5] <= Rin_sel;

                            18:  Rq[4][4] <= Rin_sel;
                            19:  Rq[4][5] <= Rin_sel;

                            20:  Rq[5][5] <= Rin_sel;
                            default: ;
                        endcase
                    end
                end

                if ((R_elem_cnt + 5'd6) >= 5'd21) begin
                    R_elem_cnt <= 5'd21;
                    R_loaded   <= 1'b1;
                end else begin
                    R_elem_cnt <= R_elem_cnt + 5'd6;
                end
            end
        end
    end

    // z every cycle
    wire start_accept;
    assign start_accept = R_loaded && (flagChannelorData == 1'b0) && start;

    // {z5,z4,z3,z2,z1,z0}
    wire [WL_Z*L-1:0] z_bus;
    assign z_bus = {InData5, InData4, InData3, InData2, InData1, InData0};

    reg               v0;
    reg [WL_Z*L-1:0]   z0;

    always @(posedge clk or posedge RST) begin
        if (RST) begin
            v0 <= 1'b0;
            z0 <= {WL_Z*L{1'b0}};
        end else begin
            v0 <= start_accept;
            z0 <= z_bus;
        end
    end

    // Pack R rows: {R(i,5),R(i,4),...,R(i,0)}
    wire [WL_R*L-1:0] Rrow5 = {Rq[5][5], Rq[5][4], Rq[5][3], Rq[5][2], Rq[5][1], Rq[5][0]};
    wire [WL_R*L-1:0] Rrow4 = {Rq[4][5], Rq[4][4], Rq[4][3], Rq[4][2], Rq[4][1], Rq[4][0]};
    wire [WL_R*L-1:0] Rrow3 = {Rq[3][5], Rq[3][4], Rq[3][3], Rq[3][2], Rq[3][1], Rq[3][0]};
    wire [WL_R*L-1:0] Rrow2 = {Rq[2][5], Rq[2][4], Rq[2][3], Rq[2][2], Rq[2][1], Rq[2][0]};
    wire [WL_R*L-1:0] Rrow1 = {Rq[1][5], Rq[1][4], Rq[1][3], Rq[1][2], Rq[1][1], Rq[1][0]};
    wire [WL_R*L-1:0] Rrow0 = {Rq[0][5], Rq[0][4], Rq[0][3], Rq[0][2], Rq[0][1], Rq[0][0]};

    // Pipeline wires
    wire                v1, v2, v3, v4, v5, v6;
    wire [WL_Z*L-1:0]   z1, z2, z3, z4, z5, z6;
    wire [WL_PED*K-1:0] ped1, ped2, ped3, ped4, ped5, ped6;
    wire [PATH_W*K-1:0] path1, path2, path3, path4, path5, path6;

    // initial parents
    wire [WL_PED-1:0] PED_MAX_CONST = {1'b0, {(WL_PED-1){1'b1}}};

    wire [WL_PED*K-1:0] ped0  = {PED_MAX_CONST, PED_MAX_CONST, PED_MAX_CONST, {WL_PED{1'b0}}};
    wire [PATH_W*K-1:0] path0 = {PATH_W*K{1'b0}};

    // 6 stages pipeline
    kbest_stage #(.K(K),.L(L),.LEV(5),.WL_R(WL_R),.WL_Z(WL_Z),.WL_T(WL_T),.WL_PED(WL_PED),
                  .FL_R(FL_R),.FL_Z(FL_Z),.FL_T(FL_T),.FL_PED(FL_PED))
    U5 (.clk(clk),.rst(RST),.valid_in(v0),
        .z_vec_in(z0),.R_row_in(Rrow5),.parent_ped_in(ped0),.parent_path_in(path0),
        .valid_out(v1),.z_vec_out(z1),.best_ped_out(ped1),.best_path_out(path1));

    kbest_stage #(.K(K),.L(L),.LEV(4),.WL_R(WL_R),.WL_Z(WL_Z),.WL_T(WL_T),.WL_PED(WL_PED),
                  .FL_R(FL_R),.FL_Z(FL_Z),.FL_T(FL_T),.FL_PED(FL_PED))
    U4 (.clk(clk),.rst(RST),.valid_in(v1),
        .z_vec_in(z1),.R_row_in(Rrow4),.parent_ped_in(ped1),.parent_path_in(path1),
        .valid_out(v2),.z_vec_out(z2),.best_ped_out(ped2),.best_path_out(path2));

    kbest_stage #(.K(K),.L(L),.LEV(3),.WL_R(WL_R),.WL_Z(WL_Z),.WL_T(WL_T),.WL_PED(WL_PED),
                  .FL_R(FL_R),.FL_Z(FL_Z),.FL_T(FL_T),.FL_PED(FL_PED))
    U3 (.clk(clk),.rst(RST),.valid_in(v2),
        .z_vec_in(z2),.R_row_in(Rrow3),.parent_ped_in(ped2),.parent_path_in(path2),
        .valid_out(v3),.z_vec_out(z3),.best_ped_out(ped3),.best_path_out(path3));

    kbest_stage #(.K(K),.L(L),.LEV(2),.WL_R(WL_R),.WL_Z(WL_Z),.WL_T(WL_T),.WL_PED(WL_PED),
                  .FL_R(FL_R),.FL_Z(FL_Z),.FL_T(FL_T),.FL_PED(FL_PED))
    U2 (.clk(clk),.rst(RST),.valid_in(v3),
        .z_vec_in(z3),.R_row_in(Rrow2),.parent_ped_in(ped3),.parent_path_in(path3),
        .valid_out(v4),.z_vec_out(z4),.best_ped_out(ped4),.best_path_out(path4));

    kbest_stage #(.K(K),.L(L),.LEV(1),.WL_R(WL_R),.WL_Z(WL_Z),.WL_T(WL_T),.WL_PED(WL_PED),
                  .FL_R(FL_R),.FL_Z(FL_Z),.FL_T(FL_T),.FL_PED(FL_PED))
    U1 (.clk(clk),.rst(RST),.valid_in(v4),
        .z_vec_in(z4),.R_row_in(Rrow1),.parent_ped_in(ped4),.parent_path_in(path4),
        .valid_out(v5),.z_vec_out(z5),.best_ped_out(ped5),.best_path_out(path5));

    kbest_stage #(.K(K),.L(L),.LEV(0),.WL_R(WL_R),.WL_Z(WL_Z),.WL_T(WL_T),.WL_PED(WL_PED),
                  .FL_R(FL_R),.FL_Z(FL_Z),.FL_T(FL_T),.FL_PED(FL_PED))
    U0 (.clk(clk),.rst(RST),.valid_in(v5),
        .z_vec_in(z5),.R_row_in(Rrow0),.parent_ped_in(ped5),.parent_path_in(path5),
        .valid_out(v6),.z_vec_out(z6),.best_ped_out(ped6),.best_path_out(path6));

    // ------------------------------------------------------------------------
    // Final pick
    // ------------------------------------------------------------------------
    wire [WL_PED-1:0] ped6_0 = ped6[15:0];
    wire [WL_PED-1:0] ped6_1 = ped6[31:16];
    wire [WL_PED-1:0] ped6_2 = ped6[47:32];
    wire [WL_PED-1:0] ped6_3 = ped6[63:48];

    wire [PATH_W-1:0] path6_0 = path6[11:0];
    wire [PATH_W-1:0] path6_1 = path6[23:12];
    wire [PATH_W-1:0] path6_2 = path6[35:24];
    wire [PATH_W-1:0] path6_3 = path6[47:36];

    reg [1:0] best_idx;
    reg signed [WL_PED-1:0] best_ped_val;

    reg signed [WL_PED-1:0] p1s, p2s, p3s;

    always @* begin
        best_idx     = 2'd0;
        best_ped_val = $signed(ped6_0);

        p1s = $signed(ped6_1);
        p2s = $signed(ped6_2);
        p3s = $signed(ped6_3);

        if (p1s < best_ped_val) begin best_ped_val = p1s; best_idx = 2'd1; end
        if (p2s < best_ped_val) begin best_ped_val = p2s; best_idx = 2'd2; end
        if (p3s < best_ped_val) begin best_ped_val = p3s; best_idx = 2'd3; end
    end

    reg [PATH_W-1:0] best_path0;
    always @* begin
        case (best_idx)
            2'd0: best_path0 = path6_0;
            2'd1: best_path0 = path6_1;
            2'd2: best_path0 = path6_2;
            default: best_path0 = path6_3;
        endcase
    end

    wire [1:0] x0 = best_path0[ 1: 0];
    wire [1:0] x1 = best_path0[ 3: 2];
    wire [1:0] x2 = best_path0[ 5: 4];
    wire [1:0] x3 = best_path0[ 7: 6];
    wire [1:0] x4 = best_path0[ 9: 8];
    wire [1:0] x5 = best_path0[11:10];

    // Match TB encoding
    wire [11:0] out_bits = {x0, x3, x1, x4, x2, x5};

    // ------------------------------------------------------------------------
    // Output register
    // ------------------------------------------------------------------------
    always @(posedge clk or posedge RST) begin
        if (RST) begin
            OutData <= 12'd0;
            done    <= 1'b0;
        end else begin
            done <= v6;
            if (v6) OutData <= out_bits;
        end
    end

endmodule


// ============================================================================
// Submodule: kbest_stage
// ============================================================================
module kbest_stage #(
    parameter integer K      = 4,   // K-best
    parameter integer L      = 6,   // fixed=6
    parameter integer LEV    = 5,   // 5..0

    parameter integer WL_R   = 8,
    parameter integer WL_Z   = 10,
    parameter integer WL_T   = 12,
    parameter integer WL_PED = 16,

    parameter integer FL_R   = 4,
    parameter integer FL_Z   = 4,
    parameter integer FL_T   = 6,
    parameter integer FL_PED = 9
)(
    input  wire                      clk,
    input  wire                      rst,
    input  wire                      valid_in,

    input  wire [WL_Z*L-1:0]         z_vec_in,        // {z5,z4,z3,z2,z1,z0}, z0 at LSB
    input  wire [WL_R*L-1:0]         R_row_in,        // {R5,R4,R3,R2,R1,R0}, R0 at LSB
    input  wire [WL_PED*K-1:0]       parent_ped_in,   // {p3,p2,p1,p0}, p0 at LSB
    input  wire [2*L*K-1:0]          parent_path_in,  // {path3,path2,path1,path0}, path0 at LSB

    output reg                       valid_out,
    output reg  [WL_Z*L-1:0]         z_vec_out,
    output reg  [WL_PED*K-1:0]       best_ped_out,
    output reg  [2*L*K-1:0]          best_path_out
);

    localparam integer PATH_W    = 2*L;        // 12
    localparam integer NCAND     = 16;         // 4*4
    localparam integer T_ACC_W   = 32;
    localparam integer PED_ACC_W = 32;
    localparam integer MUL_Rx_W  = WL_R + 4;   // 12

    localparam integer SHIFT_T_Z = (FL_T - FL_Z);
    localparam integer SHIFT_T_R = (FL_T - FL_R);
    localparam integer SHIFT_PED = (2*FL_T - FL_PED);

    localparam [PATH_W-1:0] PATH_KEEP_MASK = ({PATH_W{1'b1}} << (2*LEV));

    localparam signed [T_ACC_W-1:0]   T_MAX_EXT   = (32'sd1 << (WL_T-1)) - 32'sd1;
    localparam signed [T_ACC_W-1:0]   T_MIN_EXT   = - (32'sd1 << (WL_T-1));
    localparam signed [PED_ACC_W-1:0] PED_MAX_EXT = (32'sd1 << (WL_PED-1)) - 32'sd1;
    localparam signed [PED_ACC_W-1:0] PED_MIN_EXT = - (32'sd1 << (WL_PED-1));

    localparam [WL_PED-1:0] PED_MAX_CONST = {1'b0, {(WL_PED-1){1'b1}}};
    localparam [WL_PED-1:0] PED_MIN_CONST = {1'b1, {(WL_PED-1){1'b0}}};

    // unpack z
    wire signed [WL_Z-1:0] z0_s, z1_s, z2_s, z3_s, z4_s, z5_s;
    assign z0_s = z_vec_in[ 9: 0];
    assign z1_s = z_vec_in[19:10];
    assign z2_s = z_vec_in[29:20];
    assign z3_s = z_vec_in[39:30];
    assign z4_s = z_vec_in[49:40];
    assign z5_s = z_vec_in[59:50];

    // unpack R row
    wire signed [WL_R-1:0] R0_s, R1_s, R2_s, R3_s, R4_s, R5_s;
    assign R0_s = R_row_in[ 7: 0];
    assign R1_s = R_row_in[15: 8];
    assign R2_s = R_row_in[23:16];
    assign R3_s = R_row_in[31:24];
    assign R4_s = R_row_in[39:32];
    assign R5_s = R_row_in[47:40];

    // unpack parents
    wire [WL_PED-1:0] ped_p0, ped_p1, ped_p2, ped_p3;
    wire [PATH_W-1:0] path_p0, path_p1, path_p2, path_p3;

    assign ped_p0  = parent_ped_in[15:0];
    assign ped_p1  = parent_ped_in[31:16];
    assign ped_p2  = parent_ped_in[47:32];
    assign ped_p3  = parent_ped_in[63:48];

    assign path_p0 = parent_path_in[11:0];
    assign path_p1 = parent_path_in[23:12];
    assign path_p2 = parent_path_in[35:24];
    assign path_p3 = parent_path_in[47:36];

    // best memories
    reg [WL_PED-1:0]  best_ped_c  [0:K-1];
    reg [PATH_W-1:0]  best_path_c [0:K-1];

    reg [WL_PED*K-1:0] best_ped_pack;
    reg [PATH_W*K-1:0] best_path_pack;

    // temps
    integer p, m, ii;
    reg [WL_PED-1:0] base_ped;
    reg [PATH_W-1:0] base_path;

    reg [PATH_W-1:0] path_tmp;

    reg signed [WL_Z-1:0]     zlev;
    reg signed [T_ACC_W-1:0]  acc_base;
    reg signed [T_ACC_W-1:0]  acc_parent_base;  //
    reg signed [T_ACC_W-1:0]  acc;
    reg signed [T_ACC_W-1:0]  term;

    reg signed [T_ACC_W-1:0]  fixed_sum;        // 

    reg signed [MUL_Rx_W-1:0] prod;

    reg signed [WL_T-1:0] T_sat;
    reg signed [2*WL_T-1:0]    t_sq;
    reg signed [PED_ACC_W-1:0] t_sq_ext;
    reg signed [PED_ACC_W-1:0] ped_acc;
    reg [WL_PED-1:0]           ped_sat;

    // decoded PAM
    reg [1:0]        xi;
    reg signed [3:0] xv;
    reg signed [3:0] xv_lev;          // 
    reg signed [WL_R-1:0] Rdiag_s;    // 

    // insertion 
    reg signed [WL_PED-1:0] ped_s0, ped_s1, ped_s2, ped_s3;

    // =========================================================================
    // combinational: generate candidates + streaming select K minima 
    // =========================================================================
    always @* begin
        // init best
        for (ii = 0; ii < K; ii = ii + 1) begin
            best_ped_c[ii]  = PED_MAX_CONST;
            best_path_c[ii] = {PATH_W{1'b0}};
        end

        // select z(LEV) once 
        case (LEV)
            0: zlev = z0_s;
            1: zlev = z1_s;
            2: zlev = z2_s;
            3: zlev = z3_s;
            4: zlev = z4_s;
            default: zlev = z5_s;
        endcase

        // acc_base = z aligned to FL_T once
        acc_base = {{(T_ACC_W-WL_Z){zlev[WL_Z-1]}}, zlev};
        if (SHIFT_T_Z >= 0) acc_base = acc_base <<< SHIFT_T_Z;
        else                acc_base = acc_base >>> (-SHIFT_T_Z);

        // diag coefficient R(LEV,LEV) once
        case (LEV)
            0: Rdiag_s = R0_s;
            1: Rdiag_s = R1_s;
            2: Rdiag_s = R2_s;
            3: Rdiag_s = R3_s;
            4: Rdiag_s = R4_s;
            default: Rdiag_s = R5_s;
        endcase

        if (valid_in) begin
            for (p = 0; p < 4; p = p + 1) begin
                case (p)
                    0: begin base_ped = ped_p0; base_path = path_p0; end
                    1: begin base_ped = ped_p1; base_path = path_p1; end
                    2: begin base_ped = ped_p2; base_path = path_p2; end
                    default: begin base_ped = ped_p3; base_path = path_p3; end
                endcase

                // ------------------------------------------------------------
                fixed_sum = 32'sd0;

                case (LEV)
                    5: begin
                        // no fixed terms
                        fixed_sum = 32'sd0;
                    end

                    4: begin
                        // only x5 term: R5_s * x5
                        xi = base_path[11:10];
                        case (xi)
                            2'b00: xv = -4'sd3;
                            2'b01: xv = -4'sd1;
                            2'b10: xv =  4'sd1;
                            default: xv =  4'sd3;
                        endcase
                        prod = $signed(R5_s) * $signed(xv);
                        term = {{(T_ACC_W-MUL_Rx_W){prod[MUL_Rx_W-1]}}, prod};
                        if (SHIFT_T_R >= 0) term = term <<< SHIFT_T_R; else term = term >>> (-SHIFT_T_R);
                        fixed_sum = fixed_sum + term;
                    end

                    3: begin
                        // x4 + x5 terms
                        xi = base_path[9:8];
                        case (xi)
                            2'b00: xv = -4'sd3;
                            2'b01: xv = -4'sd1;
                            2'b10: xv =  4'sd1;
                            default: xv =  4'sd3;
                        endcase
                        prod = $signed(R4_s) * $signed(xv);
                        term = {{(T_ACC_W-MUL_Rx_W){prod[MUL_Rx_W-1]}}, prod};
                        if (SHIFT_T_R >= 0) term = term <<< SHIFT_T_R; else term = term >>> (-SHIFT_T_R);
                        fixed_sum = fixed_sum + term;

                        xi = base_path[11:10];
                        case (xi)
                            2'b00: xv = -4'sd3;
                            2'b01: xv = -4'sd1;
                            2'b10: xv =  4'sd1;
                            default: xv =  4'sd3;
                        endcase
                        prod = $signed(R5_s) * $signed(xv);
                        term = {{(T_ACC_W-MUL_Rx_W){prod[MUL_Rx_W-1]}}, prod};
                        if (SHIFT_T_R >= 0) term = term <<< SHIFT_T_R; else term = term >>> (-SHIFT_T_R);
                        fixed_sum = fixed_sum + term;
                    end

                    2: begin
                        // x3 + x4 + x5 terms
                        xi = base_path[7:6];
                        case (xi)
                            2'b00: xv = -4'sd3;
                            2'b01: xv = -4'sd1;
                            2'b10: xv =  4'sd1;
                            default: xv =  4'sd3;
                        endcase
                        prod = $signed(R3_s) * $signed(xv);
                        term = {{(T_ACC_W-MUL_Rx_W){prod[MUL_Rx_W-1]}}, prod};
                        if (SHIFT_T_R >= 0) term = term <<< SHIFT_T_R; else term = term >>> (-SHIFT_T_R);
                        fixed_sum = fixed_sum + term;

                        xi = base_path[9:8];
                        case (xi)
                            2'b00: xv = -4'sd3;
                            2'b01: xv = -4'sd1;
                            2'b10: xv =  4'sd1;
                            default: xv =  4'sd3;
                        endcase
                        prod = $signed(R4_s) * $signed(xv);
                        term = {{(T_ACC_W-MUL_Rx_W){prod[MUL_Rx_W-1]}}, prod};
                        if (SHIFT_T_R >= 0) term = term <<< SHIFT_T_R; else term = term >>> (-SHIFT_T_R);
                        fixed_sum = fixed_sum + term;

                        xi = base_path[11:10];
                        case (xi)
                            2'b00: xv = -4'sd3;
                            2'b01: xv = -4'sd1;
                            2'b10: xv =  4'sd1;
                            default: xv =  4'sd3;
                        endcase
                        prod = $signed(R5_s) * $signed(xv);
                        term = {{(T_ACC_W-MUL_Rx_W){prod[MUL_Rx_W-1]}}, prod};
                        if (SHIFT_T_R >= 0) term = term <<< SHIFT_T_R; else term = term >>> (-SHIFT_T_R);
                        fixed_sum = fixed_sum + term;
                    end

                    1: begin
                        // x2 + x3 + x4 + x5 terms
                        xi = base_path[5:4];
                        case (xi)
                            2'b00: xv = -4'sd3;
                            2'b01: xv = -4'sd1;
                            2'b10: xv =  4'sd1;
                            default: xv =  4'sd3;
                        endcase
                        prod = $signed(R2_s) * $signed(xv);
                        term = {{(T_ACC_W-MUL_Rx_W){prod[MUL_Rx_W-1]}}, prod};
                        if (SHIFT_T_R >= 0) term = term <<< SHIFT_T_R; else term = term >>> (-SHIFT_T_R);
                        fixed_sum = fixed_sum + term;

                        xi = base_path[7:6];
                        case (xi)
                            2'b00: xv = -4'sd3;
                            2'b01: xv = -4'sd1;
                            2'b10: xv =  4'sd1;
                            default: xv =  4'sd3;
                        endcase
                        prod = $signed(R3_s) * $signed(xv);
                        term = {{(T_ACC_W-MUL_Rx_W){prod[MUL_Rx_W-1]}}, prod};
                        if (SHIFT_T_R >= 0) term = term <<< SHIFT_T_R; else term = term >>> (-SHIFT_T_R);
                        fixed_sum = fixed_sum + term;

                        xi = base_path[9:8];
                        case (xi)
                            2'b00: xv = -4'sd3;
                            2'b01: xv = -4'sd1;
                            2'b10: xv =  4'sd1;
                            default: xv =  4'sd3;
                        endcase
                        prod = $signed(R4_s) * $signed(xv);
                        term = {{(T_ACC_W-MUL_Rx_W){prod[MUL_Rx_W-1]}}, prod};
                        if (SHIFT_T_R >= 0) term = term <<< SHIFT_T_R; else term = term >>> (-SHIFT_T_R);
                        fixed_sum = fixed_sum + term;

                        xi = base_path[11:10];
                        case (xi)
                            2'b00: xv = -4'sd3;
                            2'b01: xv = -4'sd1;
                            2'b10: xv =  4'sd1;
                            default: xv =  4'sd3;
                        endcase
                        prod = $signed(R5_s) * $signed(xv);
                        term = {{(T_ACC_W-MUL_Rx_W){prod[MUL_Rx_W-1]}}, prod};
                        if (SHIFT_T_R >= 0) term = term <<< SHIFT_T_R; else term = term >>> (-SHIFT_T_R);
                        fixed_sum = fixed_sum + term;
                    end

                    default: begin // LEV=0
                        // x1 + x2 + x3 + x4 + x5 terms
                        xi = base_path[3:2];
                        case (xi)
                            2'b00: xv = -4'sd3;
                            2'b01: xv = -4'sd1;
                            2'b10: xv =  4'sd1;
                            default: xv =  4'sd3;
                        endcase
                        prod = $signed(R1_s) * $signed(xv);
                        term = {{(T_ACC_W-MUL_Rx_W){prod[MUL_Rx_W-1]}}, prod};
                        if (SHIFT_T_R >= 0) term = term <<< SHIFT_T_R; else term = term >>> (-SHIFT_T_R);
                        fixed_sum = fixed_sum + term;

                        xi = base_path[5:4];
                        case (xi)
                            2'b00: xv = -4'sd3;
                            2'b01: xv = -4'sd1;
                            2'b10: xv =  4'sd1;
                            default: xv =  4'sd3;
                        endcase
                        prod = $signed(R2_s) * $signed(xv);
                        term = {{(T_ACC_W-MUL_Rx_W){prod[MUL_Rx_W-1]}}, prod};
                        if (SHIFT_T_R >= 0) term = term <<< SHIFT_T_R; else term = term >>> (-SHIFT_T_R);
                        fixed_sum = fixed_sum + term;

                        xi = base_path[7:6];
                        case (xi)
                            2'b00: xv = -4'sd3;
                            2'b01: xv = -4'sd1;
                            2'b10: xv =  4'sd1;
                            default: xv =  4'sd3;
                        endcase
                        prod = $signed(R3_s) * $signed(xv);
                        term = {{(T_ACC_W-MUL_Rx_W){prod[MUL_Rx_W-1]}}, prod};
                        if (SHIFT_T_R >= 0) term = term <<< SHIFT_T_R; else term = term >>> (-SHIFT_T_R);
                        fixed_sum = fixed_sum + term;

                        xi = base_path[9:8];
                        case (xi)
                            2'b00: xv = -4'sd3;
                            2'b01: xv = -4'sd1;
                            2'b10: xv =  4'sd1;
                            default: xv =  4'sd3;
                        endcase
                        prod = $signed(R4_s) * $signed(xv);
                        term = {{(T_ACC_W-MUL_Rx_W){prod[MUL_Rx_W-1]}}, prod};
                        if (SHIFT_T_R >= 0) term = term <<< SHIFT_T_R; else term = term >>> (-SHIFT_T_R);
                        fixed_sum = fixed_sum + term;

                        xi = base_path[11:10];
                        case (xi)
                            2'b00: xv = -4'sd3;
                            2'b01: xv = -4'sd1;
                            2'b10: xv =  4'sd1;
                            default: xv =  4'sd3;
                        endcase
                        prod = $signed(R5_s) * $signed(xv);
                        term = {{(T_ACC_W-MUL_Rx_W){prod[MUL_Rx_W-1]}}, prod};
                        if (SHIFT_T_R >= 0) term = term <<< SHIFT_T_R; else term = term >>> (-SHIFT_T_R);
                        fixed_sum = fixed_sum + term;
                    end
                endcase

                acc_parent_base = acc_base - fixed_sum;

                // ------------------------------------------------------------
                // 4 children: only differ in x(LEV) (from m)
                // ------------------------------------------------------------
                for (m = 0; m < 4; m = m + 1) begin
                    // set x(LEV)=m, keep decided bits (>=LEV)
                    path_tmp = base_path & PATH_KEEP_MASK;
                    path_tmp[2*LEV+1 : 2*LEV] = m[1:0];

                    // start from per-parent base
                    acc = acc_parent_base;

                    // x(LEV) from m directly (avoid re-decode)
                    case (m[1:0])
                        2'b00: xv_lev = -4'sd3;
                        2'b01: xv_lev = -4'sd1;
                        2'b10: xv_lev =  4'sd1;
                        default: xv_lev =  4'sd3;
                    endcase

                    // subtract diag term: R(LEV,LEV)*x(LEV)
                    prod = $signed(Rdiag_s) * $signed(xv_lev);
                    term = {{(T_ACC_W-MUL_Rx_W){prod[MUL_Rx_W-1]}}, prod};
                    if (SHIFT_T_R >= 0) term = term <<< SHIFT_T_R; else term = term >>> (-SHIFT_T_R);
                    acc = acc - term;

                    // saturate acc -> T_sat
                    if (acc > T_MAX_EXT)      T_sat = T_MAX_EXT[WL_T-1:0];
                    else if (acc < T_MIN_EXT) T_sat = T_MIN_EXT[WL_T-1:0];
                    else                      T_sat = acc[WL_T-1:0];

                    // t_sq
                    t_sq = $signed(T_sat) * $signed(T_sat);
                    t_sq_ext = {{(PED_ACC_W-(2*WL_T)){t_sq[2*WL_T-1]}}, t_sq};

                    // scale to FL_PED (rounding)
                    if (SHIFT_PED > 0) begin
                        t_sq_ext = t_sq_ext + (32'sd1 << (SHIFT_PED-1));
                        t_sq_ext = t_sq_ext >>> SHIFT_PED;
                    end
                    else if (SHIFT_PED < 0) begin
                        t_sq_ext = t_sq_ext <<< (-SHIFT_PED);
                    end

                    // add parent ped
                    ped_acc = {{(PED_ACC_W-WL_PED){base_ped[WL_PED-1]}}, base_ped} + t_sq_ext;

                    // saturate PED
                    if (ped_acc > PED_MAX_EXT)      ped_sat = PED_MAX_CONST;
                    else if (ped_acc < PED_MIN_EXT) ped_sat = PED_MIN_CONST;
                    else                            ped_sat = ped_acc[WL_PED-1:0];

                    // --------------------------------------------------------
                    // Streaming Top-K insertion (stable with strict '<')
                    // Keep best_ped_c[0]..[3] sorted ascending
                    // --------------------------------------------------------
                    ped_s0 = $signed(best_ped_c[0]);
                    ped_s1 = $signed(best_ped_c[1]);
                    ped_s2 = $signed(best_ped_c[2]);
                    ped_s3 = $signed(best_ped_c[3]);

                    if ($signed(ped_sat) < ped_s0) begin
                        best_ped_c[3]  = best_ped_c[2];
                        best_path_c[3] = best_path_c[2];
                        best_ped_c[2]  = best_ped_c[1];
                        best_path_c[2] = best_path_c[1];
                        best_ped_c[1]  = best_ped_c[0];
                        best_path_c[1] = best_path_c[0];
                        best_ped_c[0]  = ped_sat;
                        best_path_c[0] = path_tmp;
                    end else if ($signed(ped_sat) < ped_s1) begin
                        best_ped_c[3]  = best_ped_c[2];
                        best_path_c[3] = best_path_c[2];
                        best_ped_c[2]  = best_ped_c[1];
                        best_path_c[2] = best_path_c[1];
                        best_ped_c[1]  = ped_sat;
                        best_path_c[1] = path_tmp;
                    end else if ($signed(ped_sat) < ped_s2) begin
                        best_ped_c[3]  = best_ped_c[2];
                        best_path_c[3] = best_path_c[2];
                        best_ped_c[2]  = ped_sat;
                        best_path_c[2] = path_tmp;
                    end else if ($signed(ped_sat) < ped_s3) begin
                        best_ped_c[3]  = ped_sat;
                        best_path_c[3] = path_tmp;
                    end
                end
            end
        end

        // pack (p0/path0 at LSB)
        best_ped_pack  = { best_ped_c[3],  best_ped_c[2],  best_ped_c[1],  best_ped_c[0] };
        best_path_pack = { best_path_c[3], best_path_c[2], best_path_c[1], best_path_c[0] };
    end

    // 1-cycle pipeline regs
    always @(posedge clk or posedge rst) begin
        if (rst) begin
            valid_out     <= 1'b0;
            z_vec_out     <= {WL_Z*L{1'b0}};
            best_ped_out  <= {WL_PED*K{1'b0}};
            best_path_out <= {PATH_W*K{1'b0}};
        end else begin
            valid_out     <= valid_in;
            z_vec_out     <= z_vec_in;
            best_ped_out  <= best_ped_pack;
            best_path_out <= best_path_pack;
        end
    end

endmodule
