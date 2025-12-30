`timescale 1ns/1ps
module timing_correlator_bank (
    input  wire               CLK,
    input  wire               RST,               //async active-high

    input  wire               Valid,             
    input  wire signed [10:0] RxSignalReal,      //S0.10
    input  wire signed [10:0] RxSignalImag,      //S0.10
    input  wire               Sp16,              //0=+1, 1=-1 (LSB-first)

    output reg                done,              
    output reg  signed [3:0]  v_hat              //-5..+5 (two's complement)
);
    localparam integer ACC_W   = 15;             //累加器位寬
    localparam integer N_SAMP  = 26;             //
    localparam integer VNUM    = 11;             //v = -5..+5
    localparam signed  [3:0] VMIN_S = -5;

    //---------------- 26-cycle----------------
    reg [4:0] cyc; // 0..25
    always @(posedge CLK or posedge RST) begin
        if (RST)       cyc <= 5'd0;
        else if (Valid) begin
            if (cyc != (N_SAMP-1)) cyc <= cyc + 5'd1;
        end
    end

    wire sp_stream = (cyc < 5'd16) ? Sp16  : 1'b0;
    wire en_stream = (cyc < 5'd16) ? Valid : 1'b0;

    //---------------- 11 組累加器（en/sp shift） ----------------
    wire [VNUM:0] sp_chain;
    wire [VNUM:0] en_chain;
    assign sp_chain[0] = sp_stream;
    assign en_chain[0] = en_stream;

    wire signed [ACC_W-1:0] acc_i [0:VNUM-1];
    wire signed [ACC_W-1:0] acc_q [0:VNUM-1];

    genvar gi;
    generate
        for (gi=0; gi<VNUM; gi=gi+1) begin : G_ACC
            corr16_accum #(.ACC_W(ACC_W)) u_acc (
                .CLK        (CLK),
                .RST        (RST),              
                .en         (en_chain[gi]),     
                .sp_bit     (sp_chain[gi]),     
                .in_i       (RxSignalReal),
                .in_q       (RxSignalImag),
                .acc_i      (acc_i[gi]),
                .acc_q      (acc_q[gi]),
                .sp_bit_out (sp_chain[gi+1]),
                .en_out     (en_chain[gi+1])
            );
        end
    endgenerate

    // ===============================================================
    //  兩乘法器 + 一比較器
    //  S0: I^2 
    //  S1/S2: I^2 + Q^2 比較 best_power 更新 v_hat
    //  最後送 done
    // ===============================================================

    // ----  S0: I^2  ----
    reg        s0_run;               //
    reg  [3:0] v_s0;                 //0..10
    reg signed [ACC_W-1:0] acc_i_sel_s0;

    always @* begin
        case (v_s0)
          4'd0:  acc_i_sel_s0 = acc_i[0];
          4'd1:  acc_i_sel_s0 = acc_i[1];
          4'd2:  acc_i_sel_s0 = acc_i[2];
          4'd3:  acc_i_sel_s0 = acc_i[3];
          4'd4:  acc_i_sel_s0 = acc_i[4];
          4'd5:  acc_i_sel_s0 = acc_i[5];
          4'd6:  acc_i_sel_s0 = acc_i[6];
          4'd7:  acc_i_sel_s0 = acc_i[7];
          4'd8:  acc_i_sel_s0 = acc_i[8];
          4'd9:  acc_i_sel_s0 = acc_i[9];
          4'd10: acc_i_sel_s0 = acc_i[10];
          default: acc_i_sel_s0 = '0;
        endcase
    end

    wire signed [2*ACC_W-1:0] i_sq_wire = acc_i_sel_s0 * acc_i_sel_s0;

    reg [2*ACC_W:0] i2_s0;   
    reg [3:0]               v_s0_d;  
    reg                     s1_en;    

    always @(posedge CLK or posedge RST) begin
        if (RST) begin
            s0_run <= 1'b0;
            v_s0   <= 4'd0;
            i2_s0  <= '0;
            v_s0_d <= 4'd0;
            s1_en  <= 1'b0;
        end else begin
            if (!s0_run && (cyc == 5'd15) && Valid) begin
                s0_run <= 1'b1;
                v_s0   <= 4'd0;
            end

            if (s0_run && (v_s0 <= 4'd10)) begin
                i2_s0  <= {1'b0, i_sq_wire};
                v_s0_d <= v_s0;
                s1_en  <= 1'b1;
                v_s0   <= v_s0 + 4'd1;   //下一個 v
            end else begin
                s1_en  <= 1'b0;
            end
        end
    end

    //---- S1/S2: Q^2 + I^2 直接比較 ----
    reg signed [ACC_W-1:0] acc_q_sel_s1;
    always @* begin
        case (v_s0_d)
          4'd0:  acc_q_sel_s1 = acc_q[0];
          4'd1:  acc_q_sel_s1 = acc_q[1];
          4'd2:  acc_q_sel_s1 = acc_q[2];
          4'd3:  acc_q_sel_s1 = acc_q[3];
          4'd4:  acc_q_sel_s1 = acc_q[4];
          4'd5:  acc_q_sel_s1 = acc_q[5];
          4'd6:  acc_q_sel_s1 = acc_q[6];
          4'd7:  acc_q_sel_s1 = acc_q[7];
          4'd8:  acc_q_sel_s1 = acc_q[8];
          4'd9:  acc_q_sel_s1 = acc_q[9];
          4'd10: acc_q_sel_s1 = acc_q[10];
          default: acc_q_sel_s1 = '0;
        endcase
    end

    wire signed [2*ACC_W-1:0] q_sq_wire = acc_q_sel_s1 * acc_q_sel_s1;
    wire [2*ACC_W:0]  mag_curr  = i2_s0 + {1'b0, q_sq_wire};
    reg  [2*ACC_W:0]  best_power;          //最大 |R|^2

    always @(posedge CLK or posedge RST) begin
        if (RST) begin
            best_power <= '0;
            v_hat      <= VMIN_S;
            done       <= 1'b0;
        end else begin
            //比較 + 更新 v_hat
            if (s1_en) begin
                if (mag_curr > best_power) begin
                    best_power <= mag_curr;
                    v_hat      <= $signed(v_s0_d) + VMIN_S;
                end
            end

            //拉 done
            done <= (s1_en && (v_s0_d == 4'd10));
        end
    end

endmodule

// ================================================================
// corr16_accum ：16-tap ±1 累加器
// ================================================================
module corr16_accum #(
    parameter integer ACC_W = 15
)(
    input  wire                    CLK,
    input  wire                    RST,      //async active-high
    input  wire                    en,       //
    input  wire                    sp_bit,   //0:+1, 1:-1

    input  wire signed [10:0]      in_i,     //S0.10
    input  wire signed [10:0]      in_q,     //S0.10

    output reg  signed [ACC_W-1:0] acc_i,
    output reg  signed [ACC_W-1:0] acc_q,
    output reg                     sp_bit_out,
    output reg                     en_out
);
    // sign-extend
    wire signed [ACC_W-1:0] sx_i = {{(ACC_W-11){in_i[10]}}, in_i};
    wire signed [ACC_W-1:0] sx_q = {{(ACC_W-11){in_q[10]}}, in_q};

    always @(posedge CLK or posedge RST) begin
        if (RST) begin
            acc_i      <= '0;
            acc_q      <= '0;
            sp_bit_out <= 1'b0;
            en_out     <= 1'b0;
        end else begin
            sp_bit_out <= sp_bit;
            en_out     <= en;

            if (en) begin
                case (sp_bit)
                1'b0: begin 
                    acc_i <= acc_i + sx_i; 
                    acc_q <= acc_q + sx_q; 
                end
                1'b1: begin 
                    acc_i <= acc_i - sx_i; 
                    acc_q <= acc_q - sx_q; 
                end
                endcase
            end
        end
    end
endmodule
