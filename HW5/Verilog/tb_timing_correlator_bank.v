`timescale 1ns/1ps
module tb_timing_correlator_bank;

  // ===== Clock / Reset =====
  reg CLK = 0;
  always #5 CLK = ~CLK;                // 100 MHz

  reg RST;
  initial begin
    RST = 1;
    repeat (4) @(posedge CLK);
    RST = 0;                           // release reset
  end

  // ===== DUT interface =====
  reg               Valid;
  reg               Sp16;              // 0:+1, 1:-1 (first 16 cycles)
  reg  signed [10:0] RxSignalReal;     // S0.10
  reg  signed [10:0] RxSignalImag;     // S0.10
  wire              done;
  wire signed [3:0] v_hat;             // -5..+5

  timing_correlator_bank dut (
    .CLK          (CLK),
    .RST          (RST),
    .Valid        (Valid),
    .RxSignalReal (RxSignalReal),
    .RxSignalImag (RxSignalImag),
    .Sp16         (Sp16),
    .done         (done),
    .v_hat        (v_hat)
  );

  //
  localparam [15:0] SP16_MASK = 16'h1AF1;
  localparam        SP_LSB_FIRST = 1'b1;   // 1: LSB-first ; 0: MSB-first
  localparam [5:0]  N_SAMP = 26;

  reg  signed [10:0] I [0:N_SAMP-1];
  reg  signed [10:0] Q [0:N_SAMP-1];

//   initial begin
//     // I (26 lines)
//     I[ 0]=11'sb11110101011;  I[ 1]=11'sb00010011010;  I[ 2]=11'sb11101100110;
//     I[ 3]=11'sb00010011010;  I[ 4]=11'sb11101100110;  I[ 5]=11'sb11110101011;
//     I[ 6]=11'sb00010011010;  I[ 7]=11'sb00001010101;  I[ 8]=11'sb00001010101;
//     I[ 9]=11'sb11101100110;  I[10]=11'sb00010011010;  I[11]=11'sb00001010101;
//     I[12]=11'sb00001010101;  I[13]=11'sb11101100110;  I[14]=11'sb11110101011;
//     I[15]=11'sb11110101011;  I[16]=11'sb11110101011;  I[17]=11'sb00010011010;
//     I[18]=11'sb11101100110;  I[19]=11'sb00010011010;  I[20]=11'sb11101100110;
//     I[21]=11'sb11110101011;  I[22]=11'sb00010011010;  I[23]=11'sb00001010101;
//     I[24]=11'sb00001010101;  I[25]=11'sb11111000011;

//     // Q (26 lines)
//     Q[ 0]=11'sb11111101111;  Q[ 1]=11'sb00001110111;  Q[ 2]=11'sb11110001001;
//     Q[ 3]=11'sb00001110111;  Q[ 4]=11'sb11110001001;  Q[ 5]=11'sb11111101111;
//     Q[ 6]=11'sb00001110111;  Q[ 7]=11'sb00000010001;  Q[ 8]=11'sb00000010001;
//     Q[ 9]=11'sb11110001001;  Q[10]=11'sb00001110111;  Q[11]=11'sb00000010001;
//     Q[12]=11'sb00000010001;  Q[13]=11'sb11110001001;  Q[14]=11'sb11111101111;
//     Q[15]=11'sb11111101111;  Q[16]=11'sb11111101111;  Q[17]=11'sb00001110111;
//     Q[18]=11'sb11110001001;  Q[19]=11'sb00001110111;  Q[20]=11'sb11110001001;
//     Q[21]=11'sb11111101111;  Q[22]=11'sb00001110111;  Q[23]=11'sb00000010001;
//     Q[24]=11'sb00000010001;  Q[25]=11'sb11111101100;
//   end
initial begin
  // I (26 lines)
  I[ 0]=11'sb00001111110;  I[ 1]=11'sb11110010110;  I[ 2]=11'sb11001111011;
  I[ 3]=11'sb00011111110;  I[ 4]=11'sb00000010100;  I[ 5]=11'sb11111011011;
  I[ 6]=11'sb11111100010;  I[ 7]=11'sb11111111101;  I[ 8]=11'sb00011110001;
  I[ 9]=11'sb00000100100;  I[10]=11'sb00100000110;  I[11]=11'sb11101110011;
  I[12]=11'sb00010011011;  I[13]=11'sb11000111100;  I[14]=11'sb11111001101;
  I[15]=11'sb11110011000;  I[16]=11'sb00000011111;  I[17]=11'sb00010000110;
  I[18]=11'sb11011000111;  I[19]=11'sb00001101011;  I[20]=11'sb11101010100;
  I[21]=11'sb11011000101;  I[22]=11'sb00011001001;  I[23]=11'sb11111001110;
  I[24]=11'sb00100000001;  I[25]=11'sb00000001101;

  // Q (26 lines)
  Q[ 0]=11'sb00001110101;  Q[ 1]=11'sb00001111010;  Q[ 2]=11'sb11110100101;
  Q[ 3]=11'sb00010010001;  Q[ 4]=11'sb11101110111;  Q[ 5]=11'sb11011110011;
  Q[ 6]=11'sb00101001001;  Q[ 7]=11'sb11100011110;  Q[ 8]=11'sb11001111101;
  Q[ 9]=11'sb11101000100;  Q[10]=11'sb00011100111;  Q[11]=11'sb00000001100;
  Q[12]=11'sb11111101001;  Q[13]=11'sb11101110001;  Q[14]=11'sb00000101011;
  Q[15]=11'sb00000101100;  Q[16]=11'sb00001100111;  Q[17]=11'sb00000000011;
  Q[18]=11'sb11011110111;  Q[19]=11'sb00011110110;  Q[20]=11'sb11101011001;
  Q[21]=11'sb11110000011;  Q[22]=11'sb11111000111;  Q[23]=11'sb11101110010;
  Q[24]=11'sb11111010111;  Q[25]=11'sb00001000011;
end


  // return 1-bit
  function [0:0] sp_bit_for_cycle;
    input integer c;   // cycle index
    begin
      if (c < 16) begin
        if (SP_LSB_FIRST)
          sp_bit_for_cycle = SP16_MASK[c];          // LSB-first
        else
          sp_bit_for_cycle = SP16_MASK[15 - c];     // MSB-first
      end else begin
        sp_bit_for_cycle = 1'b0; // after 16 taps: don't care
      end
    end
  endfunction

  //===== Driver =====
  integer n;
  initial begin
    Valid = 1'b0;
    Sp16  = 1'b0;
    RxSignalReal = '0;
    RxSignalImag = '0;

    @(negedge RST);          //wait reset deassert
    @(posedge CLK);

    // stream 26 cycles
    Valid = 1'b1;
    for (n = 0; n < N_SAMP; n = n + 1) begin
      RxSignalReal <= I[n];
      RxSignalImag <= Q[n];
      Sp16         <= sp_bit_for_cycle(n);
      @(posedge CLK);
    end
    Valid = 1'b0;
    Sp16  = 1'b0;
    RxSignalReal <= '0;
    RxSignalImag <= '0;

    //wait for result
    @(posedge done);
    $display("[TB] DONE. v_hat = %0d (signed)", $signed(v_hat));

    //leave a few cycles for inspection
    repeat (5) @(posedge CLK);
    $finish;
  end

  //===== Dump waves=====
  initial begin
    $dumpfile("tb_timing_correlator_bank.vcd");
    $dumpvars(0, tb_timing_correlator_bank);
  end

endmodule

