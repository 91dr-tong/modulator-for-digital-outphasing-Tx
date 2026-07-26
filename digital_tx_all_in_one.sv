`timescale 1ns / 1ps

//=============================================================================
// ALL-IN-ONE DIGITAL TRANSMITTER DESIGN
// This file contains all modules needed for the digital transmitter
// Combined in a single file for synthesis convenience
//=============================================================================

//=============================================================================
// MODULE: arcsin_lut
// Description: Lookup table for arcsin function
//=============================================================================
module arcsin_lut #(
  parameter WIDTH      = 9,            // Bit-width of unsigned amplitude input
  parameter FRAC       = 8,            // Number of fractional bits (same as amplitude precision)
  parameter LUT_DEPTH  = 256,           // Number of LUT entries
  parameter ADDR_WIDTH = 8,            // log2(LUT_DEPTH)
  parameter ARCSIN_WIDTH = 10         // Output width
)(
  input  logic                     clk,
  input  logic                     rst,
  input  logic [WIDTH-1:0]  A,         // Input amplitude (unsigned, 0 to 1)
  output logic [ARCSIN_WIDTH-1:0]  arcsin_out // arcsin(A) output (unsigned, range [0, π/2])
);

  //-------------------------------------------------------------------------
  // Because arcsin(x) is an odd function, we store LUT values only for
  // nonnegative inputs. For negative A, the output will be the negative of
  // the value computed for abs(A).
  //-------------------------------------------------------------------------
  // A is already unsigned (amplitude), so no need for abs()
  // logic signed [WIDTH-1:0] absA;
  // assign absA = (A < 0) ? -A : A;

  //-------------------------------------------------------------------------
  // Mapping Input to LUT Address:
  // Since the amplitude input uses FRAC fractional bits, 1.0 is (1<<FRAC).
  // We assume the LUT covers x values in [0, 1] uniformly. We extract the most
  // significant ADDR_WIDTH bits of the fractional part (ignoring the integer part)
  // to generate the LUT address.

  // fractional part
  //-------------------------------------------------------------------------
  logic [ADDR_WIDTH-1:0] lut_addr;
  assign lut_addr = A[FRAC-1 -: ADDR_WIDTH];  // A is already unsigned

  //-------------------------------------------------------------------------
  // ROM is initialized directly from the hex file data to avoid path issues.
  localparam logic signed [15:0] rom [0:LUT_DEPTH-1] = '{
    16'h0000, 16'h0001, 16'h0002, 16'h0003, 16'h0004, 16'h0005, 16'h0006, 16'h0007,
    16'h0008, 16'h0009, 16'h000A, 16'h000B, 16'h000C, 16'h000D, 16'h000E, 16'h000F,
    16'h0010, 16'h0011, 16'h0012, 16'h0013, 16'h0014, 16'h0015, 16'h0016, 16'h0017,
    16'h0018, 16'h0019, 16'h001A, 16'h001B, 16'h001C, 16'h001D, 16'h001E, 16'h001F,
    16'h0020, 16'h0021, 16'h0022, 16'h0023, 16'h0024, 16'h0025, 16'h0026, 16'h0027,
    16'h0028, 16'h0029, 16'h002A, 16'h002B, 16'h002C, 16'h002D, 16'h002E, 16'h002F,
    16'h0030, 16'h0031, 16'h0032, 16'h0033, 16'h0034, 16'h0035, 16'h0036, 16'h0037,
    16'h0038, 16'h0039, 16'h003B, 16'h003C, 16'h003D, 16'h003E, 16'h003F, 16'h0040,
    16'h0041, 16'h0042, 16'h0043, 16'h0044, 16'h0045, 16'h0046, 16'h0047, 16'h0048,
    16'h0049, 16'h004A, 16'h004B, 16'h004C, 16'h004D, 16'h004E, 16'h004F, 16'h0050,
    16'h0051, 16'h0052, 16'h0053, 16'h0055, 16'h0056, 16'h0057, 16'h0058, 16'h0059,
    16'h005A, 16'h005B, 16'h005C, 16'h005D, 16'h005E, 16'h005F, 16'h0060, 16'h0061,
    16'h0062, 16'h0063, 16'h0065, 16'h0066, 16'h0067, 16'h0068, 16'h0069, 16'h006A,
    16'h006B, 16'h006C, 16'h006D, 16'h006E, 16'h006F, 16'h0071, 16'h0072, 16'h0073,
    16'h0074, 16'h0075, 16'h0076, 16'h0077, 16'h0078, 16'h007A, 16'h007B, 16'h007C,
    16'h007D, 16'h007E, 16'h007F, 16'h0080, 16'h0081, 16'h0083, 16'h0084, 16'h0085,
    16'h0086, 16'h0087, 16'h0088, 16'h008A, 16'h008B, 16'h008C, 16'h008D, 16'h008E,
    16'h008F, 16'h0091, 16'h0092, 16'h0093, 16'h0094, 16'h0095, 16'h0097, 16'h0098,
    16'h0099, 16'h009A, 16'h009B, 16'h009D, 16'h009E, 16'h009F, 16'h00A0, 16'h00A2,
    16'h00A3, 16'h00A4, 16'h00A5, 16'h00A6, 16'h00A8, 16'h00A9, 16'h00AA, 16'h00AC,
    16'h00AD, 16'h00AE, 16'h00AF, 16'h00B1, 16'h00B2, 16'h00B3, 16'h00B5, 16'h00B6,
    16'h00B7, 16'h00B9, 16'h00BA, 16'h00BB, 16'h00BD, 16'h00BE, 16'h00BF, 16'h00C1,
    16'h00C2, 16'h00C3, 16'h00C5, 16'h00C6, 16'h00C8, 16'h00C9, 16'h00CA, 16'h00CC,
    16'h00CD, 16'h00CF, 16'h00D0, 16'h00D2, 16'h00D3, 16'h00D5, 16'h00D6, 16'h00D8,
    16'h00D9, 16'h00DB, 16'h00DC, 16'h00DE, 16'h00DF, 16'h00E1, 16'h00E2, 16'h00E4,
    16'h00E6, 16'h00E7, 16'h00E9, 16'h00EA, 16'h00EC, 16'h00EE, 16'h00EF, 16'h00F1,
    16'h00F3, 16'h00F5, 16'h00F6, 16'h00F8, 16'h00FA, 16'h00FC, 16'h00FD, 16'h00FF,
    16'h0101, 16'h0103, 16'h0105, 16'h0107, 16'h0109, 16'h010B, 16'h010D, 16'h010F,
    16'h0111, 16'h0113, 16'h0115, 16'h0117, 16'h0119, 16'h011B, 16'h011E, 16'h0120,
    16'h0122, 16'h0125, 16'h0127, 16'h012A, 16'h012C, 16'h012F, 16'h0132, 16'h0134,
    16'h0137, 16'h013A, 16'h013D, 16'h0140, 16'h0143, 16'h0147, 16'h014A, 16'h014E,
    16'h0152, 16'h0156, 16'h015B, 16'h015F, 16'h0165, 16'h016B, 16'h0172, 16'h017B
  };

  //-------------------------------------------------------------------------
  // Lookup: retrieve the LUT entry (combinational logic).
  //-------------------------------------------------------------------------
//   logic signed [15:0] arcsin_positive;
  assign arcsin_out = rom[lut_addr][ARCSIN_WIDTH-1:0];

  //-------------------------------------------------------------------------
  // Adjust for negative inputs: use the odd symmetry of arcsin.
  //-------------------------------------------------------------------------
//   always_comb begin
//     if (A < 0)
//       arcsin_out = -arcsin_positive;
//     else
//       arcsin_out = arcsin_positive;
//   end

endmodule


//=============================================================================
// MODULE: sign_func_from_phase
// Description: Computes sign of sin and cos from phase input
//=============================================================================
module sign_func_from_phase #(
    parameter PHASE_WIDTH = 12 // Total phase bits; current use keeps 8 fractional bits
)(
    input  logic [PHASE_WIDTH-1:0] x,           // Unsigned phase input with 8 fractional bits
    output logic                   sign_sin_out,  // Sign of sin(x)
    output logic                   sign_cos_out   // Sign of cos(x)
);
localparam int BINARY_PHASE_WIDTH = 16;
logic [BINARY_PHASE_WIDTH:0] x_reg;
logic [PHASE_WIDTH:0] normalized;
logic [BINARY_PHASE_WIDTH:0] normalized_ext;

// zero_crossing has already normalized x to unsigned [0, 2*pi).
// Do not reinterpret it as signed here; that creates an erroneous 2fc component.
assign normalized = {1'b0, x};

// Extend x to avoid overflow during multiplication.
// Multiplication by 41 is implemented using bit shifts and additions (41 = 32 + 8 + 1).
assign normalized_ext = normalized;
assign x_reg = ((normalized_ext << 5) + (normalized_ext << 3) + normalized_ext);

    // x_reg maps the Q*.8 radian input to a 16-bit turn. Bit 15 selects [0, pi) vs [pi, 2*pi).
    // sign_out=0 for positive, 1 for negative.
    assign sign_sin_out = x_reg[BINARY_PHASE_WIDTH-1];

    // cos is negative in quadrants 2 and 3.
    assign sign_cos_out = (x_reg[BINARY_PHASE_WIDTH-1] ^ x_reg[BINARY_PHASE_WIDTH-2]);

endmodule


//=============================================================================
// MODULE: phase_accumulator
// Description: Phase accumulator with programmable increment
//=============================================================================
module phase_accumulator #(
    parameter int PHASE_WIDTH = 19,  // Bit width of the phase accumulator
    parameter logic [PHASE_WIDTH-1:0] PHASE_WRAP_Q = 19'd411775, // 2*pi in Q*.16
    parameter int WRAP_SUBTRACTS = 4,
    parameter int OMEGA = 1          // constant of frequency
)(
    input  logic                  clk,           // Clock input
    input  logic                  rst_n,         // Asynchronous active-low reset
    input  logic                  en,            // Enable increment
    input  logic [PHASE_WIDTH-1:0] phase_inc,    // Phase increment input
    input  logic [PHASE_WIDTH-1:0] initial_phase,// Initial phase input
    output logic [PHASE_WIDTH-1:0] phase_out     // Phase accumulator output
);

    logic [PHASE_WIDTH-1:0] phase_reg;
    logic [PHASE_WIDTH-1:0] initial_phase_reg;
    logic                   initial_phase_loaded;
    localparam int PHASE_ACC_SUM_WIDTH = PHASE_WIDTH + 1;

    function automatic logic [PHASE_WIDTH-1:0] wrap_phase_0_to_2pi (
        input logic [PHASE_ACC_SUM_WIDTH-1:0] phase
    );
        logic [PHASE_ACC_SUM_WIDTH-1:0] norm;
        logic [PHASE_ACC_SUM_WIDTH-1:0] wrap_val;
        begin
            norm = phase;
            wrap_val = {1'b0, PHASE_WRAP_Q};
            for (int i = 0; i < WRAP_SUBTRACTS; i++) begin
                if (norm >= wrap_val) begin
                    norm = norm - wrap_val;
                end
            end
            return norm[PHASE_WIDTH-1:0];
        end
    endfunction

    always_ff @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            phase_reg            <= '0; // Standard Async Reset to 0
            initial_phase_reg    <= '0;
            initial_phase_loaded <= 1'b0;
        end else begin
            if (!initial_phase_loaded) begin
                initial_phase_reg    <= wrap_phase_0_to_2pi({1'b0, initial_phase});
                initial_phase_loaded <= 1'b1;
            end

            if (en) begin
                phase_reg <= wrap_phase_0_to_2pi({1'b0, phase_reg} + {1'b0, phase_inc});
            end
        end
    end
    
    assign phase_out = wrap_phase_0_to_2pi({1'b0, phase_reg} + {1'b0, initial_phase_reg});

endmodule


//=============================================================================
// MODULE: Cordic
// Description: Parameterized CORDIC module for rotation/vectoring mode
//=============================================================================
module Cordic #(
    parameter MODE = 1, 
    parameter STAGES = 12, 
    parameter WIDTH = 9, 
    parameter PHASE_WIDTH = 19,
    parameter FRAC = 16,
    parameter FRAC_A = 8
)(
input wire                        in_clk,
input wire                        in_rst,
input wire                        in_enable,
input wire signed [WIDTH-1:0]     in_x,
input wire signed [WIDTH-1:0]     in_y,
input wire signed [PHASE_WIDTH-1:0] in_phase,

output logic                                out_valid,
output logic signed [PHASE_WIDTH-1:0]       out_phase,
output logic signed [WIDTH:0]               out_x,
output logic signed [WIDTH:0]               out_y,
output logic        [36:0]                  out_amp
);

localparam	ROTATIONAL = 0, 
			VECTORING  = 1;
			
// each packed array represents a Cordic stage
wire signed   [WIDTH:0]         xn [STAGES:0];
wire signed   [WIDTH:0]         yn [STAGES:0];
wire signed   [PHASE_WIDTH-1:0]   zn [STAGES:0];

// create a register for each stage to apply pipelining
reg signed  [WIDTH:0]         xn_reg [STAGES:0];
reg signed  [WIDTH:0]         yn_reg [STAGES:0];
reg signed  [PHASE_WIDTH-1:0] zn_reg [STAGES:0];

// Shift amount register for amplitude compensation (VECTORING mode only)
reg [3:0] shift_reg [STAGES:0];

// delay starting of cordic by 1 cycle
reg start;
// Calculate shift amount and normalize inputs
reg [3:0] norm_shift;
reg signed [WIDTH:0] norm_x, norm_y;

generate
	if(MODE == ROTATIONAL) begin
// quad adjustment stage
reg signed [WIDTH-1:0] temp_x, temp_y;
reg signed [PHASE_WIDTH-1:0] temp_z;


always @ (posedge in_clk or negedge in_rst) 
begin
 if(!in_rst) begin
	temp_x <= 'b0;
	temp_y <= 'b0;
	temp_z <= 'b0; 
 end else if (start) begin
	temp_x <= in_x;
	temp_y <= in_y;
	temp_z <= in_phase;
	end
end

wire signed [PHASE_WIDTH-1:0] half_pi = 19'sd102944;
wire signed [PHASE_WIDTH-1:0] z_limit = 19'sd111411;
reg signed [WIDTH-1:0] adjusted_x, adjusted_y;
reg signed [PHASE_WIDTH-1:0] adjusted_z;

always @ (*) 
begin
	if(temp_z[PHASE_WIDTH-1] == 1'b0 && temp_z > z_limit) begin
		adjusted_x = ~temp_y + 'b1;
		adjusted_y = temp_x;
		adjusted_z = temp_z - half_pi;
	end 
	else if(temp_z[PHASE_WIDTH-1] == 1'b1 && (-temp_z) > z_limit) begin
		adjusted_x = temp_y;
		adjusted_y = ~temp_x + 'b1;
		adjusted_z = temp_z + half_pi;
	end 
	else begin
		adjusted_x = temp_x;
		adjusted_y = temp_y;
		adjusted_z = temp_z;
	end
end
// apply inputs to first stage directly
assign xn[0] = {adjusted_x[WIDTH-1], adjusted_x};
assign yn[0] = {adjusted_y[WIDTH-1], adjusted_y};
assign zn[0] = adjusted_z;

end else if(MODE == VECTORING) begin
// VECTOR MODE with Dynamic Normalization for small signals
// Calculate absolute values for finding max
wire [WIDTH-2:0] abs_x = in_x[WIDTH-1] ? (~in_x[WIDTH-2:0] + 1'b1) : in_x[WIDTH-2:0];
wire [WIDTH-2:0] abs_y = in_y[WIDTH-1] ? (~in_y[WIDTH-2:0] + 1'b1) : in_y[WIDTH-2:0];
wire [WIDTH-2:0] max_val = (abs_x > abs_y) ? abs_x : abs_y;

// Count leading zeros to determine shift amount
function [3:0] count_leading_zeros;
  input [WIDTH-2:0] val;
  integer k;
  reg found;
  begin
    count_leading_zeros = WIDTH-1; // Default: all zeros
    found = 1'b0;
    for (k = WIDTH-2; k >= 0; k = k - 1) begin
      if (!found && val[k] == 1'b1) begin
        count_leading_zeros = (WIDTH-2) - k;
        found = 1'b1;
      end
    end
  end
endfunction



always @(*) begin
  if (max_val == 0) begin
    // Both inputs are zero
    norm_shift = 4'd0;
    norm_x = in_x;
    norm_y = in_y;
  end else begin
    norm_shift = count_leading_zeros(max_val);
    // Limit shift to prevent overflow (keep margin for CORDIC gain)
    if (norm_shift > (WIDTH-3))
      norm_shift = WIDTH-3;
    
    norm_x = in_x <<< norm_shift;
    norm_y = in_y <<< norm_shift;
  end
end

// Apply normalized inputs to first stage and handle Quadrant Mapping
// CORDIC vectoring works best when x > 0 (right half plane).
// Standard trick: If x < 0, then x = -x, y = -y. This rotates vector by 180 deg.

reg signed [WIDTH:0] x_start, y_start;
reg signed [PHASE_WIDTH-1:0] z_start;

// 180 degrees in Q*.16 format (PI) -> 3.14159 * 2^16 = 205887
localparam signed [PHASE_WIDTH-1:0] PI_VAL = 19'sd205887;

always @(*) begin
    if (max_val == 0) begin
        // Zero vector has no defined phase; force a deterministic 0 phase.
        x_start = '0;
        y_start = '0;
        z_start = '0;
    end else
    // Check sign of norm_x (WIDTH-1 is the sign bit)
    if (norm_x[WIDTH-1]) begin
        // If x is negative (Q2 or Q3), rotate by 180 degrees to map to Q4 or Q1
        x_start = -norm_x; // Negate to make positive
        y_start = -norm_y; // Also negate y to preserve relative angle for rotation
        
        // Initial phase adjustment
        if (norm_y[WIDTH-1])
            z_start = -PI_VAL; // -pi if y was negative
        else
            z_start = PI_VAL;  // +pi if y was positive
    end else begin
        // Already in right half plane (Q1 or Q4)
        x_start = norm_x;
        y_start = norm_y;
        z_start = 'b0;
    end
end

  assign xn[0] = x_start;
  assign yn[0] = y_start;
  assign zn[0] = z_start;
end

endgenerate


// genrate number of cordic stages equal to (STAGES) parameter
generate 
genvar i;
 
	if(MODE == ROTATIONAL) begin
for(i=0; i<STAGES; i=i+1) begin
  assign xn[i+1] = (zn_reg[i][PHASE_WIDTH-1] == 1'b0) ? xn_reg[i]-(yn_reg[i]>>>(i+1))   : xn_reg[i]+(yn_reg[i]>>>i);
  assign yn[i+1] = (zn_reg[i][PHASE_WIDTH-1] == 1'b0) ? yn_reg[i]+(xn_reg[i]>>>(i+1))   : yn_reg[i]-(xn_reg[i]>>>i);
  assign zn[i+1] = (zn_reg[i][PHASE_WIDTH-1] == 1'b0) ? zn_reg[i]-arctangent(i) : zn_reg[i]+arctangent(i);
end
end else if(MODE == VECTORING) begin
for(i=0; i<STAGES; i=i+1) begin
  assign xn[i+1] = (yn_reg[i][WIDTH] == 1'b1) ? xn_reg[i]-(yn_reg[i]>>>i)   : xn_reg[i]+(yn_reg[i]>>>i);
  assign yn[i+1] = (yn_reg[i][WIDTH] == 1'b1) ? yn_reg[i]+(xn_reg[i]>>>i)   : yn_reg[i]-(xn_reg[i]>>>i);
  assign zn[i+1] = ((xn_reg[i] == '0) && (yn_reg[i] == '0)) ? zn_reg[i] :
                   (yn_reg[i][WIDTH] == 1'b1) ? zn_reg[i]-arctangent(i) : zn_reg[i]+arctangent(i);
end
  
end
 
endgenerate
  
  
// PIPELINING
always @ (posedge in_clk or negedge in_rst)
	if(!in_rst)
		start <= 1'b0;
	else
		start <= in_enable;
	
reg [STAGES+2:0] valid_reg;	
// register the value of each stage on positive clock edge
generate
for(i=0; i<=STAGES; i=i+1) begin : stage_regs
  always @ (posedge in_clk or negedge in_rst)
    if(!in_rst)begin
      xn_reg[i] <= 'b0;
      yn_reg[i] <= 'b0;
      zn_reg[i] <= 'b0;
      shift_reg[i] <= 'b0;
    end
    else if(valid_reg[i+1]) begin
      xn_reg[i] <= xn[i];
      yn_reg[i] <= yn[i];
      zn_reg[i] <= zn[i];
      // Pipeline the shift amount through stages
      if (i == 0 && MODE == VECTORING)
        shift_reg[i] <= norm_shift;
      else if (i > 0)
        shift_reg[i] <= shift_reg[i-1];
    end
end
endgenerate

//   assign out_x = xn_reg[STAGES];
//   assign out_y = yn_reg[STAGES];
//   assign out_phase = zn_reg[STAGES];
//   // Compensate amplitude for normalization: right-shift by the same amount we left-shifted
//   assign out_amp = (MODE == VECTORING) ? 
//                    ((xn_reg[STAGES])*scaling_lut(STAGES-1)>>>FRAC_A) >>> shift_reg[STAGES] :
//                    ((xn_reg[STAGES])*scaling_lut(STAGES-1)>>>FRAC_A);



always_ff @(posedge in_clk or negedge in_rst) begin
    if (!in_rst) begin
        out_x     <= '0;
        out_y     <= '0;
        out_phase <= '0;
        out_amp   <= '0;
        out_valid <= 1'b0;
    end else begin
        // 所有信号严格同步延迟 1 拍
        out_x     <= xn_reg[STAGES];
        out_y     <= yn_reg[STAGES];
        out_phase <= zn_reg[STAGES];
        out_valid <= valid_reg[STAGES+2]; 
        
        // 斩断最长的乘法器+移位器链路
        if (MODE == VECTORING)
            out_amp <= ((xn_reg[STAGES]) * scaling_lut(STAGES-1) >>> FRAC_A) >>> shift_reg[STAGES];
        else
            out_amp <= ((xn_reg[STAGES]) * scaling_lut(STAGES-1) >>> FRAC_A);
    end
end

// when in_enable is high, cordic starts in the next cycle
// valid signal logic
always@(posedge in_clk or negedge in_rst)
begin
  if(!in_rst)
    valid_reg <= 'b0;
  else
    valid_reg <= {valid_reg[STAGES+1:0], in_enable};
end
// assign out_valid = valid_reg[STAGES+2];


  // q1.8
  function  [WIDTH-1:0] scaling_lut;
    input [4:0] i;
    begin
   case (i)
  0:  scaling_lut = 9'd181; // For 1 stage: 0.70710678 * 256 ≈ 181
  1:  scaling_lut = 9'd162; // For 2 stages: 0.63245553 * 256 ≈ 162
  2:  scaling_lut = 9'd157; // For 3 stages: 0.61357199 * 256 ≈ 157
  3:  scaling_lut = 9'd155; // For 4 stages: 0.60725294 * 256 ≈ 155
  4:  scaling_lut = 9'd155; // For 5 stages
  5:  scaling_lut = 9'd155; // For 6 stages
  6:  scaling_lut = 9'd155; // For 7 stages
  7:  scaling_lut = 9'd155; // For 8 stages
  8:  scaling_lut = 9'd155; // For 9 stages
  9:  scaling_lut = 9'd155; // For 10 stages
  10: scaling_lut = 9'd155; // For 11 stages
  11: scaling_lut = 9'd155; // For 12 stages
  12: scaling_lut = 9'd155; // For 13 stages
  13: scaling_lut = 9'd155; // For 14 stages
  14: scaling_lut = 9'd155; // For 15 stages
  15: scaling_lut = 9'd155; // For 16 stages
  16: scaling_lut = 9'd155; // For 17 stages
  17: scaling_lut = 9'd155; // For 18 stages
  18: scaling_lut = 9'd155; // For 19 stages
  19: scaling_lut = 9'd155; // For 20 stages
  default: scaling_lut = 9'd0; // Default to zero if index out of range
	endcase
  end
  endfunction
  
/*
   arctan table in Q*.16 format, phases are stored in radians
*/
function automatic logic signed [PHASE_WIDTH-1:0] arctangent;
  input [3:0] i;
  begin
    case (i)
     0: arctangent = 19'sd51472; // atan(2^-0)
     1: arctangent = 19'sd30386; // atan(2^-1)
     2: arctangent = 19'sd16055; // atan(2^-2)
     3: arctangent = 19'sd8150; // atan(2^-3)
     4: arctangent = 19'sd4091; // atan(2^-4)
     5: arctangent = 19'sd2047; // atan(2^-5)
     6: arctangent = 19'sd1024; // atan(2^-6)
     7: arctangent = 19'sd512; // atan(2^-7)
     8: arctangent = 19'sd256; // atan(2^-8)
     9: arctangent = 19'sd128; // atan(2^-9)
    10: arctangent = 19'sd64; // atan(2^-10)
    11: arctangent = 19'sd32; // atan(2^-11)
    12: arctangent = 19'sd16; // atan(2^-12)
    13: arctangent = 19'sd8; // atan(2^-13)
    14: arctangent = 19'sd4; // atan(2^-14)
    15: arctangent = 19'sd2; // atan(2^-15)
    default: arctangent = '0;
    endcase
  end
endfunction

endmodule


//=============================================================================
// MODULE: async_fifo_gray
// Description: Dual-clock FIFO for FPGA sample clock to ASIC/core clock CDC.
//              Multi-bit I/Q data crosses clock domains through gray-coded
//              read/write pointers. Single-bit controls still need separate
//              synchronizers if they are asynchronous to clk_1ghz.
//=============================================================================
module async_fifo_gray #(
    parameter int DATA_WIDTH = 20,
    parameter int ADDR_WIDTH = 4
)(
    input  logic                  wr_clk,
    input  logic                  rd_clk,
    input  logic                  rst_n,

    input  logic                  wr_en,
    input  logic [DATA_WIDTH-1:0] wr_data,
    output logic                  wr_full,

    input  logic                  rd_en,
    output logic [DATA_WIDTH-1:0] rd_data,
    output logic                  rd_empty
);

    localparam int DEPTH = 1 << ADDR_WIDTH;

    logic [DATA_WIDTH-1:0] mem [0:DEPTH-1];

    logic [ADDR_WIDTH:0] wr_bin;
    logic [ADDR_WIDTH:0] wr_bin_next;
    logic [ADDR_WIDTH:0] wr_gray;
    logic [ADDR_WIDTH:0] wr_gray_next;
    logic [ADDR_WIDTH:0] wr_gray_rdclk_ff1;
    logic [ADDR_WIDTH:0] wr_gray_rdclk_ff2;

    logic [ADDR_WIDTH:0] rd_bin;
    logic [ADDR_WIDTH:0] rd_bin_next;
    logic [ADDR_WIDTH:0] rd_gray;
    logic [ADDR_WIDTH:0] rd_gray_next;
    logic [ADDR_WIDTH:0] rd_gray_wrclk_ff1;
    logic [ADDR_WIDTH:0] rd_gray_wrclk_ff2;

    function automatic logic [ADDR_WIDTH:0] bin_to_gray(
        input logic [ADDR_WIDTH:0] bin
    );
        bin_to_gray = (bin >> 1) ^ bin;
    endfunction

    assign wr_bin_next  = wr_bin + ((wr_en && !wr_full) ? 1'b1 : 1'b0);
    assign wr_gray_next = bin_to_gray(wr_bin_next);

    assign rd_bin_next  = rd_bin + ((rd_en && !rd_empty) ? 1'b1 : 1'b0);
    assign rd_gray_next = bin_to_gray(rd_bin_next);

    assign wr_full = (wr_gray_next == {
        ~rd_gray_wrclk_ff2[ADDR_WIDTH:ADDR_WIDTH-1],
         rd_gray_wrclk_ff2[ADDR_WIDTH-2:0]
    });

    assign rd_empty = (rd_gray == wr_gray_rdclk_ff2);

    always_ff @(posedge wr_clk or negedge rst_n) begin
        if (!rst_n) begin
            wr_bin  <= '0;
            wr_gray <= '0;
        end else begin
            wr_bin  <= wr_bin_next;
            wr_gray <= wr_gray_next;
            if (wr_en && !wr_full) begin
                mem[wr_bin[ADDR_WIDTH-1:0]] <= wr_data;
            end
        end
    end

    always_ff @(posedge rd_clk or negedge rst_n) begin
        if (!rst_n) begin
            rd_bin  <= '0;
            rd_gray <= '0;
            rd_data <= '0;
        end else begin
            rd_bin  <= rd_bin_next;
            rd_gray <= rd_gray_next;
            if (rd_en && !rd_empty) begin
                rd_data <= mem[rd_bin[ADDR_WIDTH-1:0]];
            end
        end
    end

    always_ff @(posedge wr_clk or negedge rst_n) begin
        if (!rst_n) begin
            rd_gray_wrclk_ff1 <= '0;
            rd_gray_wrclk_ff2 <= '0;
        end else begin
            rd_gray_wrclk_ff1 <= rd_gray;
            rd_gray_wrclk_ff2 <= rd_gray_wrclk_ff1;
        end
    end

    always_ff @(posedge rd_clk or negedge rst_n) begin
        if (!rst_n) begin
            wr_gray_rdclk_ff1 <= '0;
            wr_gray_rdclk_ff2 <= '0;
        end else begin
            wr_gray_rdclk_ff1 <= wr_gray;
            wr_gray_rdclk_ff2 <= wr_gray_rdclk_ff1;
        end
    end

endmodule


//=============================================================================
// MODULE: polyphase_upsampler_3x
// Description: 3x upsampler with linear interpolation, single 1GHz clock
//              Uses enable signal to control sample capture rate (every 3 clk cycles)
//=============================================================================
module polyphase_upsampler_3x #(
    parameter int DATA_WIDTH  = 10, // Input and output data width Q2.8
    parameter int COEFF_WIDTH = 10,
    parameter int TOTAL_TAPS  = 33  // Total number of FIR taps
)(
    input  logic clk,                                    // Single clock (1 GHz)
    input  logic rst,                                    // Reset
    input  logic sample_valid,                           // One-cycle pulse for a new input sample
    input  logic signed [DATA_WIDTH-1:0] data_in,        // Input data
    output logic signed [DATA_WIDTH-1:0] data_out        // Output data (3x rate internal)
);

    // --- Stage 1: Linear Interpolation ---

    // Registers to hold previous and current input samples for interpolation
    logic signed [DATA_WIDTH-1:0] sample_n_minus_1, sample_n;
    logic [1:0] interp_mux_sel;
    
    // --- Pipeline Registers (4 Stages) ---
    // Stage 1: Input Buffer (CDC Isolation)
    logic signed [DATA_WIDTH-1:0] sample_n_s1;
    logic signed [DATA_WIDTH-1:0] sample_n_m1_s1;
    logic [1:0]                   mux_sel_s1;

    // Stage 2: Difference
    logic signed [DATA_WIDTH:0]   delta_s2;
    logic signed [DATA_WIDTH-1:0] sample_n_s2;
    logic [1:0]                   mux_sel_s2;

    // Stage 3: Multiplication
    logic signed [DATA_WIDTH+8:0] prod1_s3; 
    logic signed [DATA_WIDTH+8:0] prod2_s3;
    logic signed [DATA_WIDTH-1:0] sample_n_s3;
    logic [1:0]                   mux_sel_s3;

    // Stage 4: Addition
    logic signed [DATA_WIDTH-1:0] val0_s4;
    logic signed [DATA_WIDTH-1:0] val1_s4;
    logic signed [DATA_WIDTH-1:0] val2_s4;
    logic [1:0]                   mux_sel_s4;

        logic [1:0]                   mux_sel_s5;

    // Capture input samples on the single clock, when sample_valid is high.
    // sample_n holds the most recent sample, sample_n_minus_1 holds the one before.
    always @(posedge clk or posedge rst) begin
        if (rst) begin
            sample_n_minus_1 <= 0;
            sample_n         <= 0;
        end else if (sample_valid) begin
            sample_n_minus_1 <= data_in;
            sample_n         <= sample_n_minus_1;
        end
    end

    // Generate 3-phase sample select internally on the single clock.
    always @(posedge clk or posedge rst) begin
        if (rst) begin
            interp_mux_sel <= 2'b01;
        end else begin
            if (interp_mux_sel == 2'd2) begin
                interp_mux_sel <= 2'd0;
            end else begin
                interp_mux_sel <= interp_mux_sel + 1;
            end
        end
    end

    // --- Pipelined Interpolation Logic (clk) ---

    // Stage 1: Input Buffer
    always @(posedge clk or posedge rst) begin
        if (rst) begin
             sample_n_s1    <= 0;
             sample_n_m1_s1 <= 0;
             mux_sel_s1     <= 0;
        end else begin
             sample_n_s1    <= sample_n;
             sample_n_m1_s1 <= sample_n_minus_1;
             mux_sel_s1     <= interp_mux_sel;
        end
    end

    // Stage 2: Delta Calculation
    always @(posedge clk or posedge rst) begin
        if (rst) begin
             delta_s2    <= 0;
             sample_n_s2 <= 0;
             mux_sel_s2  <= 0;
        end else begin
             delta_s2    <= sample_n_m1_s1 - sample_n_s1;
             sample_n_s2 <= sample_n_s1;
             mux_sel_s2  <= mux_sel_s1;
        end
    end

    // Stage 3: Multiplication
    always @(posedge clk or posedge rst) begin
        if (rst) begin
             prod1_s3    <= 0;
             prod2_s3    <= 0;
             sample_n_s3 <= 0;
             mux_sel_s3  <= 0;
        end else begin
             prod1_s3    <= delta_s2 * 85; 
             prod2_s3    <= delta_s2 * 171;
             sample_n_s3 <= sample_n_s2;
             mux_sel_s3  <= mux_sel_s2;
        end
    end

    // Stage 4: Addition
    always @(posedge clk or posedge rst) begin
        if (rst) begin
             val0_s4     <= 0;
             val1_s4     <= 0;
             val2_s4     <= 0;
             mux_sel_s4  <= 0;
        end else begin
             val0_s4     <= sample_n_s3;
             val1_s4     <= sample_n_s3 + (prod1_s3 >>> 8);
             val2_s4     <= sample_n_s3 + (prod2_s3 >>> 8);
             mux_sel_s4  <= mux_sel_s3;
        end
    end

    always @(posedge clk or posedge rst) begin
        if (rst) begin
             
             mux_sel_s5  <= 0;
        end else begin
             
             mux_sel_s5  <= mux_sel_s4;
        end
    end

    // Output multiplexer for the interpolator stage, creating a high-speed stream
    // This is now the final output.
    always @(posedge clk or posedge rst) begin
        if (rst) begin
            data_out <= 0;
        end else begin
            case (mux_sel_s5)
                2'd0:    data_out <= val0_s4;        // First sample
                2'd1:    data_out <= val1_s4;        // Second (interpolated)
                2'd2:    data_out <= val2_s4;        // Third (interpolated)
                default: data_out <= 0;
            endcase
        end
    end

endmodule


//=============================================================================
// MODULE: zero_crossing
// Description: Zero-crossing modulator with phase accumulator
//=============================================================================
module zero_crossing #(
    parameter PHASE_WIDTH = 19,      // Bit width for phase accumulator (Q*.16)
    parameter FRAC_PHASE  = 16       // Fractional bits in phase
)(
    input  logic                      clk,
    input  logic                      rst,   //rst = 0 then reset
    input  logic signed [PHASE_WIDTH-1:0]  phi,           // φ input (signed)
    input  logic [PHASE_WIDTH-1:0]          omega,         // Constant ω (unsigned)
    input  logic [PHASE_WIDTH-1:0]   arcsin_A,      // arcsin(A) from arcsin_lut (unsigned, range [0, π/2])
    input  logic [PHASE_WIDTH-1:0]     initial_phase, // Initial phase for the phase accumulator
    input  logic                      en,

    output logic                      sign_sin_x,//0 for positive, 1 for negative
    output logic                      sign_sin_y,
    output logic                      sign_cos_x,
    output logic                      sign_cos_y
);

    // Internal signals
    logic [PHASE_WIDTH-1:0] phase_accu_out;
    logic [PHASE_WIDTH-1:0]       reg_phi;
    logic [PHASE_WIDTH-1:0]       reg_arcsin_A;
    localparam int PHASE_GUARD_BITS = 3;
    localparam int PHASE_SUM_WIDTH  = PHASE_WIDTH + PHASE_GUARD_BITS;
    localparam logic [PHASE_WIDTH-1:0] TWO_PI_PHASE = 19'd411775; // 2*pi in Q*.16 format
    localparam logic signed [PHASE_SUM_WIDTH-1:0] TWO_PI_Q = $signed({{PHASE_GUARD_BITS{1'b0}}, TWO_PI_PHASE});
    localparam int NORMALIZE_SUBTRACTS = 4;
    localparam int SIGN_PHASE_FRAC = 8;
    localparam int SIGN_PHASE_WIDTH = PHASE_WIDTH - FRAC_PHASE + SIGN_PHASE_FRAC;

    logic signed [PHASE_SUM_WIDTH-1:0] x_sum, y_sum;
    logic [PHASE_WIDTH-1:0] x, y;

    function automatic logic [PHASE_WIDTH-1:0] normalize_phase_0_to_2pi (
        input logic signed [PHASE_SUM_WIDTH-1:0] phase
    );
        logic signed [PHASE_SUM_WIDTH-1:0] norm_0;
        logic signed [PHASE_SUM_WIDTH-1:0] norm_n;
        begin
            norm_0 = (phase < 0) ? (phase + TWO_PI_Q) : phase;
            norm_n = norm_0;
            for (int i = 0; i < NORMALIZE_SUBTRACTS; i++) begin
                if (norm_n >= TWO_PI_Q) begin
                    norm_n = norm_n - TWO_PI_Q;
                end
            end
            return norm_n[PHASE_WIDTH-1:0];
        end
    endfunction

    // Register inputs to align with phase accumulator latency
    always_ff @(posedge clk or negedge rst) begin
        if (!rst) begin
            reg_phi <= 0;
            reg_arcsin_A <= 0;
        end else if (en) begin
            reg_phi <= phi;
            reg_arcsin_A <= arcsin_A;
        end
    end

    // Phase accumulator
    phase_accumulator #(
        .PHASE_WIDTH(PHASE_WIDTH),
        .PHASE_WRAP_Q(TWO_PI_PHASE),
        .WRAP_SUBTRACTS(NORMALIZE_SUBTRACTS)
    ) phase_accu_inst (
        .clk(clk),
        .rst_n(rst),
        .en(en),
        .phase_inc(omega),
        .initial_phase(initial_phase),
        .phase_out(phase_accu_out)
    );

    // Calculate x = ωt + φ + arcsin(A)
    // Use registered inputs to match phase accumulator delay
    assign x_sum = $signed({{PHASE_GUARD_BITS{1'b0}}, phase_accu_out})
                 + $signed({{PHASE_GUARD_BITS{reg_phi[PHASE_WIDTH-1]}}, reg_phi})
                 + $signed({{PHASE_GUARD_BITS{1'b0}}, reg_arcsin_A});
    assign x = normalize_phase_0_to_2pi(x_sum);

    // Calculate y = ωt + φ - arcsin(A)
    assign y_sum = $signed({{PHASE_GUARD_BITS{1'b0}}, phase_accu_out})
                 + $signed({{PHASE_GUARD_BITS{reg_phi[PHASE_WIDTH-1]}}, reg_phi})
                 - $signed({{PHASE_GUARD_BITS{1'b0}}, reg_arcsin_A});
    assign y = normalize_phase_0_to_2pi(y_sum);

    // --- Synthesizable Sign Function Instantiation ---

    // Convert Q*.16 phase to Q*.8 for the sign function module
    logic [SIGN_PHASE_WIDTH-1:0] x_q4_8;
    logic [SIGN_PHASE_WIDTH-1:0] y_q4_8;
    assign x_q4_8 = x[PHASE_WIDTH-1 : FRAC_PHASE-SIGN_PHASE_FRAC];
    assign y_q4_8 = y[PHASE_WIDTH-1 : FRAC_PHASE-SIGN_PHASE_FRAC];

    // Instantiate sign function for the 'x' phase
    sign_func_from_phase #(
        .PHASE_WIDTH(SIGN_PHASE_WIDTH)
    ) sign_x_inst (
        .x(x_q4_8),
        .sign_sin_out(sign_sin_x),
        .sign_cos_out(sign_cos_x)
    );

    // Instantiate sign function for the 'y' phase
    sign_func_from_phase #(
        .PHASE_WIDTH(SIGN_PHASE_WIDTH)
    ) sign_y_inst (
        .x(y_q4_8),
        .sign_sin_out(sign_sin_y),
        .sign_cos_out(sign_cos_y)
    );

endmodule


//=============================================================================
// MODULE: top_cordic
// Description: Top-level CORDIC with interleaved instances and arcsin LUT
//=============================================================================
module top_cordic #(
    parameter int DATA_WIDTH   = 10,  // Width for x, y data
    parameter int PHASE_WIDTH  = 19, // Width for output phase data
    parameter int ARCSIN_WIDTH = 10,  // Width for the final arcsin output
    parameter int FRAC = 16,         // Fractional bits of phase_out
    parameter int FRAC_ARCSIN = 8,   // Fractional bits of arcsinA_out
    parameter int NUM_CORDICS  = 12  // Number of interleaved CORDIC instances
)(
  input  logic         clk,
  input  logic         rst,
  input  logic         enable,
  input  logic [DATA_WIDTH-1:0]  x_in,    // Input vector real part
  input  logic [DATA_WIDTH-1:0]  y_in,    // Input vector imaginary part
  input  logic [PHASE_WIDTH-1:0] phase_in,// Input phase (only used in rotation mode)
  output logic         out_valid,
  output logic signed [PHASE_WIDTH-1:0] out_phase,  // Phase can be negative (range ≈ [-π, +π])
  output logic [DATA_WIDTH-1:0]  out_x,
  output logic [DATA_WIDTH-1:0]  out_y,
  output logic [DATA_WIDTH-1:0] cordic_amp,   // Amplitude output from CORDIC (unsigned)
  output logic [ARCSIN_WIDTH-1:0] arcsin_out  // arcsin(Amplitude) output (unsigned, range [0, π/2])
);

//   //=========================================================================
//   // Round-robin input distributor
//   //=========================================================================
//   logic [3:0] rr_cnt;

//   always_ff @(posedge clk or negedge rst) begin
//     if (!rst)
//       rr_cnt <= 4'd0;
//     else if (enable)
//       rr_cnt <= (rr_cnt == NUM_CORDICS - 1) ? 4'd0 : rr_cnt + 4'd1;
//   end

// ==========================================
// 【修改点】：使用独热码环形移位寄存器替代二进制计数器
// ==========================================
logic [NUM_CORDICS-1:0] rr_ring;

always_ff @(posedge clk or negedge rst) begin
  if (!rst)
    // 复位时，只有第0位是1，其余都是0 (例如: 12'b0000_0000_0001)
   rr_ring <= {{(NUM_CORDICS-1){1'b0}}, 1'b1};

  else if (enable)
    // 每次使能有效时，将唯一的 1 循环左移
    rr_ring <= {rr_ring[NUM_CORDICS-2:0],rr_ring[NUM_CORDICS-1]};
end

  //=========================================================================
  // 12 interleaved CORDIC instances (vectoring mode)
  //=========================================================================
  logic                    inst_en    [NUM_CORDICS];
  logic                    inst_valid [NUM_CORDICS];
  logic [PHASE_WIDTH-1:0]  inst_phase [NUM_CORDICS];
  logic [DATA_WIDTH:0]     inst_ox    [NUM_CORDICS];
  logic [DATA_WIDTH:0]     inst_oy    [NUM_CORDICS];
  logic [36:0]             inst_oamp  [NUM_CORDICS];

  // Input holding registers
  logic [DATA_WIDTH-1:0]   x_hold  [NUM_CORDICS];
  logic [DATA_WIDTH-1:0]   y_hold  [NUM_CORDICS];
  logic [PHASE_WIDTH-1:0]  ph_hold [NUM_CORDICS];

  genvar g;
  generate
    for (g = 0; g < NUM_CORDICS; g = g + 1) begin : gen_cordic

      assign inst_en[g] = enable & (rr_ring[g] == 1'b1);

      always_ff @(posedge clk or negedge rst) begin
        if (!rst) begin
          x_hold[g]  <= '0;
          y_hold[g]  <= '0;
          ph_hold[g] <= '0;
        end else if (inst_en[g]) begin
          x_hold[g]  <= x_in;
          y_hold[g]  <= y_in;
          ph_hold[g] <= phase_in;
        end
      end

      // CORDIC core (vectoring mode, 12 stages)
      Cordic #(
        .MODE(1),
        .STAGES(12),
        .WIDTH(DATA_WIDTH),
        .PHASE_WIDTH(PHASE_WIDTH),
        .FRAC(FRAC)
      ) u_cordic (
        .in_clk    (clk),
        .in_rst    (rst),
        .in_enable (inst_en[g]),
        .in_x      (x_hold[g]),
        .in_y      (y_hold[g]),
        .in_phase  (ph_hold[g]),
        .out_valid (inst_valid[g]),
        .out_phase (inst_phase[g]),
        .out_x     (inst_ox[g]),
        .out_y     (inst_oy[g]),
        .out_amp   (inst_oamp[g])
      );

    end
  endgenerate

  //=========================================================================
  // Output multiplexer
  //=========================================================================
  logic                    mux_valid;
  logic [PHASE_WIDTH-1:0]  mux_phase;
  logic [DATA_WIDTH:0]     mux_x;
  logic [DATA_WIDTH:0]     mux_y;
  logic [36:0]             mux_amp;

  integer i;
  always_comb begin
    mux_valid = 1'b0;
    mux_phase = '0;
    mux_x    = '0;
    mux_y    = '0;
    mux_amp  = '0;
    for (i = 0; i < NUM_CORDICS; i = i + 1) begin
      if (inst_valid[i]) begin
        mux_valid = 1'b1;
        mux_phase = inst_phase[i];
        mux_x    = inst_ox[i];
        mux_y    = inst_oy[i];
        mux_amp  = inst_oamp[i];
      end
    end
  end

// ------------------------------------------------------------------------
  // 【新增流水线级 A】：寄存 MUX 的输出，斩断 12-to-1 MUX 的巨大延时
 
logic                    mux_valid_reg;
  logic [PHASE_WIDTH-1:0]  mux_phase_reg;
  logic [DATA_WIDTH:0]     mux_x_reg;
  logic [DATA_WIDTH:0]     mux_y_reg;
  logic [DATA_WIDTH-1:0]              mux_amp_reg; // 截取所需位宽
  always_ff @(posedge clk or negedge rst) begin
      if (!rst) begin
          mux_valid_reg <= 1'b0;
          mux_phase_reg <= '0;
          mux_x_reg     <= '0;
          mux_y_reg     <= '0;
          mux_amp_reg   <= '0;
      end else begin
          mux_valid_reg <= mux_valid;
          mux_phase_reg <= mux_phase;
          mux_x_reg     <= mux_x;
          mux_y_reg     <= mux_y;
          mux_amp_reg   <= mux_amp[8:0]; 
      end
  end

//   assign out_valid  = mux_valid;
//   assign out_phase  = mux_phase;
//   assign out_x      = mux_x;
//   assign out_y      = mux_y;
//   assign cordic_amp = mux_amp[8:0];

logic [ARCSIN_WIDTH-1:0] arcsin_comb_out; 
  
  arcsin_lut #(
    .WIDTH(DATA_WIDTH),      
    .FRAC(8),     
    .LUT_DEPTH(256),
    .ADDR_WIDTH(8),
    .ARCSIN_WIDTH(ARCSIN_WIDTH)  
  ) arcsin_lut_inst (
    .clk        (clk),
    .rst        (rst),
    .A          (mux_amp_reg),     // 使用打拍后的 MUX 结果作为输入
    .arcsin_out (arcsin_comb_out)  // 接收 LUT 的计算结果
  );

  // ------------------------------------------------------------------------
  // 【新增流水线级 B】：终极对齐与 LUT 寄存输出
  // 这里将 phase, x, y, valid 再打一拍，陪着 Arcsin 的结果一起输出，保证 100% 同步！
  // ------------------------------------------------------------------------
  // 注意：你需要将 top_cordic 的输出端口从 wire 改为 logic！
  always_ff @(posedge clk or negedge rst) begin
      if (!rst) begin
          out_valid  <= 1'b0;
          out_phase  <= '0;
          out_x      <= '0;
          out_y      <= '0;
          arcsin_out <= '0;
      end else begin
          out_valid  <= mux_valid_reg;
          out_phase  <= mux_phase_reg;
          // 注意位宽匹配，截取低 DATA_WIDTH 位
          out_x      <= mux_x_reg[DATA_WIDTH-1:0]; 
          out_y      <= mux_y_reg[DATA_WIDTH-1:0];
          // 将 Arcsin 的组合逻辑结果打拍（Pipelining the Arcsin function）
          arcsin_out <= arcsin_comb_out; 
      end
  end

  //=========================================================================
//   // Shared arcsin LUT
//   //=========================================================================
//   arcsin_lut #(
//     .WIDTH(DATA_WIDTH),      // LUT input width
//     .FRAC(FRAC_ARCSIN),     // Fractional bits for LUT input
//     .LUT_DEPTH(256),
//     .ADDR_WIDTH(8),
//     .ARCSIN_WIDTH(ARCSIN_WIDTH)  // Output width
//   ) arcsin_lut_inst (
//     .clk        (clk),
//     .rst        (rst),
//     .A          (cordic_amp),
//     .arcsin_out (arcsin_out)
//   );

endmodule


//=============================================================================
// MODULE: top_modulator_interleaved
// Description: Interleaved modulator with 4 parallel modulators
//=============================================================================
module top_modulator_interleaved #(
    parameter PHASE_WIDTH = 19,  // Bit width of the phase accumulator
    parameter FRAC_ARCSIN = 8,        // Fractional bits in arcsin_A
    parameter FRAC_PHASE  = 16,       // Fractional bits in phase
    parameter ARCSIN_WIDTH = 10,
    parameter MUX_LATENCY  = 1
)(
    input  logic         clk_1ghz,
    input  logic         rst,
    input  logic         en,

    // --- Demux Control ---
    // input  logic [1:0]   demux_sel, // Selects which modulator's registers to write to (0-3)
    input  logic         write_en,  // Enables writing to the selected registers

    // --- Shared Data Inputs (to be demultiplexed) ---
    input  logic [ARCSIN_WIDTH-1:0]  arcsin_A,  // arcsin is unsigned (range [0, π/2])
    input  logic [PHASE_WIDTH-1:0]   omega,
    input  logic signed [PHASE_WIDTH-1:0]   phi,  // phase is signed
    input  logic [PHASE_WIDTH-1:0]   initial_phase,

    // --- Modulator Outputs ---
    output logic         I1,
    output logic         Q1,
    output logic         I2,
    output logic         Q2
);


    logic [1:0] demux_sel;
    logic [1:0] mux_sel;
    logic       mod_update;
    logic       output_en;
    logic [PHASE_WIDTH-1:0] arcsin_A_MODIFIED;
    
    // Delay selected modulator index until the selected zero_crossing output is stable.
    logic [1:0] sel_delay_chain [MUX_LATENCY-1:0];
    logic       en_delay_chain  [MUX_LATENCY-1:0];

    always_ff @(posedge clk_1ghz or negedge rst) begin
        if (!rst) begin
            demux_sel <= 2'd0;
            for (int i = 0; i < MUX_LATENCY; i++) begin
                sel_delay_chain[i] <= 2'd0;
                en_delay_chain[i]  <= 1'b0;
            end
        end else begin
            sel_delay_chain[0] <= demux_sel;
            en_delay_chain[0]  <= mod_update;
            for (int i = 1; i < MUX_LATENCY; i++) begin
                sel_delay_chain[i] <= sel_delay_chain[i-1];
                en_delay_chain[i]  <= en_delay_chain[i-1];
            end

            if (mod_update) begin
                demux_sel <= demux_sel + 2'd1;
            end
        end
    end

    assign mod_update = en && write_en;
    assign mux_sel    = sel_delay_chain[MUX_LATENCY-1];
    assign output_en  = en_delay_chain[MUX_LATENCY-1];

    assign arcsin_A_MODIFIED = ({{(PHASE_WIDTH-ARCSIN_WIDTH){1'b0}}, arcsin_A}) << (FRAC_PHASE-FRAC_ARCSIN);

    // 4 Modulator outputs and one-hot per-instance enables
    logic [3:0] mod_en;
    logic [3:0] mod_sign_sin_x, mod_sign_cos_x, mod_sign_sin_y, mod_sign_cos_y;

    assign mod_en = mod_update ? (4'b0001 << demux_sel) : 4'b0000;

    // Each interleaved modulator advances once every four output phase points.
    // Offset the four lanes by one ideal phase step while each lane accumulates
    // with four times the ideal omega.
    logic [PHASE_WIDTH-1:0] lane_phase_step;
    logic [PHASE_WIDTH-1:0] lane_initial_phase [0:3];

    assign lane_phase_step       = omega >> 2;
    assign lane_initial_phase[0] = initial_phase;
    assign lane_initial_phase[1] = initial_phase + lane_phase_step;
    assign lane_initial_phase[2] = initial_phase + (lane_phase_step << 1);
    assign lane_initial_phase[3] = initial_phase + (lane_phase_step << 1) + lane_phase_step;

    // 4 Modulator instances, each connected to its own set of registers
    zero_crossing #( .PHASE_WIDTH(PHASE_WIDTH), .FRAC_PHASE(FRAC_PHASE)) mod0 (
        .clk(clk_1ghz), .rst(rst), .en(mod_en[0]),
        .phi(phi),
        .initial_phase(lane_initial_phase[0]),
        .omega(omega),
        .arcsin_A(arcsin_A_MODIFIED),
        .sign_sin_x(mod_sign_sin_x[0]), .sign_cos_x(mod_sign_cos_x[0]),
        .sign_sin_y(mod_sign_sin_y[0]), .sign_cos_y(mod_sign_cos_y[0])
    );
    zero_crossing #( .PHASE_WIDTH(PHASE_WIDTH), .FRAC_PHASE(FRAC_PHASE)) mod1 (
        .clk(clk_1ghz), .rst(rst), .en(mod_en[1]),
        .phi(phi),
        .initial_phase(lane_initial_phase[1]),
        .omega(omega),
        .arcsin_A(arcsin_A_MODIFIED),
        .sign_sin_x(mod_sign_sin_x[1]), .sign_cos_x(mod_sign_cos_x[1]),
        .sign_sin_y(mod_sign_sin_y[1]), .sign_cos_y(mod_sign_cos_y[1])
    );
    zero_crossing #( .PHASE_WIDTH(PHASE_WIDTH), .FRAC_PHASE(FRAC_PHASE)) mod2 (
        .clk(clk_1ghz), .rst(rst), .en(mod_en[2]),
        .phi(phi),
        .initial_phase(lane_initial_phase[2]),
        .omega(omega),
        .arcsin_A(arcsin_A_MODIFIED),
        .sign_sin_x(mod_sign_sin_x[2]), .sign_cos_x(mod_sign_cos_x[2]),
        .sign_sin_y(mod_sign_sin_y[2]), .sign_cos_y(mod_sign_cos_y[2])
    );
    zero_crossing #(.PHASE_WIDTH(PHASE_WIDTH), .FRAC_PHASE(FRAC_PHASE)) mod3 (
        .clk(clk_1ghz), .rst(rst), .en(mod_en[3]),
        .phi(phi),
        .initial_phase(lane_initial_phase[3]),
        .omega(omega),
        .arcsin_A(arcsin_A_MODIFIED),
        .sign_sin_x(mod_sign_sin_x[3]), .sign_cos_x(mod_sign_cos_x[3]),
        .sign_sin_y(mod_sign_sin_y[3]), .sign_cos_y(mod_sign_cos_y[3])
    );

    // Output selection logic
  always_ff @(posedge clk_1ghz or negedge rst) begin
        if (!rst) begin
            I1 <= '0; Q1 <= '0;
            I2 <= '0; Q2 <= '0;
        end else if (output_en) begin
            case (mux_sel)
                2'd0: begin
                    I1 <= mod_sign_sin_x[0]; Q1 <= mod_sign_cos_x[0];
                    I2 <= mod_sign_sin_y[0]; Q2 <= mod_sign_cos_y[0];
                end
                2'd1: begin
                    I1 <= mod_sign_sin_x[1]; Q1 <= mod_sign_cos_x[1];
                    I2 <= mod_sign_sin_y[1]; Q2 <= mod_sign_cos_y[1];
                end
                2'd2: begin
                    I1 <= mod_sign_sin_x[2]; Q1 <= mod_sign_cos_x[2];
                    I2 <= mod_sign_sin_y[2]; Q2 <= mod_sign_cos_y[2];
                end
                2'd3: begin
                    I1 <= mod_sign_sin_x[3]; Q1 <= mod_sign_cos_x[3];
                    I2 <= mod_sign_sin_y[3]; Q2 <= mod_sign_cos_y[3];
                end
            endcase
        end
    end

endmodule


//=============================================================================
// MODULE: top_digital_tx_core
// Description: 1GHz core for the complete digital transmitter chain
//=============================================================================
module top_digital_tx_core #(
    // Parameters for the upsampler
    parameter UPSAMPLER_DATA_WIDTH  = 10, // Input and output data width Q2.8
    parameter UPSAMPLER_COEFF_WIDTH = 10,
    // Parameters for the CORDIC and Modulator
    parameter CORDIC_PHASE_WIDTH = 19,
    parameter CORDIC_FRAC_PHASE  = 16,
    parameter FRAC_ARCSIN = 8,
    parameter MOD_PHASE_WIDTH    = 19,
    parameter ARCSIN_WIDTH   = 10
)(
    // --- System Clocks and Reset ---
    input  logic clk_1ghz,     // 1GHz clock for the entire system (1GHz) 
    input  logic rst,          // System reset
    input  logic sample_valid_1ghz, // New input sample pulse in clk_1ghz domain

    // --- External phase configuration ---
    input  logic [MOD_PHASE_WIDTH-1:0] initial_phase,
    input  logic [MOD_PHASE_WIDTH-1:0] omega,         // Phase increment for modulator

    // --- Data and Control Inputs ---
    input  logic signed [UPSAMPLER_DATA_WIDTH-1:0] data_in_i, // Initial I data
    input  logic signed [UPSAMPLER_DATA_WIDTH-1:0] data_in_q, // Initial Q data
  
    // input  logic [1:0] interp_mux_sel, // External mux select for upsampler

    // --- Final Outputs ---
    output logic I1,
    output logic Q1,
    output logic I2,
    output logic Q2
);

    // --- Internal Wires ---

    // Stage 1: Upsampler outputs
    logic signed [UPSAMPLER_DATA_WIDTH-1:0] upsampled_i;
    logic signed [UPSAMPLER_DATA_WIDTH-1:0] upsampled_q;
    // buffer registers to hold the upsampled data before feeding into CORDIC
 
    logic signed [UPSAMPLER_DATA_WIDTH-1:0] upsampled_i_1g;
    logic signed [UPSAMPLER_DATA_WIDTH-1:0] upsampled_q_1g;

    always_ff @(posedge clk_1ghz or negedge rst) begin
        if (!rst) begin
            upsampled_i_1g <= '0;
            upsampled_q_1g <= '0;
        end else begin
            upsampled_i_1g <= upsampled_i;
            upsampled_q_1g <= upsampled_q;
            end
        end
    




    // Stage 2: CORDIC outputs
    logic signed [CORDIC_PHASE_WIDTH-1:0] cordic_phi;  // Phase is signed (range ≈ [-π, +π])
    logic [ARCSIN_WIDTH-1:0] cordic_arcsin_a;  // arcsin is unsigned (range [0, π/2])
    logic cordic_out_valid;

    // Pipeline buffer between CORDIC and Modulator (registered on clk_1ghz)
    logic signed [CORDIC_PHASE_WIDTH-1:0] cordic_phi_buf;  // Phase is signed (range ≈ [-π, +π])
    logic [ARCSIN_WIDTH-1:0] cordic_arcsin_a_buf;  // arcsin is unsigned (range [0, π/2])
    logic cordic_out_valid_buf;
    logic signed [MOD_PHASE_WIDTH-1:0] mod_phi;

    // Modulator stage outputs (intermediate signals before final pipeline)
    logic mod_I1, mod_Q1, mod_I2, mod_Q2;

    assign mod_phi = $signed(cordic_phi_buf);

    //=========================================================================
    // STAGE 1: Polyphase Upsamplers (for I and Q paths)
    // All working in 1 GHz clock domain, sampling rate controlled internally
    //=========================================================================
    polyphase_upsampler_3x #(
        .DATA_WIDTH(UPSAMPLER_DATA_WIDTH),
        .COEFF_WIDTH(UPSAMPLER_COEFF_WIDTH)
    ) upsampler_i_inst (
        .clk(clk_1ghz),
        .rst(!rst),
        .sample_valid(sample_valid_1ghz),
        .data_in(data_in_i),
        .data_out(upsampled_i)
    );

    polyphase_upsampler_3x #(
        .DATA_WIDTH(UPSAMPLER_DATA_WIDTH),
        .COEFF_WIDTH(UPSAMPLER_COEFF_WIDTH)
    ) upsampler_q_inst (
        .clk(clk_1ghz),
        .rst(!rst),
        .sample_valid(sample_valid_1ghz),
        .data_in(data_in_q),
        .data_out(upsampled_q)
    );


    //=========================================================================
    // STAGE 2: CORDIC Vectoring
    // Calculates phase (phi) and arcsin(amplitude) from the upsampled I/Q
    //=========================================================================
    top_cordic  #(
        .DATA_WIDTH(UPSAMPLER_DATA_WIDTH),
        .PHASE_WIDTH(CORDIC_PHASE_WIDTH),
        .ARCSIN_WIDTH(ARCSIN_WIDTH),
        .FRAC(CORDIC_FRAC_PHASE),
        .FRAC_ARCSIN(FRAC_ARCSIN)
    ) cordic_stage_inst (
        .clk(clk_1ghz),
        .rst(rst),
        .enable(1'b1),
        .x_in(upsampled_i_1g),
        .y_in(upsampled_q_1g),
        .phase_in('0), // Not used in vectoring mode
        .out_valid(cordic_out_valid),
        .out_phase(cordic_phi),
        .arcsin_out(cordic_arcsin_a),
        // Unused outputs from CORDIC
        .out_x(),
        .out_y(),
        .cordic_amp()
    );

    //=========================================================================
    // Pipeline Buffer: Register CORDIC outputs on clk_1ghz
    // This aligns the data transfer to occur on different clock edges,
    // improving timing and avoiding combinational path issues.
    //=========================================================================
   

    always_ff @(posedge clk_1ghz or negedge rst) begin
        if (!rst) begin
            cordic_phi_buf       <= '0;
            cordic_arcsin_a_buf  <= '0;
            cordic_out_valid_buf <= 1'b0;
        end else begin
            cordic_phi_buf       <= cordic_phi;
            cordic_arcsin_a_buf  <= cordic_arcsin_a;
            cordic_out_valid_buf <= cordic_out_valid;
        end
    end

    //=========================================================================
    // STAGE 3: Baseband to IF Modulator
    // Takes phi and arcsin(A) to generate the final modulated signals
    //=========================================================================
    top_modulator_interleaved #(
        .PHASE_WIDTH(MOD_PHASE_WIDTH),
        .ARCSIN_WIDTH(ARCSIN_WIDTH),
        .FRAC_ARCSIN(FRAC_ARCSIN),
        .FRAC_PHASE(CORDIC_FRAC_PHASE)
    ) modulator_stage_inst (
        .clk_1ghz(clk_1ghz),
        
        .en(cordic_out_valid_buf),
        .rst(rst),
        .arcsin_A(cordic_arcsin_a_buf),
        
        .write_en(1'b1),
        .omega(omega),
        .phi(mod_phi),
        .initial_phase(initial_phase),
        .I1(mod_I1),
        .Q1(mod_Q1),
        .I2(mod_I2),
        .Q2(mod_Q2)
    );

    //=========================================================================
    // STAGE 4: Output Pipeline Register
    // Registers modulator outputs to improve timing
    //=========================================================================
    always_ff @(posedge clk_1ghz or negedge rst) begin
        if (!rst) begin
            I1 <= '0;
            Q1 <= '0;
            I2 <= '0;
            Q2 <= '0;
        end else begin
            I1 <= mod_I1;
            Q1 <= mod_Q1;
            I2 <= mod_I2;
            Q2 <= mod_Q2;
        end
    end

endmodule


//=============================================================================
// MODULE: top_digital_tx
// Description: Top-level wrapper with a two-stage flip-flop input buffer from
//              the FPGA/sample clock domain into the 1GHz digital TX core.
//=============================================================================
module top_digital_tx #(
    // Parameters for the upsampler
    parameter UPSAMPLER_DATA_WIDTH  = 10,
    parameter UPSAMPLER_COEFF_WIDTH = 10,
    // Parameters for the CORDIC and Modulator
    parameter CORDIC_PHASE_WIDTH = 19,
    parameter CORDIC_FRAC_PHASE  = 16,
    parameter FRAC_ARCSIN = 8,
    parameter MOD_PHASE_WIDTH    = 19,
    parameter ARCSIN_WIDTH   = 10,
    parameter FIFO_ADDR_WIDTH = 4
)(
    // --- FPGA/sample clock domain ---
    input  logic clk_sample,
    input  logic sample_valid,
    input  logic signed [UPSAMPLER_DATA_WIDTH-1:0] data_in_i,
    input  logic signed [UPSAMPLER_DATA_WIDTH-1:0] data_in_q,

    // --- ASIC/core clock and reset ---
    input  logic clk_1ghz,
    input  logic rst,

    // --- External phase configuration ---
    input  logic [MOD_PHASE_WIDTH-1:0] initial_phase,
    input  logic [MOD_PHASE_WIDTH-1:0] omega,

    // --- Input-buffer status ---
    output logic fifo_full,
    output logic fifo_empty,

    // --- Final Outputs ---
    output logic I1,
    output logic Q1,
    output logic I2,
    output logic Q2
);

    localparam int INPUT_DATA_WIDTH = 2 * UPSAMPLER_DATA_WIDTH;

    logic [INPUT_DATA_WIDTH-1:0] sample_buffer0_clk_sample;
    logic [INPUT_DATA_WIDTH-1:0] sample_buffer1_clk_sample;
    logic                       sample_wr_slot_clk_sample;
    logic                       sample_wr_toggle_clk_sample;

    (* ASYNC_REG = "TRUE" *) logic                       sample_wr_toggle_sync1;
    (* ASYNC_REG = "TRUE" *) logic                       sample_wr_toggle_sync2;
    (* ASYNC_REG = "TRUE" *) logic [INPUT_DATA_WIDTH-1:0] sample_buffer0_sync1;
    (* ASYNC_REG = "TRUE" *) logic [INPUT_DATA_WIDTH-1:0] sample_buffer0_sync2;
    (* ASYNC_REG = "TRUE" *) logic [INPUT_DATA_WIDTH-1:0] sample_buffer1_sync1;
    (* ASYNC_REG = "TRUE" *) logic [INPUT_DATA_WIDTH-1:0] sample_buffer1_sync2;

    logic                       sample_wr_toggle_seen;
    logic [INPUT_DATA_WIDTH-1:0] pending_input_data;
    logic                       pending_input_valid;
    logic [INPUT_DATA_WIDTH-1:0] core_input_data;
    logic                       core_sample_valid;
    logic [1:0]                 input_read_phase;

    // Keep two source-domain slots so each I/Q word remains stable for two
    // sample periods while the destination-domain two-flop buffer settles.
    always_ff @(posedge clk_sample or negedge rst) begin
        if (!rst) begin
            sample_buffer0_clk_sample <= '0;
            sample_buffer1_clk_sample <= '0;
            sample_wr_slot_clk_sample <= 1'b0;
            sample_wr_toggle_clk_sample <= 1'b0;
        end else if (sample_valid) begin
            if (sample_wr_slot_clk_sample) begin
                sample_buffer1_clk_sample <= {data_in_i, data_in_q};
            end else begin
                sample_buffer0_clk_sample <= {data_in_i, data_in_q};
            end
            sample_wr_slot_clk_sample   <= ~sample_wr_slot_clk_sample;
            sample_wr_toggle_clk_sample <= ~sample_wr_toggle_clk_sample;
        end
    end

    always_ff @(posedge clk_1ghz or negedge rst) begin
        if (!rst) begin
            sample_wr_toggle_sync1 <= 1'b0;
            sample_wr_toggle_sync2 <= 1'b0;
            sample_buffer0_sync1   <= '0;
            sample_buffer0_sync2   <= '0;
            sample_buffer1_sync1   <= '0;
            sample_buffer1_sync2   <= '0;
            sample_wr_toggle_seen  <= 1'b0;
            pending_input_data     <= '0;
            pending_input_valid    <= 1'b0;
            core_input_data        <= '0;
            core_sample_valid      <= 1'b0;
            input_read_phase       <= 2'd0;
        end else begin
            sample_wr_toggle_sync1 <= sample_wr_toggle_clk_sample;
            sample_wr_toggle_sync2 <= sample_wr_toggle_sync1;
            sample_buffer0_sync1   <= sample_buffer0_clk_sample;
            sample_buffer0_sync2   <= sample_buffer0_sync1;
            sample_buffer1_sync1   <= sample_buffer1_clk_sample;
            sample_buffer1_sync2   <= sample_buffer1_sync1;

            if (input_read_phase == 2'd2) begin
                input_read_phase <= 2'd0;
            end else begin
                input_read_phase <= input_read_phase + 1'b1;
            end

            core_sample_valid <= 1'b0;

            if (pending_input_valid && (input_read_phase == 2'd1)) begin
                core_input_data   <= pending_input_data;
                core_sample_valid <= 1'b1;
                pending_input_valid <= 1'b0;
            end

            if (sample_wr_toggle_sync2 != sample_wr_toggle_seen) begin
                sample_wr_toggle_seen <= sample_wr_toggle_sync2;
                pending_input_data <= sample_wr_toggle_sync2
                    ? sample_buffer0_sync2
                    : sample_buffer1_sync2;
                pending_input_valid <= 1'b1;
            end
        end
    end

    // Legacy FIFO status ports are kept so existing top-level hookups still compile.
    assign fifo_full  = 1'b0;
    assign fifo_empty = !pending_input_valid &&
                        (sample_wr_toggle_sync2 == sample_wr_toggle_seen);

    top_digital_tx_core #(
        .UPSAMPLER_DATA_WIDTH(UPSAMPLER_DATA_WIDTH),
        .UPSAMPLER_COEFF_WIDTH(UPSAMPLER_COEFF_WIDTH),
        .CORDIC_PHASE_WIDTH(CORDIC_PHASE_WIDTH),
        .CORDIC_FRAC_PHASE(CORDIC_FRAC_PHASE),
        .FRAC_ARCSIN(FRAC_ARCSIN),
        .MOD_PHASE_WIDTH(MOD_PHASE_WIDTH),
        .ARCSIN_WIDTH(ARCSIN_WIDTH)
    ) core_inst (
        .clk_1ghz(clk_1ghz),
        .rst(rst),
        .sample_valid_1ghz(core_sample_valid),
        .initial_phase(initial_phase),
        .omega(omega),
        .data_in_i(core_input_data[INPUT_DATA_WIDTH-1:UPSAMPLER_DATA_WIDTH]),
        .data_in_q(core_input_data[UPSAMPLER_DATA_WIDTH-1:0]),
        .I1(I1),
        .Q1(Q1),
        .I2(I2),
        .Q2(Q2)
    );

endmodule
