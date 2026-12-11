// TScatter tag, high-throughput mode (NSDI'21 Sec. 4-5): the switch control of the tag.
//
// Clock: 80 MHz, four ticks per 20 MHz switching cycle. The 20 MHz square wave is bit 1 of a 2-bit tick counter;
// adding a chip's value k (0..3) to the counter turns that 50 ns cycle by k quarter turns (0, pi/2, pi, 3pi/2).
// A two-phase frame only uses k = 0 and k = 2.
//
// After a trigger from the packet detector:
//   ticks 0 .. START-1        square wave, phase 0 (reflects the Wi-Fi preamble and the first symbols)
//   then NSYM OFDM symbols    80 chips each = 320 ticks = 4 us: the symbol's 40 chips from the ROM, sent twice
//   up to TOTAL ticks         square wave, phase 0
// then the switch rests (sw = 1) until the next trigger.
//
// The ROM holds 40 chips per OFDM symbol (2 header symbols, the data symbols, 2 trailer symbols), one hex digit per
// line, written by receiver/tag_frame.py --rom. sw comes out LAT = 2 clock ticks after the tick it belongs to
// (ROM read, output register); START already counts from the trigger, so set it LAT ticks early or fold LAT into
// the detector's delay.
`timescale 1ns / 1ps
module tscatter_tag #(
    parameter START    = 2140,          // ticks from the trigger to the first chip (26.75 us; a multiple of 4)
    parameter NSYM     = 52,            // OFDM symbols with chips: 2 header + 48 data + 2 trailer
    parameter TOTAL    = 20000,         // ticks the switch runs after a trigger (250 us)
    parameter ROM_FILE = "chips.hex"
) (
    input  wire clk,                    // 80 MHz
    input  wire rst,
    input  wire trig,                   // packet detector, any phase against clk; a rising edge starts a frame
    output reg  sw,                     // RF switch control
    output wire busy
);
    localparam LAT = 2;

    reg [1:0] rom [0:NSYM*40-1];
    initial $readmemh(ROM_FILE, rom);

    // trigger: two flip-flops into this clock domain, then the rising edge
    reg [2:0] tr;
    always @(posedge clk) tr <= rst ? 3'b000 : {tr[1:0], trig};
    wire go = tr[1] & ~tr[2];

    reg        run;
    reg [15:0] t;                       // tick since the trigger
    reg        in_chips;                // the current cycle carries a chip
    reg [5:0]  pos;                     // chip 0..39 inside the 40
    reg        rep;                     // 0: first copy of the 40, 1: second copy
    reg [6:0]  sym;                     // OFDM symbol 0..NSYM-1
    reg [11:0] base, addr;              // ROM address of the symbol's first chip, of the current chip
    assign busy = run;

    wire last_tick_of_cycle = (t[1:0] == 2'd3);

    always @(posedge clk) begin
        if (rst) begin
            run <= 1'b0; t <= 16'd0; in_chips <= 1'b0; pos <= 6'd0; rep <= 1'b0; sym <= 7'd0; base <= 12'd0; addr <= 12'd0;
        end else if (!run) begin
            if (go) begin
                run <= 1'b1; t <= 16'd0; in_chips <= (START == 0); pos <= 6'd0; rep <= 1'b0; sym <= 7'd0; base <= 12'd0; addr <= 12'd0;
            end
        end else begin
            t <= t + 16'd1;
            if (t == TOTAL - 1) run <= 1'b0;
            if (t == START - 1) in_chips <= 1'b1;
            else if (in_chips && last_tick_of_cycle) begin          // next chip
                if (pos != 6'd39) begin
                    pos <= pos + 6'd1; addr <= addr + 12'd1;
                end else begin
                    pos <= 6'd0;
                    if (!rep) begin rep <= 1'b1; addr <= base; end   // send the same 40 chips again
                    else begin
                        rep <= 1'b0; base <= base + 12'd40; addr <= base + 12'd40; sym <= sym + 7'd1;
                        if (sym == NSYM - 1) in_chips <= 1'b0;
                    end
                end
            end
        end
    end

    // stage 1: ROM read; stage 2: the square wave turned by the chip
    reg [1:0] k, q1;
    reg       run1, chip1;
    always @(posedge clk) begin
        k <= rom[addr]; q1 <= t[1:0]; run1 <= run; chip1 <= in_chips;
    end
    wire [1:0] q = q1 + (chip1 ? k : 2'd0);
    always @(posedge clk) sw <= rst ? 1'b1 : (run1 ? ~q[1] : 1'b1);
endmodule
