// Testbench: one trigger, then writes sw of every clock tick to sw.txt (one character per tick, from the tick the
// frame starts). check_tag.py compares the file with the switch wave tag_frame.py describes.
`timescale 1ns / 1ps
module tb_tscatter_tag;
    parameter START = 2140, NSYM = 52, TOTAL = 20000;
    reg clk = 0, rst = 1, trig = 0;
    wire sw, busy;
    tscatter_tag #(.START(START), .NSYM(NSYM), .TOTAL(TOTAL), .ROM_FILE("chips.hex")) dut (.clk(clk), .rst(rst), .trig(trig), .sw(sw), .busy(busy));
    always #6.25 clk = ~clk;                                   // 80 MHz
    integer f, n;
    reg busy1 = 0, busy2 = 0, started = 0;
    initial begin
        f = $fopen("sw.txt", "w"); n = 0;
        repeat (8) @(posedge clk); rst = 0;
        repeat (5) @(posedge clk); #3 trig = 1; #400 trig = 0;
    end
    always @(posedge clk) begin                                // sw is LAT = 2 ticks behind the frame's tick counter
        busy1 <= busy; busy2 <= busy1;
        if (busy2 || started) begin
            started <= 1;
            if (n < TOTAL + 8) begin $fwrite(f, "%0d", sw); n = n + 1; end
            else begin $fclose(f); $finish; end
        end
    end
endmodule
