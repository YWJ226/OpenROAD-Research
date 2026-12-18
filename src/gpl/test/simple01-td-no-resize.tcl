# Exercise timing reweighting on a critical HBT net with the netlist frozen.
source helpers.tcl
read_liberty ./library/nangate45/NangateOpenCellLibrary_typical.lib
read_lef ./nangate45.lef
read_def ./simple01-td.def

create_clock -name core_clock -period 0.15 clk
set_input_delay 1.0 -clock core_clock [get_ports req_val]
set_wire_rc -signal -layer metal3
set_wire_rc -clock -layer metal5
set_debug_level GPL timing 1

# In this flat test library ITerms default to bottom and BTerms to upper.
# The constrained input port thus gives us an actual timed HBT crossing.
set hbinfo [make_result_file simple01-td-no-resize.json]
set stream [open $hbinfo w]
puts $stream {{"grids":[{"x":1000,"y":1000}],"hbCoordinates":{"req_val":{"x":33350,"y":61460}},"MapIdx":[0]}}
close $stream

set before [make_result_file simple01-td-no-resize-before.v]
set after [make_result_file simple01-td-no-resize-after.v]
write_verilog $before
sta::redirect_string_begin
try {
  global_placement -timing_driven -timing_driven_no_resize -hbt_info $hbinfo
} finally {
  set log [sta::redirect_string_end]
}
write_verilog $after
if {[diff_files $before $after]} {
  error "Timing analysis changed cell masters, instances or net connectivity"
}
if {![string match {*Estimated placement RC through a fixed HBT for 1 nets.*} $log]} {
  error "Missing HBT parasitics on the critical input"
}
if {![regexp {net:req_val slack:\S+ weight:([0-9.eE+-]+)} $log -> weight] || $weight <= 1.0} {
  error "The critical HBT input net did not receive a timing weight above 1"
}
# Reverting a virtual repair would also give identical before/after Verilog.
# Neither of the repair_design or fullyRebuffer progress tables may appear.
if {[regexp {Resized\s*\|\s*Buffers|Removed\s*\|\s*Inserted} $log]} {
  error "Found a Resizer repair pass in timing-driven no-resize mode"
}
puts "HBT timing-driven placement preserved the netlist and weighted req_val."
