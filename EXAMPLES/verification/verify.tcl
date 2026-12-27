# verify.tcl - helpers for the verification scripts (same functions as verify.py)
#
#   isclose a b ?rel_tol? ?abs_tol?
#       1 if a and b are equal within the tolerances, as Python's math.isclose
#   assert_close actual expected ?label? ?rel_tol? ?abs_tol?
#       compares a single value or a list of values; a failure is recorded
#       (and printed by report) but does not stop the script
#   report name
#       prints PASSED or FAILED, appends "PASSED : name" or "FAILED : name" to
#       results.out, clears the recorded failures, and returns 1 (passed) or 0

set ::verifyFailures {}

proc isclose {a b {rel_tol 1e-6} {abs_tol 1e-10}} {
    expr {abs($a - $b) <= max($rel_tol * max(abs($a), abs($b)), $abs_tol)}
}

proc assert_close {actual expected {label ""} {rel_tol 1e-6} {abs_tol 1e-10}} {
    if {[llength $actual] != [llength $expected]} {
        lappend ::verifyFailures "$label: [llength $actual] values, expected [llength $expected]"
        return
    }
    set i 0
    foreach x $actual y $expected {
        if {![isclose $x $y $rel_tol $abs_tol]} {
            set where [expr {[llength $expected] > 1 ? "$label\[$i\]" : $label}]
            lappend ::verifyFailures "$where: $x != $y"
        }
        incr i
    }
}

proc report {name} {
    set ok [expr {[llength $::verifyFailures] == 0}]
    foreach f $::verifyFailures {
        puts "  failed $f"
    }
    set status [expr {$ok ? "PASSED" : "FAILED"}]
    puts "\n$status Verification Test $name\n"
    set fh [open results.out a+]
    puts $fh "$status : $name"
    close $fh
    set ::verifyFailures {}
    return $ok
}
