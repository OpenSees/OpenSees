# eleLoad -beamUniform on a 3d beam: trapezoidal loads in the Tcl interpreter
#
# A 3d cantilever (fixed at node 1, free at node 2) is loaded with
#   eleLoad -ele 1 -type -beamUniform Wy Wz <Wx> <aOverL bOverL Wyb Wzb Wxb>
# and the tip displacements and the fixed-end reactions are compared with
# closed forms. For a load varying linearly from w0 at the fixed end to w1 at
# the tip:
#   transverse tip deflection  L^4 (4 w0 + 11 w1) / (120 E I)
#   axial tip displacement     L^2 (w0 / 6 + w1 / 3) / (E A)
#
# The whole-length trapezoid (aOverL = 0, bOverL = 1, different end values)
# is the case this script was written for: the 3d branch made a uniform load
# from the start values and dropped the end values. The partial and uniform
# forms are checked too, so that they keep their results.
#
# Each case runs with elasticBeamColumn and with forceBeamColumn.
#
# Run:  OpenSees eleLoad_beam3d_trapezoid_check.tcl
# Exit code 0 = all checks passed, 1 = at least one failed.

set L  4.0
set E  30000.0
set G  12000.0
set A  0.2
set Iz 2.0e-3
set Iy 1.0e-3
set J  3.0e-3
set rtol 1.0e-9

proc tip {w0 w1 EI} {
    global L
    return [expr {$L**4 * (4.0*$w0 + 11.0*$w1) / (120.0*$EI)}]
}

proc axialTip {w0 w1} {
    global L E A
    return [expr {$L**2 * ($w0/6.0 + $w1/3.0) / ($E*$A)}]
}

# resultant of a load from w0 at aOverL to w1 at bOverL
proc resultant {w0 w1 a b} {
    global L
    return [expr {0.5 * ($w0 + $w1) * ($b - $a) * $L}]
}

# Builds the cantilever, applies "eleLoad ... -beamUniform <loadArgs>",
# runs one linear static step and returns {ux uy uz Rx Ry Rz} (tip
# displacements, reactions at the fixed end).
proc solve {eleType loadArgs} {
    global L E G A Iz Iy J
    wipe
    model basic -ndm 3 -ndf 6
    node 1 0.0 0.0 0.0
    node 2 $L  0.0 0.0
    fix 1 1 1 1 1 1 1
    # local y = global Y, local z = global Z
    geomTransf Linear 1 0.0 0.0 1.0
    if {$eleType == "elasticBeamColumn"} {
        element elasticBeamColumn 1 1 2 $A $E $G $J $Iy $Iz 1
    } else {
        section Elastic 1 $E $A $Iz $Iy $G $J
        beamIntegration Lobatto 1 1 5
        element forceBeamColumn 1 1 2 1 1
    }
    timeSeries Linear 1
    pattern Plain 1 1 {
        eval eleLoad -ele 1 -type -beamUniform $loadArgs
    }
    constraints Plain
    numberer Plain
    system FullGeneral
    test NormDispIncr 1.0e-12 10
    integrator LoadControl 1.0
    algorithm Newton
    analysis Static
    if {[analyze 1] != 0} {
        error "analysis failed for $eleType with -beamUniform $loadArgs"
    }
    reactions
    return [list [nodeDisp 2 1] [nodeDisp 2 2] [nodeDisp 2 3] \
                 [nodeReaction 1 1] [nodeReaction 1 2] [nodeReaction 1 3]]
}

set nFail 0
set nCheck 0

proc check {label got expected} {
    global rtol nFail nCheck
    incr nCheck
    set err [expr {abs($got - $expected)}]
    if {$err > $rtol * max(abs($expected), 1.0e-12)} {
        puts "FAIL  $label : got [format %.10e $got], expected [format %.10e $expected]"
        incr nFail
    } else {
        puts "PASS  $label : [format %.10e $got]"
    }
}

foreach eleType {elasticBeamColumn forceBeamColumn} {

    # whole-length trapezoid in local y, z and x at once
    set r [solve $eleType {-10.0 -4.0 5.0 0.0 1.0 -20.0 -12.0 15.0}]
    check "$eleType whole-length trapezoid: tip uy" [lindex $r 1] [tip -10.0 -20.0 [expr {$E*$Iz}]]
    check "$eleType whole-length trapezoid: tip uz" [lindex $r 2] [tip -4.0 -12.0 [expr {$E*$Iy}]]
    check "$eleType whole-length trapezoid: tip ux" [lindex $r 0] [axialTip 5.0 15.0]
    check "$eleType whole-length trapezoid: Ry"     [lindex $r 4] [expr {-[resultant -10.0 -20.0 0.0 1.0]}]
    check "$eleType whole-length trapezoid: Rz"     [lindex $r 5] [expr {-[resultant -4.0 -12.0 0.0 1.0]}]
    check "$eleType whole-length trapezoid: Rx"     [lindex $r 3] [expr {-[resultant 5.0 15.0 0.0 1.0]}]

    # only the first end value differs: the others default to their start values
    set r [solve $eleType {-10.0 -4.0 5.0 0.0 1.0 -20.0}]
    check "$eleType Wyb only: tip uy" [lindex $r 1] [tip -10.0 -20.0 [expr {$E*$Iz}]]
    check "$eleType Wyb only: tip uz" [lindex $r 2] [tip -4.0 -4.0 [expr {$E*$Iy}]]
    check "$eleType Wyb only: tip ux" [lindex $r 0] [axialTip 5.0 5.0]

    # whole length with equal end values: a uniform load, as before
    set r [solve $eleType {-10.0 -4.0 5.0 0.0 1.0 -10.0 -4.0 5.0}]
    check "$eleType uniform, end values given: tip uy" [lindex $r 1] [tip -10.0 -10.0 [expr {$E*$Iz}]]
    check "$eleType uniform, end values given: tip uz" [lindex $r 2] [tip -4.0 -4.0 [expr {$E*$Iy}]]

    # start values only: a uniform load, as before
    set r [solve $eleType {-10.0 -4.0 5.0}]
    check "$eleType uniform: tip uy" [lindex $r 1] [tip -10.0 -10.0 [expr {$E*$Iz}]]
    check "$eleType uniform: tip ux" [lindex $r 0] [axialTip 5.0 5.0]

    # a trapezoid over part of the length: equilibrium, as before
    set r [solve $eleType {-10.0 -4.0 5.0 0.25 0.75 -20.0 -12.0 15.0}]
    check "$eleType partial trapezoid: Ry" [lindex $r 4] [expr {-[resultant -10.0 -20.0 0.25 0.75]}]
    check "$eleType partial trapezoid: Rz" [lindex $r 5] [expr {-[resultant -4.0 -12.0 0.25 0.75]}]
    check "$eleType partial trapezoid: Rx" [lindex $r 3] [expr {-[resultant 5.0 15.0 0.25 0.75]}]
}

wipe
if {$nFail > 0} {
    puts "$nFail of $nCheck check(s) FAILED"
    exit 1
}
puts "All $nCheck eleLoad 3d trapezoid checks passed"
exit 0
