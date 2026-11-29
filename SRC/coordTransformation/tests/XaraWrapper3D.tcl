# XaraWrapper3D.tcl
#
# Runs the xara geometric transformations through the Xara wrapper
# (geomTransf Xara ... -method name, class XaraWrapperCrdTransf) on two
# 3d large-rotation benchmarks, with the element nodes as given and reversed:
#
#   1) Bathe & Bolourchi 45-degree bend, out-of-plane tip load 600
#      (8 elements). Reference (Corot3DBattini / xara Corotational03,
#      Euler-Bernoulli elements): tip = (-23.7823, 53.6463, -13.6962)
#   2) Cantilever roll-up by an end moment, M = frac * 2 pi EI/L
#      (10 elements). Exact tip: ux = sin(kL)/k - L, uy = (1-cos(kL))/k
#
# CorotationalBattini (Corot3DBattini) and Corotational (CorotCrdTransf3d)
# are run for comparison. Linear, LinearIsometric and PDelta are not large
# rotation formulations and are not run here.
#
# Sources: Bathe, K.-J. and Bolourchi, S. (1979), IJNME 14(7):961-986;
# Perez, C.M. and Filippou, F.C. (2024) "On nonlinear geometric
# transformations of finite elements", IJNME 125(17), e7506.
#
# usage: OpenSees XaraWrapper3D.tcl ?elastic|force? ?nsteps? ?frac?

set eleType elastic
set nsteps  3
set frac    0.5
if {[llength $argv] > 0} {set eleType [lindex $argv 0]}
if {[llength $argv] > 1} {set nsteps  [lindex $argv 1]}
if {[llength $argv] > 2} {set frac    [lindex $argv 2]}

# transformations to run: {label geomTransf-type-and-options}
set transfList {
    {"Xara Souza"            {Xara -method Souza}}
    {"Xara Rankin"           {Xara -method Rankin}}
    {"Xara Battini"          {Xara -method Battini}}
    {"Xara Crisfield"        {Xara -method Crisfield}}
    {"Xara CrisfieldNonOrth" {Xara -method CrisfieldNonOrth}}
    {"Xara Spherical"        {Xara -method Spherical}}
    {"CorotationalBattini"   {CorotationalBattini}}
    {"Corotational"          {Corotational}}
}

# geomTransf $type $tag $vx $vy $vz ?options?, with options after the vector
proc addTransf {spec tag vx vy vz} {
    set type [lindex $spec 0]
    set opts [lrange $spec 1 end]
    geomTransf $type $tag $vx $vy $vz {*}$opts
}

proc addElements {ne eleType reverse A E G J Iy Iz} {
    if {$eleType == "force"} {
        section Elastic 1 $E $A $Iz $Iy $G $J
        beamIntegration Lobatto 1 1 5
    }
    for {set e 1} {$e <= $ne} {incr e} {
        set i $e; set j [expr $e+1]
        if {$reverse} {set t $i; set i $j; set j $t}
        if {$eleType == "force"} {
            element forceBeamColumn $e $i $j 1 1
        } else {
            element elasticBeamColumn $e $i $j $A $E $G $J $Iy $Iz 1
        }
    }
}

proc solve {tip nsteps} {
    system FullGeneral
    numberer Plain
    constraints Plain
    test NormDispIncr 1.0e-10 60 0
    algorithm Newton
    integrator LoadControl [expr 1.0/$nsteps]
    analysis Static

    set its {}
    for {set s 0} {$s < $nsteps} {incr s} {
        if {[analyze 1] != 0} {
            return "diverged in step [expr $s+1]"
        }
        lappend its [testIter]
    }
    return [format "%10.4f %10.4f %10.4f   its: %s" \
                [nodeDisp $tip 1] [nodeDisp $tip 2] [nodeDisp $tip 3] $its]
}

proc runBathe {spec reverse eleType nsteps} {
    wipe
    model basic -ndm 3 -ndf 6
    set ne 8; set R 100.0
    set pi [expr acos(-1.0)]
    for {set n 1} {$n <= [expr $ne+1]} {incr n} {
        set a [expr ($n-1)*$pi/4.0/$ne]
        node $n [expr $R*sin($a)] 0.0 [expr $R*(1-cos($a))]
    }
    fix 1 1 1 1 1 1 1
    set E 1.0e7; set G 0.5e7; set A 1.0
    set I [expr 1.0/12.0]; set J [expr 2*$I*0.8436]
    addTransf $spec 1 0 1 0
    addElements $ne $eleType $reverse $A $E $G $J $I $I
    set tip [expr $ne+1]
    pattern Plain 1 Linear { load $tip 0. 600. 0. 0. 0. 0. }
    return [solve $tip $nsteps]
}

proc runRollup {spec reverse eleType nsteps frac} {
    wipe
    model basic -ndm 3 -ndf 6
    set ne 10; set L 10.0
    set E 1.0e4; set G 1.0e4; set A 1.0; set I 1.0e-2; set J 1.0e-2
    set pi [expr acos(-1.0)]
    for {set n 1} {$n <= [expr $ne+1]} {incr n} {
        node $n [expr ($n-1)*$L/$ne] 0.0 0.0
    }
    fix 1 1 1 1 1 1 1
    addTransf $spec 1 0 0 1
    addElements $ne $eleType $reverse $A $E $G $J $I $I
    set tip [expr $ne+1]
    set M [expr $frac*2*$pi*$E*$I/$L]
    pattern Plain 1 Linear { load $tip 0. 0. 0. 0. 0. $M }
    return [solve $tip $nsteps]
}

puts "Bathe 45-degree bend, $eleType elements, $nsteps load steps"
puts [format "%-24s %-3s %10s %10s %10s" "transformation" "rev" "ux" "uy" "uz"]
puts [format "%-24s %-3s %10.4f %10.4f %10.4f" "reference (Battini)" "" -23.7823 53.6463 -13.6962]
foreach t $transfList {
    foreach reverse {0 1} {
        puts [format "%-24s %-3d %s" [lindex $t 0] $reverse [runBathe [lindex $t 1] $reverse $eleType $nsteps]]
    }
}

set k [expr 2*acos(-1.0)*$frac/10.0]
puts ""
puts "Cantilever roll-up, frac = $frac, $eleType elements, $nsteps load steps"
puts [format "%-24s %-3s %10s %10s %10s" "transformation" "rev" "ux" "uy" "uz"]
puts [format "%-24s %-3s %10.4f %10.4f %10.4f" "exact" "" \
          [expr sin($k*10.0)/$k - 10.0] [expr (1-cos($k*10.0))/$k] 0.0]
foreach t $transfList {
    foreach reverse {0 1} {
        puts [format "%-24s %-3d %s" [lindex $t 0] $reverse [runRollup [lindex $t 1] $reverse $eleType $nsteps $frac]]
    }
}
