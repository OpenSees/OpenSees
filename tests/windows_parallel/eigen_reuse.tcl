# OpenSeesMP regression: eigen on an ArpackSOE that an earlier eigen
# made with a serial system. Run at 2 ranks:
#     mpiexec -n 2 OpenSeesMP.exe eigen_reuse.tcl
# Expected on every rank: 87.0 and 6478.12 (the A2 cantilever of models.tcl).
# Before the fix this aborts with heap corruption (c0000374); with only the rank/channels
# part of the fix it aborts with an access violation (c0000005, ArpackSolver work arrays).
# Use 2 ranks only: at 4 ranks, switching from numberer Plain to ParallelPlain gives wrong
# eigenvalues (a separate problem, not fixed here).
set pid [getPID]; set np [getNP]
model BasicBuilder -ndm 2 -ndf 3
set E 29000.0; set I 1000.0; set A 100.0; set L 100.0
# element e on rank e % np, as in models.tcl
array set loc {}
for {set e 1} {$e <= 10} {incr e} { if {$e % $np == $pid} { set loc($e) 1; set loc([expr {$e+1}]) 1 } }
for {set i 1} {$i <= 11} {incr i} { if {[info exists loc($i)]} { node $i [expr {($i-1)*$L/10}] 0.0 } }
if {[info exists loc(1)]} { fix 1 1 1 1 }
geomTransf Linear 1
for {set e 1} {$e <= 10} {incr e} { if {$e % $np == $pid} { element elasticBeamColumn $e $e [expr {$e+1}] $A $E $I 1 } }
# mass on one rank only: the lowest rank among the node's elements
for {set i 2} {$i <= 11} {incr i} {
    set o 99
    foreach e [list [expr {$i-1}] $i] { if {$e >= 1 && $e <= 10 && $e % $np < $o} { set o [expr {$e % $np}] } }
    if {$o == $pid} { if {$i == 11} { mass $i 1.0 1.0 0.0 } else { mass $i 1.0 0.0 0.0 } }
}
# step 1: serial system; each rank solves its own part, which may fail (that is fine)
constraints Plain; numberer Plain; system ProfileSPD
test NormDispIncr 1e-12 10; algorithm Linear; integrator LoadControl 1.0; analysis Static
catch {eigen 2}
# step 2: parallel system; eigen reuses the ArpackSOE from step 1
numberer ParallelPlain
system Mumps
set lam [eigen 2]
puts "rank $pid eigen: $lam (expected 87.0 6478.12)"
if {abs([lindex $lam 0] - 87.0) > 1e-6 * 87.0} { puts "rank $pid FAIL"; exit 1 }
puts "rank $pid PASS"
