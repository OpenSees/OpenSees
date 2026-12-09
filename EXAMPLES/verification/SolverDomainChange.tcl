# Linear solvers must give correct results after the domain changes more than
# once (elements and nodes removed between analysis steps), since each change
# calls setSize() again on the same system of equations.
#
# Model: node 1 (fixed) -- three parallel trusses -- node 2 (loaded) -- node 3 -- node 4
# Exact result: displacement of node 2 = P / (n E), n = number of parallel trusses
# (A = L = 1).

source verify.tcl

puts "SolverDomainChange.tcl: Verification of linear solvers after repeated domain changes"

set E 100.0
set P 10.0

foreach system {UmfPack SparseGeneral FullGeneral BandGeneral} {

    wipe
    model basic -ndm 1 -ndf 1
    for {set tag 1} {$tag <= 4} {incr tag} {
        node $tag [expr {$tag - 1.0}]
    }
    fix 1 1
    uniaxialMaterial Elastic 1 $E
    foreach tag {1 2 3} {
        element truss $tag 1 2 1.0 1
    }
    element truss 4 2 3 1.0 1
    element truss 5 3 4 1.0 1

    timeSeries Constant 1
    pattern Plain 1 1 {
        load 2 $P
    }

    system $system
    numberer RCM
    constraints Plain
    integrator LoadControl 1.0
    algorithm Linear
    analysis Static

    # initial system, then two domain changes (each resizes the system of equations)
    set stages {
        initial          {}                                  3
        "first change"   {{element 3} {element 5} {node 4}}  2
        "second change"  {{element 2} {element 4} {node 3}}  1
    }
    foreach {stage removals nTruss} $stages {
        foreach r $removals {
            remove {*}$r
        }
        assert_close [analyze 1] 0 "$system $stage: analyze"
        assert_close [nodeDisp 2 1] [expr {$P / ($nTruss * $E)}] "$system $stage: node 2 disp"
    }
    puts "  $system done"
}

wipe
report SolverDomainChange.tcl
