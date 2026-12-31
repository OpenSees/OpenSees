# Verification models for the Windows serial / OpenSeesSP / OpenSeesMP builds.
# Driven by tests/windows_parallel/verify.py through environment variables:
#   OPS_MODE  serial | sp | mp
#   OPS_OUT   output prefix; each process writes <OPS_OUT>_p<pid>.txt as "key value" lines
#
# Units are consistent (kip, inch, s). Closed-form answers are in verify.py.
# In MP mode each process builds only the elements with tag % np == pid and the nodes those
# elements touch; nodal mass and load go on one owning process only, because masses and
# loads on shared nodes are summed across processes.

set mode $env(OPS_MODE)
if {$mode eq "mp"} {
    set pid [getPID]
    set np  [getNP]
} else {
    set pid 0
    set np  1
}
set fout [open "$env(OPS_OUT)_p$pid.txt" w]
proc out {key val} { global fout; puts $fout [format "%s %.15e" $key $val]; flush $fout }

# --- partition bookkeeping (identical on every process) -------------------------------
proc resetModel {} {
    global eleNodes localNodes
    wipe
    model BasicBuilder -ndm 2 -ndf 3
    array unset eleNodes
    array unset localNodes
}
proc eleOwner {tag} { global np; return [expr {$tag % $np}] }
proc mine {tag} { global pid; return [expr {[eleOwner $tag] == $pid}] }
# owner of a node = lowest owner among its elements
proc nodeOwner {n} {
    global eleNodes
    set o 1000000
    foreach {t nodes} [array get eleNodes] {
        if {[lsearch $nodes $n] >= 0 && [eleOwner $t] < $o} { set o [eleOwner $t] }
    }
    return $o
}
proc declare {tag nodes} {
    global eleNodes localNodes
    set eleNodes($tag) $nodes
    if {[mine $tag]} { foreach n $nodes { set localNodes($n) 1 } }
}
proc isLocal {n} { global localNodes; return [info exists localNodes($n)] }
proc ownNode {n} { global pid; return [expr {[isLocal $n] && [nodeOwner $n] == $pid}] }

proc setSolver {} {
    global mode
    constraints Plain
    if {$mode eq "serial"} {
        numberer RCM
        system UmfPack
    } elseif {$mode eq "sp"} {
        numberer RCM
        system Mumps
    } else {
        numberer ParallelPlain
        system Mumps
    }
}

# --- model A: cantilever, 10 elastic beam elements, L = 100 ----------------------------
set E 29000.0;  set Ic 1000.0;  set Ac 100.0;  set L 100.0;  set nEle 10

proc buildCantilever {withSpring} {
    global E Ic Ac L nEle
    resetModel
    for {set e 1} {$e <= $nEle} {incr e} { declare $e [list $e [expr {$e+1}]] }
    if {$withSpring} { declare [expr {$nEle+1}] [list 100 1] }
    for {set i 1} {$i <= $nEle+1} {incr i} {
        if {[isLocal $i]} { node $i [expr {($i-1)*$L/$nEle}] 0.0 }
    }
    if {$withSpring} {
        if {[isLocal 100]} { node 100 0.0 0.0; fix 100 1 1 1 }
        if {[isLocal 1]} { fix 1 1 1 0 }
        uniaxialMaterial ElasticPP 1 1.0e6 5.0e-4
        if {[mine [expr {$nEle+1}]]} { element zeroLength [expr {$nEle+1}] 100 1 -mat 1 -dir 6 }
    } else {
        if {[isLocal 1]} { fix 1 1 1 1 }
    }
    geomTransf Linear 1
    for {set e 1} {$e <= $nEle} {incr e} {
        if {[mine $e]} { element elasticBeamColumn $e $e [expr {$e+1}] $Ac $E $Ic 1 }
    }
}

# A1: linear static, tip load P = 10
buildCantilever 0
set tip [expr {$nEle+1}]
timeSeries Linear 1
pattern Plain 1 1 { if {[ownNode $tip]} { load $tip 0.0 10.0 0.0 } }
setSolver
test NormDispIncr 1.0e-12 10
algorithm Linear
integrator LoadControl 1.0
analysis Static
if {[analyze 1] != 0} { out cant.static.FAILED 1 }
if {[isLocal $tip]} { out cant.static.tipdisp [nodeDisp $tip 2] }
reactions
if {[isLocal 1]} { out cant.static.baseM [expr {abs([nodeReaction 1 3])}] }

# A2: modal. Unit axial (X) mass at every free node, a 10-mass fixed-free chain with
#     k = EA/10, and a unit transverse (Y) mass at the tip only. Axial and bending motion
#     are uncoupled, so mode 1 is the tip-mass bending mode and mode 2 the first axial mode.
#     (ARPACK needs clearly more massed DOFs than 2 x modes; two massed DOFs failed.)
buildCantilever 0
for {set i 2} {$i <= $tip} {incr i} {
    if {[ownNode $i]} {
        if {$i == $tip} { mass $i 1.0 1.0 0.0 } else { mass $i 1.0 0.0 0.0 }
    }
}
setSolver
set lam [eigen 2]
out cant.eig1 [lindex $lam 0]
out cant.eig2 [lindex $lam 1]

# A3: nonlinear static, elastic-perfectly-plastic rotational spring at the base
#     (k = 1e6, My = 500), displacement control at the tip to 2.0
buildCantilever 1
timeSeries Linear 1
pattern Plain 1 1 { if {[ownNode $tip]} { load $tip 0.0 1.0 0.0 } }
setSolver
test NormDispIncr 1.0e-10 50
algorithm Newton
# MP: the tip node exists on its owning rank only; plain DisplacementControl fails with
# "Node does not exist" on the other ranks, ParallelDisplacementControl shares its dof id
if {$mode eq "mp"} {
    integrator ParallelDisplacementControl $tip 2 0.01
} else {
    integrator DisplacementControl $tip 2 0.01
}
analysis Static
for {set s 1} {$s <= 200} {incr s} {
    if {[analyze 1] != 0} { out cant.nl.FAILED $s; break }
    if {$s == 5}   { out cant.nl.lam_at_0.05 [getLoadFactor 1] }
}
out cant.nl.lam_final [getLoadFactor 1]
if {[isLocal $tip]} { out cant.nl.tipdisp_final [nodeDisp $tip 2] }

# --- model B: 3-story, 1-bay shear frame -----------------------------------------------
# Columns E = 29000, I = 1000, h = 144; floor nodes have rotation fixed and beams are
# axially very stiff, so each story is a pure shear spring k = 2 * 12 E I / h^3.
set h 144.0;  set bay 240.0;  set nSt 3;  set mFloor 1.0

proc buildFrame {} {
    global E Ic Ac h bay nSt
    resetModel
    # node 10*level + col ; elements: columns 1..2*nSt, beams 100+level
    for {set lv 1} {$lv <= $nSt} {incr lv} {
        declare [expr {2*$lv-1}] [list [expr {10*($lv-1)+1}] [expr {10*$lv+1}]]
        declare [expr {2*$lv}]   [list [expr {10*($lv-1)+2}] [expr {10*$lv+2}]]
        declare [expr {100+$lv}] [list [expr {10*$lv+1}] [expr {10*$lv+2}]]
    }
    for {set lv 0} {$lv <= $nSt} {incr lv} {
        foreach c {1 2} {
            set n [expr {10*$lv+$c}]
            if {![isLocal $n]} continue
            node $n [expr {($c-1)*$bay}] [expr {$lv*$h}]
            if {$lv == 0} { fix $n 1 1 1 } else { fix $n 0 0 1 }
        }
    }
    geomTransf Linear 1
    for {set lv 1} {$lv <= $nSt} {incr lv} {
        foreach c {1 2} {
            set t [expr {2*$lv-2+$c}]
            if {[mine $t]} { element elasticBeamColumn $t [expr {10*($lv-1)+$c}] [expr {10*$lv+$c}] $Ac $E $Ic 1 }
        }
        set t [expr {100+$lv}]
        if {[mine $t]} { element elasticBeamColumn $t [expr {10*$lv+1}] [expr {10*$lv+2}] 1.0e6 $E $Ic 1 }
    }
}
proc frameMass {} {
    global nSt mFloor
    for {set lv 1} {$lv <= $nSt} {incr lv} {
        foreach c {1 2} {
            set n [expr {10*$lv+$c}]
            # vertical mass too: lateral and vertical motion are uncoupled here (rotations
            # fixed, linear geometry), so the lateral eigenvalues are unchanged, and ARPACK
            # gets enough massed DOFs
            if {[ownNode $n]} { mass $n [expr {$mFloor/2.0}] [expr {$mFloor/2.0}] 0.0 }
        }
    }
}
set roof [expr {10*$nSt+1}]

# B1: linear static, 10 per floor
buildFrame
timeSeries Linear 1
pattern Plain 1 1 {
    for {set lv 1} {$lv <= $nSt} {incr lv} {
        foreach c {1 2} { if {[ownNode [expr {10*$lv+$c}]]} { load [expr {10*$lv+$c}] 5.0 0.0 0.0 } }
    }
}
setSolver
test NormDispIncr 1.0e-12 10
algorithm Linear
integrator LoadControl 1.0
analysis Static
if {[analyze 1] != 0} { out frame.static.FAILED 1 }
if {[isLocal $roof]} { out frame.static.roof [nodeDisp $roof 1] }
reactions
if {[isLocal 1]} { out frame.static.baseM [expr {abs([nodeReaction 1 3])}] }

# B2: modal
buildFrame
frameMass
setSolver
set lam [eigen 3]
for {set i 0} {$i < 3} {incr i} { out frame.eig[expr {$i+1}] [lindex $lam $i] }

# B3: linear transient, sine ground acceleration, Newmark average acceleration
buildFrame
frameMass
timeSeries Sine 2 0.0 2.0 0.5 -factor 100.0
pattern UniformExcitation 2 1 -accel 2
setSolver
test NormDispIncr 1.0e-12 10
algorithm Linear
integrator Newmark 0.5 0.25
analysis Transient
set umax 0.0
for {set s 1} {$s <= 400} {incr s} {
    if {[analyze 1 0.01] != 0} { out frame.tr.FAILED $s; break }
    if {[isLocal $roof]} {
        set u [nodeDisp $roof 1]
        if {abs($u) > $umax} { set umax [expr {abs($u)}] }
    }
}
if {[isLocal $roof]} {
    out frame.tr.roof_maxabs $umax
    out frame.tr.roof_final [nodeDisp $roof 1]
}

# --- model C: regressions for OpenSeesSP-specific bugs ---------------------------------

# C1: A1 again, base reaction read through a Node recorder instead of `reactions`. In
#     OpenSeesSP a subdomain's recorder sends its data to P0 during commit; reactions
#     gathered by request/reply from a recorder read that data instead and MPI aborted
#     ("Message truncated").
buildCantilever 0
timeSeries Linear 1
pattern Plain 1 1 { if {[ownNode $tip]} { load $tip 0.0 10.0 0.0 } }
set recFile "$env(OPS_OUT)_rec_p$pid.txt"
# nodes along the whole length (node 1 first), so that in OpenSeesSP the subdomains hold
# recorded nodes and their recorder copies send data (recording node 1 alone did not
# trigger the bug)
set recNodes {}
for {set i 1} {$i <= $tip} {incr i} { if {[isLocal $i]} { lappend recNodes $i } }
if {[isLocal 1]} { recorder Node -file $recFile -precision 15 -node {*}$recNodes -dof 1 2 3 reaction }
setSolver
test NormDispIncr 1.0e-12 10
algorithm Linear
integrator LoadControl 1.0
analysis Static
if {[analyze 1] != 0} { out cant.rec.FAILED 1 }
remove recorders
if {[isLocal 1]} {
    set f [open $recFile r]; set last ""
    while {[gets $f line] >= 0} { if {[string trim $line] ne ""} { set last $line } }
    close $f
    out cant.rec.baseM [expr {abs([lindex $last 2])}]
}

# C2: plate of skewed (non-rectangular) quads under SurfaceLoad pressure. SurfaceLoad's
#     Gauss points were set only by its full constructor, so in OpenSeesSP the copies made
#     by recvSelf integrated with all four points at the centre: same total load, but a
#     different split between the nodes, and so a different deflection. Checked vs serial.
set nP 4
proc pn {i j} { global nP; return [expr {1000 + $i + ($nP+1)*$j}] }
resetModel
model BasicBuilder -ndm 3 -ndf 6
for {set j 0} {$j < $nP} {incr j} {
    for {set i 0} {$i < $nP} {incr i} {
        set q [list [pn $i $j] [pn [expr {$i+1}] $j] [pn [expr {$i+1}] [expr {$j+1}]] [pn $i [expr {$j+1}]]]
        declare [expr {1 + $i + $nP*$j}] $q
        declare [expr {101 + $i + $nP*$j}] $q
    }
}
for {set j 0} {$j <= $nP} {incr j} {
    for {set i 0} {$i <= $nP} {incr i} {
        set n [pn $i $j]
        if {![isLocal $n]} continue
        set dx 0.0; set dy 0.0
        if {$i > 0 && $i < $nP && $j > 0 && $j < $nP} {
            set dx [expr {0.15*((($i*7+$j*3)%5)-2)/2.0}]
            set dy [expr {0.12*((($i*2+$j*5)%5)-2)/2.0}]
        }
        node $n [expr {$i+$dx}] [expr {$j+$dy}] 0.0
        if {$i == 0 || $i == $nP || $j == 0 || $j == $nP} { fix $n 1 1 1 0 0 0 }
    }
}
section ElasticMembranePlateSection 1 3000.0 0.2 0.2
for {set j 0} {$j < $nP} {incr j} {
    for {set i 0} {$i < $nP} {incr i} {
        set q [list [pn $i $j] [pn [expr {$i+1}] $j] [pn [expr {$i+1}] [expr {$j+1}]] [pn $i [expr {$j+1}]]]
        set t [expr {1 + $i + $nP*$j}]
        if {[mine $t]} { element ShellDKGQ $t {*}$q 1 }
        set t [expr {101 + $i + $nP*$j}]
        if {[mine $t]} { element SurfaceLoad $t {*}$q -1.0 }
    }
}
timeSeries Linear 1
pattern Plain 1 1 {
    for {set t 101} {$t < 101 + $nP*$nP} {incr t} { if {[mine $t]} { eleLoad -ele $t -type -surfaceLoad } }
}
setSolver
test NormDispIncr 1.0e-12 10
algorithm Linear
integrator LoadControl 1.0
analysis Static
if {[analyze 1] != 0} { out plate.FAILED 1 }
set pc [pn [expr {$nP/2}] [expr {$nP/2}]]
if {[ownNode $pc]} { out plate.uz_center [nodeDisp $pc 3] }

out done 1
close $fout
wipe
