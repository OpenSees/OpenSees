.. _XaraTR:

Xara Transformation
*******************

This command constructs a 3D geometric transformation (XaraWrapperCrdTransf) that wraps the frame geometric transformations of `xara <https://xara.so>`_ so they can be used by the existing OpenSees 3D frame elements (``elasticBeamColumn``, ``dispBeamColumn``, ``forceBeamColumn``, ...). The formulation is selected with ``-method``: linear, P-Delta, and several corotational formulations that differ in how the corotated element frame is defined (Perez & Filippou 2024).

.. tabs::

   .. tab:: Tcl

      .. function:: geomTransf Xara $transfTag $vecxzX $vecxzY $vecxzZ <-method $method> <-jntOffset $dXi $dYi $dZi $dXj $dYj $dZj>

   .. tab:: Python

      .. code-block:: python

         osp.geomTransf('Xara', transfTag, vecxzX, vecxzY, vecxzZ)
         osp.geomTransf('Xara', transfTag, vecxzX, vecxzY, vecxzZ, '-method', method)
         osp.geomTransf('Xara', transfTag, vecxzX, vecxzY, vecxzZ, '-method', method, '-jntOffset', dXi, dYi, dZi, dXj, dYj, dZj)

.. csv-table::
   :header: "Argument", "Type", "Description"
   :widths: 10, 10, 40

   $transfTag, |integer|, integer tag identifying the transformation
   $vecxzX $vecxzY $vecxzZ, |float|, "X, Y and Z components of vecxz, a vector in the local x-z plane, given in global coordinates. See :ref:`previous <geomTransf>`."
   $method, |string|, "the xara formulation, see the table below (optional, default ``Rankin``)"
   $dXi $dYi $dZi, |float|, "rigid joint offset from node i to element end i, in global coordinates (optional)"
   $dXj $dYj $dZj, |float|, "rigid joint offset from node j to element end j, in global coordinates (optional)"

.. csv-table:: Methods
   :header: "$method", "xara name", "Formulation"
   :widths: 15, 15, 50

   Linear, Linear, "linear transformation"
   LinearIsometric, LinearIsometric, "linear transformation written in the isometric (Euclid) form"
   PDelta, PDelta02, "P-Delta with consistent tangent"
   Souza, Corotational01, "corotational; the formulation of the OpenSees 3D :ref:`Corotational <CorotTR>` transformation (Souza 2000)"
   Rankin, "Corotational02, Corotational", "corotational, element frame of Nour-Omid & Rankin (1991) (default)"
   Battini, Corotational03, "corotational, element frame of Battini (2002); the same formulation as :ref:`CorotationalBattini <CorotBattiniTR>`"
   Crisfield, Corotational04, "corotational, element frame from the mean nodal rotation (Crisfield 1990), orthogonalized"
   CrisfieldNonOrth, Corotational05, "corotational, Crisfield frame without orthogonalization"
   Spherical, Spherical, "corotational, frame carried along the chord by the smallest rotation"
   Identity, Identity, "isometric form with the identity frame (for verification)"

The xara names (``Corotational01`` ... ``Corotational05``, ``PDelta02``) are also accepted for ``$method``.

.. note::

   * Available for 3D models with 6 degrees of freedom per node (``-ndm 3 -ndf 6``).
   * The element coordinate system and joint offsets are defined previously in :ref:`Geometric Transformation <geomTransf>` transformation.
   * The corotational tangents are in general not symmetric; use a nonsymmetric solver such as ``BandGeneral``, ``UmfPack`` or ``FullGeneral``.


When to Use It
==============

For most analyses use the native :ref:`Linear <linearTR>`, :ref:`PDelta <PDeltaTR>`, :ref:`Corotational <CorotTR>` or :ref:`CorotationalBattini <CorotBattiniTR>` transformations. The ``Xara`` transformation is intended for comparing geometric transformations in OpenSees, for example to reproduce the studies of Perez & Filippou (2024) with OpenSees elements, and for models moved between xara and OpenSees.

``-method Battini`` gives the same results as ``CorotationalBattini``, and ``-method Souza`` the same results as ``Corotational``, to all printed digits (see the example below).


Implementation
==============

The xara formulations are compiled into OpenSees from the xara sources in ``SRC/coordTransformation/Frame`` (the same files as in xara). ``XaraWrapperCrdTransf`` adapts the xara ``FrameTransform`` interface, which works with the 12 element-end degrees of freedom, to the OpenSees ``CrdTransf`` interface, which works with the 6 basic deformations

.. math::

   \mathbf{u}_b = \left[\, L_n - L,\ \ \theta_{I,z},\ \theta_{J,z},\ \ \theta_{I,y},\ \theta_{J,y},\ \ \theta_{J,x} - \theta_{I,x} \,\right],

where the nodal rotations :math:`\boldsymbol{\theta}` are the rotation logarithms relative to the corotated element frame computed by xara. The basic forces and stiffness are transformed to the element ends and passed to xara, which returns the global resisting force and the global tangent (material and geometric parts).

The corotational formulations use the rotation of each node, which ``Node`` stores as a unit quaternion and updates as :math:`\mathbf{R} \leftarrow \exp(\widehat{\Delta\boldsymbol{\theta}})\,\mathbf{R}` with each displacement increment, in static and transient analysis.

The initial stiffness, the rotation of the element mass matrix to global coordinates, the basic velocities and accelerations, and the post-processing methods are computed with a linear transformation with the same vecxz and joint offsets (as xara does for the initial stiffness and mass).


Limitations
===========

* 3D only, 6 degrees of freedom per node.
* Joint offsets are in global coordinates. ``-method Souza`` ignores joint offsets.
* Basic velocities and accelerations are computed with the linear transformation.
* Element loads (``eleLoad``) are applied in the element frame and contribute no load stiffness.
* ``sendSelf``/``recvSelf`` transmit only the definition of the transformation (method, vecxz, offsets), not the committed nodal rotations.
* Response sensitivity (DDM) is passed to the xara transformations but has not been verified in OpenSees.


Example
=======

**Bathe and Bolourchi 45-degree bend with every method, element nodes as given and reversed.** A cantilever curved in the x-z plane (radius 100, 45 degrees, 8 elements, unit square section, E = 1e7) is loaded at the tip by a force of 600 normal to its plane, in 3 load steps (Bathe & Bolourchi 1979; Perez & Filippou 2024, Table 8). The script runs every method twice: first with the element nodes ordered from the support to the tip (node i at the support end of each element), then with the node order of every element reversed. The model is the same in both cases, so a transformation whose result depends on the node order is not treating the two element ends alike. For each method the script prints the tip displacement and the Newton iterations of each load step.

.. tabs::

   .. tab:: Tcl

      .. code-block:: tcl

         # Bathe & Bolourchi 45-degree bend with every Xara wrapper method,
         # with the element nodes as given (i -> j along the bend) and reversed
         set methods {Linear LinearIsometric PDelta Souza Rankin Battini Crisfield CrisfieldNonOrth Spherical Identity}
         set nsteps 3

         foreach reverse {0 1} {
             if {$reverse == 0} {
                 puts "\nelement nodes as given (i at the support end)"
             } else {
                 puts "\nelement nodes reversed (i at the tip end)"
             }
             puts [format "%-17s %10s %10s %10s   %s" method ux uy uz "iterations/step"]

             foreach method $methods {
                 wipe
                 model basic -ndm 3 -ndf 6

                 # 8 elements on a 45-degree arc of radius 100 in the x-z plane
                 set ne 8; set R 100.0; set pi [expr acos(-1.0)]
                 for {set n 1} {$n <= [expr $ne+1]} {incr n} {
                     set a [expr ($n-1)*$pi/4.0/$ne]
                     node $n [expr $R*sin($a)] 0.0 [expr $R*(1.0-cos($a))]
                 }
                 fix 1 1 1 1 1 1 1

                 # unit square section
                 set E 1.0e7; set G 0.5e7; set A 1.0
                 set I [expr 1.0/12.0]; set J [expr 2*$I*0.8436]

                 geomTransf Xara 1 0 1 0 -method $method
                 for {set e 1} {$e <= $ne} {incr e} {
                     if {$reverse == 0} {
                         element elasticBeamColumn $e $e [expr $e+1] $A $E $G $J $I $I 1
                     } else {
                         element elasticBeamColumn $e [expr $e+1] $e $A $E $G $J $I $I 1
                     }
                 }

                 # out-of-plane (y) tip load of 600
                 set tip [expr $ne+1]
                 timeSeries Linear 1
                 pattern Plain 1 1 { load $tip 0.0 600.0 0.0 0.0 0.0 0.0 }

                 system FullGeneral
                 numberer Plain
                 constraints Plain
                 test NormDispIncr 1.0e-10 60 0
                 algorithm Newton
                 integrator LoadControl [expr 1.0/$nsteps]
                 analysis Static

                 set its {}
                 set ok 0
                 for {set step 1} {$step <= $nsteps} {incr step} {
                     if {[analyze 1] != 0} {set ok $step; break}
                     lappend its [testIter]
                 }
                 if {$ok == 0} {
                     puts [format "%-17s %10.4f %10.4f %10.4f   %s" $method \
                               [nodeDisp $tip 1] [nodeDisp $tip 2] [nodeDisp $tip 3] $its]
                 } else {
                     puts [format "%-17s %s" $method "failed to converge in step $ok"]
                 }
             }
         }

   .. tab:: Python

      .. code-block:: python

         # Bathe & Bolourchi 45-degree bend with every Xara wrapper method,
         # with the element nodes as given (i -> j along the bend) and reversed
         import openseespy.opensees as ops
         from math import pi, sin, cos

         methods = ['Linear', 'LinearIsometric', 'PDelta', 'Souza', 'Rankin', 'Battini',
                    'Crisfield', 'CrisfieldNonOrth', 'Spherical', 'Identity']
         nsteps = 3

         for reverse in (False, True):
             if not reverse:
                 print("\nelement nodes as given (i at the support end)")
             else:
                 print("\nelement nodes reversed (i at the tip end)")
             print(f"{'method':<17} {'ux':>10} {'uy':>10} {'uz':>10}   iterations/step")

             for method in methods:
                 ops.wipe()
                 ops.model('basic', '-ndm', 3, '-ndf', 6)

                 # 8 elements on a 45-degree arc of radius 100 in the x-z plane
                 ne, R = 8, 100.0
                 for n in range(1, ne + 2):
                     a = (n - 1) * pi / 4.0 / ne
                     ops.node(n, R * sin(a), 0.0, R * (1.0 - cos(a)))
                 ops.fix(1, 1, 1, 1, 1, 1, 1)

                 # unit square section
                 E, G, A = 1.0e7, 0.5e7, 1.0
                 I = 1.0 / 12.0
                 J = 2 * I * 0.8436

                 ops.geomTransf('Xara', 1, 0, 1, 0, '-method', method)
                 for e in range(1, ne + 1):
                     i, j = (e + 1, e) if reverse else (e, e + 1)
                     ops.element('elasticBeamColumn', e, i, j, A, E, G, J, I, I, 1)

                 # out-of-plane (y) tip load of 600
                 tip = ne + 1
                 ops.timeSeries('Linear', 1)
                 ops.pattern('Plain', 1, 1)
                 ops.load(tip, 0.0, 600.0, 0.0, 0.0, 0.0, 0.0)

                 ops.system('FullGeneral')
                 ops.numberer('Plain')
                 ops.constraints('Plain')
                 ops.test('NormDispIncr', 1.0e-10, 60, 0)
                 ops.algorithm('Newton')
                 ops.integrator('LoadControl', 1.0 / nsteps)
                 ops.analysis('Static')

                 its, failed = [], 0
                 for step in range(1, nsteps + 1):
                     if ops.analyze(1) != 0:
                         failed = step
                         break
                     its.append(ops.testIter())
                 if not failed:
                     ux, uy, uz = ops.nodeDisp(tip)[:3]
                     print(f"{method:<17} {ux:10.4f} {uy:10.4f} {uz:10.4f}   {' '.join(map(str, its))}")
                 else:
                     print(f"{method:<17} failed to converge in step {failed}")

Output (the same from Tcl and Python):

.. code-block:: none

   element nodes as given (i at the support end)
   method                    ux         uy         uz   iterations/step
   Linear                0.0000   114.4101     0.0000   2 2 2
   LinearIsometric   failed to converge in step 1
   PDelta               -0.0000   114.4101    -0.0000   2 2 2
   Souza               -23.8196    53.6778   -13.7170   8 8 8
   Rankin              -23.7777    53.6431   -13.6951   8 8 8
   Battini             -23.7823    53.6463   -13.6962   8 8 8
   Crisfield           -23.7821    53.6460   -13.6961   9 9 9
   CrisfieldNonOrth  failed to converge in step 2
   Spherical         failed to converge in step 1
   Identity          failed to converge in step 1

   element nodes reversed (i at the tip end)
   method                    ux         uy         uz   iterations/step
   Linear                0.0000   114.4101     0.0000   2 2 2
   LinearIsometric   failed to converge in step 1
   PDelta               -0.0000   114.4101    -0.0000   2 2 2
   Souza               -23.8195    53.6777   -13.7171   8 8 8
   Rankin              -23.7768    53.6413   -13.6925   8 8 8
   Battini             -23.7823    53.6463   -13.6962   8 8 8
   Crisfield           -23.7888    53.6200   -13.6753   10 12 13
   CrisfieldNonOrth  failed to converge in step 1
   Spherical         failed to converge in step 1
   Identity          failed to converge in step 1

.. note::

   Only ``Battini`` gives the same tip displacement and the same iterations in both tables. When the element nodes are reversed the ``Rankin`` result shifts slightly, and the ``Crisfield`` result shifts more and needs more iterations. ``Linear`` and ``PDelta`` give the same linear answer because the load is normal to the plane of the bend, so there is no axial force for P-Delta to act on.

.. figure:: figures/XaraBatheNodeOrder.png
   :align: center
   :width: 90%
   :figclass: align-center

   Effect of the element node order for the corotational methods. Left: difference of the tip displacement from the reference solution (percent of its magnitude). Right: total Newton iterations for the 3 load steps. A circle with a diamond inside means the two node orders give the same value.

The reference solution for Euler-Bernoulli elements is (-23.7823, 53.6463, -13.6962). Comments on the results:

* **Battini** is the only corotational method that gives the same tip displacement and the same iterations (8 per step, quadratic convergence) in both tables, and it gives the reference solution. Its element frame is built from the chord and the average of the y-axes of the two nodes, so it treats both element ends alike. This is why the Battini formulation was chosen for the native :ref:`CorotationalBattini <CorotBattiniTR>` transformation.
* **Rankin** converges just as fast, but the tip displacement changes with the node order (uz -13.6951 as given, -13.6925 reversed): its element frame is built from the chord and the y-axis of node i only. The difference is small and decreases as the mesh is refined.
* **Crisfield** gives the reference solution with the nodes as given, but with the nodes reversed the result changes more (uz -13.6753) and it needs more iterations (10 12 13), so its tangent is not fully consistent.
* **Souza** (the formulation of the native ``Corotational`` transformation) is nearly independent of the node order but gives a slightly different answer (the tip displacement is 0.09% from the reference).
* ``Linear`` and ``PDelta`` give the linear solution: the load is normal to the plane of the bend, so there is no axial force for the P-Delta effect.
* ``LinearIsometric``, ``CrisfieldNonOrth``, ``Spherical`` and ``Identity`` do not converge for this problem. They behave the same way in xara itself, so this is a property of these formulations and not of the wrapper.
* Every converged result, iteration count and convergence failure in both tables is the same as in xara with its own ``elasticBeamColumn`` and the same transformation.

The test script ``XaraWrapper3D.tcl`` in ``SRC/coordTransformation/tests`` runs this problem and a cantilever rolled up by an end moment, with elastic and force-based elements and with the element nodes in both orders.


References
==========

#. Perez, C.M. and Filippou, F.C. (2024). "On nonlinear geometric transformations of finite elements." *International Journal for Numerical Methods in Engineering*, 125(17), e7506. https://doi.org/10.1002/nme.7506
#. Nour-Omid, B. and Rankin, C.C. (1991). "Finite rotation analysis and consistent linearization using projectors." *Computer Methods in Applied Mechanics and Engineering*, 93(3), 353-384.
#. Battini, J.-M. (2002). *Co-rotational beam elements in instability problems*. Doctoral thesis, Department of Mechanics, Royal Institute of Technology (KTH), Stockholm.
#. Crisfield, M.A. (1990). "A consistent co-rotational formulation for non-linear, three-dimensional, beam-elements." *Computer Methods in Applied Mechanics and Engineering*, 81(2), 131-150.
#. de Souza, R.M. (2000). *Force-based finite element for large displacement inelastic analysis of frames*. PhD thesis, Department of Civil and Environmental Engineering, University of California, Berkeley.
#. Bathe, K.-J. and Bolourchi, S. (1979). "Large displacement analysis of three-dimensional beam structures." *International Journal for Numerical Methods in Engineering*, 14(7), 961-986.


| Code Developed by: Xara transformations by Claudio M. Perez and Filip C. Filippou, wrapper for OpenSees developed by |fmk| working with Claude (Opus 5.5); 
