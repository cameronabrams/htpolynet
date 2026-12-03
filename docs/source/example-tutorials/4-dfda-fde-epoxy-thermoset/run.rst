.. _dfe_run:

Running the Build
-----------------

From inside the working directory containing
``4-dfda-fde-epoxy-thermoset.yaml``:

.. code-block:: console

   $ htpolynet run -diag diagnostics.log 4-dfda-fde-epoxy-thermoset.yaml &> console.log &

Because the chemistry, ``CURE`` controls, ``precure`` cascade, and
``postcure`` cascade are identical to
:ref:`example 3 <pde_run>`, the stage layout and the diagnostic-log
shape are also the same.  Refer back to tutorial 3 for the per-stage
narrative; below are the few items that are specific to this build.

Setup
^^^^^

``setup`` parameterizes the same kind of template set as example 3 —
FDE and DFA primitives, the four primary-to-secondary cure products,
the eight secondary-to-tertiary products, the cap variants, and the
diastereomer pool from FDE's stereocenters.  Furan ring perception adds
a small overhead compared to the all-carbocycle PACM/DGEBA case, but
``antechamber`` and ``tleap`` still complete cleanly thanks to the
atom-mapped SMILES path described in :ref:`monomers <dfe_monomers>`.
The block ends with the template count and the composition:

.. code-block:: text

   INFO> Generated 19 molecule templates
   INFO> Initial composition is FDE 1600, DFA 800
   INFO> 100% conversion is 3200 bonds

``initialization`` then places the 2400 molecules at 300 kg/m³ in a
14.098 nm cubic box.

Densification, precure, CURE, postcure
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

These mirror example 3 exactly — same 300 kg/m³ initial density, same
300 ps NPT densification gated on measured density, same 0.5 nm starting search radius, same
0.95 desired conversion (target 3040 of 3200 bonds), same 0.85 late
threshold, same drag/relax/equilibrate cascades.

Densification needed four extensions of the 300 ps NPT segment before
the density settled, shrinking the box from 14.098 nm to 9.071 nm:

.. code-block:: text

   INFO> ********** Densification in proj-0/systems/densification **********
   INFO> Running Gromacs: minimization
   INFO> Running Gromacs: nvt ensemble;  10.00 ps,  300.00 K
   INFO> Running Gromacs: npt ensemble; 300.00 ps,  300.00 K,  10.00 bar
   INFO> Current box side lengths: 9.125 nm x 9.125 nm x 9.125 nm
   INFO> Density                      1106.20
   INFO> Running-average-Density       922.46
   INFO> Rolling-10-average-Density   1107.36
   INFO> Density not settled (sem 136.177 exceeds tolerance 1.000); extending, 1 of 6
   ...
   INFO> Density not settled (still drifting: halves differ by +0.949, more than 2 x its standard error 0.393); extending, 4 of 6
   INFO> Current box side lengths: 9.071 nm x 9.071 nm x 9.071 nm
   INFO> Density                      1126.21
   INFO> Running-average-Density      1126.70
   INFO> Rolling-10-average-Density   1125.67
   INFO> Density converged after 4 extension(s): 1126.7 +/- 0.15 kg/m^3 (tau_int 2 samples, drift +0.05)
   INFO> Densified coordinates in proj-0/systems/densification/densified-converge-4-npt.gro

The CURE took 29 iterations to reach the target.  Early iterations
grab hundreds of bonds (553 in the first, 477 in the second); by
iteration 21 they are down to about ten.  From iteration 23 on, the
0.5 nm search radius no longer finds enough pairs, so it grows to
0.75 nm (and to 1.0 nm in iterations 26 to 28), and each iteration
runs a ``cure_drag`` stage before relaxing.  The last iteration forms the single bond that
reaches 3040:

.. code-block:: text

   INFO> ~~~~~~~~~~~~~~~~~~~~~~~ Iteration 29 begins ~~~~~~~~~~~~~~~~~~~~~~~
   INFO> Bond search using radius 0.5 nm initiated
   INFO> Radius increased to 0.75 nm (0/1 eligible bonds so far)
   INFO> Iteration 29 will generate 1 new bond
   INFO> Step "cure_drag" initiated on 1 distance (max 0.676 nm)
   ...
   INFO> Step "cure_relax" initiated on 1 distance (max 0.301 nm)
   ...
   INFO> Running Gromacs: npt ensemble; 100.00 ps,  300.00 K,   1.00 bar
   INFO> Current box side lengths: 8.884 nm x 8.884 nm x 8.884 nm
   INFO> Density                      1184.24
   INFO> Running-average-Density      1171.26
   INFO> Rolling-10-average-Density   1181.66
   INFO> Iteration 29 current conversion 0.950 or 3040 bonds
   INFO> 663 of 800 DFA are fully reacted (82.9%)

Bonds formed per iteration, and the conversion after each:

.. list-table::
   :header-rows: 1
   :widths: 20 20 20 20 20 20

   * - Iteration
     - New bonds
     - Conversion
     - Iteration
     - New bonds
     - Conversion
   * - 1
     - 553
     - 0.173
     - 16
     - 44
     - 0.874
   * - 2
     - 477
     - 0.322
     - 17
     - 26
     - 0.882
   * - 3
     - 400
     - 0.447
     - 18
     - 19
     - 0.888
   * - 4
     - 303
     - 0.542
     - 19
     - 18
     - 0.893
   * - 5
     - 230
     - 0.613
     - 20
     - 13
     - 0.897
   * - 6
     - 177
     - 0.669
     - 21
     - 10
     - 0.901
   * - 7
     - 148
     - 0.715
     - 22
     - 11
     - 0.904
   * - 8
     - 104
     - 0.748
     - 23
     - 40
     - 0.917
   * - 9
     - 86
     - 0.774
     - 24
     - 19
     - 0.922
   * - 10
     - 68
     - 0.796
     - 25
     - 18
     - 0.928
   * - 11
     - 46
     - 0.810
     - 26
     - 36
     - 0.939
   * - 12
     - 48
     - 0.825
     - 27
     - 21
     - 0.946
   * - 13
     - 47
     - 0.840
     - 28
     - 12
     - 0.950
   * - 14
     - 26
     - 0.848
     - 29
     - 1
     - 0.950
   * - 15
     - 39
     - 0.860
     -
     -
     -

Capping then re-forms 160 oxirane rings on the FDE arms that never
reacted, and postcure brings the network to 1211 kg/m³ in an 8.816 nm
box:

.. code-block:: text

   INFO> ************************* Capping begins **************************
   INFO> Capping will generate 160 new bonds
   ...
   INFO> *************** Postcure in proj-0/systems/postcure ***************
   INFO> Annealing: 5 points for 2 cycles over 160 ps
   INFO> Running Gromacs: anneal; 160.00 ps, 2 cycle(s), 300.00-600.00 K
   INFO> Annealed coordinates in annealed.gro
   INFO> Running Gromacs: npt ensemble; 100.00 ps,  300.00 K,   1.00 bar
   INFO> Current box side lengths: 8.816 nm x 8.816 nm x 8.816 nm
   INFO> Density                      1211.07
   INFO> Running-average-Density      1209.88
   INFO> Rolling-10-average-Density   1210.00

The whole build took 5h51m on one V100 GPU plus 16 CPU cores of a
cluster node (Drexel's Picotte); a laptop will be much slower.  The
:ref:`results page <dfe_results>` breaks that time down by stage.

The ``CURE.controls.min_bonds_per_iteration`` knob applies the same
way here as in :ref:`example 3 <pde_run>`.  The default of ``10`` was
chosen using measurements on the DGEBA/PACM system (see the table at
:ref:`pde_run`); the same chemistry runs through this system so the
sweet spot is likely similar.  To explore, drop the knob to ``1`` and
compare ``profile.json`` between runs to see the cost of the
un-batched regime.

Final
^^^^^

After postcure, ``htpolynet`` writes ``final.gro``, ``final.top``,
``final.tpx``, ``final.grx``, the VMD viz pair, ``summary.yaml`` and
``seed.txt`` into ``proj-N/systems/final-results/``, and the profile
report into ``proj-N/profile.json``.  ``summary.yaml`` is the place to
check that the cure reached its target: it records the bonds formed and
the conversion against the target, with the reason if it fell short.
The project directory also keeps its own copy of the config
(``proj-N/4-dfda-fde-epoxy-thermoset.yaml``), of the diagnostic log
(``proj-N/diagnostics.log``), and the build's ``seed.txt``.  The
:ref:`next page <dfe_results>` describes what to look at.
