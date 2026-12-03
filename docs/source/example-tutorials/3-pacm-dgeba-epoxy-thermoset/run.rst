.. _pde_run:

Running the Build
-----------------

From inside the working directory containing
``3-pacm-dgeba-epoxy-thermoset.yaml``:

.. code-block:: console

   $ htpolynet run -diag diagnostics.log 3-pacm-dgeba-epoxy-thermoset.yaml &> console.log &

Stage layout under ``proj-N/systems/`` is the same as
:ref:`example 1 <ps_run>` — ``init/``, ``densification/``, ``precure/``,
``iter-K/``, ``capping/``, ``postcure/``, ``final-results/`` — plus
``plots/`` and ``profile.json`` at the project root.  The project
directory also keeps its own copy of the config
(``proj-0/3-pacm-dgeba-epoxy-thermoset.yaml``) and of the diagnostic
log (``proj-0/diagnostics.log``), and ``seed.txt`` with the build's
seed; ``final-results/`` gets ``summary.yaml`` and another
``seed.txt``.

Setup
^^^^^

At ``setup`` time ``htpolynet`` parameterizes all 22 molecule templates
discussed in the :ref:`configuration page <pde_configuration>`.  An
abbreviated view of the diagnostic log:

.. code-block:: text

   INFO> Templates in proj-0/molecules/parameterized
   INFO> 22 molecules detected in 3-pacm-dgeba-epoxy-thermoset.yaml
   INFO>                       explicit: 5
   INFO>     implied by stereochemistry: 6
   INFO>            implied by symmetry: 11
   INFO> AmberTools> generating GAFF parameters from PAC.mol2
   INFO> PAC: 210.36 g/mol
   INFO> AmberTools> generating GAFF parameters from DGE.mol2
   INFO> DGE: 344.43 g/mol
   INFO> AmberTools> generating GAFF parameters from PAC~N1-C1~DGE.mol2
   INFO> PAC~N1-C1~DGE: 552.78 g/mol
   INFO> AmberTools> generating GAFF parameters from DGE-capped-O1-C1.mol2
   INFO> DGE-capped-O1-C1: 342.42 g/mol
   INFO> AmberTools> generating GAFF parameters from PAC~N1-C1~DGE-C1~DGE.mol2
   INFO> PAC~N1-C1~DGE-C1~DGE: 895.19 g/mol
   ...
   INFO> Generated 22 molecule templates
   INFO> Initial composition is DGE 1600, PAC 800
   INFO> 100% conversion is 3200 bonds

The 2400 monomers go into a cubic box 15.850 nm on a side, at the
configured initial density of 300 kg/m³.

Densification + precure
^^^^^^^^^^^^^^^^^^^^^^^

This is a more compact monomer pair than the bisGMA/styrene system,
so the starting density (300 kg/m³) is higher.  The 300 ps NPT segment
carries a ``converge`` block, so it is repeated (up to 6 times) until
the mean density is known to within 1 kg/m³, rather than run a fixed
number of times.  Here it took four extensions:

.. code-block:: text

   INFO> Densification in proj-0/systems/densification
   INFO> Running Gromacs: minimization
   INFO> Running Gromacs: nvt ensemble;  10.00 ps,  300.00 K
   INFO> Running Gromacs: npt ensemble; 300.00 ps,  300.00 K,  10.00 bar
   INFO> Current box side lengths: 10.546 nm x 10.546 nm x 10.546 nm
   INFO> Density                      1018.51
   INFO> Running-average-Density       869.80
   INFO> Rolling-10-average-Density   1016.74
   INFO> Density not settled (sem 105.798 exceeds tolerance 1.000); extending, 1 of 6
   ...
   INFO> Density not settled (still drifting: halves differ by +2.393, more than 2 x its standard error 0.210); extending, 4 of 6
   INFO> Current box side lengths: 10.433 nm x 10.433 nm x 10.433 nm
   INFO> Density                      1051.95
   INFO> Running-average-Density      1052.18
   INFO> Rolling-10-average-Density   1052.94
   INFO> Density converged after 4 extension(s): 1052.2 +/- 0.13 kg/m^3 (tau_int 3 samples, drift +0.30)

The precure anneal (two 300–600 K cycles) and the 100 ps NPT after it
leave the box at 10.418 nm and 1056.37 kg/m³ going into the cure.

CURE iterations
^^^^^^^^^^^^^^^

Target conversion is 0.95, so the cure aims for 3040 of the maximum
3200 bonds.  Early iterations are productive (hundreds of bonds at a
time); the long tail picks up bonds by the dozen with the
search-radius growth machinery doing the work.  With the default
``min_bonds_per_iteration: 10`` this build took 36 iterations to reach
95 % conversion.  Excerpted:

.. code-block:: text

   INFO> Connect-Update-Relax-Equilibrate (CURE) begins
   INFO> Attempting to form 3040 bonds
   INFO> ~~~~~~~~~~~~~~ Iteration 1 begins ~~~~~~~~~~~~~~
   INFO> Bond search using radius 0.5 nm initiated
   INFO> Iteration 1 will generate 555 new bonds
   INFO> Step "cure_relax" initiated on 555 distances (max 0.496 nm)
   ...
   INFO> Iteration 1 current conversion 0.173 or 555 bonds
   INFO> ~~~~~~~~~~~~~~ Iteration 2 begins ~~~~~~~~~~~~~~
   INFO> Bond search using radius 0.5 nm initiated
   INFO> Iteration 2 will generate 464 new bonds
   ...
   INFO> Iteration 2 current conversion 0.318 or 1019 bonds
   ...
   INFO> ~~~~~~~~~~~~~~ Iteration 36 begins ~~~~~~~~~~~~~~
   INFO> Bond search using radius 0.5 nm initiated
   INFO> Radius increased to 0.75 nm (0/3 eligible bonds so far)
   INFO> Radius increased to 1.0 nm (0/3 eligible bonds so far)
   INFO> Radius increased to 1.25 nm (1/3 eligible bonds so far)
   INFO> Iteration 36 will generate 4 new bonds
   INFO> Step "cure_drag" initiated on 4 distances (max 1.226 nm)
   ...
   INFO> Iteration 36 current conversion 0.950 or 3040 bonds
   INFO> 666 of 800 PAC are fully reacted (83.2%)

Bonds per iteration, from the same log:

.. list-table::
   :header-rows: 1
   :widths: 30 30 40

   * - Iterations
     - Bonds formed
     - Conversion at end
   * - 1–5
     - 555, 464, 340, 256, 206
     - 0.569 (1821 bonds)
   * - 6–10
     - 158, 105, 104, 96, 59
     - 0.732 (2343 bonds)
   * - 11–19
     - 11–57 each
     - 0.819 (2620 bonds)
   * - 20–29
     - 11–72 each
     - 0.914 (2925 bonds)
   * - 30–36
     - 29, 19, 13, 15, 23, 12, 4
     - 0.950 (3040 bonds)

Notice the late iterations engaging the ``cure_drag`` step — when the
remaining reactive pairs are far apart, ``htpolynet`` adds a harmonic
restraint and pulls them together over short MD before forming the
bond and relaxing.  In this build it first fires at iteration 20,
where the 0.5 nm search found only 9 of the 10 bonds the iteration
needs and the radius grew to 0.75 nm; by iteration 34 the search was
reaching out to 1.25 nm.  The iterations that drag take up to three times
the wall time of those that do not (roughly 20–38 minutes, against
about 12 minutes).  This is also where the
``CURE.controls.min_bonds_per_iteration`` knob has its biggest effect:
raising it batches the small late-stage finds together and collapses
many ``iter-K`` directories into fewer, larger ones.

Measured iteration counts on the earlier, smaller build of this
system (400-bond maximum, one-eighth the monomers of the current
configuration):

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - ``min_bonds_per_iteration``
     - Iterations to reach 95% cure
   * - ``1``
     - 41
   * - ``10`` (default)
     - 16
   * - ``20``
     - 14

So, at that size, the default of ``10`` is roughly a 2.7× iteration-count cut over
the un-batched (``1``) regime, and the marginal benefit from raising
further to ``20`` is small — diminishing returns set in fast once you
clear the floor of "every late-stage iteration finds one or two bonds
at a time".

Capping and postcure
^^^^^^^^^^^^^^^^^^^^

At 95 % conversion 5 % of the oxirane rings are still unreacted, so
capping has real work to do: the 160 bonds short of full conversion.

.. code-block:: text

   INFO> Capping begins
   INFO> Capping will generate 160 new bonds
   INFO> Step "cap_relax" initiated on 160 distances (max 0.259 nm)
   ...
   INFO> Running Gromacs: npt ensemble; 100.00 ps,  300.00 K,   1.00 bar
   INFO> Current box side lengths: 10.380 nm x 10.380 nm x 10.380 nm
   INFO> Density                      1058.64
   ...
   INFO> Molecule charges after cure: all 8 molecules neutral to within 0.01 e

The postcure anneal and NPT then bring the system to its final state:

.. code-block:: text

   INFO> Postcure in proj-0/systems/postcure
   INFO> Annealing: 5 points for 2 cycles over 160 ps
   INFO> Running Gromacs: anneal; 160.00 ps, 2 cycle(s), 300.00-600.00 K
   INFO> Annealed coordinates in annealed.gro
   INFO> Running Gromacs: npt ensemble; 100.00 ps,  300.00 K,   1.00 bar
   INFO> Current box side lengths: 10.309 nm x 10.309 nm x 10.309 nm
   INFO> Density                      1080.66
   ...
   INFO> Final data to proj-0/systems/final-results
   INFO> Pruned 320 stale [ pairs ] entries left over from cure-induced path shortening
   INFO> Molecule charges in final: all 8 molecules neutral to within 0.01 e
   INFO> Bond lengths in final: no bond among 116800 exceeds 0.2 nm

The final density after postcure is 1080.66 kg/m³ (about
1.08 g/cm³), in a cubic box 10.309 nm on a side.  ``htpolynet`` then
writes ``final.gro``, ``final.top``, ``final.tpx``, ``final.grx``, the
VMD viz pair, ``summary.yaml`` and ``seed.txt``, and the profile
report.

The whole build took 12 h 46 min of wall time, 11 h 56 min of it in
the cure, on one cluster node (Drexel's Picotte) with one V100 GPU and
16 CPU cores.  On a laptop expect it to take much longer.  The next
page covers a few of the diagnostic plots: :ref:`pde_results`.
