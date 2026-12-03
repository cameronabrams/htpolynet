.. _bgs_run:

Running the Build
-----------------

From inside the working directory containing
``2-bisgma-styrene-thermoset.yaml``:

.. code-block:: console

   $ htpolynet run -diag diagnostics.log 2-bisgma-styrene-thermoset.yaml &> console.log &

The stage layout under ``proj-N/systems/`` is the same as
:ref:`example 1 <ps_run>` — ``init/``, ``densification/``, ``precure/``,
``iter-K/`` (one per CURE iteration), ``capping/``, ``postcure/``,
``final-results/`` — plus ``plots/``, ``profile.json``, ``seed.txt``,
and copies of the configuration file and of ``diagnostics.log`` at the
project root.

Setup
^^^^^

The ``setup`` stage is where the ``param``-stage reactions actually run.
``htpolynet`` first applies each ``activate`` key, deriving the active
forms of STY and HIE and writing the two cap reactions.  After
parameterizing the three primitive species, it assembles
``GM1`` and then ``GMA``, then enumerates the 16 GMA diastereomers
implied by HIE's ``stereocenters`` declaration, and finally builds the 32
chain-expanded cure templates.  An abbreviated view of the diagnostic log
during this stage, from a first run of the bundled configuration (no
parameters cached, so every template goes through AmberTools):

.. code-block:: text

   INFO> STY: active form of c1ccccc1[CH:1]=[CH2:2] is c1ccccc1[CH2:1][CH3:2]
   ...
   INFO> HIE: active form of [CH2:2]=[C:1]([CH3])C(=O)OC[CH:3]1[O:5][CH2:4]1 is [CH3:2][CH:1](C)C(=O)OC[CH:3]([OH:5])[CH3:4]
   ...
   INFO> *********** Templates in proj-0/molecules/parameterized ***********
   INFO> 32 molecules detected in 2-bisgma-styrene-thermoset.yaml
   INFO>                       explicit: 11
   INFO>     implied by stereochemistry: 21
   INFO>            implied by symmetry: 0
   INFO> AmberTools> generating GAFF parameters from HIE.mol2
   INFO> HIE: 146.18 g/mol
   INFO> AmberTools> generating GAFF parameters from BPA.mol2
   INFO> BPA: 228.28 g/mol
   INFO> AmberTools> generating GAFF parameters from STY.mol2
   INFO> STY: 106.16 g/mol
   INFO> AmberTools> generating GAFF parameters from GM1.mol2
   INFO> GM1: 372.44 g/mol
   ...
   INFO> AmberTools> generating GAFF parameters from STY-capped-C1-C2.mol2
   INFO> STY-capped-C1-C2: 104.14 g/mol
   ...
   INFO> AmberTools> generating GAFF parameters from GMA.mol2
   INFO> GMA: 516.61 g/mol
   ...
   INFO> Built GMAS-1 using topology of GMA; copying GMA.top to GMAS-1.top
   INFO> GMAS-1: 516.61 g/mol
   ...
   INFO> 32 molecules implied by C-C bondchains
   ...
   INFO> Parameterization summary: 0 of 64 molecule templates reused from the library (...), 64 freshly parameterized.
   INFO> Generated 64 molecule templates
   INFO> Initial composition is STY 1200, GMA 600
   INFO> 100% conversion is 2400 bonds

GMA itself is fully GAFF-parameterized; the diastereomers ``GMAS-1`` …
``GMAS-15`` are *built* (atom positions reflected) but reuse GMA's
topology directly — they're geometry-only variants.

Densification
^^^^^^^^^^^^^

One 100 ps NPT segment and its eight repeats compress the initial
100 kg/m³ liquid up to roughly the polymer's bulk density, and
``converge`` then extends it until the density settles.  Sample trace
from the diagnostic log:

.. code-block:: text

   INFO> Initial density: 100.0 kg/m^3
   INFO> Initial box side lengths: 19.366 nm x 19.366 nm x 19.366 nm
   ...
   INFO> Current box side lengths: 9.044 nm x 9.044 nm x 9.044 nm
   INFO> Density                      981.81
   INFO> Running-average-Density      757.03
   INFO> Rolling-10-average-Density   972.91
   INFO> Repeat 6 out of 8
   ...
   INFO> Current box side lengths: 8.898 nm x 8.898 nm x 8.898 nm
   INFO> Density                      1030.77
   INFO> Running-average-Density      1030.22
   INFO> Rolling-10-average-Density   1032.20
   INFO> Density not settled (still drifting: halves differ by +1.034, more than 2 x its standard error 0.389); extending, 1 of 6
   INFO> Current box side lengths: 8.894 nm x 8.894 nm x 8.894 nm
   INFO> Density                      1032.41
   ...
   INFO> Density converged after 1 extension(s): 1030.5 +/- 0.47 kg/m^3 (tau_int 6 samples, drift -0.58)

By the end of densification the liquid is at about 1.03 g/cm³, in a
box 8.894 nm on a side.

CURE iterations
^^^^^^^^^^^^^^^

Each STY and each HIE moiety carries one ``C1``–``C2`` pair, so 1200
STY and 600 GMA (1200 HIE) allow at most 2400 cure bonds, and
``desired_conversion: 0.95`` sets the target at 2280.  Early
iterations grab hundreds of bonds at a time at the default 0.5 nm search
radius; as conversion approaches the target, the remaining reactive
pairs get sparser and ``htpolynet`` has to grow the radius (and drag
pairs in) to find enough.  In the run excerpted below, iterations 1 and
2 alone formed 1214 bonds, the radius first grew to 0.75 nm in
iteration 12 and to 1.0 nm in iteration 16, and the target was reached
in iteration 18:

.. code-block:: text

   INFO> Attempting to form 2280 bonds
   INFO> ~~~~~~~~~~~~~~~~~~~~~~~ Iteration 1 begins ~~~~~~~~~~~~~~~~~~~~~~~~
   INFO> Bond search using radius 0.5 nm initiated
   INFO> Iteration 1 will generate 677 new bonds
   ...
   INFO> Iteration 1 current conversion 0.282 or 677 bonds
   INFO> ~~~~~~~~~~~~~~~~~~~~~~~ Iteration 2 begins ~~~~~~~~~~~~~~~~~~~~~~~~
   INFO> Bond search using radius 0.5 nm initiated
   INFO> Iteration 2 will generate 537 new bonds
   ...
   INFO> Iteration 2 current conversion 0.506 or 1214 bonds
   ...
   INFO> ~~~~~~~~~~~~~~~~~~~~~~~ Iteration 12 begins ~~~~~~~~~~~~~~~~~~~~~~~
   INFO> Bond search using radius 0.5 nm initiated
   INFO> Radius increased to 0.75 nm (9/10 eligible bonds so far)
   INFO> Iteration 12 will generate 70 new bonds
   INFO> Step "cure_drag" initiated on 70 distances (max 0.748 nm)
   ...
   INFO> Iteration 12 current conversion 0.892 or 2141 bonds
   ...
   INFO> ~~~~~~~~~~~~~~~~~~~~~~~ Iteration 18 begins ~~~~~~~~~~~~~~~~~~~~~~~
   INFO> Bond search using radius 0.5 nm initiated
   INFO> Radius increased to 0.75 nm (2/7 eligible bonds so far)
   INFO> Radius increased to 1.0 nm (6/7 eligible bonds so far)
   INFO> Iteration 18 will generate 8 new bonds
   INFO> Step "cure_drag" initiated on 8 distances (max 0.810 nm)
   ...
   INFO> Iteration 18 current conversion 0.950 or 2280 bonds

.. tip::

   The late iterations, each picking up a handful of bonds, are what
   ``CURE.controls.min_bonds_per_iteration`` is designed to compress:
   ``htpolynet`` keeps growing the search radius until an iteration has
   at least that many bonds, clamped against the bonds still needed to
   reach the target.  Raising it above the default ``10`` batches more
   bonds per iteration.  Whether that's a win depends on whether your
   relax cascade can absorb the larger strained-bond batches — try it
   on this example and watch how many iterations are needed.

Capping and postcure
^^^^^^^^^^^^^^^^^^^^

After the last cure iteration, ``htpolynet`` looks for any unreacted
``C1–C2`` sites:

.. code-block:: text

   INFO> ************************* Capping begins **************************
   INFO> Capping will generate 1 new bond
   INFO> Step "cap_relax" initiated on 1 distance (max 0.153 nm)
   ...
   INFO> Current box side lengths: 8.809 nm x 8.809 nm x 8.809 nm
   INFO> Density                      1051.17

At 95% conversion in this run, capping had only a single bond to
restore — but on a build that hits ``max_iterations`` before reaching
``desired_conversion``, expect the cap reactions (``STY-restore-C1-C2``
and ``HIE-restore-C2-C1``) to do more work.

Postcure runs two more 300/600 K annealing cycles plus a 100 ps NPT at
300 K, then ``htpolynet`` writes ``final.gro``, ``final.top``,
``final.tpx``, ``final.grx``, the VMD viz files, ``summary.yaml`` and
``seed.txt`` into ``proj-N/systems/final-results/`` and emits the run
profile.  A cure that hits ``max_iterations`` short of its target still
finishes, with a warning; ``summary.yaml`` records the conversion
reached against the target and what stopped it.  In this run the
postcure NPT ended at 1075.95 kg/m³ in a box 8.741 nm on a side.

The whole build took 2h57m37.6s of wall time, 2h35m05.2s of it in the
CURE stage, on one V100 GPU plus 16 CPU cores of a node on Drexel's
Picotte cluster; expect a laptop to take much longer.  Its parameters
came from a cache, so its ``setup`` stage took only seconds; a first run
also pays for parameterizing all 64 templates through AmberTools.

Now to look at some :ref:`results <bgs_results>`.
