.. _htpb_run:

Running the Build
-----------------

From inside the working directory containing ``5-htpb-ipdi.yaml``:

.. code-block:: console

   $ htpolynet run -diag diagnostics.log 5-htpb-ipdi.yaml &> console.log &

This is by far the longest of the depot examples — plan for **about a
full day** rather than a coffee break.  The run measured on this page
took 23h56m21.9s on one V100 GPU plus 16 CPU cores on a node of
Drexel's Picotte cluster; a laptop will be much slower.  The stage layout
under ``proj-N/systems/`` is the standard one (``init/``,
``densification/``, ``precure/``, ``iter-K/``, ``capping/``,
``postcure/``, ``final-results/``, plus ``plots/`` and
``profile.json``).  ``proj-N/`` also keeps its own copy of
``5-htpb-ipdi.yaml`` and of the diagnostic log, complete from its first
line, and ``seed.txt``, the build's random seed.  At the end
of the build, ``systems/final-results/summary.yaml`` records what it
produced: atom and molecule counts, density, and the cure's bonds and
conversion against ``desired_conversion``, with the reason if it fell
short.

Setup
^^^^^

``htpolynet`` parameterizes the 35 templates discussed in the
:ref:`configuration page <htpb_configuration>`.  The run measured here
reused a prebuilt parameterization cache, so each template reads
``Using cached parameterization``; on a first run you will instead see
``AmberTools> generating GAFF parameters from X.mol2`` for each one,
and setup takes correspondingly longer:

.. code-block:: text

   INFO> *********** Templates in proj-0/molecules/parameterized ***********
   INFO> 35 molecules detected in 5-htpb-ipdi.yaml
   INFO>                       explicit: 34
   INFO>     implied by stereochemistry: 1
   INFO>            implied by symmetry: 0
   INFO> Using cached parameterization for IPD
   INFO> Using cached parameterization for TB
   INFO> Using cached parameterization for OB
   INFO> Using cached parameterization for TBO
   INFO> Using cached parameterization for A2
   ...
   INFO> Using cached parameterization for DHT
   INFO> Generating 6 conformers for DHT
   ...
   INFO> Using cached parameterization for THT
   INFO> Generating 6 conformers for THT
   ...
   INFO> Parameterization summary: 35 of 35 molecule templates reused from the library (lib or cache), 0 freshly parameterized.
   ...
   INFO> Generated 35 molecule templates
   INFO> Initial composition is IPD 250, DHT 100, THT 100
   INFO> 100% conversion is 500 bonds

Conformer generation runs as part of setup: 6 thermalized conformers
of each ``DHT`` and ``THT`` chain at 900 K via short GROMACS NVT MD
(12 conformer-generation MD runs in all).  On the measured run the
whole setup stage, conformers included, took 39.00 s, because no
template needed ``antechamber``.

Densification + precure
^^^^^^^^^^^^^^^^^^^^^^^

The 50 densification NPT repeats at 600 K / 10 bar progressively
compact a dilute initial state (a 46.785 nm cubic box at
10 kg/m³) into a melt at 600 K.  Each repeat is 100 ps, and the stage
is then extended further until the density settles -- one extra
segment on the run measured here:

.. code-block:: text

   INFO> Repeat 50 out of 50
   INFO> Current box side lengths: 11.427 nm x 11.427 nm x 11.427 nm
   INFO> Density                      686.39
   INFO> Running-average-Density      683.15
   INFO> Rolling-10-average-Density   685.53
   INFO> Density not settled (sem 1.296 exceeds tolerance 1.000); extending, 1 of 6
   INFO> Current box side lengths: 11.438 nm x 11.438 nm x 11.438 nm
   INFO> Density                      684.29
   INFO> Running-average-Density      683.22
   INFO> Rolling-10-average-Density   685.35
   INFO> Density converged after 1 extension(s): 683.2 +/- 0.78 kg/m^3 (tau_int 6 samples, drift -0.01)

The full densification takes 2h31m37.9s of wall clock, which is the
single most expensive stage outside the cure.  Precure adds a 300 ps
NPT preequilibration at 300 K / 1 bar, then an anneal cycle (two
cycles between 300 and 600 K, 200 ps per segment) so the chains can
explore conformational space before cure starts, and a final 200 ps
NPT at 300 K that leaves the box at 10.462 nm and the density at
894.14 kg/m³.  Total precure wall-clock: 31m02.1s.

Cure
^^^^

CURE runs until either ``desired_conversion: 0.95`` or
``max_iterations: 150`` is reached.  On the run measured here cure
converges in **22 iterations**, forming 475 of the 500 possible
urethane bonds.  The per-iteration wall-times are revealing:

.. list-table::
   :header-rows: 1
   :widths: 15 25 25 35

   * - Iteration
     - Bonds formed
     - Cumulative conversion
     - Wall time
   * - 1
     - 137
     - 0.274
     - 22m11.8s
   * - 2
     - 65
     - 0.404
     - 19m40.4s
   * - 3
     - 30
     - 0.464
     - 18m03.4s
   * - 4
     - 22
     - 0.508
     - 18m58.2s
   * - 5
     - 16
     - 0.540
     - 16m16.4s
   * - 6
     - 14
     - 0.568
     - 35m18.7s
   * - 7
     - 18
     - 0.604
     - 17m02.2s
   * - 8
     - 19
     - 0.642
     - 44m33.8s
   * - 9
     - 14
     - 0.670
     - 18m06.7s
   * - 10
     - 11
     - 0.692
     - 45m11.4s
   * - 11
     - 12
     - 0.716
     - 43m54.9s
   * - 12
     - 15
     - 0.746
     - 43m56.7s
   * - 13
     - 11
     - 0.768
     - 39m28.9s
   * - 14
     - 12
     - 0.792
     - 1h08m33.6s
   * - 15
     - 12
     - 0.816
     - 1h19m38.4s
   * - 16
     - 14
     - 0.844
     - 1h20m29.4s
   * - 17
     - 12
     - 0.868
     - 1h21m36.1s
   * - 18
     - 10
     - 0.888
     - 1h22m26.4s
   * - 19
     - 11
     - 0.910
     - 1h59m00.8s
   * - 20
     - 10
     - 0.930
     - 1h26m18.3s
   * - 21
     - 9
     - 0.948
     - 2h57m40.2s
   * - 22
     - 1
     - 0.950
     - 1h20m28.8s

The cure-tail effect is sharp: the first 13 iterations together take
6h22m43.5s and carry conversion to 0.768; the last 9 take another
14h16m12.0s to reach 0.950, and iteration 21 alone takes 2h57m40.2s.
From iteration 10 on, every iteration needs a ``cure_drag`` step: by
the late iterations only a handful of hydroxyl / isocyanate pairs are
left unbonded, finding pairs within the bond-search radius requires
the ``cure_drag`` step to pull distant atoms together over multiple MD
segments, and each ``cure_drag`` cascade scales with the inter-atom
separation.  The single bond of iteration 22 was found only after the
search radius had grown to 2.0 nm, and took 24 drag stages to bring
in.  ``min_bonds_per_iteration`` (10 by default;
this YAML does not set it) is what keeps the iteration count from blowing up to 50+ at the tail;
raising it further would slightly reduce iteration count but each
iteration would have to drag further-apart atoms together, with
diminishing returns.

Total cure wall-time: 20h38m56.2s.  Capping is trivially fast (0
bonds) and runs in milliseconds.

Postcure
^^^^^^^^

Postcure runs two anneal cycles between 300 K and 600 K (50 ps per
segment) followed by a 200 ps NPT postequilibration at 300 K /
1 bar to let the cured network relax meaningfully before the final
coordinates are written; it ends with a 10.436 nm box and a density of
899.60 kg/m³.  Postcure wall-clock: 8m54.8s.

Profile
^^^^^^^

End-of-run stage profile from the measured run (one V100 GPU plus 16
CPU cores on a Picotte node):

.. code-block:: text

   INFO> Total wall time: 23h56m21.9s
   INFO>
   INFO> Stage                                                   wall      subprocess
   INFO> ------------------------------------------------------------------------------
   INFO> setup                                                39.00 s          9.16 s
   INFO> initialization                                       1m59.0s          1.83 s
   INFO> densification                                     2h31m37.9s      2h31m13.7s
   INFO> precure                                             31m02.1s        31m00.4s
   INFO> cure                                             20h38m56.2s            0 ms
   INFO>   iter-1                                            22m11.8s        15m25.2s
   INFO>   iter-2                                            19m40.4s        15m34.6s
   ...
   INFO>   iter-21                                         2h57m40.2s      2h49m28.8s
   INFO>   iter-22                                         1h20m28.8s      1h15m10.3s
   INFO>   capping                                               7 ms            0 ms
   INFO> postcure                                             8m54.8s         8m53.9s
   INFO> final                                                3m13.0s            0 ms
   INFO> ------------------------------------------------------------------------------
   INFO>
   INFO> Subprocess time aggregated by kind:
   INFO>   gmx-mdrun               21h08m09.8s   ( 88.3% of wall)
   INFO>   gmx-grompp              1h00m07.2s   (  4.2% of wall)
   ...
   INFO>   total                   22h08m31.4s   ( 92.5% of wall)

Total: **23h56m21.9s**, of which the cure is 86 %.  gmx-mdrun
consumes 88.3 % of the wall time and about 95 % of the subprocess
time.  These are cluster-node numbers -- one V100 GPU plus 16 CPU
cores on Drexel's Picotte -- and wall times scale with the hardware,
so treat them as a shape rather than a promise: a laptop will be much
slower.

The next page covers the :ref:`results <htpb_results>`.
