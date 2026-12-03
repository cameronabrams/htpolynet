.. _badcy_run:

Running the Build
-----------------

From inside the working directory containing ``6-cyanate-ester.yaml``:

.. code-block:: console

   $ htpolynet run -diag diagnostics.log 6-cyanate-ester.yaml &> console.log &

The stage layout under ``proj-N/systems/`` matches the earlier examples: ``init/``,
``densification/``, ``precure/``, one ``iter-K/`` per ring-cure iteration,
``postcure/`` and ``final-results/``, plus ``plots/`` and ``profile.json`` at the
project root.  The ring cure also keeps its progress in ``systems/ring_state.yaml``,
which is what lets ``-restart`` resume it.  ``proj-N/`` also keeps its own copy of
``6-cyanate-ester.yaml`` and of the diagnostic log, complete from its first line, and
``seed.txt``, the build's random seed; at the end of the build
``systems/final-results/summary.yaml`` records what it produced, including the ring
cure's outcome.

Setup
^^^^^

``htpolynet`` parameterizes the two templates, BDC and BDC3 (three monomers, 105
atoms), discussed on the :ref:`reactions page <badcy_reactions>`.  With ``bcc``
charges the setup stage takes about 18 minutes on 16 CPU cores, nearly all of it in
``sqm``; the Gasteiger (``gas``) charges this example used through htpolynet 2.17
took seconds.  Because the only cure reaction closes a
ring, the log says that conversion is counted by the ring cure rather than quoting a
bond count::

   INFO> Generated 2 molecule templates
   INFO> Initial composition is BDC 2880
   INFO> Conversion is counted in reactive groups by the ring cure; see "Ring cure begins" for the total

Densification + precure
^^^^^^^^^^^^^^^^^^^^^^^

200 kg/m³ initial density and NPT segments at 300 K and 10 bar, extended until the
mean density is known to within 1 kg/m³, bring the box to liquid density.  Precure
runs a 200 ps NPT preequilibration at 300 K and 1 bar and two anneal cycles between
300 and 500 K to relax high-energy contacts from the random initial placement.

On the reference build the box started 18.809 nm on a side.  After the four
configured NPT segments the mean density was not yet settled, so densification
extended twice and converged at 1149.3 ± 0.19 kg/m³ in a 10.494 nm box; precure ended
at 1150.7 kg/m³.

Ring cure
^^^^^^^^^

The log brackets the ring cure, reports each iteration's rings and the running group
count, and reports the settle::

   INFO>  Ring cure begins: 5760 reactive BDC group(s), (('N1', 'C1'), ('N2', 'C2')), template BDC3
   INFO> Iteration 1: 5760 unreacted group(s) (4.9799 per nm^3), 987 candidate ring(s) within 0.500 nm, 603 accepted
   INFO> Closing 603 ring(s) from at most 0.500 nm over 6 stages
   INFO> Rings closed to at most 0.230 nm (target 0.150)
   ...
   INFO> Iteration 1: 603 ring(s), 1809 of 5760 groups consumed (conversion 0.314)
   ...
   INFO> Iteration 9: 1962 unreacted group(s) (1.7311 per nm^3), 26 candidate ring(s) within 0.500 nm, 23 accepted
   INFO> Radius increased to 0.550 nm (23/32 ring(s) so far)
   INFO> Iteration 9: 1962 unreacted group(s) (1.7311 per nm^3), 66 candidate ring(s) within 0.550 nm, 57 accepted
   ...
   INFO> Iteration 23: 7 ring(s), 5604 of 5760 groups consumed (conversion 0.973)
   INFO> Ring cure reached conversion 0.973
   INFO> Ring cure settled after 1868 ring(s); the network is relaxed before postcure rather than at 500 K
   INFO> ********* Ring cure ends: 1868 ring(s), conversion 0.973 **********

On the reference build, run on one V100 GPU plus 16 CPU cores of a node on Drexel's
Picotte cluster, the ring cure took 23 iterations and 24 h 04 min; a laptop will be
much slower:

.. list-table::
   :header-rows: 1
   :widths: 20 20 30 30

   * - Iteration
     - Rings closed
     - Groups consumed (of 5760)
     - Cyanate conversion
   * - 1
     - 603
     - 1809
     - 0.314
   * - 2
     - 264
     - 2601
     - 0.452
   * - 3
     - 136
     - 3009
     - 0.522
   * - 4
     - 88
     - 3273
     - 0.568
   * - 5
     - 56
     - 3441
     - 0.597
   * - 6
     - 42
     - 3567
     - 0.619
   * - 7
     - 32
     - 3663
     - 0.636
   * - 8
     - 45
     - 3798
     - 0.659
   * - 9
     - 57
     - 3969
     - 0.689
   * - 10
     - 40
     - 4089
     - 0.710
   * - 11
     - 52
     - 4245
     - 0.737
   * - 12
     - 43
     - 4374
     - 0.759
   * - 13
     - 54
     - 4536
     - 0.787
   * - 14
     - 45
     - 4671
     - 0.811
   * - 15
     - 53
     - 4830
     - 0.839
   * - 16
     - 50
     - 4980
     - 0.865
   * - 17
     - 41
     - 5103
     - 0.886
   * - 18
     - 31
     - 5196
     - 0.902
   * - 19
     - 46
     - 5334
     - 0.926
   * - 20
     - 31
     - 5427
     - 0.942
   * - 21
     - 34
     - 5529
     - 0.960
   * - 22
     - 18
     - 5583
     - 0.969
   * - 23
     - 7
     - 5604
     - 0.973

It stopped at iteration 23 because 5604 groups is the first count at or above
``desired_conversion: 0.97``.  From iteration 9 on, whenever the search accepted fewer
rings than the 32-ring floor, it widened by 0.05 nm and searched again; by iteration 23 it
reached 1.400 nm.  Twenty candidate rings were declined along the way.  Eleven, in
iterations 18-23, were left 0.304-0.327 nm from closing by the closure ladder against
the 0.300 nm limit; nine, in iterations 14-23, would have closed around an existing
bond and so were declined for threading.  Their groups stayed unreacted and were
offered again later.

Expect the familiar long tail.  Early iterations close hundreds of rings at once while
groups are plentiful and close together; late ones close a handful, because each
remaining group must find two partners within reach that are not already used up,
and the ring cure must pull three separate molecules into place inside a network that
is already crosslinked.

Postcure
^^^^^^^^

Postcure runs the standard anneal -- two cycles between 300 and 500 K -- followed by a
100 ps NPT postequilibration at 300 K and 1 bar.

The reference build ended at 1164.8 kg/m³.  The :ref:`results page <badcy_results>`
has the stage profile, and the :ref:`postsim page <badcy_postsim>` explains why that
density is not the one to quote.

Next is the :ref:`results page <badcy_results>`.
