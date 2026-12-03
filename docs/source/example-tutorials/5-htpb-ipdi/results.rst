.. _htpb_results:

Results
-------

The standard final-results bundle is in
``proj-0/systems/final-results/``:

.. code-block:: console

   $ vmd final.viz.psf final.gro -e final.viz.tcl

Diagnostic-log plots:

.. code-block:: console

   $ htpolynet plots diag --diags diagnostics.log

.. figure:: pics/densification-density.png

   Density vs. time during densification, from the earlier, smaller
   build of this example (not yet re-recorded at the current size).
   The NPT repeats at 600 K / 10 bar progressively compact the system
   from its low initial density.  The staircase shape is one step per
   repeat; the slope flattens as the chains finish interpenetrating.

.. figure:: pics/cure_info.png

   Left: cure conversion vs. cure runtime.  Middle: cure runtime vs.
   cure iteration.  Right: conversion vs. cure iteration.  The cure
   took 22 iterations and 20.6 hours of runtime to reach conversion
   0.950.  Notice how the rightmost portion of the left plot rises
   slowly — conversion reaches 0.844 after 10.2 hours, and the final
   ~10 % takes the other 10.5.  This is the cure-tail effect; the
   late-iteration ``cure_drag`` steps dominate as remaining hydroxyl /
   isocyanate pairs become scarce.

.. figure:: pics/reaction_network.png

   The final bond network, from the earlier, smaller build of this
   example (not yet re-recorded at the current size).  Each IPD node
   connects to two HTPB
   chain-end ``TBO`` residues; HTPB chains are the long backbones
   of OB + TB + TBO nodes.

For end-to-end traces:

.. code-block:: console

   $ htpolynet plots build --proj proj-0 --buildplot t --traces t d p

.. figure:: pics/buildtraces.png

   Top: temperature vs. time (cumulative bond count overlaid).
   Middle: density vs. time.  Bottom: potential energy vs. time.
   From the earlier, smaller build of this example (not yet
   re-recorded at the current size).  The visible "shelves" in the
   density trace correspond to the densification repeats; the
   postcure anneal segments dominate the right edge.

Before and after
^^^^^^^^^^^^^^^^

Snapshots of one complete urethane crosslink site (one IPDI tethered
to two HTPB chain ends) alongside the densified liquid and the cured
network.  The detail and densified-liquid panels are from the
earlier, smaller build of this example: atoms are colored CPK by
element — carbon grey, nitrogen blue, oxygen red — and in the liquid
panel the polybutadiene backbone (``TB`` residues) is hidden, so only
the IPDI crosslinkers (``IPD``) and HTPB chain end-groups (``TBO``)
are rendered, in thick CPK Licorice.  The cured-network panel is from
the current full-size build, drawn with the VMD scripts ``htpolynet``
writes to ``final-results/``:

.. list-table::

    * - .. figure:: pics/htpb-ipdi-detail.png

           One complete crosslink: one IPDI bonded to two HTPB chain
           ends via urethane bonds (earlier, smaller build).

      - .. figure:: pics/htpb-ipdi-liq.png

           System before cure: densified liquid of HTPB chains and
           free IPDs (earlier, smaller build).

      - .. figure:: pics/htpb-ipdi-cured.png

           System after cure (current build, 111450 atoms), colored
           by residue name; display bonds longer than 3 Å, which
           cross the periodic boundary, are hidden.  IPDs bridge HTPB
           chain ends via urethane bonds, forming a sparse 3D network.

Residue census
^^^^^^^^^^^^^^

Measured on the full-size build whose logs appear on the :ref:`run page <htpb_run>` (95 % cure, 475 / 500 urethane bonds): 111450 atoms in 10450 residues, 111725 bonds in the final topology.

.. list-table::
   :header-rows: 1
   :widths: 20 20 20 40

   * - Residue
     - Residues
     - Atom count
     - Atoms per residue
   * - ``IPD``
     - 250
     - 9025
     - 36.10 (mean; 36–38)
   * - ``OB``
     - 100
     - 1000
     - 10
   * - ``TB``
     - 9600
     - 95900
     - 9.99 (mean; 9–10)
   * - ``TBO``
     - 500
     - 5525
     - 11.05 (mean; 11–12)
   * - **Total**
     - **10450**
     - **111450**
     -

The system was packed as **450 molecules**.  After the cure the bond graph has **9 connected components**: a single gel of 109498 atoms (98.2 % of the system), plus 8 unattached fragments of 862 atoms or fewer.

.. note::

   ``final.grx``'s ``molecule`` column is the index of the molecule each
   atom was *packed* as, not what the cure produced -- for this build it
   reads 450.  The component count above comes from the bond graph in
   ``final.top``, which is what percolation should be quoted from.

Profile interpretation
^^^^^^^^^^^^^^^^^^^^^^

The end-of-run profile (in ``console.log`` and
``proj-0/profile.json``) shows where the wall time went.  In a
typical HTPB/IPDI run:

* ``setup`` is comparatively brief (39 s on the measured run, which
  took every template from a prebuilt parameterization cache; a first
  run also spends ``antechamber`` time on the 35 templates).
* ``densification`` and ``precure`` together consume about 3 hours
  (2h31m37.9s + 31m02.1s).  The long initial densification (50 NPT
  repeats plus one ``converge`` extension) is the dominant cost.
* ``cure`` dominates the total at 86 % of wall-clock (20h38m56.2s of
  23h56m21.9s, on one V100 GPU plus 16 CPU cores of Drexel's Picotte
  cluster).  The per-iteration breakdown on the :ref:`run page
  <htpb_run>` shows the late-iteration cost growth vividly — the last
  9 of 22 iterations take 69 % of the cure time, and iteration 21
  alone takes 2h57m40.2s.
* ``capping`` and ``postcure`` are short by comparison.

A useful tuning experiment: rerun with
``CURE.controls.min_bonds_per_iteration: 1`` to see what happens
without batching.  The expected outcome is *more* iterations, *each*
mostly spent in ``cure_drag`` looking for the last few pairs, with
total wall-time roughly the same or longer.  Conversely, raising
``min_bonds_per_iteration`` to 20+ would consolidate the tail but
make individual iterations even slower as the drag distances grow.

The next page covers the postsim + analyze workflow, which follows
the canonical pattern documented in :ref:`tutorial 3
<tutorials_postsim_analyses>`.
