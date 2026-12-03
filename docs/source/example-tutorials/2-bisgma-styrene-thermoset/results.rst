.. _bgs_results:

Results
-------

At the end of the run, ``proj-0/systems/final-results/`` contains the
usual files (``final.gro``, ``final.top``, ``final.tpx``,
``final.grx``, the ``final.viz.psf``/``final.viz.tcl`` pair and a
``final.viz.macros.tcl`` of constituent-keyed selection macros, plus
``summary.yaml`` and ``seed.txt``).  Check the cure's conversion
against its target in ``summary.yaml`` first.
Open with:

.. code-block:: console

   $ vmd final.viz.psf final.gro -e final.viz.tcl

Because bis-GMA is a *built* constituent (``BPA`` + 2 ``HIE`` joined by
the two param-stage reactions in the YAML), each GMA molecule appears
in the system gro as three residues with their building-block names.
The constituent macros loaded from ``final.viz.macros.tcl`` let you
select whole bis-GMAs as one chemical entity — useful for highlighting
the network in the cured snapshot below:

.. code-block:: tcl

   mol modselect 0 top mol_GMA       ;# all 600 bis-GMA molecules
   mol modselect 0 top mol_STY       ;# all 1200 styrenes
   mol modselect 0 top mol_GMA_007   ;# one specific bis-GMA (global molecule index 7)

Plots from the build log
^^^^^^^^^^^^^^^^^^^^^^^^

Diagnostic-log plots:

.. code-block:: console

   $ htpolynet plots diag --diags diagnostics.log

.. figure:: pics/densification-density.png

   Density vs. time during the densification stage of the bisGMA/STY
   liquid, from the earlier, smaller build (not the full-size build on
   the run page).  Each 100 ps NPT segment is colored distinctly along
   the ``matplotlib`` ``plasma`` colormap.

.. figure:: pics/cure_info.png

   Cure progress of the full-size build on the run page.  Left:
   conversion vs. cure wall time.  Middle: cumulative cure wall time
   vs. iteration.  Right: conversion vs. iteration.  The cure reached
   0.950 in 18 iterations and 2.55 hours.  Iterations 1 and 2 alone
   reach 0.506 in 0.34 hours, and 0.717 (three quarters of the final
   conversion) is reached after iteration 4, at 0.60 hours, under a
   quarter of the cure wall time.  The long tail belongs to the late
   iterations: 12 through 18 add only 0.087 of conversion but take 1.25
   hours, each slower than the iterations before them because the bond
   search radius has to grow and new bonds are dragged in.

For a full system-build trace from ``edr`` files:

.. code-block:: console

   $ htpolynet plots build --proj proj-0 --buildplot t --traces t d p

This walks every ``edr`` in the project tree and stitches together the
trace; it takes a few minutes on a moderate-sized build.

.. figure:: pics/buildtraces.png

   Build traces from the earlier, smaller build (not the full-size
   build on the run page).  Top: temperature vs. time through the cure
   of bisGMA/STY.  Middle: density vs. time, overlaid with cumulative
   bond count.  Bottom: potential energy vs. time.

Before and after
^^^^^^^^^^^^^^^^

Snapshots of one complete crosslink site (three connected styrene
units lifted from the cured box) alongside the initial liquid and
the cured system.  Atoms are colored CPK by element — carbon gray,
nitrogen blue, oxygen red — so the colors in the detail panel
transfer directly to the bulk views.  In the bulk panels the
``C1``-``C2`` chain carbons of STY and HIE residues are drawn in
thick CPK Licorice on a faded gray lines background, so the new
chain bonds formed during cure stand out from the carrier mass.  The
detail and liquid panels are from the earlier, smaller build; the cured
panel is the full-size build from the run page, rendered differently:

.. list-table::

    * - .. figure:: pics/gma-sty-detail.png

           One complete crosslink: three styrenes bonded into a chain
           segment via cure-formed ``C1``-``C2`` C-C bonds (earlier,
           smaller build).

      - .. figure:: pics/gma-sty-liq.png

           Liquid before cure.  Each monomer's intra-monomer ``C1``-``C2``
           single bond is in licorice; cure will convert most of these
           into the network backbone (earlier, smaller build).

      - .. figure:: pics/gma-sty-cured.png

           Cured network of the full-size build (1200 STY, 600 GMA,
           0.950 conversion), rendered with the ``final.viz.tcl`` that
           ``htpolynet`` writes, colored by residue name.  Display bonds
           longer than 3 Å (bonds drawn across the periodic boundary)
           are hidden.

Residue census
^^^^^^^^^^^^^^

Measured on the bccsweep-20261116 rep-0 build: 63238 atoms in 3000 residues, 66118 bonds in the final topology.

.. list-table::
   :header-rows: 1
   :widths: 20 20 20 40

   * - Residue
     - Residues
     - Atom count
     - Atoms per residue
   * - ``STY``
     - 1200
     - 19297
     - 16.08 (mean; 16–17)
   * - ``BPA``
     - 600
     - 18600
     - 31
   * - ``HIE``
     - 1200
     - 25341
     - 21.12 (mean; 21–22)
   * - **Total**
     - **3000**
     - **63238**
     -

The system was packed as **1800 molecules**.  After the cure the bond graph has **2 connected components**: a single gel of 63222 atoms (100.0 % of the system), plus 1 unattached fragment of 16 atoms or fewer.

.. note::

   ``final.grx``'s ``molecule`` column is the index of the molecule each
   atom was PACKED as, not what the cure produced -- for this build it
   reads 1800.  The component count above comes from the bond graph in
   ``final.top``, which is what percolation should be quoted from.

Profile
^^^^^^^

The end-of-run profile report (in ``console.log`` and
``proj-0/profile.json``) shows wall-time and aggregate subprocess time
by stage.  In a build like this the ``setup`` stage is non-trivial
because of all the chain-expansion templates that have to be
parameterized through AmberTools; expect ``antechamber`` and ``tleap``
to take a meaningful share of total wall time alongside ``gmx-mdrun``.
In the full-size build recorded on the :ref:`run page <bgs_run>`, whose
parameters came from a cache, the CURE stage took 2h35m05.2s of the
2h57m37.6s total, and ``gmx-mdrun`` accounted for 63.3% of wall time
(one V100 GPU plus 16 CPU cores on Drexel's Picotte cluster; a laptop
will be much slower).
