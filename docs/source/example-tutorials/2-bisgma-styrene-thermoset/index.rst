.. _bgs_tutorial:

BisGMA-Styrene Thermoset
========================

This tutorial covers a free-radical cure of bisGMA with styrene comonomers.
What makes it interesting beyond :ref:`example 1 <ps_tutorial>` is that
``htpolynet`` assembles the bisGMA molecule itself at runtime by reacting
glycidyl methacrylate (HIE) onto each hydroxyl of bisphenol A
(BPA) via two **param**-stage reactions, then uses the assembled GMA
(and free STY) as the building blocks for the cure.  It also exercises
stereochemistry handling: HIE has two chiral carbons, so each GMA in the
initial liquid is drawn from a racemic pool of 16 diastereomers.

.. note::

   The configuration was enlarged in November 2026 for showcasing the analysis: it
   doubles the box side, 8 times the monomers of the earlier one.  The log excerpts, counts
   and timings on the :ref:`run page <bgs_run>` are from a build at the new size, which took
   about 3 hours on one V100 GPU plus 16 CPU cores of a node on Drexel's Picotte cluster; a
   laptop will be much slower.  The cure-progress plot, the cured-network snapshot and the
   residue census on the results page are from that build too.  Still from the earlier,
   smaller build, until re-recorded: the densification-density plot, the build-traces plot,
   and the crosslink-detail and pre-cure-liquid snapshots.

.. toctree::
   :maxdepth: 2
   :caption: Contents:

   introduction
   reactions
   configuration
   run
   results
   postsim
