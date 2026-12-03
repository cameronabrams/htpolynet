.. _badcy_results:

Results
-------

The numbers on this page, the cure-trace figure and the network snapshot come from the
reference build at the current size, 2880 BDC, run through the container on one V100
GPU plus 16 CPU cores of a node on Drexel's Picotte cluster; a laptop will be much
slower.  The densification and reaction-network figures are still from the earlier,
360-monomer build, as their captions say.

The standard final-results bundle is in ``proj-0/systems/final-results/``:

.. code-block:: console

   $ vmd final.viz.psf final.gro -e final.viz.tcl

Diagnostic-log plots:

.. code-block:: console

   $ htpolynet plots diag --diags diagnostics.log

.. figure:: pics/densification-density.png

   Density vs. time during densification of the BDC liquid, from 200 kg/m³, on the
   earlier 360-monomer build.  The NPT stage is extended until its mean density is
   known to within the configured 1 kg/m³; the :ref:`run page <badcy_run>` gives the
   current build's convergence.

.. figure:: pics/cure_info.png

   Left: cyanate conversion vs. wall-clock time.  Middle: wall-clock time vs. ring-cure
   iteration.  Right: conversion vs. iteration.  The first iteration closes 603 rings
   and reaches 0.314 after 6.6 hours; the last four close 31, 34, 18 and 7 rings, and
   the cure reaches 0.973 at iteration 23, 24.0 hours in.

.. figure:: pics/reaction_network.png

   The reaction network: one reaction, ``cyclotrimerize``, taking three BDC and making
   the trimer template BDC3.  Rendered from the earlier 360-monomer build; the reaction
   network does not depend on the system size.

The conversion on these plots is the cyanate conversion -- groups consumed over groups
present -- which is the quantity FTIR measures at 2270 cm\ :sup:`-1`, so it can be
compared with experiment directly.

.. note::

   ``htpolynet plots build`` does not yet trace the ring cure's own MD stages: its
   temperature, density and energy traces run from densification through precure and
   then jump to postcure, and its bond-count overlay stays at zero.  Use the
   ``plots diag`` figures above, and the per-iteration ``plots/ring-iter-*-density.png``
   images, for the cure itself.

Before and after
^^^^^^^^^^^^^^^^

.. figure:: pics/bdc-network.png

   The cured network of the reference build: 2880 BDC, 100800 atoms, rendered in VMD
   from ``final-results/`` with the ``final.viz.tcl`` htpolynet writes there, colored by
   element (carbon gray, nitrogen blue, oxygen red).  The script hides display bonds
   longer than 3 Å, so bonds that cross the periodic boundary do not streak across the
   box.

.. admonition:: Placeholder
   :class: caution

   **TODO:** VMD renders of one complete triazine junction and the densified liquid.

The network
^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 50 50

   * - Quantity
     - Reference build
   * - Triazine rings formed
     - 1868
   * - Cyanate groups consumed
     - 5604 of 5760
   * - Cyanate conversion
     - 0.973
   * - Connected components in the final bond graph
     - 4
   * - Final density (end of postcure)
     - 1164.8 kg/m³
   * - Bonds longer than 0.2 nm
     - none of 109284

The cure stops at the first ring count at or above ``desired_conversion: 0.97``.  The
156 unreacted groups remain intact -O-C#N end groups.  The network percolates: one gel
of 100695 atoms, 99.9 % of the system, spans the box.  The other three components hold
the remaining 105 atoms, three unreacted BDC monomers of 35 atoms each.

Nothing needed repairing.  Twenty candidate rings were declined: eleven, in iterations
18-23, because the closure ladder left them 0.304 to 0.327 nm from closing against the
0.300 nm limit, and nine, in iterations 14-23, because they would have closed around an
existing bond.  Their groups stayed unreacted and were offered again in later
iterations.

Residue census
^^^^^^^^^^^^^^

Counted from ``final.top``: 100800 atoms in 2880 residues, 109284 bonds.

.. list-table::
   :header-rows: 1
   :widths: 20 20 20 40

   * - Residue
     - Residues
     - Atom count
     - Atoms per residue
   * - ``BDC``
     - 2880
     - 100800
     - 35
   * - **Total**
     - **2880**
     - **100800**
     -

Every residue is still ``BDC``: a triazine ring is made of the cyanate groups' own
atoms, so the cure re-types and re-charges atoms but renames no residue.

.. note::

   ``final.grx``'s ``molecule`` column is the index of the molecule each atom was
   *packed* as, not what the cure produced -- for this build it reads 2880.  Quote
   percolation from the bond graph in ``final.top``, as above.

Profile
^^^^^^^

The end-of-run profile of the current-size reference build (in ``console.log`` and
``proj-0/profile.json``), on one V100 GPU plus 16 CPU cores of a node on Drexel's
Picotte cluster; a laptop will be much slower:

.. list-table::
   :header-rows: 1
   :widths: 50 50

   * - Stage
     - Wall time
   * - setup
     - 190 ms
   * - initialization
     - 2m11.5s
   * - densification
     - 16m09.9s
   * - precure
     - 6m14.5s
   * - ring-cure
     - 24h04m03.2s
   * - postcure
     - 3m51.1s
   * - final
     - 2m59.6s
   * - **total**
     - **24h35m29.8s**

Setup is short here because both templates were reused from the parameterization
library; a first run parameterizes them with ``bcc`` charges, which takes longer.

The ring cure is 98 % of the build.  ``gmx mdrun`` accounts for only 14.5 % of the
build's wall time (3h33m48s), and all subprocesses together for 15.5 %; of the ring
cure's 24h04m, 20h42m is spent outside any subprocess, in the triple search, the
threading checks and the topology updates.

The next page covers the same kind of postsim + analyze workflow documented for
:ref:`tutorial 3 <pde_postsim>`.
