.. _pde_tutorial:

DGEBA-PACM Epoxy Thermoset
==========================

This tutorial covers a step-growth cure between a diepoxide (DGEBA) and a
diamine (PACM): primary amines open epoxide rings to form secondary
amines, which can then react with a second epoxide to form tertiary
amines.  Compared to :ref:`example 2 <bgs_tutorial>`, the new wrinkles are:

* **Two sequential cure reactions**.  The product of the first reaction
  (a secondary amine) is itself a reactant in the second reaction
  (forming a tertiary amine).  ``htpolynet`` chain-expands these into a
  full set of templates that cover both bond environments.
* **Symmetry-equivalent atoms**.  DGEBA has two chemically equivalent
  reactive carbons (and two equivalent oxiranes); PACM has two
  equivalent reactive nitrogens.  The ``symmetry_equivalent_atoms``
  block tells ``htpolynet`` to expand the user-supplied reactions into
  the full set of symmetry-equivalent products.
* **A monomer written as it really is**.  DGEBA is given as the real
  diepoxide, and its ``activate`` key names the ring bonds the cure
  opens.  ``htpolynet`` derives the active form it cures from that, and
  writes the cap reaction that re-closes any oxirane still unreacted at
  the end of the build.

.. note::

   The configuration was enlarged in November 2026 for showcasing the analysis: it
   doubles the box side, 8 times the monomers of the earlier one (1600 DGEBA and
   800 PACM).  The logs, counts and timings on the :ref:`run page <pde_run>`, and the
   cure-progress plot, after-cure snapshot, residue census and profile on the
   :ref:`results page <pde_results>`, are from a build at the new size, which took
   12 h 46 min on one cluster node (Drexel's Picotte) with one V100 GPU and 16 CPU
   cores; a laptop will be much slower.  Still from the earlier, smaller build: the
   ``min_bonds_per_iteration`` comparison table on the run page; the densification and
   build-trace plots and the crosslink-detail and before-cure snapshots on the results
   page; and all recorded output and figures on the :ref:`post-build page <pde_postsim>`.

.. toctree::
   :maxdepth: 2
   :caption: Contents:

   introduction
   monomers
   reactions
   configuration
   run
   results
   postsim
