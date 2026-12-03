.. _dfe_tutorial:

DFA-FDE Furan-Based Epoxy Thermoset
===================================

This tutorial covers an epoxy-amine cure using **furan-derived**
monomers: FDE, a furfuryl diepoxide, and DFA, a difurfuryl diamine.
The cure chemistry is the same step-growth epoxy-amine reaction
covered in :ref:`example 3 <pde_tutorial>` — the new content here is:

* **Furan heterocycles in the monomers.**  Both species carry one or
  two aromatic furan rings, which are an attractive "green" feedstock
  family for thermoset polymers (furans can be derived from sugars).
* **A bisphenol-A-free, fused-heterocycle alternative.**  FDE plays
  the structural role DGEBA played in tutorial 3; DFA plays the
  structural role of PACM.  The reactive atoms and atom-mapping
  scheme on FDE are deliberately identical to those on DGE, so the
  reactions block reads almost the same.

Historically this example was painful because openbabel's mol2 writer
produced inconsistent atom numbering for fused heterocycles, forcing a
PDB-based workflow with manual atom renaming.  The SMILES atom-mapping
path now in ``htpolynet`` (``[CH:1]``, ``[NH2:1]`` etc.) sidesteps that
entirely — the same self-contained-YAML approach used by the earlier
examples works cleanly here too.

.. note::

   The configuration was enlarged in November 2026 for showcasing the analysis: it
   doubles the box side, 8 times the monomers of the earlier one.  The recorded output,
   counts and run profile on these pages are from a build at the new size, which took
   about 5 hours 51 minutes on one V100 GPU plus 16 CPU cores of a cluster node
   (Drexel's Picotte); expect a laptop to be much slower.  So are the residue census,
   the cure-progress plot and the cured-network snapshot on the
   :ref:`results page <dfe_results>`.  Still from the earlier, smaller build: the
   densification-density, reaction-network and build-trace figures, and the crosslink
   detail and densified-liquid snapshots.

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
