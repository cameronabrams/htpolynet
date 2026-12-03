.. _htpb_tutorial:

HTPB / IPDI Polyurethane Thermoset
==================================

This tutorial covers a **polyurethane thermoset** built from
hydroxyl-terminated polybutadiene (HTPB) and isophorone diisocyanate
(IPDI).  Two features are unique to this example among the depot
examples:

* **Long-chain monomers assembled at runtime.**  HTPB is a long
  polybutadiene chain (typical molecular weight 2-3 kDa) terminated at
  both ends by hydroxyl groups.  Rather than write out a single
  monstrous SMILES for it, ``htpolynet``'s param-stage and build-stage
  reactions chain together small parameterized sub-units (a 2-butene
  dimer, an 18-residue chain, a hydroxyl end-cap) into the assembled
  monomer.  Two variants are built: ``DHT`` (linear, head + tail end-
  caps) and ``THT`` (branched, three end-caps).  This is the only
  depot example that exercises the param/build-stage reaction
  pipeline at scale.

* **Urethane cure chemistry.**  Each HTPB hydroxyl bonds to one of
  IPDI's two non-equivalent isocyanate carbons to form a urethane
  linkage (``HTPB-O-C(=O)-NH-IPDI``).  The system is end-functional —
  cure only happens at the HTPB chain ends — so the network grows by
  IPDI joining HTPB chain ends rather than by attacks along the
  backbone.  The composition (250 IPD : 100 DHT : 100 THT) balances
  the two groups exactly: 2 × 100 + 3 × 100 = 500 hydroxyls against
  2 × 250 = 500 isocyanates.

This is the largest depot example by atom count (~111,000 atoms after
build) and by wall-clock time: the full build took 23h56m21.9s, cure
alone 20h38m56.2s, on one V100 GPU plus 16 CPU cores on a node of
Drexel's Picotte cluster, and a laptop will be much slower.  A full
run is meaningful as a day-long batch job rather than an interactive
demo.

.. note::

   The configuration was enlarged in November 2026 for showcasing the analysis: it
   has 5 times the monomers of the earlier one.  The logs, timings, iteration
   counts, residue census, cure-progress plot and cured-network snapshot on these
   pages are from a build at the new size.  Still from the earlier, smaller build,
   until they are re-recorded: on the :ref:`results page <htpb_results>`, the
   densification-density plot, the reaction-network graph, the build-traces plot,
   and the crosslink-detail and densified-liquid snapshots.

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
