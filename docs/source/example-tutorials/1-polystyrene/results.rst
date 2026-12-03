.. _ps_results:

Results
-------

At the end of the run, ``proj-0/systems/final-results/`` contains:

* ``final.gro``, ``final.top``, ``final.tpx``, ``final.grx`` — the
  cured polystyrene system in GROMACS-friendly form;
* ``final.viz.psf``, ``final.viz.tcl`` — VMD-friendly companion files
  that carry the real bond topology and trim PBC-crossing bonds at
  display time.  Open with:

  .. code-block:: console

     $ vmd final.viz.psf final.gro -e final.viz.tcl

* ``summary.yaml`` — what the build produced: atom and molecule counts,
  net charge, box and density, the cure's bonds and conversion against
  its target (with the reason, if it fell short), and the version,
  config and seed that made it;
* ``seed.txt`` — the build seed.

.. figure:: pics/final-box.png
   :align: center
   :width: 320px

   The cured polystyrene box rendered from ``final.viz.psf`` +
   ``final.gro``, colored by atom name.  The TCL helper has trimmed bonds
   that would otherwise wrap across the periodic image, leaving each
   polymer chain visually contiguous.

``summary.yaml`` for this build reports 950 bonds (conversion 0.95),
16100 atoms in 50 molecules, the largest of them 962 atoms (6.0 % of the
system), and a density of 974.7 kg/m³ in a 5.621 nm box.  So the 1000
styrenes became 50 linear chains averaging 20 monomers: a polymer melt
of short chains, not a network.

Before and after
^^^^^^^^^^^^^^^^

For a sense of how the cure turns the liquid into chains, the figures
below show three connected styrenes extracted from a cured system
(from an earlier build of this example) alongside the densified pre-cure
box and the cured final state of the build above.  The two bulk panels
were rendered through one camera at one scale, so the box really is
smaller after cure: 5.940 nm before, 5.621 nm after, a 15 % volume
contraction as 950 van der Waals contacts between monomers become
covalent bonds.  All snapshots
use the same CPK-by-element convention — carbon gray, hydrogen-free
heavy atoms only — so the colors in the detail panel transfer
directly to the bulk views.  In the bulk panels the polystyrene
backbone (``C1``-``C2`` chain carbons) is rendered in thick CPK
Licorice on top of a faded gray lines background, so the new chain
bonds formed during cure stand out from the phenyl side groups.

.. list-table::

    * - .. figure:: pics/sty-detail.png

           Three styrenes bonded in a chain segment via the cured
           ``C1``-``C2`` backbone (earlier build).

      - .. figure:: pics/sty-liq.png

           Before cure: the densified liquid of 1000 activated
           styrenes (18000 atoms), no inter-monomer ``C1``-``C2``
           bonds yet.

      - .. figure:: pics/sty-cured.png

           After cure: 50 chains, 16100 atoms (the 1900 fewer are the
           two sacrificial hydrogens of each of the 950 bonds);
           periodic-image bonds trimmed for clarity.

Plots from the build log
^^^^^^^^^^^^^^^^^^^^^^^^

``htpolynet`` writes per-stage trace plots into ``proj-0/plots/`` and a
machine-readable ``proj-0/profile.json`` recording wall time per stage
and subprocess time per tool.  The plotting subcommand can also
produce summary figures from the diagnostic log (``cure_info.png``, by
default) and from the build's ``edr`` files (``proj-0/buildtraces.png``):

.. code-block:: console

   $ htpolynet plots diag --diags diagnostics.log
   $ htpolynet plots build --proj proj-0

.. figure:: pics/cure_info.png
   :align: center

   ``cure_info.png`` from ``plots diag``: conversion against cure runtime,
   runtime against iteration, and conversion against iteration.  The cure
   reaches 0.95 in 11 iterations and 0.37 h, a little over half of the
   43 min build.

.. figure:: pics/buildtraces.png
   :align: center

   ``buildtraces.png`` from ``plots build``: temperature, density and
   potential energy through the whole build, with the bond count (black)
   on the right axis.  Densification takes the density from 300 to about
   850 kg/m³; the two 300-600 K precure anneal cycles follow; then each of
   the 11 cure iterations shows as a density drop and recovery as the
   bond count steps up to 950, and the postcure anneal and NPT end near
   975 kg/m³.

A further exercise
^^^^^^^^^^^^^^^^^^

Copy the YAML and dial down the desired conversion to see what the same
cure looks like at a lower extent of reaction:

.. code-block:: console

   $ cp 1-polystyrene.yaml 1-polystyrene-low.yaml
   $ # edit 1-polystyrene-low.yaml: CURE.controls.desired_conversion: 0.50
   $ htpolynet run -diag diagnostics-low.log 1-polystyrene-low.yaml &> console-low.log &

The second build lands in ``proj-1/``.  Comparing the two
``summary.yaml`` files, the density traces, and the ``profile.json``
files between the two runs gives a feel for how
much of the total wall time goes into the cure loop itself.

Post-build analyses
^^^^^^^^^^^^^^^^^^^

Once you have a cured polystyrene system, ``htpolynet postsim`` and
``htpolynet analyze`` can drive production MD and compute properties
such as the glass-transition temperature.  See the :doc:`postsim`
section for the recommended workflow for this system;
:ref:`pde_tutorial` shows the full set of techniques (including
uniaxial deformation for Young's modulus) with real production-quality
plots.
