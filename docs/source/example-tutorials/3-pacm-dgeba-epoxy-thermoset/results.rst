.. _pde_results:

Results
-------

The standard final-results bundle is in
``proj-0/systems/final-results/``.  Check ``summary.yaml`` there first:
it records the bonds formed and the conversion reached against the
target (with the reason if the cure fell short), along with atom and
molecule counts, box, density, and the version, config and seed that
made the build.  Then look at the structure:

.. code-block:: console

   $ vmd final.viz.psf final.gro -e final.viz.tcl

Diagnostic-log plots:

.. code-block:: console

   $ htpolynet plots diag --diags diagnostics.log

.. figure:: pics/densification-density.png

   Density vs. time during the densification of the DGEBA/PACM liquid,
   from the earlier, smaller build of this system.  Starting from
   ``initial_density: 300 kg/m³``, the liquid reaches roughly ambient
   polymer density during the first NPT segment.  (In the full-size
   build on the :ref:`run page <pde_run>`, the ``converge`` block
   extended that segment four times before the density settled.)

.. figure:: pics/cure_info.png

   Cure progress in the full-size build on the :ref:`run page <pde_run>`.
   Left: conversion vs. cure runtime.  Middle: cure runtime vs.
   iteration.  Right: conversion vs. iteration.  Half of the 3200
   possible bonds form in the first 4 iterations (1.4 h); conversion
   passes 0.80 at iteration 16, 4.2 h in, and the last 0.15 to the
   0.95 target takes the remaining 20 iterations and 7.6 h, for 11.7 h
   in all.  The runtime curve steepens from iteration 30 on, where the
   bond search has to grow to 1.0 nm and beyond and each iteration
   takes 27–38 min instead of about 12.

For end-to-end traces from ``edr`` files:

.. code-block:: console

   $ htpolynet plots build --proj proj-0 --buildplot t --traces t d p

.. figure:: pics/buildtraces.png

   Top: temperature vs. time across the full build (with cumulative
   bond count overlaid).  Middle: density vs. time.  Bottom: potential
   energy vs. time.  From the earlier, smaller build of this system;
   its times and bond counts do not describe the current configuration.

Before and after
^^^^^^^^^^^^^^^^

Snapshots of one complete crosslink site (one PACM bonded to four
DGEBAs at all four amine slots) alongside the initial liquid and
the cured network.  In the detail and before-cure panels atoms are
colored CPK by element — carbon gray, nitrogen blue, oxygen red — so
the colors in the detail panel transfer directly to the bulk view.  In
the before-cure panel the
amine→epoxide chemistry atoms (PAC ``N1``/``N2``, DGE ``C1``/``C2``,
hydroxyl carbons, and DGE oxygens) are drawn in thick CPK Licorice
on a faded gray lines background, so the crosslink sites stand out
from the DGEBA carrier mass.  The detail and before-cure panels are
from the earlier, smaller build; the after-cure panel is the full-size
build from the :ref:`run page <pde_run>`, drawn differently (see its
caption):

.. list-table::

    * - .. figure:: pics/dge-pac-detail.png

           One complete crosslink: one PACM bonded to four DGEBAs at
           both amine slots of each nitrogen.

      - .. figure:: pics/dge-pac-liq.png

           System before cure.

      - .. figure:: pics/dge-pac-cured.png

           Full-size system after cure, colored by residue name
           (DGEBA and PACM in different colors); bonds longer than
           3 Å, which wrap across the periodic box, are hidden.

Residue census
^^^^^^^^^^^^^^

Measured on the full-size build from the :ref:`run page <pde_run>`: 111200 atoms in 2400 residues, 116800 bonds in the final topology.

.. list-table::
   :header-rows: 1
   :widths: 20 20 20 40

   * - Residue
     - Residues
     - Atom count
     - Atoms per residue
   * - ``DGE``
     - 1600
     - 81440
     - 50.90 (mean; 49–51)
   * - ``PAC``
     - 800
     - 29760
     - 37.20 (mean; 37–40)
   * - **Total**
     - **2400**
     - **111200**
     -

The system was packed as **2400 molecules**.  After the cure the bond graph has **8 connected components**: a single gel of 110857 atoms (99.7 % of the system), plus 7 unattached fragments of 49 atoms or fewer.

.. note::

   ``final.grx``'s ``molecule`` column is the index of the molecule each
   atom was packed as, not what the cure produced; for this build it
   reads 2400.  The component count above comes from the bond graph in
   ``final.top``, which is what percolation should be quoted from.

Profile
^^^^^^^

The end-of-run profile (in ``console.log`` and
``proj-0/profile.json``) shows where the wall time went.  For the
full-size build recorded on the :ref:`run page <pde_run>` (12 h 46 min
in all, on one V100 GPU plus 16 CPU cores of a Picotte cluster node):

* ``setup`` took 2 s, because all 22 templates came from the
  parameterization cache; on a first run, antechamber + tleap
  parameterizing the 22 templates dominate this stage;
* ``densification`` took 30 min and ``precure`` 8.5 min;
* ``cure`` took 11 h 56 min over 36 iterations, about 12 to 38 min each; across
  the whole build ``gmx-mdrun`` accounts for 59.2 % of the wall time
  and ``gmx-grompp`` for 6.0 %;
* ``capping`` (a single pass over the 160 leftover oxiranes) took
  12.4 min, about as long as one mid-cure iteration, and ``postcure``
  6.3 min.

A laptop will be much slower.

Comparing ``profile.json`` between a run with
``CURE.controls.min_bonds_per_iteration: 1`` and the default
``min_bonds_per_iteration: 10`` is a useful way to see how the knob
trades iteration count for batch size (the iteration counts measured
on an earlier, smaller build of this system are tabulated in
:ref:`pde_run`).
