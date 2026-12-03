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

   Density vs. time during the densification of the DGEBA/PACM liquid.
   With ``initial_density: 300 kg/m³`` and a single 300 ps NPT segment,
   the system reaches roughly ambient polymer density on the first
   pass.

.. figure:: pics/cure_info.png

   Left: cure conversion vs. wall-clock.  Right: cure iteration index
   vs. wall-clock.  The shape is typical: ~80 % conversion in the
   first half of the cure wall time, the remaining 20 % takes a
   comparable amount of wall time because the late iterations find
   only a handful of bonds each.

For end-to-end traces from ``edr`` files:

.. code-block:: console

   $ htpolynet plots build --proj proj-0 --buildplot t --traces t d p

.. figure:: pics/buildtraces.png

   Top: temperature vs. time across the full build (with cumulative
   bond count overlaid).  Middle: density vs. time.  Bottom: potential
   energy vs. time.

Before and after
^^^^^^^^^^^^^^^^

Snapshots of one complete crosslink site (one PACM bonded to four
DGEBAs at all four amine slots) alongside the initial liquid and
the cured network.  Atoms are colored CPK by element — carbon
gray, nitrogen blue, oxygen red — so the colors in the detail
panel transfer directly to the bulk views.  In the bulk panels the
amine→epoxide chemistry atoms (PAC ``N1``/``N2``, DGE ``C1``/``C2``,
hydroxyl carbons, and DGE oxygens) are drawn in thick CPK Licorice
on a faded gray lines background, so the crosslink sites stand out
from the DGEBA carrier mass:

.. list-table::

    * - .. figure:: pics/dge-pac-detail.png

           One complete crosslink: one PACM bonded to four DGEBAs at
           both amine slots of each nitrogen.

      - .. figure:: pics/dge-pac-liq.png

           System before cure.

      - .. figure:: pics/dge-pac-cured.png

           System after cure.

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
