.. _dfe_results:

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

   Density vs. time during densification of the DFA/FDE liquid,
   starting from ``initial_density: 300 kg/m³``.  This figure is from
   the earlier, smaller build; the current build's densification
   (four extensions, settling at 1126.7 kg/m³) is logged on the
   :ref:`run page <dfe_run>`.

.. figure:: pics/cure_info.png

   Left: conversion vs. CURE runtime.  Middle: runtime vs. CURE
   iteration.  Right: conversion vs. CURE iteration.  The cure reaches
   its 0.950 target (3040 of 3200 bonds) in 29 iterations and 5.2
   hours; capping then re-forms 160 unreacted oxirane rings (see the
   :ref:`run page <dfe_run>`).  Iteration 1 alone takes conversion to
   0.173 and the first 10 reach 0.796; the remaining 0.154 takes 19
   more iterations.  The runtime curve steepens after
   iteration 22, where the search radius starts growing and each
   iteration adds a ``cure_drag`` stage.

.. figure:: pics/reaction_network.png

   The user-declared reaction set as a bipartite DAG (drawn for the
   earlier, smaller build; the reaction set is unchanged).  Two
   cure reactions (``Primary-to-secondary-amine`` and
   ``Secondary-to-tertiary-amine``) feed one intermediate
   (``DFA~N1-C1~FDE``) and one final crosslink product
   (``DFA~N1-C1~FDE-C1~FDE``); the cap reaction
   (``Oxirane-formation`` in this recorded run, ``FDE-restore-O1-C1``
   now) re-forms unreacted oxirane rings into ``FDEC``
   (``FDE-capped-O1-C1`` now).

For end-to-end traces:

.. code-block:: console

   $ htpolynet plots build --proj proj-0 --buildplot t --traces t d p

.. figure:: pics/buildtraces.png

   Top: temperature vs. time (cumulative bond count overlaid).
   Middle: density vs. time.  Bottom: potential energy vs.
   time.  From the earlier, smaller build, so its times and
   values do not describe the current one.  The first big
   temperature spike is the precure anneal cycle; each subsequent
   narrow temperature pulse with a paired density dip is one CURE
   iteration's relax + equilibrate cascade, with the density
   stepping up at each iteration boundary as new C-N bonds shrink
   the box.

Before and after
^^^^^^^^^^^^^^^^

Snapshots of one complete crosslink site (one DFA bonded to its
amine-side FDEs) alongside the densified liquid and the cured
network.  The first two panels are from the earlier, smaller build
and are colored CPK by element (carbon gray, nitrogen blue, oxygen
red), with the amine→epoxide chemistry atoms (DFA ``N1``/``N2``,
FDE ``C1``/``C2``, hydroxyl carbons, and FDE oxygens) in thick
Licorice on a faded gray lines background.  The third is the
current, full-size build's final network, rendered with the
``final.viz.tcl`` that ``htpolynet`` writes:

.. list-table::

    * - .. figure:: pics/dfa-fde-detail.png

           One complete crosslink: one DFA bonded to FDEs at its
           amine slots (earlier, smaller build).

      - .. figure:: pics/dfa-fde-liq.png

           System before cure: densified liquid of FDE and DFA
           (earlier, smaller build).

      - .. figure:: pics/dfa-fde-cured.png

           System after cure + cap: the full-size network of 1600
           FDE and 800 DFA, colored by residue name.  Display bonds
           longer than 3 Å (those that wrap through the periodic
           boundary) are hidden.

Residue census
^^^^^^^^^^^^^^

Counted from ``final.top`` of the build recorded on the :ref:`run page <dfe_run>`: 71200 atoms
in 2400 residues, 75200 bonds.

.. list-table::
   :header-rows: 1
   :widths: 20 20 20 40

   * - Residue
     - Residues
     - Atom count
     - Atoms per residue
   * - ``FDE``
     - 1600
     - 51040
     - 31.90 (mean; 30–32)
   * - ``DFA``
     - 800
     - 20160
     - 25.20 (mean; 25–28)
   * - **Total**
     - **2400**
     - **71200**
     -

The system was packed as 2400 molecules.  After the cure the bond graph
has 14 connected components: a single gel of 70810 atoms (99.5 % of the
system), plus 13 unattached fragments of 30 atoms or fewer.

The component count comes from the bond graph in ``final.top``.  Do not
read it from the ``molecule`` column of ``final.grx``: that is the index
of the molecule each atom was packed as, so it still reads 2400 after
the cure.

Profile
^^^^^^^

From the build recorded on the :ref:`run page <dfe_run>`, on one V100
GPU plus 16 CPU cores of a cluster node (Drexel's Picotte):

.. code-block:: text

   Total wall time: 5h51m19.9s

   Stage                                                   wall      subprocess
   ------------------------------------------------------------------------------
   setup                                                 2.08 s            0 ms
   initialization                                       1m21.6s          3.72 s
   densification                                       18m07.2s        18m05.1s
   precure                                              5m10.2s         5m09.0s
   cure                                              5h20m59.5s            0 ms
     iter-1                                            10m56.2s         5m48.3s
     iter-2                                            14m04.7s         6m13.1s
     iter-3                                            13m10.7s         5m51.7s
     ...
     iter-21                                            7m05.6s         4m59.7s
     iter-22                                            7m35.0s         5m23.1s
     iter-23                                           14m03.3s         9m51.5s
     iter-24                                           14m13.2s        10m14.2s
     iter-25                                           13m16.4s         9m23.4s
     iter-26                                           17m51.1s        12m02.6s
     iter-27                                           17m52.1s        12m13.6s
     iter-28                                           17m48.1s        12m08.3s
     iter-29                                           13m07.0s         9m07.9s
     capping                                            8m02.1s         3m18.8s
   postcure                                             3m25.5s         3m24.8s
   final                                                2m13.7s            0 ms
   ------------------------------------------------------------------------------

   Subprocess time aggregated by kind:
     gmx-mdrun               3h27m45.8s   ( 59.1% of wall)
     gmx-grompp                19m01.2s   (  5.4% of wall)
     gmx-energy                 13.11 s   (  0.1% of wall)
     gmx-insert-molecules        3.72 s   (  0.0% of wall)
     total                   3h47m03.8s   ( 64.6% of wall)

Total: about 5 hours 51 minutes, of which the 29 CURE iterations and
capping take 5h21m; a laptop will be much slower.  On the same node
the PACM/DGEBA system of :ref:`example 3 <pde_tutorial>`, with the
same 3200 possible bonds, took 12h46m, and the HTPB/IPDI system about
24 hours.  Densification is longer than its ``ps: 300`` implies
because the stage repeats until the density settles (four extensions
here).  ``gmx-mdrun`` dominates subprocess time.  Iterations 23 to 29
cost nearly twice the earlier ones because each adds a ``cure_drag``
stage, and every iteration's wall time exceeds its subprocess time by
the bond search and topology updates ``htpolynet`` does itself.
``setup`` took 2 s here only because every template came from the
cache; a first run parameterizes all 19.

Try it
^^^^^^

A useful exercise on this system: run it twice, once with
``CURE.controls.min_bonds_per_iteration: 1`` and once with the
default ``min_bonds_per_iteration: 10``, and compare:

* total wall time;
* total number of CURE iterations;
* the breakdown of ``cure/iter-*`` wall times in
  ``profile.json``.

Because the late-iteration "one bond per iteration" regime is
particularly long-tailed in this system, this is a good
showcase for why the default isn't ``1``.
