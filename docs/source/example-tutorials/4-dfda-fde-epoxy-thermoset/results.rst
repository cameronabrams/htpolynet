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

   Density vs. time during densification of the DFA/FDE liquid.
   With ``initial_density: 300 kg/m³`` and a single 300 ps NPT
   segment the system reaches roughly 1.05 g/cm³ on the first
   pass — comparable to the DGEBA/PACM system, since the
   furan + cyclohexyl backbones pack at similar density.

.. figure:: pics/cure_info.png

   Left: cure conversion vs. wall-clock.  Right: cure iteration
   index vs. wall-clock.  Converges in 15 iterations to 95 %
   conversion plus a capping iteration that re-forms 20
   unreacted oxirane rings (see the run page).  The shape is
   typical of the DGEBA/PACM-style stepwise amine cure — long
   tail driven by the secondary-to-tertiary reaction having
   ``probability: 0.5`` and the late-stage pairs being scarce.

.. figure:: pics/reaction_network.png

   The user-declared reaction set as a bipartite DAG.  Two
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
   time.  The first big temperature spike around 500 ps is the
   precure anneal cycle; each subsequent narrow temperature
   pulse with a paired density dip is one CURE iteration's
   relax + equilibrate cascade.  Density rises monotonically
   from ~0.3 g/cm³ at the end of densification to ~1.0 g/cm³
   after postcure, with the trace stepping up at each iteration
   boundary as new C-N bonds shrink the box.

Before and after
^^^^^^^^^^^^^^^^

Snapshots of one complete crosslink site (one DFA bonded to its
amine-side FDEs) alongside the densified liquid and the cured
network.  Atoms are colored CPK by element — carbon gray, nitrogen
blue, oxygen red — so the colors in the detail panel transfer
directly to the bulk views.  In the bulk panels the amine→epoxide
chemistry atoms (DFA ``N1``/``N2``, FDE ``C1``/``C2``, hydroxyl
carbons, and FDE oxygens) are drawn in thick CPK Licorice on a
faded gray lines background, so the crosslink sites stand out
from the FDE carrier mass:

.. list-table::

    * - .. figure:: pics/dfa-fde-detail.png

           One complete crosslink: one DFA bonded to FDEs at its
           amine slots.

      - .. figure:: pics/dfa-fde-liq.png

           System before cure: densified liquid of FDE and DFA.

      - .. figure:: pics/dfa-fde-cured.png

           System after cure + cap: amine-bridged network with
           leftover oxiranes re-closed by the cap reaction.

Residue census
^^^^^^^^^^^^^^

On the representative run logged below (95 % cure, 380 / 400
C–N bonds, plus 20 cap-stage re-closures):

.. list-table::
   :header-rows: 1
   :widths: 30 30 40

   * - Residue
     - Atom count
     - Source
   * - ``FDE``
     - 6380
     - 200 FDE × ~32 atoms each, the diepoxide.
   * - ``DFA``
     - 2520
     - 100 DFA × ~25 atoms each, the diamine.
   * - **Total**
     - **8900**
     - 100 DFA + 200 FDE = 300 monomers.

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
