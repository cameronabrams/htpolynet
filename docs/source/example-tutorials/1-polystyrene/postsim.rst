Post-build simulations and analyses
-----------------------------------

Polystyrene is a linear polymer rather than a cross-linked network, so a uniaxial-deformation measurement of Young's modulus is not particularly meaningful for the short chains built here.  What we *can* do is anneal and equilibrate the system, then perform a temperature ladder to estimate the glass-transition temperature, and use ``analyze`` to measure the fractional free volume of the equilibrated melt.

The :ref:`pde_tutorial` walks through the full set of postsim and analyze techniques in detail (including deformation, which is well-suited to thermosets); this section adapts that workflow to a linear polymer.

The postsim configuration
^^^^^^^^^^^^^^^^^^^^^^^^^

Create ``postsim.yaml`` in the project base directory:

.. code-block:: yaml

    - anneal:
        input_top: systems/final-results/final.top
        input_gro: systems/final-results/final.gro
        P: 1
        T0: 300
        T1: 600
        ncycles: 2
        T0_to_T1_ps: 10
        T1_ps: 10
        T1_to_T0_ps: 10
        T0_ps: 10
    - equilibrate:
        input_top: systems/final-results/final.top
        input_gro: postsim/anneal/anneal.gro
        T: 300
        ps: 100
    - ladder:
        input_top: systems/final-results/final.top
        input_gro: postsim/equilibrate/equilibrate.gro
        subdir: postsim/ladder-cool
        Tlo: 100
        Thi: 700
        deltaT: -5
        ps_per_rise: 10
        ps_per_run: 90
        warmup_ps: 10
    - ladder:
        input_top: systems/final-results/final.top
        input_gro: postsim/ladder-cool/ladder.gro
        subdir: postsim/ladder-heat
        Tlo: 100
        Thi: 700
        deltaT: 5
        ps_per_rise: 10
        ps_per_run: 90
        warmup_ps: 10

The two ladders run from 100 to 700 K, 121 rungs of 100 ps each, so
12.1 ns apiece.  That is wide enough for both of the two lines ``plots post`` fits for
*T*:sub:`g` to sit beyond the transition.

The cooling ladder runs first, starting from the equilibrated structure, and the
heating ladder starts from where it ends.  Run the other way round, the heating
ladder's 10 ps warmup would drop the 300 K structure to 100 K, a quench that distorts
the glassy branch the fit depends on.  The cooling ladder instead begins with a jump
from 300 K to 700 K in its warmup.  That was tested on example 1 (htpolynet-sweep, 2026-11-06): against cooling from
an already-hot structure, on the same builds, neither *T*:sub:`g`
moved significantly over five builds (heating -4.4 +/- 4.8 K, cooling +6.9 +/- 5.8 K),
and the top cooling rungs show no sign of an unrelaxed start.

Run it:

.. code-block:: console

    $ htpolynet postsim -cfg postsim.yaml -ocfg 1-polystyrene.yaml -proj proj-0

This produces ``proj-0/postsim/{anneal,equilibrate,ladder-heat,ladder-cool}/`` with the usual Gromacs outputs plus on-the-fly density-vs-time plots.

Density during annealing and equilibration
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. figure:: pics/postsim-anneal-rho.png
   :width: 70%
   :align: center

   Density during the two 300–600 K annealing cycles.

.. figure:: pics/postsim-equilibrate-rho.png
   :width: 70%
   :align: center

   Density during the 100 ps post-anneal equilibration at 300 K.

The annealing did not densify the system, as is usual for builds this
short: the anneal starts at 974.7 kg/m³ and ends at 960.7 kg/m³, 14 kg/m³
lower after two 300–600 K cycles.  The post-anneal equilibration recovers
that and a little more, rising from 960.7 to 978.5 kg/m³ over the stage.
Over its second half the mean is 976.0 ± 4.1 kg/m³ (standard deviation),
flat enough to quote but still creeping: the drift across that half is
+3.9 kg/m³.

Glass-transition temperature
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

After ``postsim`` has produced the heating and cooling ladders, fit T\ :sub:`g` from the density-vs-temperature traces with:

.. code-block:: console

    $ htpolynet plots post --cfg postsim.yaml --proj proj-0

This writes, in the directory you run it from, ``tg.png``, the
per-ladder curves ``ladder<k>-data.csv`` (read each file's ``direction``
column, not its number, to tell heating from cooling), and ``tg.csv``,
one row per ladder with its *T*:sub:`g`, the between-build spread, and
the glassy and rubbery slopes.

.. figure:: pics/tg.png
   :width: 70%
   :align: center

   Density against temperature for the cooling and heating ladders, with
   the fitted *T*:sub:`g`.

The cooling ladder (−0.05 K/ps) gives *T*:sub:`g` = 396.8 K and the
heating ladder (+0.05 K/ps) gives 390.2 K; ``tg.csv`` marks both as
quotable.  They differ by 6.6 K, and heating sits below cooling.  The
experimental *T*:sub:`g` of high-molecular-weight polystyrene is about
373 K (100 °C).  Simulated cooling rates are many orders of magnitude
faster than experimental ones, which raises a simulated *T*:sub:`g`.

Running ``plots post`` on this ladder prints the following warning,
which you will see on your own console:

.. code-block:: text

    WARNING> the heating whole-curve hyperbola Tg moves +15.4 K when the top 50 K
    of the ladder is removed, more than 5.0 K, the larger of its error bar and one
    rung: the ladder is not tall enough for this Tg to have settled, so raise its top

It means that with ``Thi: 700`` the heating fit has not settled: the
rubbery branch above the transition is not long enough to pin it down.
The fix is to raise ``Thi``, at the cost of a longer ladder.

Free volume
^^^^^^^^^^^

Use ``htpolynet analyze`` to invoke ``gmx freevolume`` on the equilibration trajectory.  Create ``fv.yaml``:

.. code-block:: yaml

    - command: freevolume

Then:

.. code-block:: console

    $ htpolynet analyze -cfg fv.yaml -proj proj-0

The fractional free volume (FFV) of this run is 0.223 ± 0.002.  That is
above the 0.15–0.20 typical of glassy polystyrene at 300 K, which is
plausible for this build: its 300 K density of 976 kg/m³ is well below
the roughly 1050 kg/m³ of real polystyrene at 300 K, the chains grown
from 1000 styrenes are short, and the equilibration lasted only 100 ps.
All three push the free volume up.  Quote only the FFV from ``ffv.dat``;
its molecule count and density units are wrong.
