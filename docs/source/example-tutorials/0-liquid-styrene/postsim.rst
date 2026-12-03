Post-build simulations and analyses
-----------------------------------

Liquid styrene is not polymerized, so post-build "production" measurements like glass-transition temperature or Young's modulus are not meaningful here.  What we *can* do — and what is useful as a sanity check — is to equilibrate the as-built liquid further at 300 K and then measure its density and fractional free volume.

The :ref:`pde_tutorial` walks through the full set of postsim and analyze techniques in detail; this section just shows the minimum useful run for an unpolymerized liquid.

The postsim configuration
^^^^^^^^^^^^^^^^^^^^^^^^^

Create ``postsim.yaml`` in the project base directory:

.. code-block:: yaml

    - equilibrate:
        input_top: systems/final-results/final.top
        input_gro: systems/final-results/final.gro
        T: 300
        ps: 100

Run it:

.. code-block:: console

    $ htpolynet postsim -cfg postsim.yaml -ocfg 0-liquid-styrene.yaml -proj proj-0

This produces ``proj-0/postsim/equilibrate/`` with the usual Gromacs outputs plus an on-the-fly density-vs-time plot.

Density during equilibration
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. figure:: pics/postsim-equilibrate-rho.png
   :width: 70%
   :align: center

   Density during the 100 ps equilibration at 300 K.

Over the second half of the trajectory the mean density is
878.4 ± 4.4 kg/m³ (standard deviation; the standard error of the mean
is 0.61 kg/m³, n = 51).  The trace is flat: the least-squares
drift over that half is +1.7 kg/m³ across the 50 ps, well inside the
scatter, so the liquid has reached a stable density.  The measured
density of liquid styrene is about 906 kg/m³ at 20 °C, so GAFF with
AM1-BCC charges comes out about 3 % low.

Free volume
^^^^^^^^^^^

Use ``htpolynet analyze`` with a one-line config to invoke ``gmx freevolume`` on the equilibration trajectory.  Create ``fv.yaml``:

.. code-block:: yaml

    - command: freevolume

Then:

.. code-block:: console

    $ htpolynet analyze -cfg fv.yaml -proj proj-0

The output lands in ``proj-0/analyze/freevolume/``.

The fractional free volume (FFV) of this run is 0.263 ± 0.002, inside
the 0.20–0.30 range typical of unpolymerized small-molecule liquids;
values much outside that range suggest the equilibration was too short.
Quote only the FFV from ``ffv.dat``: its ``Number of molecules`` line
reports 1 for the whole box, so the per-molecule mass and volume lines
are whole-box values, and its density line carries the wrong units.
