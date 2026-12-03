.. _example_tutorials:

Example Tutorials
=================

We present here a series of tutorials to help illustrate usage of ``htpolynet``.  Each tutorial walks through one polymerization recipe end-to-end: setting up monomer structures and reactions, running the build with ``htpolynet run``, and then performing post-build MD simulations and analyses with ``htpolynet postsim``, ``plots``, and ``analyze``.  Example ``0`` (liquid styrene) does no polymerization and is the simplest possible build; the remaining examples add cure reactions of increasing complexity, with tutorial ``6`` (BADCy cyanate-ester thermoset) curing by cyclotrimerization, a three-body reaction that closes a ring.  Each tutorial number matches the example number returned by ``htpolynet fetch-example``.

.. note::

   **Every example writes its monomers as they really are.**  Each constituent is a
   SMILES string in the configuration, with RDKit atom-map labels (``[CH:1]``) naming
   its reactive atoms, and an ``activate`` key naming the bonds the cure consumes.  From example 1:

   .. code-block:: yaml

      STY:
        smiles: "c1ccccc1[CH:1]=[CH2:2]"     # styrene
        reactive_atoms: {1: C1, 2: C2}
        activate: [[1, 2]]                 # the C=C the cure consumes

   ``htpolynet`` derives the active form it cures (each opened bond's atoms gain a
   sacrificial hydrogen) and writes the cap reactions that restore any group left
   unreacted, so none of the examples supplies an activated monomer, a mol2 file, or a
   cap reaction by hand.  Amines and alcohols are already in their active form and
   need no ``activate``, and a cure that loses no atom (example 6's cyclotrimerization,
   ``sacrificial_h: false``) needs none at all.  Writing the active form out directly
   in the SMILES still works, but it is no longer the recommended route.

.. note::

   **IMPORTANT DISCLAIMER**

   These are *not* production-level builds.  The system sizes are *way too small* and the equilibration and post-build simulation times are *way too short*.  You as a user are responsible for conducting the appropriate finite-size-effect tests and equilibration tests needed to guarantee robustness of your simulations.

.. note::

   **Every example gates its densification on measured density.**  Each one's
   final densification NPT stage carries a ``converge`` block, so instead of
   running for a fixed number of steps it repeats until the density has
   settled -- or reports that it has not.  Wall times below therefore vary
   with how quickly a given box compacts, and a densification stage may run
   two or three times the duration its ``ps`` value suggests.  See
   :ref:`the converge subdirective <configuration_run>` for what the criterion
   is and how to loosen or tighten it.

.. note::

   **Every example uses AM1-BCC partial charges** (``charge_method: bcc``)
   with GAFF (``gaff``, i.e. GAFF1).  GAFF's Lennard-Jones and bonded
   parameters were fitted alongside RESP charges, and AM1-BCC exists to
   reproduce RESP cheaply, so this is the pairing GAFF is meant to be used
   with.  It costs a semi-empirical (``sqm``) calculation for every distinct
   molecule before the build starts, which on 16 CPU cores takes from under
   5 minutes (example 5) to about 4 hours (example 3); molecule size, not the
   number of templates, sets it.  ``sqm`` does not use a GPU, and the results
   are kept in the library, so only the first build pays.

   Through htpolynet 2.17 the examples used Gasteiger charges
   (``charge_method: gas``), which are fast but are not designed to reproduce
   RESP.  On example 6 the switch raised the density at 300 K by about 1.1 %
   and Young's modulus by about 20 %, and did not change *T*:sub:`g`.  The run logs,
   counts and timings on the pages for examples 2-6 are from AM1-BCC builds at
   the current sizes; **some figures and tables, and the post-simulation
   results, are still from the earlier Gasteiger builds**, and each example's
   index page says which.  Expect your own densities and moduli to come out
   higher than those.  Since htpolynet 2.20, ``bcc`` is also the default for a
   configuration that does not set ``charge_method``.  A parameterization
   already in your library is reused only if it was made with the same
   ``charge_method``; see :ref:`the ambertools directive <configuration_run>`.

.. note::

   **The** *T*:sub:`g` **to quote is the two-line crossing**, the ``Tg =``
   line of the ``plots post`` log, with the per-build spread on the line
   after it when there is more than one build.  ``plots post`` also logs a
   whole-curve hyperbola fit, as a diagnostic only: its *T*:sub:`g` depends
   on whether density, its logarithm or the specific volume is fitted, and
   drifts as the ladder's top changes.  Some *T*:sub:`g` values on these
   pages come from that fit and will be replaced when the pages are
   re-recorded.

.. toctree::
   :maxdepth: 2
   :caption: Contents:

   0-liquid-styrene/index
   1-polystyrene/index
   2-bisgma-styrene-thermoset/index
   3-pacm-dgeba-epoxy-thermoset/index
   4-dfda-fde-epoxy-thermoset/index
   5-htpb-ipdi/index
   6-cyanate-ester/index
