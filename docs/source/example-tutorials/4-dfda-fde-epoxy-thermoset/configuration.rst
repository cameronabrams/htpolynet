.. _dfe_configuration:

The Configuration File
----------------------

The complete ``4-dfda-fde-epoxy-thermoset.yaml`` from the depot:

.. literalinclude:: ../../../../src/htpolynet/resources/example_depot/4-dfda-fde-epoxy-thermoset.yaml
   :language: yaml

Most blocks follow the same pattern as
:ref:`example 3 <pde_configuration>` — same ``densification``,
``precure``, ``CURE``, and ``postcure`` cascades — so the discussion
here focuses on what is specific to this build.

``constituents``
^^^^^^^^^^^^^^^^

A 2:1 stoichiometric ratio (1600 FDE : 800 DFA) gives at most 3200 C–N
bonds at full conversion — the same maximum-bond count as example 3.
FDE is written as the real diepoxide, and its ``activate`` key has
``htpolynet`` derive the opened, active form it cures (see
:ref:`dfe_monomers`).

.. code-block:: yaml

   constituents:
     FDE:
       smiles: "N(Cc1occc1)(C[CH:3]1[O:5][CH2:1]1)C[CH:4]1[O:6][CH2:2]1"
       reactive_atoms: {1: C1, 2: C2, 3: C3, 4: C4, 5: O1, 6: O2}
       activate: [[5, 1], [6, 2]]         # each epoxide's O-CH2 bond, opened by an amine
       count: 1600
       symmetry_equivalent_atoms: [[C1, C2], [C3, C4], [O1, O2]]
       stereocenters: [C3]
     DFA:
       smiles: "C(c1oc([CH2][NH2:1])cc1)c1oc([CH2][NH2:2])cc1"
       reactive_atoms: {1: N1, 2: N2}
       count: 800
       symmetry_equivalent_atoms: [[N1, N2]]

The mapping onto example 3 is direct: FDE.{C1,C2,C3,C4,O1,O2}
corresponds to DGE.{C1,C2,C3,C4,O1,O2}; DFA.{N1,N2} corresponds to
PAC.{N1,N2}.  The downstream behavior — reaction expansion, the
diastereomer pool for FDE, the cap reaction generated from
``activate`` — also carries over.

Two small differences from example 3 worth noting:

* DFA carries no ``stereocenters`` declaration.  The aromatic furan
  rings are planar; the central methylene is not chiral.  So unlike
  PACM (which contributes 4 diastereomers via its two cyclohexyl
  stereocenters), DFA contributes only a single canonical form.
* The furan rings are aromatic five-membered heterocycles.  GAFF/AMBER
  handle them, but during ``setup`` the AmberTools chain spends a bit
  more time on type-perception than for the all-carbocycle systems —
  watch for that in the ``profile.json``.

What the expansion produces
^^^^^^^^^^^^^^^^^^^^^^^^^^^

For the same reasons spelled out in
:ref:`example 3 <pde_configuration>`, the 2 cure reactions in the YAML,
plus the cap reaction ``htpolynet`` generates from ``activate``, expand
into 4 + 8 = 12 cure templates plus 2 cap templates.
Together with the two monomers, that is 16 templates; FDE's one
declared stereocenter, mirrored onto C4 by ``symmetry_equivalent_atoms``,
adds 3 more FDE diastereomers, for 19 in all.  The diagnostic log at
the start of the run reports:

.. code-block:: text

   INFO> *********** Templates in proj-0/molecules/parameterized ***********
   INFO> 19 molecules detected in 4-dfda-fde-epoxy-thermoset.yaml
   INFO>                       explicit: 5
   INFO>     implied by stereochemistry: 3
   INFO>            implied by symmetry: 11

Now we can turn to actually :ref:`running the build <dfe_run>`.
