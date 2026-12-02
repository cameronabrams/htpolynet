.. _pde_configuration:

The Configuration File
----------------------

The complete ``3-pacm-dgeba-epoxy-thermoset.yaml`` from the depot:

.. literalinclude:: ../../../../src/htpolynet/resources/example_depot/3-pacm-dgeba-epoxy-thermoset.yaml
   :language: yaml

The ``Title``, ``gromacs``, ``ambertools``, ``densification``,
``precure``, ``CURE``, and ``postcure`` blocks follow the same structure
as :ref:`example 1 <ps_configuration>`.  The two interesting items here
are ``constituents`` (specifically the ``symmetry_equivalent_atoms`` and
``stereocenters`` keys) and what those mean for the template set
``htpolynet`` ends up generating.

``constituents``
^^^^^^^^^^^^^^^^

.. code-block:: yaml

   constituents:
     DGE:
       smiles: "CC(C)(c1ccc(OC[CH:3]2[O:5][CH2:1]2)cc1)c1ccc(OC[CH:4]2[O:6][CH2:2]2)cc1"
       reactive_atoms: {1: C1, 2: C2, 3: C3, 4: C4, 5: O1, 6: O2}
       activate: [[5, 1], [6, 2]]         # each epoxide's O-CH2 bond, opened by an amine
       count: 1600
       symmetry_equivalent_atoms: [[C1, C2], [C3, C4], [O1, O2]]
       stereocenters: [C3]
     PAC:
       # Both amine carbons named C1 and both nitrogens named N1 -- the
       # symmetry_equivalent_atoms entry below tells htpolynet to treat the
       # second copies as C2 / N2.
       smiles: "C1C[CH:1](CCC1CC2CC[CH:2](CC2)[NH2:3])[NH2:4]"
       reactive_atoms: {1: C1, 2: C1, 3: N1, 4: N1}
       count: 800
       symmetry_equivalent_atoms: [[N1, N2], [C1, C2]]
       stereocenters: [C1]

DGE is the real diepoxide; its ``activate`` key has ``htpolynet``
derive the opened, active form it cures (see :ref:`pde_monomers`).
A 2:1 stoichiometric ratio (1600 DGE : 800 PAC) gives at most 3200 C–N
bonds at full conversion.

Reaction expansion via ``symmetry_equivalent_atoms``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

DGEBA has two chemically equivalent reactive carbons (C1, C2), two
equivalent stereo carbons (C3, C4), and two equivalent oxirane oxygens
(O1, O2); PACM has two equivalent amine nitrogens (N1, N2) and the two
carbons they're attached to (C1, C2).  Declaring these pairings via
``symmetry_equivalent_atoms`` tells ``htpolynet`` to **expand** each
user-supplied reaction into the full set of symmetry-equivalent
variants.  The two reactions in this YAML expand as follows:

* The single primary-to-secondary reaction ``PAC.N1 + DGE.C1`` expands
  into **four**: ``PAC.{N1,N2} × DGE.{C1,C2}``, with products
  ``PAC~N1-C1~DGE``, ``PAC~N1-C2~DGE``, ``PAC~N2-C1~DGE``,
  ``PAC~N2-C2~DGE``.
* Because each of those products is itself a reactant in the
  secondary-to-tertiary reaction, *that* reaction expands into **eight**
  variants — one per (primary-stage product) × (which DGEBA carbon
  reacts next).  See the diagnostic log at the start of a run for the
  full list.

So the user wrote 2 cure reactions and no cap reaction in the YAML;
``htpolynet`` writes the cap reaction from DGE's ``activate`` key and
produces 12 cure templates + 2 cap templates (one per DGEBA carbon).

Diastereomer expansion via ``stereocenters``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``stereocenters: [C3]`` (for DGE) and ``stereocenters: [C1]`` (for PAC)
look like a single chirality declaration each — but combined with the
symmetry-equivalence above, they expand:

* On DGEBA, declaring ``C3`` as chiral implicitly makes ``C4`` chiral
  too (they're symmetry-equivalent), giving 2 stereocenters →
  **4 stereoisomers**.  ``C1``/``C2`` are never chiral: each is a methyl
  in the active form and a CH\ :sub:`2` once it bonds to a nitrogen.
* On PACM, ``C1`` chirality plus the C1↔C2 symmetry pairing gives
  2 stereocenters → **4 diastereomers**.

``htpolynet`` builds the entire diastereomer pool at startup by flipping
stereocenters, then samples uniformly from the pool when placing
molecules into the initial liquid.  This guarantees the starting state
is racemic; polymerization cannot then introduce a net handedness as an
artifact.

This dance — 2 user reactions plus 1 generated cap → 12 cure templates + 2 cap templates,
and 1 + 1 stereocenter declarations → 4 + 4 stereoisomers, 6 of them beyond the two monomers as written —
explains why the diagnostic log for this example reports 22 molecules
detected (5 explicit + 6 implied by stereochemistry + 11 implied by
symmetry).

Now we can turn to actually :ref:`running the build <pde_run>`.
