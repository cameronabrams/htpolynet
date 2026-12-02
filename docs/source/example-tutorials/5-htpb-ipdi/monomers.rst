.. _htpb_monomers:

Monomers
--------

Six constituents:

* Four small **building blocks** (SMILES-defined):

  * ``OB`` — 1-butene
  * ``TB`` — trans-2-butene
  * ``TBO`` — 1-hydroxy-trans-2-butene (the chain terminator)
  * ``IPD`` — isophorone diisocyanate, written as the real
    diisocyanate; htpolynet derives its urethane-active form

* Two long-chain **assembled monomers** (built from the small blocks
  by param- and build-stage reactions):

  * ``DHT`` — linear HTPB chain
  * ``THT`` — three-arm branched HTPB chain

Every small constituent is written as the real molecule.  Only ``IPD``
needs an ``activate`` key: the butene units already carry the
hydrogens that chain extension removes, and ``TBO``'s hydroxyl is
already in the form the urethane cure consumes.

OB: 1-butene
^^^^^^^^^^^^

.. figure:: pics/monomers/OB.png
   :align: center
   :width: 300px

   OB as the configuration writes it.  Reactive atoms are highlighted and labeled with their ``reactive_atoms`` names; it needs no ``activate``.

A four-carbon vinyl monomer; the vinyl C=C provides the bond-forming
site for chain extension.

.. code-block:: yaml

   OB:
     smiles: "[CH2:1]=[CH:2][CH2:3][CH3:4]"
     reactive_atoms: {1: C1, 2: C2, 3: C3, 4: C4}

All four carbons are named explicitly because the chain-assembly
reactions reference both ``C3`` (in the ``OBT`` dimer) and ``C4``
(propagated through ``OB3``).  ``OB`` acts as the chain initiator on
each HTPB chain — the chain assembly grows out of one ``OB`` per
chain plus a long tail of ``TB`` segments and a ``TBO`` end-cap.

TB: trans-2-butene
^^^^^^^^^^^^^^^^^^

.. figure:: pics/monomers/TB.png
   :align: center
   :width: 300px

   TB as the configuration writes it.  Reactive atoms are highlighted and labeled with their ``reactive_atoms`` names; it needs no ``activate``.

The repeat unit.  HTPB chains are mostly polymerized trans-2-butene.

.. code-block:: yaml

   TB:
     smiles: "[CH3:1]/[CH:2]=[CH:3]/[CH3:4]"
     reactive_atoms: {1: C1, 2: C2, 3: C3, 4: C4}

``C1`` and ``C4`` are the two methyl carbons that lose a sacrificial H
to extend the chain; ``C2`` and ``C3`` are the internal vinyl carbons
that retain their double bond after extension.  In the assembled HTPB
chain, the conjugated C=C bonds remain — HTPB is famously elastomeric
because of this internal unsaturation.

TBO: 1-hydroxy-trans-2-butene
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. figure:: pics/monomers/TBO.png
   :align: center
   :width: 300px

   TBO as the configuration writes it.  Reactive atoms are highlighted and labeled with their ``reactive_atoms`` names; it needs no ``activate``.

The chain terminator: a 2-butene unit with one methyl replaced by a
hydroxymethyl.  Provides the reactive ``-OH`` group at the chain end
that bonds to IPDI during cure.

.. code-block:: yaml

   TBO:
     smiles: "[OH:5][CH2:1]/[CH:2]=[CH:3]/[CH3:4]"
     reactive_atoms: {1: C1, 2: C2, 3: C3, 4: C4, 5: O1}

``C4`` is the chain-extension site (bonds to a ``TB.C4`` during
build); ``O1`` is the cure site (bonds to an ``IPD.C1`` or
``IPD.C2`` during cure).  Each HTPB chain ends in a ``TBO`` residue
on each terminus, so linear ``DHT`` has 2 hydroxyls and branched
``THT`` has 3.

IPD: isophorone diisocyanate
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. figure:: pics/monomers/IPD.png
   :align: center

   IPD as the configuration writes it (left) and the active form ``htpolynet`` derives from its ``activate`` list (right).  Reactive atoms are highlighted and labeled with their ``reactive_atoms`` names.

`Isophorone diisocyanate
<https://en.wikipedia.org/wiki/Isophorone_diisocyanate>`_ is a
cyclohexyl ring carrying two non-equivalent ``-N=C=O`` isocyanate
groups.  The YAML writes it as it really is:

.. code-block:: yaml

   IPD:
     smiles: "CC1(C[N:12]=[C:2]=O)C[CH:3]([N:11]=[C:1]=O)CC(C)(C)C1"
     reactive_atoms: {1: C1, 2: C2, 3: C3}
     activate: [[12, 2], [11, 1]]
     stereocenters:
       - C3
     count: 250

htpolynet cures an active form in which each reactive carbon carries a
sacrificial H.  The ``activate`` key derives it: each pair names an
``N=C`` bond, which drops to a single bond while its N and C each gain a
hydrogen, turning each ``-N=C=O`` into the formamide ``-N(H)-C(H)=O``.
The N atoms carry labels (``:11``, ``:12``) only so ``activate`` can name
them; they are not in ``reactive_atoms``, so they keep their element
names, and no cap reaction is written for them.  An isocyanate the cure
leaves unreacted therefore stays a formamide, as it always has in this
example.  (Earlier versions of the example wrote the formamide form
directly; that still works and gives exactly the same structure.)

* ``C1, C2`` — the two formyl carbons.  Each loses its sacrificial H
  when forming a urethane bond with a ``TBO.O1``.  The two are
  distinguished because IPDI's chemistry makes the primary (``C1``,
  on the secondary carbon ``C3``) and secondary (``C2``, on the
  methylene of the ring substituent) isocyanates non-equivalent.  The
  YAML therefore declares ``urethane-1`` (TBO.O1 + IPD.C1) and
  ``urethane-2`` (TBO.O1 + IPD.C2) as two independent cure reactions
  — see :ref:`htpb_reactions`.
* ``C3`` — the ring stereocenter.  Declared in ``stereocenters:``
  so the initial liquid samples both diastereomers uniformly; the
  one user-declared center expands to a 2-isomer pool that htpolynet
  draws from when placing the 250 IPD molecules in the initial box.

DHT and THT: assembled HTPB chains
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``DHT`` (linear) and ``THT`` (three-arm branched) are not declared
with a SMILES.  htpolynet assembles them at runtime from the four
small constituents using a sequence of param- and build-stage
reactions, detailed on the :ref:`reactions page <htpb_reactions>`.
The constituent declarations only specify counts and conformer-
generation parameters:

.. code-block:: yaml

   DHT:
     count: 100
     conformers:
       count: 6
       generator:
         name: gromacs
         params:
           ensemble: nvt
           temperature: 900
           ps: 100
           pad: 10.0
   THT:
     count: 100
     conformers:
       count: 6
       ...

The ``conformers`` block tells htpolynet to generate **6 thermalized
conformers of each chain** at 900 K via GROMACS MD before placement, so
the initial liquid has chain-shape diversity rather than 100 copies of
a single rigid conformer.  That is 12 short MD runs in all, a
meaningful part of the setup time, but essential for getting a
plausible starting state of a polymer melt.

Once assembled, each ``DHT`` chain has 414 atoms and each ``THT``
chain has 615; with 250 IPDs of 38 atoms each, ``htpolynet
input-check 5-htpb-ipdi.yaml`` reports 112,400 atoms in the initial
system.

The next page walks through the :ref:`param/build/cure reactions
<htpb_reactions>` that assemble the chains and cure the urethane
network.
