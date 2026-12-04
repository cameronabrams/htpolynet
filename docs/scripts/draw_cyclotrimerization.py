"""Draws the cyanate ester example's cure reaction, cyclotrimerization.

Writes ``docs/source/example-tutorials/6-cyanate-ester/pics/cyclotrimerization.png``:
three aryl cyanates closing into a 1,3,5-triazine, with the ring atoms labeled by
the keys the ``cyclotrimerize`` reaction in ``6-cyanate-ester.yaml`` uses
(``N1`` ... ``C3``).  Atoms are shaded by the reactant they came from, so the three
unshaded bonds in the product are the three bonds the reaction forms.

Run from the repository root if that reaction's atom keys change:

    uv run python docs/scripts/draw_cyclotrimerization.py
"""
from pathlib import Path

from rdkit.Chem import rdChemReactions
from rdkit.Chem.Draw import rdMolDraw2D

REPO = Path(__file__).resolve().parents[2]
OUT = REPO / 'docs' / 'source' / 'example-tutorials' / '6-cyanate-ester' / 'pics' / 'cyclotrimerization.png'

# map numbers -> the reaction's atom keys; O (10-12) and Ar (7-9) are mapped only
# so that they are shaded with their reactant
KEYS = {1: 'N1', 2: 'C1', 3: 'N2', 4: 'C2', 5: 'N3', 6: 'C3'}
SMILES = ('[*:7][O:10][C:2]#[N:1].[*:8][O:11][C:4]#[N:3].[*:9][O:12][C:6]#[N:5]>>'
          '[*:7][O:10][C:2]1=[N:1][C:4]([O:11][*:8])=[N:3][C:6]([O:12][*:9])=[N:5]1')


def main():
    rxn = rdChemReactions.ReactionFromSmarts(SMILES, useSmiles=True)
    for mol in list(rxn.GetReactants()) + list(rxn.GetProducts()):
        for a in mol.GetAtoms():
            if a.GetAtomMapNum() in KEYS:
                a.SetProp('atomNote', KEYS[a.GetAtomMapNum()])
            if a.GetAtomicNum() == 0:
                a.SetProp('_displayLabel', 'Ar')
    d = rdMolDraw2D.MolDraw2DCairo(1300, 380)
    opts = d.drawOptions()
    opts.includeAtomTags = False
    opts.annotationFontScale = 0.8
    opts.fixedBondLength = 40
    d.DrawReaction(rxn, highlightByReactant=True)
    d.FinishDrawing()
    OUT.write_bytes(d.GetDrawingText())
    print(OUT.relative_to(REPO))


if __name__ == '__main__':
    main()
