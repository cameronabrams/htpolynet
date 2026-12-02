"""Draws each bundled example's monomers, as written and in their active forms.

For every constituent in ``src/htpolynet/resources/example_depot/<n>-*.yaml``
that carries a ``smiles``, writes
``docs/source/example-tutorials/<example>/pics/monomers/<NAME>.png``: the
monomer as the config writes it, with its reactive atoms labeled by their
``reactive_atoms`` names and highlighted, and, when the config has
``activate``, the active form htpolynet derives from it beside it (drawn by
:func:`htpolynet.external.smiles_input.activate_mol`, the function a build
uses).  Constituents a build assembles from reactions (no ``smiles``) are
skipped.

Run from the repository root whenever an example's constituents change:

    uv run python docs/scripts/draw_monomers.py
"""
import os
import sys
from pathlib import Path

import yaml
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D

from htpolynet.external.smiles_input import activate_mol

REPO = Path(__file__).resolve().parents[2]
DEPOT = REPO / 'src' / 'htpolynet' / 'resources' / 'example_depot'
TUTORIALS = REPO / 'docs' / 'source' / 'example-tutorials'
PANEL = (480, 380)
HIGHLIGHT = (0.55, 0.80, 1.0)


def _prepare(mol, names):
    """Labels mapped atoms with their config names, then drops the map numbers."""
    mol = Chem.Mol(mol)
    highlight = []
    for a in mol.GetAtoms():
        n = a.GetAtomMapNum()
        if n:
            if n in names:
                a.SetProp('atomNote', str(names[n]))
                # spell out the hydrogens: what activation adds is otherwise
                # invisible in a skeletal drawing
                nh = a.GetTotalNumHs()
                h = '' if nh == 0 else 'H' if nh == 1 else f'H<sub>{nh}</sub>'
                a.SetProp('_displayLabel', f'{a.GetSymbol()}{h}')
                highlight.append(a.GetIdx())
            a.SetAtomMapNum(0)
    AllChem.Compute2DCoords(mol)
    return mol, highlight


def draw(name, spec, out):
    """Writes one monomer's figure; returns the number of panels drawn."""
    names = {int(k): v for k, v in (spec.get('reactive_atoms') or {}).items()}
    written = Chem.MolFromSmiles(spec['smiles'])
    if written is None:
        raise ValueError(f'{name}: RDKit cannot parse {spec["smiles"]!r}')
    panels = [(written, f'{name} as written')]
    if spec.get('activate'):
        panels.append((activate_mol(name, spec['smiles'], spec['activate']),
                       f'{name} active form (derived)'))
    d = rdMolDraw2D.MolDraw2DCairo(PANEL[0] * len(panels), PANEL[1], PANEL[0], PANEL[1])
    opts = d.drawOptions()
    opts.legendFontSize = 18
    opts.annotationFontScale = 0.9
    opts.fixedBondLength = 32
    opts.setHighlightColour(HIGHLIGHT)
    mols, legends, hl = [], [], []
    for mol, legend in panels:
        m, h = _prepare(mol, names)
        mols.append(m)
        legends.append(legend)
        hl.append(h)
    # atoms only: a highlighted bond between two reactive atoms reads as a double bond
    d.DrawMolecules(mols, legends=legends, highlightAtoms=hl, highlightBonds=[[] for _ in mols])
    d.FinishDrawing()
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes(d.GetDrawingText())
    return len(panels)


def main():
    written = 0
    for cfg in sorted(DEPOT.glob('[0-9]-*.yaml')):
        tutorial = TUTORIALS / cfg.stem
        if not tutorial.is_dir():
            print(f'{cfg.name}: no tutorial directory {tutorial}; skipped', file=sys.stderr)
            continue
        constituents = yaml.safe_load(cfg.read_text()).get('constituents', {})
        for name, spec in constituents.items():
            if not isinstance(spec, dict) or not spec.get('smiles'):
                continue
            out = tutorial / 'pics' / 'monomers' / f'{name}.png'
            n = draw(name, spec, out)
            print(f'{os.path.relpath(out, REPO)} ({n} panel{"s" if n > 1 else ""})')
            written += 1
    print(f'{written} figures written')


if __name__ == '__main__':
    main()
