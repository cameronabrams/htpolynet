"""The constituent macros must not shadow residue names in VMD selections."""
import os
import shutil
import subprocess
import tempfile
import unittest

from htpolynet.utils.vmd_viz import MACRO_PREFIX, write_macros_file

GRX = """globalIdx molecule_name molecule
1 STY 0
2 STY 0
3 STY 1
4 STY 1
"""


class TestMacroNames(unittest.TestCase):

    def _write(self, d):
        grx = os.path.join(d, 'x.grx')
        with open(grx, 'w') as f:
            f.write(GRX)
        out = os.path.join(d, 'x.viz.macros.tcl')
        self.assertTrue(write_macros_file(grx, out))
        with open(out) as f:
            return out, f.read()

    def test_every_macro_is_prefixed(self):
        with tempfile.TemporaryDirectory() as d:
            _, text = self._write(d)
        names = [l.split()[2] for l in text.splitlines() if l.startswith('atomselect macro')]
        self.assertEqual(names, [f'{MACRO_PREFIX}STY', f'{MACRO_PREFIX}STY_000', f'{MACRO_PREFIX}STY_001'])

    @unittest.skipUnless(shutil.which('vmd'), 'needs vmd')
    def test_resname_still_parses_in_vmd(self):
        with tempfile.TemporaryDirectory() as d:
            macros, _ = self._write(d)
            pdb = os.path.join(d, 'x.pdb')
            with open(pdb, 'w') as f:
                for i in range(4):
                    f.write(f'ATOM  {i+1:5d}  C{i+1}  STY     {i//2+1:2d}    {1.5*i:8.3f}   0.000   0.000  1.00  0.00           C\n')
                f.write('END\n')
            tcl = os.path.join(d, 't.tcl')
            with open(tcl, 'w') as f:
                f.write(f'mol new {pdb}\nsource {macros}\n'
                        f'puts "RES [[atomselect top "resname STY"] num]"\n'
                        f'puts "MAC [[atomselect top "{MACRO_PREFIX}STY_001"] num]"\nquit\n')
            out = subprocess.run(['vmd', '-dispdev', 'text', '-e', tcl],
                                 capture_output=True, text=True, timeout=120).stdout
        self.assertIn('RES 4', out)
        self.assertIn('MAC 2', out)
