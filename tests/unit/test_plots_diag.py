"""

.. module:: test_plots_diag
   :synopsis: ``htpolynet plots diag`` reads both CURE and ring-cure diagnostic logs

.. moduleauthor: Cameron F. Abrams, <cfa22@drexel.edu>

"""
import os
import tempfile
import unittest

import pandas as pd

from htpolynet.analysis.plot import diagnostics_graphs

# verbatim lines from the example 6 reference build (6ca6406), trimmed to three iterations
RING_LOG = """\
2026-10-03 11:19:19,971 htpolynet.core.runtime.my_logger INFO>  Ring cure begins: 720 reactive BDC group(s), (('N1', 'C1'), ('N2', 'C2')), template BDC3
2026-10-03 11:28:39,000 htpolynet.cure.ringcontroller.record INFO> Iteration 1: 97 ring(s), 291 of 720 groups consumed (conversion 0.404)
2026-10-03 11:33:00,000 htpolynet.cure.ringcontroller.record INFO> Iteration 2: 30 ring(s), 381 of 720 groups consumed (conversion 0.529)
2026-10-03 12:14:25,420 htpolynet.cure.ringcontroller.record INFO> Iteration 3: 2 ring(s), 702 of 720 groups consumed (conversion 0.975)
"""

CURE_LOG = """\
2026-05-29 04:26:48,821 htpolynet.core.runtime.my_logger INFO> ********* Connect-Update-Relax-Equilibrate (CURE) begins **********
2026-05-29 04:29:10,323 htpolynet.cure.curecontroller.do_iter INFO> Iteration 1 current conversion 0.222 or 160 bonds
2026-05-29 04:31:10,323 htpolynet.cure.curecontroller.do_iter INFO> Iteration 2 current conversion 0.411 or 296 bonds
"""


class TestPlotsDiag(unittest.TestCase):
    def parse(self, text):
        with tempfile.TemporaryDirectory() as d:
            log = os.path.join(d, 'diagnostics.log')
            with open(log, 'w') as f:
                f.write(text)
            diagnostics_graphs([log], os.path.join(d, 'cure_info.png'))
            self.assertTrue(os.path.exists(os.path.join(d, 'cure_info.png')))
            return pd.read_csv(os.path.join(d, 'diagnostics.csv'), sep=' ')

    def test_ring_cure_log(self):
        df = self.parse(RING_LOG)
        self.assertEqual(df['iter'].tolist(), [0, 1, 2, 3])
        self.assertEqual(df['nbonds'].tolist(), [0, 291, 381, 702])
        self.assertEqual(df['conv'].tolist(), [0.0, 0.404, 0.529, 0.975])
        self.assertAlmostEqual(df['elapsed'].iloc[-1], (55 * 60 + 5.449) / 3600, places=4)

    def test_cure_log_still_parses(self):
        df = self.parse(CURE_LOG)
        self.assertEqual(df['iter'].tolist(), [0, 1, 2])
        self.assertEqual(df['nbonds'].tolist(), [0, 160, 296])

    def test_a_log_with_no_cure_says_so(self):
        with self.assertRaisesRegex(ValueError, 'no CURE or ring-cure progress lines'):
            self.parse('2026-05-29 04:26:48,821 htpolynet.core.runtime INFO> nothing here\n')


class TestIterationTicks(unittest.TestCase):
    """A long cure's iteration axis is thinned, a short one's is not."""

    def test_short_cure_labels_every_iteration(self):
        from htpolynet.analysis.plot import _iteration_ticks
        self.assertEqual(_iteration_ticks(18), list(range(19)))

    def test_long_cure_is_thinned(self):
        from htpolynet.analysis.plot import _iteration_ticks
        self.assertEqual(_iteration_ticks(36), list(range(0, 37, 2)))
        self.assertEqual(_iteration_ticks(150), list(range(0, 151, 10)))
        for n in (1, 19, 20, 21, 40, 99, 1000):
            t = _iteration_ticks(n)
            self.assertLessEqual(len(t), 20)
            self.assertEqual(t[0], 0)


class TestScatterLabels(unittest.TestCase):
    """postsim's scatter plots label the y axis, with units."""

    def test_axis_labels(self):
        from htpolynet.analysis.plot import _axis_label
        self.assertEqual(_axis_label('Density'), 'Density (kg/m$^3$)')
        self.assertEqual(_axis_label('Pres-XX-stress'), 'Pres-XX-stress (bar)')
        self.assertEqual(_axis_label('Box-X-strain'), 'Box-X-strain')
        self.assertEqual(_axis_label('time(ps)'), 'time(ps)')

    def test_single_column_gets_ylabel(self):
        import matplotlib.pyplot as plt
        from unittest import mock
        from htpolynet.analysis import plot
        df = pd.DataFrame({'time(ps)': [0.0, 1.0], 'Density': [870.0, 880.0]})
        with tempfile.TemporaryDirectory() as d, \
                mock.patch.object(plt, 'close') as close:
            plot.scatter(df, 'time(ps)', ['Density'], os.path.join(d, 'rho.png'))
            ax = close.call_args[0][0].axes[0]
            self.assertEqual(ax.get_ylabel(), 'Density (kg/m$^3$)')
            self.assertTrue(os.path.exists(os.path.join(d, 'rho.png')))


class TestHasBonds(unittest.TestCase):
    """plots build draws the nbonds axis only for a build that formed bonds."""

    def test_has_bonds(self):
        from htpolynet.analysis.plot import _has_bonds
        self.assertFalse(_has_bonds(pd.DataFrame({'nbonds': [0, 0, 0]})))
        self.assertFalse(_has_bonds(pd.DataFrame({'Density': [1.0]})))
        self.assertTrue(_has_bonds(pd.DataFrame({'nbonds': [0, 3, None]})))
