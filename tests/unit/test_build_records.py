"""What a build and the analysis subcommands leave behind: the project's own log and
config, a results summary, logs for postsim/analyze/plots, and --version.
Also three small fixes from the 2026-12-02 audit."""
import logging
import os
import types
from unittest import mock

import numpy as np
import pandas as pd
import pytest
import yaml

from htpolynet import HTPOLYNET_VERSION
from htpolynet.cli import _build_parser
from htpolynet.core import projectfilesystem as pfs
from htpolynet.core import seeding
from htpolynet.core.runtime import Runtime
from htpolynet.cure.curecontroller import CureController
from htpolynet.utils.logsetup import attach_project_log, keep_copy, setup_logging


@pytest.fixture
def clean_root_logger():
    """setup_logging configures the root logger; put it back afterwards.

    The handlers are cleared by a call inside the test, because pytest adds its own
    capture handler to the root logger after fixtures run, and basicConfig does
    nothing to a root logger that already has a handler.
    """
    root = logging.getLogger('')
    saved_handlers, saved_level = root.handlers[:], root.level
    def clear():
        root.handlers = []
        return root
    yield clear
    for h in root.handlers:
        if h not in saved_handlers:
            h.close()
    root.handlers = saved_handlers
    root.setLevel(saved_level)


# --- the project's own log -------------------------------------------------

def test_the_project_log_holds_everything_from_before_the_project_existed(tmp_path, clean_root_logger):
    root = clean_root_logger()
    base = tmp_path / 'base.log'
    setup_logging('debug', diag=str(base), no_banner=True, hold_for_project=True)
    log = logging.getLogger('htpolynet.test')
    log.debug('before the project directory exists')
    (tmp_path / 'proj-0').mkdir()
    fh = attach_project_log(str(tmp_path / 'proj-0' / 'base.log'))
    log.info('after it exists')
    fh.flush()
    proj = (tmp_path / 'proj-0' / 'base.log').read_text()
    assert 'before the project directory exists' in proj and 'after it exists' in proj
    assert proj.index('before') < proj.index('after')
    for h in root.handlers:
        h.flush()
    assert 'after it exists' in base.read_text()   # the base-directory log is unchanged


def test_a_restart_backs_up_the_projects_earlier_log(tmp_path, clean_root_logger):
    root = clean_root_logger()
    (tmp_path / 'proj-0').mkdir()
    old = tmp_path / 'proj-0' / 'run.log'
    old.write_text('the first run\n')
    setup_logging('info', diag=str(tmp_path / 'run.log'), no_banner=True, hold_for_project=True)
    attach_project_log(str(old))
    assert (tmp_path / 'proj-0' / '#1#run.log').read_text() == 'the first run\n'


def test_without_hold_there_is_nothing_to_attach(tmp_path, clean_root_logger):
    root = clean_root_logger()
    setup_logging('info', diag=str(tmp_path / 'a.log'), no_banner=True)
    assert attach_project_log(str(tmp_path / 'b.log')) is None
    assert not (tmp_path / 'b.log').exists()


def test_a_log_in_another_directory_is_backed_up_beside_itself(tmp_path, clean_root_logger):
    """The backup name used to be '#1#' + the whole path, which fails for any path with a directory."""
    root = clean_root_logger()
    d = tmp_path / 'logs'
    d.mkdir()
    (d / 'x.log').write_text('earlier\n')
    setup_logging('info', diag=str(d / 'x.log'), no_banner=True)
    assert (d / '#1#x.log').read_text() == 'earlier\n'


# --- the project's own config ----------------------------------------------

def test_the_config_is_copied_and_a_changed_one_backs_up_the_old(tmp_path):
    cfg = tmp_path / 'build.yaml'
    proj = tmp_path / 'proj-0'
    proj.mkdir()
    cfg.write_text('a: 1\n')
    assert keep_copy(str(cfg), str(proj)) == str(proj / 'build.yaml')
    assert (proj / 'build.yaml').read_text() == 'a: 1\n'
    keep_copy(str(cfg), str(proj))                       # unchanged: no backup
    assert not (proj / '#1#build.yaml').exists()
    cfg.write_text('a: 2\n')
    keep_copy(str(cfg), str(proj))
    assert (proj / 'build.yaml').read_text() == 'a: 2\n'
    assert (proj / '#1#build.yaml').read_text() == 'a: 1\n'


def test_a_missing_config_is_not_copied(tmp_path):
    assert keep_copy(str(tmp_path / 'nope.yaml'), str(tmp_path)) is None


# --- proj-N numbering --------------------------------------------------------

def test_a_project_number_taken_after_the_scan_is_skipped(tmp_path):
    """Two runs started together both see proj-0 free; mkdir decides, and the loser moves on."""
    real_mkdir = os.mkdir
    def racing_mkdir(path, *a, **k):
        if path == 'proj-0' and not os.path.exists(tmp_path / 'proj-0'):
            real_mkdir(tmp_path / 'proj-0')          # the other run wins
        return real_mkdir(path, *a, **k)
    cwd = os.getcwd()
    try:
        with mock.patch('htpolynet.core.projectfilesystem.os.mkdir', side_effect=racing_mkdir):
            p = pfs.ProjectFileSystem(root=str(tmp_path), topdirs=[])
    finally:
        os.chdir(cwd)
    assert os.path.basename(p.projPath) == 'proj-1'


# --- the command line --------------------------------------------------------

def test_version_prints_and_exits(capsys):
    with pytest.raises(SystemExit) as e:
        _build_parser().parse_args(['--version'])
    assert e.value.code == 0
    assert capsys.readouterr().out.strip() == f'htpolynet {HTPOLYNET_VERSION}'


@pytest.mark.parametrize('sub', ['postsim', 'analyze'])
def test_postsim_and_analyze_take_a_log_file(sub):
    a = _build_parser().parse_args([sub, '-cfg', 'x.yaml', '-proj', 'proj-0', '-diag', 'mine.log'])
    assert a.diag == 'mine.log'
    assert _build_parser().parse_args([sub, '-cfg', 'x.yaml', '-proj', 'proj-0']).diag is None


def test_plots_has_a_log_file_by_default():
    a = _build_parser().parse_args(['plots', 'post', '--cfg', 'x.yaml', '--proj', 'proj-0'])
    assert a.logfile == 'htpolynet_plots_diagnostics.log'


# --- summary.yaml -----------------------------------------------------------

def fake_runtime(tmp_path, cum=60, failed=False):
    rt = Runtime.__new__(Runtime)
    rt.cfgfile = 'configs/build.yaml'
    box = np.diag([4.0, 5.0, 6.0])
    topo = types.SimpleNamespace(
        total_mass=lambda units='gromacs': 7.2e-23,               # kg
        molecule_charges=lambda: [(90, 0.0), (6, 0.5), (4, -0.5)])
    coords = types.SimpleNamespace(box=box, A=pd.DataFrame({'globalIdx': range(100)}))
    rt.TopoCoord = types.SimpleNamespace(Coordinates=coords, Topology=topo)
    cc = CureController({'controls': {'max_iterations': 12, 'desired_conversion': 0.9}})
    st = cc.state
    st.max_nxlinkbonds, st.desired_nxlinkbonds, st.cum_nxlinkbonds = 100, 90, cum
    st.iter, st.current_radius = 12, 1.25
    cc.search_failed = failed
    rt.cc = cc
    rt.reactions = []
    return rt


def test_the_summary_says_what_the_build_produced(tmp_path):
    seeding.set_seed(4242, source='--seed')
    rt = fake_runtime(tmp_path)
    f = tmp_path / 'summary.yaml'
    rt._write_summary(str(f))
    s = yaml.safe_load(f.read_text())
    assert s['htpolynet_version'] == HTPOLYNET_VERSION
    assert s['config'] == 'build.yaml'
    assert (s['seed'], s['seed_source']) == (4242, '--seed')
    sysd = s['system']
    assert sysd['atoms'] == 100 and sysd['molecules'] == 3
    assert sysd['largest_molecule_atoms'] == 90 and sysd['largest_molecule_fraction'] == 0.9
    assert sysd['net_charge'] == 0.0
    assert sysd['box_nm'] == [4.0, 5.0, 6.0]
    assert sysd['density_kg_m3'] == pytest.approx(7.2e-23 / (120.0e-27), abs=0.1)
    cure = s['cure']
    assert (cure['bonds'], cure['target_bonds'], cure['max_bonds']) == (60, 90, 100)
    assert cure['conversion'] == 0.6 and cure['desired_conversion'] == 0.9
    assert cure['reached_target'] is False
    assert 'max_iterations (12)' in cure['shortfall']
    assert 'ring_cure' not in s


def test_a_cure_that_reached_its_target_has_no_shortfall(tmp_path):
    rt = fake_runtime(tmp_path, cum=90)
    rt._write_summary(str(tmp_path / 's.yaml'))
    cure = yaml.safe_load((tmp_path / 's.yaml').read_text())['cure']
    assert cure['reached_target'] is True and cure['shortfall'] is None


def test_a_summary_failure_warns_and_does_not_end_the_build(tmp_path, caplog):
    rt = fake_runtime(tmp_path)
    rt.TopoCoord.Coordinates.box = None
    with caplog.at_level(logging.WARNING):
        rt._write_summary(str(tmp_path / 's.yaml'))
    assert 'Could not write' in caplog.text


# --- three small fixes ---------------------------------------------------------

def test_gromacs_distance_keeps_an_existing_column_of_the_name_it_writes():
    """It looked for a column called 'r' whatever new_column_name said, so asking for
    'd' recomputed (or, with an 'r' column present, skipped) the wrong thing."""
    from htpolynet.external import gromacs
    idf = pd.DataFrame({'ai': [1], 'aj': [2], 'd': [0.3]})
    with mock.patch.object(gromacs, 'run') as run:
        out = gromacs.gromacs_distance(idf, 'x.gro', new_column_name='d')
    run.assert_not_called()
    assert list(out['d']) == [0.3]


def test_postsim_density_evolution_appends_the_directory_name(tmp_path):
    from htpolynet.analysis.utils import postsim_density_evolution
    for stage in ('anneal', 'equilibrate'):
        d = tmp_path / 'postsim' / stage
        d.mkdir(parents=True)
        pd.DataFrame({'time(ps)': [0.0, 1.0], 'Density': [1.0, 2.0]}).to_csv(d / f'{stage}.csv', index=False)
    df = postsim_density_evolution(str(tmp_path), append_dirname=True)
    assert all(c.endswith(f'-{tmp_path}') for c in df.columns)


def test_type_consistency_check_reports_the_type_it_was_asked_about():
    """It reported dihedraltypes func 4 whatever typename and funcidx it was given."""
    calls = []
    class Topo:
        def report_duplicate_types(self, other, typename='', funcidx=4):
            return [('c', 'c')]
        def report_type(self, t, typename='', funcidx=-1):
            calls.append((typename, funcidx))
            return [funcidx, 0.1, 1000.0 if len(calls) == 1 else 2000.0]
        def reset_type(self, typename, t, values):
            calls.append(('reset', typename, tuple(values)))
    rt = Runtime.__new__(Runtime)
    rt.molecules = {m: types.SimpleNamespace(TopoCoord=types.SimpleNamespace(Topology=Topo())) for m in 'AB'}
    with mock.patch('htpolynet.core.runtime.select_topology_type_option', side_effect=lambda o, n, rule: o[-1]):
        rt._type_consistency_check(typename='bondtypes', funcidx=1)
    assert calls[:2] == [('bondtypes', 1), ('bondtypes', 1)]
    assert calls[2][:2] == ('reset', 'bondtypes')


def test_run_leaves_its_log_and_config_in_the_project(tmp_path, clean_root_logger):
    """cli.run with the build itself mocked out: proj-0 gets the config and a log
    that starts at the banner, before the project directory existed."""
    from htpolynet import cli
    root = clean_root_logger()
    (tmp_path / 'build.yaml').write_text('Title: test\n')
    args = _build_parser().parse_args(['run', 'build.yaml'])
    cwd = os.getcwd()
    os.chdir(tmp_path)
    try:
        with mock.patch.object(cli, 'Runtime') as R, mock.patch.object(cli.software, 'sw_setup'), \
             mock.patch.object(cli.software, 'to_string', return_value='software'):
            cli.run(args)
        R.assert_called_once()
    finally:
        os.chdir(cwd)
    for h in root.handlers:
        h.flush()
    assert (tmp_path / 'proj-0' / 'build.yaml').read_text() == 'Title: test\n'
    projlog = (tmp_path / 'proj-0' / 'htpolynet_runtime_diagnostics.log').read_text()
    baselog = (tmp_path / 'htpolynet_runtime_diagnostics.log').read_text()
    assert 'htpolynet runtime begins' in projlog and 'htpolynet runtime ends' in projlog
    assert 'New project in' in projlog
    assert projlog.count('\n') == baselog.count('\n')


# --- run --strict-cure ---------------------------------------------------------

@pytest.mark.parametrize('strict,short,code', [
    (True, ['The cure stopped short'], 3),
    (True, [], None),
    (False, ['The cure stopped short'], None),
])
def test_strict_cure_exits_3_only_when_asked_and_short(tmp_path, clean_root_logger, strict, short, code):
    from htpolynet import cli
    clean_root_logger()
    (tmp_path / 'build.yaml').write_text('Title: test\n')
    argv = ['run', 'build.yaml'] + (['--strict-cure'] if strict else [])
    args = _build_parser().parse_args(argv)
    cwd = os.getcwd()
    os.chdir(tmp_path)
    try:
        with mock.patch.object(cli, 'Runtime') as R, mock.patch.object(cli.software, 'sw_setup'), \
             mock.patch.object(cli.software, 'to_string', return_value='software'):
            R.return_value.cure_shortfalls.return_value = short
            if code is None:
                cli.run(args)
            else:
                with pytest.raises(SystemExit) as e:
                    cli.run(args)
                assert e.value.code == code
        R.return_value.do_workflow.assert_called_once()   # outputs come first
    finally:
        os.chdir(cwd)


def test_strict_cure_reaches_the_slurm_script():
    from htpolynet.external.slurm import _build_run_cmd
    assert '--strict-cure' in _build_run_cmd('c.yaml', {'strict_cure': True})


def test_cure_shortfalls_names_a_short_ring_cure(tmp_path):
    rt = fake_runtime(tmp_path, cum=90)
    rt._ring_state = (types.SimpleNamespace(rings=10, conversion=0.5), 0.95)
    short = rt.cure_shortfalls()
    assert len(short) == 1 and 'ring cure' in short[0] and '0.500 against 0.950' in short[0]
