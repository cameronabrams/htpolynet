"""mdp parsing: ';' starts a comment, as it does for grompp (htpolynet-sweep, 2026-12-02)."""
import logging

import pytest

from htpolynet.external.gromacs import (mdp_get, mdp_modify, mdp_to_dict,
                                        report_lincs_warnings)

COMMENTED = """; header comment
; ladder.csv comes from the .edr, so rho = f(T) = unaffected
; nstxout-compressed = 0 for this arm
integrator = md   ; leapfrog
dt = 0.002 ; 2 fs timestep
nsteps=1000
tc-grps = System

annealing-temp = 300 400 ; two points
"""


@pytest.fixture
def mdp(tmp_path):
    f = tmp_path / 'commented.mdp'
    f.write_text(COMMENTED)
    return str(f)


def test_inline_comments_leave_the_value(mdp):
    d = mdp_to_dict(mdp)
    assert d['dt'] == '0.002'
    assert d['integrator'] == 'md'
    assert d['nsteps'] == '1000'
    assert d['annealing-temp'] == '300 400'


def test_a_comment_holding_two_equals_signs_is_skipped(mdp):
    assert not any(k.startswith(';') or 'rho' in k for k in mdp_to_dict(mdp))


def test_a_commented_out_key_is_not_a_key(mdp):
    assert 'nstxout-compressed' not in mdp_to_dict(mdp)


def test_dt_reads_as_a_number(mdp):
    assert float(mdp_get(mdp, 'dt')) == 0.002


def test_a_value_holding_an_equals_sign_keeps_it(tmp_path):
    f = tmp_path / 'eq.mdp'
    f.write_text('define = -DPOSRES -DFLEX=1\n')
    assert mdp_to_dict(str(f))['define'] == '-DPOSRES -DFLEX=1'


def test_modify_round_trips_a_commented_file(mdp, tmp_path):
    out = str(tmp_path / 'out.mdp')
    mdp_modify(mdp, {'nsteps': 50, 'ref_t': 400}, new_filename=out)
    d = mdp_to_dict(out)
    assert d['nsteps'] == '50' and d['ref_t'] == '400' and d['dt'] == '0.002'
    assert 'nstxout-compressed' not in d


def test_lincs_warnings_are_counted_and_reported(tmp_path, caplog):
    log = tmp_path / 'md.log'
    log.write_text('Step 10, time 0.02 (ps)  LINCS WARNING\nrelative constraint deviation\n'
                   'Step 11, time 0.022 (ps)  LINCS WARNING\n')
    with caplog.at_level(logging.WARNING, logger='htpolynet.external.gromacs'):
        assert report_lincs_warnings(str(log)) == 2
    assert '2 LINCS warning(s)' in caplog.text


def test_lincs_warnings_are_counted_from_stderr(tmp_path, caplog):
    # GROMACS 2025.4 writes LINCS WARNING to stderr only; the .log never has it
    log = tmp_path / 'md.log'
    log.write_text('Finished mdrun\n')
    err = ('\nStep 10, time 0.02 (ps)  LINCS WARNING\nrelative constraint deviation after LINCS:\n'
           'rms 0.1, max 0.5 (between atoms 1 and 2)\n'
           '\nStep 11, time 0.022 (ps)  LINCS WARNING\n'
           'Step 12, time 0.024 (ps)  LINCS WARNING\n')
    with caplog.at_level(logging.WARNING, logger='htpolynet.external.gromacs'):
        assert report_lincs_warnings(str(log), err) == 3
        assert report_lincs_warnings(str(tmp_path / 'absent.log'), err) == 3
    assert '3 LINCS warning(s)' in caplog.text


def test_a_clean_or_missing_log_reports_nothing(tmp_path, caplog):
    log = tmp_path / 'md.log'
    log.write_text('Finished mdrun\n')
    with caplog.at_level(logging.WARNING, logger='htpolynet.external.gromacs'):
        assert report_lincs_warnings(str(log)) == 0
        assert report_lincs_warnings(str(tmp_path / 'absent.log')) == 0
    assert caplog.text == ''


def test_a_failed_command_hands_back_its_stderr():
    # grompp_and_mdrun counts LINCS warnings from this when mdrun crashes
    import subprocess
    from htpolynet.external.command import run
    try:
        run("echo 'Step 1, time 0.002 (ps)  LINCS WARNING' >&2; exit 3")
    except subprocess.SubprocessError as e:
        assert 'LINCS WARNING' in e.stderr
    else:
        raise AssertionError('run() did not raise')
