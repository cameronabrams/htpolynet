"""Cure stage records honor ps, nstages works without increment, repeat is flagged."""
import logging

import pytest

from htpolynet.cure.curecontroller import attenuation_stage_count
from htpolynet.external.gromacs import stage_nsteps


@pytest.fixture
def mdp(tmp_path):
    f = tmp_path / 'relax-nvt.mdp'
    f.write_text('dt = 0.001 ; 1 fs\n')
    return str(f)


def test_ps_is_converted_with_the_mdp_timestep(mdp):
    assert stage_nsteps({'ensemble': 'nvt', 'ps': 2.5}, mdp) == 2500


def test_nsteps_wins(mdp):
    assert stage_nsteps({'ensemble': 'nvt', 'ps': 2.5, 'nsteps': 10}, mdp) == 10


def test_neither_is_an_error_unless_there_is_a_default(mdp):
    with pytest.raises(ValueError, match='neither nsteps nor ps'):
        stage_nsteps({'ensemble': 'nvt'}, mdp)
    assert stage_nsteps({'ensemble': 'nvt'}, mdp, default=1000) == 1000


def test_repeat_is_ignored_out_loud(mdp, caplog):
    with caplog.at_level(logging.WARNING, logger='htpolynet.external.gromacs'):
        stage_nsteps({'ensemble': 'nvt', 'nsteps': 5, 'repeat': 2}, mdp)
    assert 'repeat=2 is ignored' in caplog.text


def test_increment_sets_the_count_when_positive():
    assert attenuation_stage_count({'increment': 0.08, 'nstages': 6}, 0.5, 'relax') == 6
    assert attenuation_stage_count({'increment': 0.1, 'nstages': 99}, 0.55, 'relax') == 5


def test_nstages_is_used_when_increment_is_zero():
    """It used to divide by the zero increment."""
    assert attenuation_stage_count({'increment': 0.0, 'nstages': 4}, 0.5, 'drag') == 4


def test_neither_is_refused():
    with pytest.raises(ValueError, match='CURE.drag'):
        attenuation_stage_count({'increment': 0.0, 'nstages': 0}, 0.5, 'drag')
