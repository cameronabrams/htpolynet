"""CURE.equilibrate and ring_cure.equilibrate: a user's ps is honored (a default nsteps used to win)."""
import yaml

from htpolynet.core.configuration import Configuration


def _read(tmp_path, cure):
    p = tmp_path / 'c.yaml'
    p.write_text(yaml.safe_dump({'Title': 't', 'CURE': cure}))
    return Configuration.read(str(p))


def test_a_ps_given_alone_is_not_shadowed_by_a_default_nsteps(tmp_path):
    eq = _read(tmp_path, {'equilibrate': {'ps': 20}}).cure['equilibrate']
    assert eq['ps'] == 20
    assert 'nsteps' not in eq


def test_nsteps_given_alone_still_wins(tmp_path):
    eq = _read(tmp_path, {'equilibrate': {'nsteps': 1000}}).cure['equilibrate']
    assert eq['nsteps'] == 1000          # TopoCoord.equilibrate reads nsteps first


def test_the_default_is_100_ps(tmp_path):
    eq = _read(tmp_path, {}).cure['equilibrate']
    assert eq.get('ps') == 100 and 'nsteps' not in eq
