"""postsim/analyze configs spell the gmx flags `options`; they used to be dropped."""
import pytest

from htpolynet.external import software


@pytest.fixture
def prefs(monkeypatch):
    saved = (software.gmx, software.gmx_options, software.mdrun, software.mdrun_single_molecule)
    monkeypatch.setattr(software.subprocess, 'run',
                        lambda *a, **k: type('CP', (), {'returncode': 0})())
    monkeypatch.setattr(software, '_get_gmx_version', lambda: None)
    monkeypatch.setattr(software, '_enforce_gpu_consistency', lambda d: None)
    yield
    software.gmx, software.gmx_options, software.mdrun, software.mdrun_single_molecule = saved


def test_options_is_read_as_gmx_options(prefs):
    software.set_gmx_preferences({'gmx': 'gmx', 'options': '-quiet -nobackup'})
    assert software.gmx_options == '-quiet -nobackup'


def test_gmx_options_wins_over_options(prefs):
    software.set_gmx_preferences({'gmx': 'gmx', 'gmx_options': '-quiet', 'options': '-nobackup'})
    assert software.gmx_options == '-quiet'


def test_the_fallback_matches_the_schema_default(prefs):
    software.set_gmx_preferences({'gmx': 'gmx'})
    assert software.gmx_options == '-quiet -nobackup'
