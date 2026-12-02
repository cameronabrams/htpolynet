"""Top-level ncpu reaches the bond search; cutoff_pad says it does nothing."""
import logging

from htpolynet.core.configuration import Configuration
from htpolynet.core.runtime import prepare_cure_dict
from htpolynet.cure.curecontroller import CureController


def test_top_level_ncpu_is_the_bond_search_fallback():
    cure = prepare_cure_dict({'controls': {}}, {'ncpu': 3})
    assert CureController(cure).dicts['controls']['ncpu'] == 3


def test_cure_controls_ncpu_wins_over_top_level():
    cure = prepare_cure_dict({'controls': {'ncpu': 5}}, {'ncpu': 3})
    assert cure['controls']['ncpu'] == 5


def test_without_either_the_controller_default_stands():
    cure = prepare_cure_dict({}, {})
    assert 'ncpu' not in cure['controls']


def test_cutoff_pad_warns(caplog):
    with caplog.at_level(logging.WARNING):
        prepare_cure_dict({'relax': {'cutoff_pad': 0.3}}, {})
    assert 'cutoff_pad is not used' in caplog.text


def test_the_bundled_configs_do_not_warn(caplog, tmp_path):
    """The schema used to default cutoff_pad, so every config would have carried it."""
    cfg = tmp_path / 'c.yaml'
    cfg.write_text('constituents:\n  STY:\n    smiles: "c1ccccc1[CH:1]=[CH2:2]"\n    count: 10\n'
                   'CURE:\n  drag:\n    limit: 0.3\n  relax:\n    increment: 0.08\n')
    c = Configuration.read(str(cfg))
    with caplog.at_level(logging.WARNING):
        prepare_cure_dict(c.cure, c.basedict)
    assert 'cutoff_pad' not in caplog.text


def test_the_default_charge_model_is_bcc_everywhere(tmp_path):
    """The schema and runtime said gas while AMBERTOOLS_DEFAULTS said bcc."""
    from htpolynet.core.runtime import Runtime
    from htpolynet.external.ambertools import AMBERTOOLS_DEFAULTS
    cfg = tmp_path / 'c.yaml'
    cfg.write_text('constituents:\n  STY:\n    smiles: "c1ccccc1[CH:1]=[CH2:2]"\n    count: 10\n')
    c = Configuration.read(str(cfg))
    assert c.ambertools['charge_method'] == 'bcc'
    assert Runtime.runtime_defaults['ambertools']['charge_method'] == 'bcc'
    assert AMBERTOOLS_DEFAULTS['charge_method'] == 'bcc'
