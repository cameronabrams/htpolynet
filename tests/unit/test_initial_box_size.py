"""densification: exactly one of initial_boxsize and initial_density, by presence."""
import numpy as np
import pytest
import yaml

from htpolynet.core.configuration import Configuration
from htpolynet.core.runtime import DEFAULT_INITIAL_DENSITY, Runtime, initial_box_size


def mass():
    return 1.0e-21   # kg


def test_a_boxsize_only_config_survives_the_schema_and_runtime_defaults(tmp_path):
    """The schema used to fill initial_density=200, so this config always failed 'both given'."""
    p = tmp_path / 'c.yaml'
    p.write_text(yaml.safe_dump({'Title': 't', 'densification': {'initial_boxsize': [5.0, 6.0, 7.0]}}))
    c = Configuration.read(str(p))
    rt = Runtime.__new__(Runtime)
    rt.cfg = c
    rt._apply_runtime_defaults()
    assert 'initial_density' not in c.densification
    assert list(initial_box_size(c.densification, mass)) == [5.0, 6.0, 7.0]


def test_a_single_number_is_a_cube():
    assert list(initial_box_size({'initial_boxsize': [4.0]}, mass)) == [4.0, 4.0, 4.0]


def test_both_given_is_refused():
    with pytest.raises(ValueError, match='not both'):
        initial_box_size({'initial_boxsize': [5.0, 5.0, 5.0], 'initial_density': 300.0}, mass)


def test_density_sizes_the_box():
    box = initial_box_size({'initial_density': 1000.0}, mass)
    assert np.allclose(box, (1.0e-21 / 1000.0)**(1 / 3) * 1e9)


def test_neither_falls_back_to_the_default_density():
    box = initial_box_size({}, mass)
    assert np.allclose(box, (1.0e-21 / DEFAULT_INITIAL_DENSITY)**(1 / 3) * 1e9)


def test_aspect_ratio_stretches_at_constant_volume():
    box = initial_box_size({'initial_density': 1000.0, 'aspect_ratio': [1.0, 1.0, 4.0]}, mass)
    assert np.isclose(np.prod(box), 1.0e-21 / 1000.0 * 1e27)
    assert np.isclose(box[2] / box[0], 4.0)


def test_a_bad_aspect_ratio_is_refused():
    with pytest.raises(ValueError, match='aspect_ratio'):
        initial_box_size({'initial_density': 1000.0, 'aspect_ratio': [2.0, 1.0, 1.0]}, mass)
