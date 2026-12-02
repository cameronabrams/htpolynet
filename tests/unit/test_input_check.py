"""input-check searches -lib, the user cache and the bundled library, and names what it misses."""
import os
import shutil
import types
from importlib import resources

import yaml

from htpolynet.utils.inputcheck import find_structure, input_check, molecule_roots

STY = str(resources.files('htpolynet.resources').joinpath('molecules/inputs/STY.mol2'))


def put(root, name):
    d = os.path.join(root, 'molecules', 'inputs')
    os.makedirs(d, exist_ok=True)
    shutil.copy(STY, os.path.join(d, f'{name}.mol2'))


def test_lib_then_cache_then_bundled(tmp_path, monkeypatch):
    lib, cache = tmp_path / 'mylib', tmp_path / 'cache'
    monkeypatch.setenv('HTPOLYNET_CACHE', str(cache))
    put(str(lib), 'AAA')
    put(str(cache), 'BBB')
    roots = molecule_roots(str(lib))
    assert find_structure('AAA', roots)[1].startswith(str(lib))
    assert find_structure('BBB', roots)[1].startswith(str(cache))
    assert find_structure('STY', roots)[0] == 'mol2'          # bundled
    assert find_structure('NOPE', roots) == (None, None)


def test_the_total_counts_every_found_constituent_and_names_the_missing(tmp_path, monkeypatch, capsys):
    lib, cache = tmp_path / 'mylib', tmp_path / 'cache'
    monkeypatch.setenv('HTPOLYNET_CACHE', str(cache))
    monkeypatch.chdir(tmp_path)
    put(str(lib), 'AAA')
    put(str(cache), 'BBB')
    cfg = tmp_path / 'c.yaml'
    cfg.write_text(yaml.safe_dump({'Title': 't', 'constituents': {
        'AAA': {'count': 2}, 'BBB': {'count': 3}, 'NOPE': {'count': 1}}}))
    n = input_check(types.SimpleNamespace(config=str(cfg), lib=str(lib)))
    out = capsys.readouterr().out
    assert n == 5 * 18                     # the bundled STY.mol2 has 18 atoms
    assert 'no structure found for NOPE' in out
