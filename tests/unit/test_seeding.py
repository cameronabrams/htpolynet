"""One seed per build (Cameron, 2026-12-02: "yes, let's implement the seed -- that is a big oversight")."""
import logging
import os
import types

import pytest
import yaml

from htpolynet.core import seeding
from htpolynet.core.configuration import Configuration
from htpolynet.core.runtime import Runtime
from htpolynet.external import gromacs
from htpolynet.external.gromacs import insert_molecules, mdp_to_dict, seeded_mdp
from htpolynet.external.slurm import _build_run_cmd


@pytest.fixture(autouse=True)
def fresh():
    seeding.reset()
    yield
    seeding.reset()


def draws(s):
    seeding.set_seed(s)
    return ([seeding.gmx_seed('insert-molecules') for _ in range(3)],
            seeding.sample('conformers', list('abcdefgh'), 3),
            [seeding.rng('bond-search').random() for _ in range(3)],
            [seeding.gmx_seed('gen-seed') for _ in range(3)])


class TestStreams:
    def test_the_same_seed_gives_the_same_draws(self):
        assert draws(12345) == draws(12345)

    def test_different_seeds_give_different_draws(self):
        assert draws(12345) != draws(12346)

    def test_one_stream_does_not_shift_another(self):
        seeding.set_seed(7)
        alone = seeding.gmx_seed('insert-molecules')
        seeding.set_seed(7)
        seeding.sample('conformers', list(range(100)), 50)
        [seeding.rng('bond-search').random() for _ in range(1000)]
        assert seeding.gmx_seed('insert-molecules') == alone

    def test_no_seed_draws_one_and_logs_it(self, caplog):
        with caplog.at_level(logging.INFO, logger='htpolynet.core.seeding'):
            s = seeding.seed()
        assert 1 <= s <= seeding.MAX_SEED
        assert seeding.source() == 'drawn'
        assert f'Seed: {s} (drawn)' in caplog.text

    def test_two_drawn_seeds_differ(self):
        assert seeding.draw_seed() != seeding.draw_seed()

    def test_gromacs_seeds_are_positive_int32(self):
        seeding.set_seed(1)
        got = [seeding.gmx_seed('gen-seed') for _ in range(1000)]
        assert all(isinstance(x, int) and 1 <= x <= 2**31 - 1 for x in got)

    def test_sample_keeps_population_order_and_is_distinct(self):
        seeding.set_seed(3)
        got = seeding.sample('conformers', list(range(20)), 7)
        assert got == sorted(got) and len(set(got)) == 7

    @pytest.mark.parametrize('bad', [0, -1, 2**31, 1.5, '12', True])
    def test_a_bad_seed_is_refused(self, bad):
        with pytest.raises(ValueError):
            seeding.set_seed(bad)

    def test_an_unknown_stream_is_refused(self):
        with pytest.raises(KeyError):
            seeding.rng('nope')


class TestSeededMdp:
    def write(self, tmp_path, text):
        f = tmp_path / 'stage.mdp'
        f.write_text(text)
        return str(f)

    def test_a_velocity_generating_mdp_gets_a_seed_in_a_copy(self, tmp_path):
        src = self.write(tmp_path, 'gen-vel = yes\ngen-seed = -1\ndt = 0.002\n')
        seeding.set_seed(11)
        out = seeded_mdp(src, str(tmp_path / 'x-seeded.mdp'))
        assert out != src
        d = mdp_to_dict(out)
        assert 1 <= int(d['gen-seed']) and d['dt'] == '0.002'
        assert mdp_to_dict(src)['gen-seed'] == '-1'   # the shared mdp is untouched

    def test_reusing_one_mdp_gives_each_stage_its_own_seed(self, tmp_path):
        src = self.write(tmp_path, 'gen_vel = yes\n')
        seeding.set_seed(11)
        a = mdp_to_dict(seeded_mdp(src, str(tmp_path / 'a.mdp')))['gen-seed']
        b = mdp_to_dict(seeded_mdp(src, str(tmp_path / 'b.mdp')))['gen-seed']
        assert a != b

    def test_an_explicit_gen_seed_is_kept(self, tmp_path):
        src = self.write(tmp_path, 'gen-vel = yes\ngen_seed = 4242\n')
        assert seeded_mdp(src, str(tmp_path / 'x.mdp')) == src

    def test_no_velocity_generation_no_seed(self, tmp_path):
        src = self.write(tmp_path, 'gen-vel = no\n')
        assert seeded_mdp(src, str(tmp_path / 'x.mdp')) == src
        assert not os.path.exists(tmp_path / 'x.mdp')


class TestInsertMolecules:
    def test_each_insertion_passes_its_own_seed(self, tmp_path, monkeypatch, caplog):
        cmds = []

        def fake_run(cmd, **kw):
            cmds.append(cmd)
            n = int(cmd.split('-nmol ')[1].split()[0])
            open(f'{tmp_path}/box.gro', 'w').close()
            return f'Added {n} molecules', ''
        monkeypatch.setattr(gromacs, 'run', fake_run)
        seeding.set_seed(99)
        with caplog.at_level(logging.INFO, logger='htpolynet.external.gromacs'):
            insert_molecules({'A': 3, 'B': 2}, 5.0, f'{tmp_path}/box', inputs_dir=str(tmp_path))
        seeds = [int(c.split('-seed ')[1].split()[0]) for c in cmds]
        assert len(seeds) == 2 and seeds[0] != seeds[1] and all(s > 0 for s in seeds)
        assert f'3 A, seed {seeds[0]}' in caplog.text
        seeding.set_seed(99)
        assert seeds[0] == seeding.gmx_seed('insert-molecules')


class TestWhereTheSeedComesFrom:
    def runtime(self, tmp_path, monkeypatch, cfg_seed=None, restart=False):
        monkeypatch.setattr('htpolynet.core.runtime.pfs.proj', lambda: str(tmp_path))
        rt = Runtime.__new__(Runtime)
        rt.cfgfile = 'build.yaml'
        rt.cfg = types.SimpleNamespace(seed=cfg_seed)
        rt.restart = restart
        return rt

    def recorded(self, tmp_path):
        return int((tmp_path / 'seed.txt').read_text().split()[0])

    def test_the_command_line_beats_the_config(self, tmp_path, monkeypatch):
        self.runtime(tmp_path, monkeypatch, cfg_seed=5)._set_seed(6)
        assert seeding.seed() == 6 and self.recorded(tmp_path) == 6
        assert seeding.source() == '--seed'

    def test_the_config_seed_is_used(self, tmp_path, monkeypatch):
        self.runtime(tmp_path, monkeypatch, cfg_seed=5)._set_seed()
        assert seeding.seed() == 5 and self.recorded(tmp_path) == 5

    def test_with_neither_a_seed_is_drawn_and_recorded(self, tmp_path, monkeypatch):
        self.runtime(tmp_path, monkeypatch)._set_seed()
        assert seeding.source() == 'drawn'
        assert self.recorded(tmp_path) == seeding.seed()
        assert 'drawn' in (tmp_path / 'seed.txt').read_text()

    def test_a_restart_reuses_the_recorded_seed(self, tmp_path, monkeypatch):
        (tmp_path / 'seed.txt').write_text('31337\n# drawn\n')
        self.runtime(tmp_path, monkeypatch, restart=True)._set_seed()
        assert seeding.seed() == 31337

    def test_a_fresh_run_ignores_a_stale_seed_file(self, tmp_path, monkeypatch):
        (tmp_path / 'seed.txt').write_text('31337\n')
        self.runtime(tmp_path, monkeypatch)._set_seed()
        assert seeding.source() == 'drawn'


def test_the_config_reads_seed(tmp_path):
    p = tmp_path / 'c.yaml'
    p.write_text(yaml.safe_dump({'Title': 't', 'seed': 2024}))
    assert Configuration.read(str(p)).seed == 2024


def test_the_config_defaults_to_no_seed(tmp_path):
    p = tmp_path / 'c.yaml'
    p.write_text(yaml.safe_dump({'Title': 't'}))
    assert Configuration.read(str(p)).seed is None


def test_the_slurm_script_passes_a_seed_only_when_given():
    assert '--seed 17' in _build_run_cmd('c.yaml', {'seed': 17})
    assert '--seed' not in _build_run_cmd('c.yaml', {'seed': None})
