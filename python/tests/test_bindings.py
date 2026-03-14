import tempfile
import numpy as np
import pytest

import cppnest


# ---------- Analysis bindings ----------

class TestAnalysis:
    def test_parse_energy_file(self):
        meta, energies, volumes = cppnest.parse_energy_file("test/data/dump/si.energies")
        assert meta.n_walkers == 600
        assert meta.n_cull == 1
        assert len(energies) > 0
        assert len(volumes) == len(energies)

    def test_analyser(self):
        meta, energies, volumes = cppnest.parse_energy_file("test/data/dump/si.energies")
        analyser = cppnest.Analyser(meta, energies, volumes)
        results = analyser.compute_temperature_range(0.1, 0.1, 5)
        assert len(results) == 5
        assert results[0].temperature == pytest.approx(0.1)
        assert np.isfinite(results[0].Helmholtz_F)
        assert np.isfinite(results[0].U)
        assert np.isfinite(results[0].Cvp)

    def test_metadata_manual(self):
        m = cppnest.Metadata()
        m.n_walkers = 100
        m.n_cull = 1
        m.n_extra_dof = 6
        m.flat_v_prior = False
        m.n_atoms = 2
        assert m.n_walkers == 100
        assert m.n_atoms == 2


# ---------- Interaction models ----------

class TestInteractionModels:
    def test_jagla_defaults(self):
        model = cppnest.JaglaModel()
        assert model.sigma == 1.0
        assert model.cutoff == 3.0

    def test_lj_defaults(self):
        model = cppnest.LennardJonesModel()
        assert model.epsilon == 4.0  # 4 * eps
        assert model.sigma == 1.0
        assert model.cutoff == 3.0

    def test_lj_custom(self):
        model = cppnest.LennardJonesModel(eps=2.0, sig=0.5, cut=2.5)
        assert model.epsilon == 8.0
        assert model.sigma == 0.5
        assert model.cutoff == 2.5

    def test_toy_model(self):
        model = cppnest.ToyModel(cutoff=10.0)
        e = model.pair_potential(1.0)
        assert np.isfinite(e)

    def test_toy_pair_potential_range(self):
        model = cppnest.ToyModel(cutoff=10.0)
        r = np.linspace(0.5, 5.0, 20)
        v = model.pair_potential_range(r)
        assert len(v) == 20
        assert all(np.isfinite(v))

    def test_eval_potential_energy(self):
        model = cppnest.JaglaModel()
        w = cppnest.WalkerConfig(
            positions=np.array([[0.0, 0.0, 0.0], [1.5, 0.0, 0.0]]),
            cell=np.eye(3) * 5.0,
        )
        e = model.eval_potential_energy(w)
        assert np.isfinite(e)


# ---------- WalkerConfig ----------

class TestWalkerConfig:
    def test_toy_constructor(self):
        w = cppnest.WalkerConfig(5.0, 2.0)
        assert w.positions.shape == (2, 3)
        assert w.cell.shape == (3, 3)
        assert w.volume == 5.0

    def test_matrix_constructor(self):
        pos = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]])
        cell = np.eye(3) * 5.0
        w = cppnest.WalkerConfig(pos, cell)
        assert w.positions.shape == (2, 3)
        np.testing.assert_allclose(w.cell, np.eye(3) * 5.0)

    def test_with_energy(self):
        pos = np.zeros((4, 3))
        cell = np.eye(3) * 3.0
        w = cppnest.WalkerConfig(pos, cell, -1.5)
        assert w.energy == pytest.approx(-1.5)

    def test_serialize(self):
        w = cppnest.WalkerConfig(5.0, 2.0)
        data = w.serialize()
        assert len(data) == 2 * 3 + 9 + 2  # positions + cell + energy + volume


# ---------- Samplers ----------

class TestRejectionNestedSampler:
    def test_run(self):
        toy = cppnest.ToyModel(cutoff=10.0)
        with tempfile.TemporaryDirectory() as tmpdir:
            sampler = cppnest.RejectionNestedSampler(
                interaction_model=toy,
                working_dir=tmpdir,
                n_walkers=20,
                pressure=0.0,
                rng_seed=42,
                min_volume_per_atom=0.5,
                max_volume_per_atom=50.0,
                init_min_volume_per_atom=0.5,
                init_max_volume_per_atom=50.0,
                traj_interval=5,
                max_rejection=5000,
            )
            sampler.run(50)
            assert sampler.iterations_ == 50
            assert np.isfinite(sampler.emax_)
            assert len(sampler.sample_energies_) == 50

    def test_walkers(self):
        toy = cppnest.ToyModel(cutoff=10.0)
        with tempfile.TemporaryDirectory() as tmpdir:
            sampler = cppnest.RejectionNestedSampler(
                interaction_model=toy,
                working_dir=tmpdir,
                n_walkers=10,
                pressure=0.0,
                rng_seed=123,
                min_volume_per_atom=0.5,
                max_volume_per_atom=50.0,
                init_min_volume_per_atom=0.5,
                init_max_volume_per_atom=50.0,
                max_rejection=5000,
            )
            sampler.run(10)
            walkers = sampler.get_walkers()
            assert len(walkers) == 10
            for w in walkers:
                assert np.isfinite(w.energy)
                assert w.energy <= sampler.emax_


class TestNestedSampler:
    def test_run_jagla(self):
        jagla = cppnest.JaglaModel()
        with tempfile.TemporaryDirectory() as tmpdir:
            sampler = cppnest.NestedSampler(
                interaction_model=jagla,
                working_dir=tmpdir,
                n_walkers=10,
                n_atoms=4,
                walklength=5,
                pressure=0.0,
                potential_model="Jagla",
                traj_interval=5,
            )
            sampler.run(20)
            assert sampler.iterations_ == 20
            assert np.isfinite(sampler.emax_)
            walkers = sampler.get_walkers()
            assert len(walkers) == 10

    def test_run_lj(self):
        lj = cppnest.LennardJonesModel()
        with tempfile.TemporaryDirectory() as tmpdir:
            sampler = cppnest.NestedSampler(
                interaction_model=lj,
                working_dir=tmpdir,
                n_walkers=10,
                n_atoms=4,
                walklength=5,
                pressure=0.0,
                potential_model="LJ",
                traj_interval=5,
            )
            sampler.run(20)
            assert sampler.iterations_ == 20
            assert np.isfinite(sampler.emax_)
