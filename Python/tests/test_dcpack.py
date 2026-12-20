"""Regression checks against Examples/check_DC_mixing_matrix.cpp and check_DC_operator.cpp."""

import unittest
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

import dcpack as dc


class TestCoefficients(unittest.TestCase):
    def test_scalar_and_strided_grid(self):
        result = dc.coefficients(5.0, 0.02)
        self.assertIsInstance(result.H_DC, float)
        assert_allclose(result.H_DC, 0.01062105763720617, rtol=2e-13)
        assert_allclose(result.a_e, 0.2159849249909711, rtol=2e-13)
        y = np.array([0, 1, 5, 1, 150, 1, 151, 1, 5])[::2]
        rates = dc.coefficients(y, 0.02)
        assert_allclose(rates.H_DC[[1, 2, 3, 4]], [result.H_DC, 3.958529135325481e-124,
                                                    0.0, result.H_DC], rtol=2e-12)
        assert_allclose(rates.a_e, 0.02 * rates.ae_over_theta)
        self.assertEqual(dc.H_DC(0, 0), 1.0)
        self.assertEqual(dc.a_e(0, 0), 0.0)
        self.assertAlmostEqual(dc.ae_over_theta(0, 0), 3.579736267392906)


class TestMixing(unittest.TestCase):
    def setUp(self):
        self.y = np.geomspace(1.e-5, 150, 129)
        self.Delta_n_over_G = self.y / np.tanh(0.5 * self.y) - 4

    def test_cpp_reference(self):
        y = np.geomspace(1.e-6, 100, 641)
        op = dc.MixingMatrix(y, 0.02)
        rate = op.apply(y / np.tanh(y / 2) - 4, Theta_e=0)
        self.assertEqual(op.mode, "full")
        self.assertAlmostEqual(op.w @ rate.soft, 17.03290648, delta=2.e-7)
        self.assertAlmostEqual(rate.matter, -1.53399033, delta=2.e-7)

    def test_modes_and_moments(self):
        op = dc.MixingMatrix(self.y, 0.02, order=3, mode="emissivity_only")
        for mode in ("emissivity_only", "emissivity_Y", "gould", "full"):
            with self.subTest(mode=mode):
                op.set_mode(mode)
                self.assertEqual(op.mode, mode)
                rate = op.apply(self.Delta_n_over_G, Theta_e=0.07)
                assert_allclose(rate.photons, rate.soft + rate.hard, atol=2.e-14)
                assert_allclose(op.B, -np.diag(op.M))
                assert_allclose(op.M @ self.Delta_n_over_G + op.E * 0.07,
                                rate.photons, atol=5.e-13)
                assert_allclose(op.M_soft @ self.Delta_n_over_G + op.E_soft * 0.07,
                                rate.soft, atol=5.e-13)
                assert_allclose((op.w / op.x) @ rate.hard, 0, atol=2.e-12)
                if mode == "emissivity_only":
                    assert_array_equal(rate.hard, 0)
                    self.assertGreater(op.w @ rate.photons, 0)
                else:
                    assert_allclose(op.w @ rate.photons + rate.matter, 0, atol=2.e-12)
                if mode != "full":
                    self.assertEqual(rate.matter, 0)
                    assert_array_equal(op.rates.a_e, 0)
                if mode == "gould":
                    assert_array_equal(rate.photons, op.apply(self.Delta_n_over_G).photons)
                common = op.apply(np.full_like(self.y, 0.07), Theta_e=0.07)
                assert_array_equal(common.photons, 0)
                self.assertEqual(common.matter, 0)

    def test_temperature_updates_and_owned_arrays(self):
        op = dc.MixingMatrix(self.y, 0.019)
        lower = op.M
        old = op.apply(self.Delta_n_over_G)
        op.set_temperature_grid([0.019, 0.021])
        op.update_temperature(0.020)
        upper = dc.MixingMatrix(self.y, 0.021).M
        assert_allclose(op.M, (lower + upper) / 2, atol=1.e-12)
        op.set_temperature_grid([])
        assert_allclose(op.M, dc.MixingMatrix(self.y, 0.020).M)
        op.set_mode("emissivity_only")
        original = dc.MixingMatrix(self.y, 0.019)
        assert_array_equal(lower, original.M)
        assert_array_equal(old.photons, original.apply(self.Delta_n_over_G).photons)
        op.M[:] = 0
        assert_array_equal(-op.M.diagonal(), op.B)

    def test_reference_grid_and_coupled_matrix(self):
        x = np.geomspace(1.e-4, 30.0, 100)
        w = np.gradient(x)
        op = dc.MixingMatrix.from_Tz(x, theta_z=0.012, Tg_Tz=1, weights=w, order=3)
        op.update_Tz(theta_z=0.016, Tg_Tz=1.25)
        assert_array_equal(op.x, x)
        assert_array_equal(op.w, w)
        assert_allclose(op.y, x / 1.25)
        self.assertAlmostEqual(op.theta_gamma, 0.02)
        assert_allclose(dc.H_DC_Tz(x, 0.016, 1.25), 1.25**5 * op.rates.H_DC)
        thermal = dc.MixingMatrix(op.y, 0.02, weights=w / 1.25, order=3)
        assert_allclose(op.M, 1.25**5 * thermal.M, atol=2.e-13)
        shift = 1 / np.expm1(op.y) - 1 / np.expm1(x)
        assert_allclose(op.Delta_n_over_G_from_Tz(shift), 0, atol=2.e-14)

        G = op.y * np.exp(-op.y) / np.expm1(-op.y)**2
        Delta_n_over_G = np.cos(op.y)
        Theta_e = 0.01
        kappa, T_z, U_z_over_CV = 1.7e-6, 2.5e5, 0.37
        block = op.coupled_matrix(kappa, T_z, U_z_over_CV)
        state = np.r_[G * Delta_n_over_G, Theta_e * T_z * op.Tg_Tz]
        rate = op.apply(Delta_n_over_G, Theta_e)
        expected = np.r_[rate.photons / x**3, U_z_over_CV * rate.matter]
        assert_allclose(block @ state / kappa, expected, rtol=2.e-10, atol=2.e-14)

    def test_bad_inputs(self):
        op = dc.MixingMatrix(self.y, 0.01)
        for grid in ([1, 1], [0, 1], [1, np.inf], [[1, 2]]):
            with self.assertRaises(ValueError):
                dc.MixingMatrix(grid, 0.01)
        with self.assertRaises(ValueError):
            dc.MixingMatrix(self.y, 0.01, weights=[1])
        with self.assertRaises(ValueError):
            op.set_mode("unknown")
        with self.assertRaises(ValueError):
            op.update_temperature(0.04)
        with self.assertRaises(ValueError):
            op.apply([1, 2])
        with self.assertRaises(ValueError):
            dc.coefficients(-1, 0.02)
        self.assertEqual(op.theta_gamma, 0.01)


DCcalc = Path(__file__).resolve().parents[2] / "DCcalc"


@unittest.skipUnless(DCcalc.is_file(), "optional DCcalc executable not built")
class TestDirect(unittest.TestCase):
    def test_example_ini(self):
        point = dc.kernel(p=0.1, omega0=0.1, w2=0.2, executable=DCcalc)
        self.assertAlmostEqual(point.kernel, 0.49158, delta=2.e-4)
        self.assertEqual(point.fail, 0)


if __name__ == "__main__":
    unittest.main()
