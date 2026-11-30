import unittest

import numpy as np
from scipy import sparse

from gluteal_strain_bound import strain_limit
from prepare_gluteal_load_test import minimum_energy_direction, preserve_cell_shapes


class RegisteredLoad(unittest.TestCase):
    def test_loaded_port_uses_minimum_energy_and_anchored_rows(self):
        k = sparse.diags([3.0, 17.0, 2.0, 4.0], format="csr")
        load = np.array([4.0, 2.0, -1.0, 3.0])
        free = np.array([False, True, True, False])
        x = minimum_energy_direction(k, load, free)
        self.assertAlmostEqual(load @ x, 1.0)
        self.assertEqual(np.linalg.norm(x[~free]), 0.0)
        null = np.array([0.0, 1.0, 2.0, 0.0])
        self.assertAlmostEqual(null @ k @ x, 0.0)
        with self.assertRaises(ValueError):
            minimum_energy_direction(k, np.zeros(4), free)

    def test_positive_loaded_direction_cannot_hide_an_indefinite_tangent(self):
        with self.assertRaisesRegex(ValueError, "Indefinite"):
            minimum_energy_direction(
                sparse.diags([2.0, -1.0], format="csr"),
                np.array([1.0, 0.0]),
                np.ones(2, dtype=bool),
            )

    def test_witness_cells_move_together_only_during_registration(self):
        k = sparse.eye(8, format="csr")
        load = np.arange(8.0)
        free = np.ones(8, dtype=bool)
        free[0] = False
        x = preserve_cell_shapes(k, load, free, np.array([[0, 1, 2, 3], [4, 5, 6, 7]]))
        np.testing.assert_allclose(x[:4], 0.0)
        np.testing.assert_allclose(x[4:], 1 / load[4:].sum())
        self.assertAlmostEqual(load @ x, 1.0)

    def test_tet_port_force_has_known_stretch_bound(self):
        xyz = np.vstack((np.zeros(3), np.eye(3)))
        cells = np.array([[0, 1, 2, 3]])
        g = np.zeros_like(xyz)
        g[3, 2] = 1.0
        for iterations in (0, 2):
            r = strain_limit(
                xyz, xyz, cells, np.array([False, False, False, True]), g, iterations
            )
            self.assertAlmostEqual(r["upper_incremental_normal_N"], 0.5)
        with self.assertRaises(ValueError):
            strain_limit(xyz, xyz, cells, np.ones(4, dtype=bool), g, -1)


if __name__ == "__main__":
    unittest.main()
