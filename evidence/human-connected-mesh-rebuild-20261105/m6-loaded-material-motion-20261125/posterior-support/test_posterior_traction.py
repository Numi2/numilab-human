import unittest
import numpy as np
from scipy import sparse
from check_load_capacity import traction_bound


class PortTraction(unittest.TestCase):
    def test_port_traction_cancels_internal_shape_gradients(self):
        grad = sparse.csr_matrix(np.column_stack((-np.ones(3), np.eye(3))))

        def bound(n):
            return traction_bound(
                np.array([1 / 6]), grad, n, 2.0, 11.0, (2 / 3, 1.5), (0.4, 2.5)
            )

        self.assertEqual(bound(4)["spectral_force_upper_bound_N"], 0.0)
        b = bound(1)
        self.assertAlmostEqual(b["effective_reference_area_m2"], np.sqrt(3) / 6)
        stretch = 1.08
        pressure = 2.0 * (stretch - 1 / stretch) + 11.0 * 3 * np.log(stretch) / stretch
        f = np.full(3, -pressure / 6)
        self.assertGreater(b["spectral_force_upper_bound_N"], np.linalg.norm(f))
