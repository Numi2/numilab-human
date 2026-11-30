"""Compare the dense runtime's port force with the nonlinear source material under load."""

import json

import numpy as np
from scipy import sparse

from assemble_gluteal_material import compliance, reference_stiffness
from check_gluteal_motion import Material, muscle_equilibrium
from solve_connected_normal_transfer import digest


class PreloadCheck:
    def __init__(self, path, assets, matrix, ports, normal, opening):
        meta = json.loads((path / "reference-tangent.json").read_bytes())
        with np.load(path / "parents.npz") as parents:
            if not np.array_equal(parents["fat"], ports):
                raise ValueError("Unmatched gluteal node ordering")
            self.points = parents["reference"]
            volumes = parents["volume"]
            H, _ = compliance(assets, parents)
        gradient = sparse.load_npz(path / "gradient.npz")
        mu, bulk = meta["material_parameters_Pa"]
        self.material = Material(gradient, volumes, mu, bulk)
        K = reference_stiffness(gradient, volumes, mu, bulk)
        self.split = 3 * len(ports)
        self.stretch = muscle_equilibrium(self.material, H, K, self.split)
        self.q0 = np.zeros(self.points.size)
        self.q0[: self.split] = (opening[ports] - self.points[: len(ports)]).ravel()
        self.normal = normal
        self.matrix = matrix.reshape(self.split, self.split).astype(float)
        self.base = self.state(self.q0)
        self.inputs = {
            f: digest(path / f)
            for f in ("gradient.npz", "reference-tangent.json", "parents.npz")
        }
        self.inputs["muscle_manifest"] = digest(assets / "manifest.json")
        self.inputs["muscle_compliance"] = digest(assets / "cortical-flexibility.bin")

    def state(self, q):
        u, st, it = self.stretch(q)
        grad = st[3][: self.split].reshape(-1, 3)
        principal = np.linalg.svd(
            np.eye(3) + self.material.gradients(u), compute_uv=False
        )
        return grad, st[0], principal, it[-1], st[4]

    def compare(self, offset):
        q = self.q0.copy()
        q[: self.split] += offset.ravel()
        gradient, J, S, residual, energy = self.state(q)
        old_gradient, old_J, old_S, _, _ = self.base
        direct = gradient - old_gradient
        linear = (self.matrix @ offset.ravel()).reshape(-1, 3)

        def invalid(j, s):
            return (j < 0.4) | (j > 2.5) | (s[:, 0] > 1.5) | (s[:, -1] < 2 / 3)

        fn = float(direct.sum(0) @ self.normal)
        kn = float(linear.sum(0) @ self.normal)
        return dict(
            nonlinear_donor_increment_N=fn,
            linear_donor_increment_N=kn,
            relative_normal_error=abs(fn - kn) / max(abs(fn), 1e-12),
            relative_nodal_error=float(
                np.linalg.norm(linear - direct) / max(np.linalg.norm(direct), 1e-12)
            ),
            introduced_cell_failures=int(
                np.sum(invalid(J, S) & ~invalid(old_J, old_S))
            ),
            min_J=float(J.min()),
            max_J=float(J.max()),
            min_stretch=float(S.min()),
            max_stretch=float(S.max()),
            muscle_residual=float(residual),
            adipose_stored_energy_J=float(energy),
        )
