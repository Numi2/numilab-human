"""Measure the opening bed response on Metal using each registered exterior triangle."""

from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy import sparse


def exterior_triangles(cells, outer, node_count):
    # Match the native plane inventory's local tetrahedral order. The clipped
    # quadrature evaluates an ordered triangle, even when the vertex set is the same.
    eligible = np.zeros(node_count, dtype=bool)
    eligible[outer] = True
    selected = cells[np.count_nonzero(eligible[cells], axis=1) >= 3]
    candidates = []
    for opposite in range(4):
        faces = np.delete(selected, opposite, axis=1)
        candidates.append(faces[eligible[faces].all(axis=1)])
    faces = np.vstack(candidates)
    _, first, count = np.unique(
        np.sort(faces, axis=1), axis=0, return_index=True, return_counts=True
    )
    if np.any(count > 2):
        raise ValueError("Nonmanifold registered exterior")
    return faces[first[count == 1]]


def measure_plane(
    helper,
    library,
    reference,
    opening,
    cells,
    outer_faces,
    masses,
    normal,
    offset,
    width,
    dt,
):
    if not np.isfinite(opening).all() or not np.isfinite(reference).all():
        raise ValueError("Nonfinite registered coordinates")
    if not np.isfinite(normal).all() or abs(np.linalg.norm(normal) - 1) > 1e-6:
        raise ValueError("Invalid registered plane normal")
    outer = np.unique(outer_faces)
    faces = exterior_triangles(cells, outer, len(opening))

    def identities(f):
        return np.unique(np.sort(f, axis=1), axis=0)

    if len(faces) != len(outer_faces) or not np.array_equal(
        identities(faces), identities(outer_faces)
    ):
        raise ValueError(
            "Registered wall and physical exterior have different face identities"
        )
    if not (
        np.isfinite([dt, width, offset]).all()
        and dt > 0
        and width > 0
        and np.isfinite(masses[outer]).all()
        and np.all(masses[outer] > 0)
    ):
        raise ValueError("Invalid registered bed mass or time scale")
    tri = reference[faces]
    area = 0.5 * np.linalg.norm(
        np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]), axis=1
    )
    dual = np.bincount(
        faces.ravel(), weights=np.repeat(area / 3, 3), minlength=len(opening)
    )
    if np.any(area <= 0) or not np.isfinite(dual).all():
        raise ValueError("Invalid registered area")
    # Use a conservative FP32 bound for culling; the GPU decides activation.
    xyz = opening.astype(np.float32)
    n32 = np.asarray(normal, dtype=np.float32)
    gap = xyz.astype(float) @ n32.astype(float) - np.float32(offset)
    error = 8 * np.finfo(np.float32).eps * (np.abs(xyz) @ np.abs(n32) + abs(offset))
    needed = np.any(gap[faces] <= width + error[faces], axis=1)
    f, area = faces[needed], area[needed]
    if not len(f):
        return sparse.csr_matrix((len(opening), len(opening))), dict(
            exterior_faces=len(faces),
            tested_faces=0,
            active_faces=0,
            active_nodes=0,
            force_N=0.0,
            off_diagonal_entries=0,
            rigid_translation_stiffness_N_per_m=0.0,
        )
    with tempfile.TemporaryDirectory(prefix="numi-plane-linearization-") as name:
        stage = Path(name)
        corner = np.arange(f.size, dtype="<u4")
        # Duplicate only the three fixture slots of each active triangle. Their
        # masses and dual areas are the assembled whole-body values.
        data = np.c_[xyz[f.ravel()], masses[f.ravel()]].astype("<f4")
        data.tofile(stage / "nodes")
        data.tofile(stage / "accepted")
        np.tile(np.r_[normal, offset], (f.size, 1)).astype("<f4").tofile(
            stage / "direction"
        )
        np.array([dt, width], dtype="<f4").tofile(stage / "params")
        np.c_[corner.reshape(-1, 3), np.zeros(len(f), dtype="<u4")].tofile(
            stage / "faces"
        )
        np.c_[area, 1 / dual[f]].astype("<f4").tofile(stage / "measure")
        np.stack([corner, np.ones_like(corner)], axis=1).tofile(stage / "range")
        corner.tofile(stage / "corners")
        out = stage / "records"
        subprocess.run(
            [str(helper), str(library), str(stage), str(out), "static"], check=True
        )
        record = np.fromfile(out, dtype="<f4").reshape(len(f), 3, 4).astype(float)
    if np.any(record < 0) or not np.isfinite(record).all():
        raise ValueError("Invalid GPU triangle response")
    force = np.bincount(
        f.ravel(), weights=record[:, :, 0].ravel() / dt, minlength=len(opening)
    )
    local = np.empty((len(f), 3, 3))
    for k in range(3):
        local[:, k, [k, (k + 1) % 3, (k + 2) % 3]] = record[:, k, 1:] / (dt * dt)
    scale = np.max(local, axis=(1, 2))
    if np.any(np.abs(local - local.transpose(0, 2, 1)).max(axis=(1, 2)) > 2e-5 * scale):
        raise ValueError("Nonreciprocal native plane tangent")
    local = 0.5 * (local + local.transpose(0, 2, 1))
    if np.any(np.linalg.eigvalsh(local)[:, 0] < -2e-6 * scale):
        raise ValueError("Indefinite native plane tangent")
    ii = np.broadcast_to(f[:, :, None], local.shape)
    jj = np.broadcast_to(f[:, None, :], local.shape)
    B = sparse.coo_matrix(
        (local.ravel(), (ii.ravel(), jj.ravel())), shape=(len(opening),) * 2
    ).tocsr()
    B.eliminate_zeros()
    summary = dict(
        exterior_faces=len(faces),
        tested_faces=len(f),
        active_faces=int((scale > 0).sum()),
        active_nodes=int(np.count_nonzero(force)),
        force_N=float(force.sum()),
        off_diagonal_entries=int(B.nnz - np.count_nonzero(B.diagonal())),
        rigid_translation_stiffness_N_per_m=float(B.sum()),
    )
    return B, summary
