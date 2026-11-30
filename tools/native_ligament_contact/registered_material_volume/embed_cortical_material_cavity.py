"""Bind a registered cavity surface to the tetrahedra that supplied its material."""

import numpy as np
from scipy.spatial import cKDTree


def embed_surface(vertices, points, cells, cell_rows, *, tolerance_m=1e-10):
    """Return parent tetrahedra and barycentric weights in existing physical node order."""
    vertices, points = (np.asarray(a, dtype=float) for a in (vertices, points))
    cells, cell_rows = map(np.asarray, (cells, cell_rows))
    if (vertices.ndim != 2 or vertices.shape[1] != 3 or points.ndim != 2
            or points.shape[1] != 3 or not np.isfinite(vertices).all()
            or not np.isfinite(points).all() or not len(cell_rows)
            or cells.ndim != 2 or cells.shape[1] != 4 or cells.dtype.kind not in "iu"
            or cell_rows.ndim != 1 or cell_rows.dtype.kind not in "iu"
            or cell_rows.min() < 0 or cell_rows.max() >= len(cells)
            or not np.isfinite(tolerance_m) or tolerance_m <= 0):
        raise ValueError("Invalid material embedding input")
    parents = cells[cell_rows]
    if parents.min() < 0 or parents.max() >= len(points):
        raise ValueError("Invalid material parent node")
    x = points[parents]
    edges = x[:, 1:] - x[:, :1]
    if np.any(np.linalg.det(edges) <= 0):
        raise ValueError("Invalid material parent orientation")
    lower, upper = x.min(1) - tolerance_m, x.max(1) + tolerance_m
    center = x.mean(1)
    radius = np.linalg.norm(x - center[:, None], axis=2).max(axis=1)
    tree = cKDTree(center)
    parent = np.empty(len(vertices), dtype=np.int64)
    weights = np.empty((len(vertices), 4))
    for i, (p, nearby) in enumerate(zip(vertices, tree.query_ball_point(vertices, radius.max() + tolerance_m), strict=True)):
        rows = np.array(nearby, dtype=np.intp)
        rows = rows[np.all((lower[rows] <= p) & (p <= upper[rows]), axis=1)]
        if not len(rows):
            raise ValueError(f"No material parent bounds vertex {i}")
        b = np.linalg.solve(edges[rows].transpose(0, 2, 1), (p - x[rows, 0])[:, :, None])[:, :, 0]
        b = np.column_stack((1 - b.sum(1), b))
        # Prefer interior parents and use the native row for deterministic boundary ties.
        order = np.lexsort((cell_rows[rows], -b.min(1).round(11)))
        for j in order:
            if b[j].min() < -1e-7:
                continue
            w = np.maximum(b[j], 0)
            w /= w.sum()
            if np.linalg.norm(w @ x[rows[j]] - p) <= tolerance_m:
                parent[i], weights[i] = cell_rows[rows[j]], w
                break
        else:
            raise ValueError(f"No conforming source tetrahedron contains vertex {i}")
    return parent, weights


def share_interface(points, surfaces, bindings, *, tolerance_m=1e-10):
    """Give coincident interface vertices identical weights on shared physical nodes."""
    first, second = surfaces
    # Match coincident vertices only. A merely close opposing tissue keeps its own parent.
    keys = {tuple(p): j for j, p in enumerate(second)}
    shared = [(i, keys[tuple(p)]) for i, p in enumerate(first) if tuple(p) in keys]
    for i, j in shared:
        (nodes_a, weights_a), (nodes_b, weights_b) = bindings
        nodes = np.intersect1d(nodes_a[i], nodes_b[j])
        if not len(nodes):
            raise ValueError("Coincident material interfaces have different parent nodes")
        face = points[nodes]
        weights = np.ones(len(nodes))
        if len(nodes) > 1:
            weights[1:] = np.linalg.lstsq((face[1:] - face[0]).T, first[i] - face[0],
                                         rcond=None)[0]
            weights[0] = 1 - weights[1:].sum()
        if weights.min() < -1e-7:
            raise ValueError("Interface point is outside its shared material face")
        weights = np.maximum(weights, 0)
        weights /= weights.sum()
        if np.linalg.norm(weights @ face - first[i]) > tolerance_m:
            raise ValueError("Unresolved common material embedding")
        padded = np.pad(nodes, (0, 4 - len(nodes)), mode="edge")
        weight = np.pad(weights, (0, 4 - len(nodes)))
        nodes_a[i] = nodes_b[j] = padded
        weights_a[i] = weights_b[j] = weight
    return len(shared)


def verify_interface_faces(layers):
    """Match every retained face of a common material boundary, including its winding."""
    boundaries = [[tuple(sorted(face)) for face in layer["original_boundary"]] for layer in layers]
    common = set(boundaries[0]).intersection(boundaries[1])
    interfaces = []
    for layer, boundary in zip(layers, boundaries, strict=True):
        retained = {}
        for parent, face in zip(layer["source_face"], layer["faces"], strict=True):
            if parent >= len(boundary) or boundary[parent] not in common:
                continue
            corners = [tuple(point) for point in layer["points"][face]]
            key = boundary[parent], tuple(sorted(corners))
            if key in retained:
                raise ValueError("Duplicate triangle on the skin-fat interface")
            start = corners.index(min(corners))
            retained[key] = corners[(start + 1) % 3] < corners[(start + 2) % 3]
        interfaces.append(retained)
    skin, fat = interfaces
    if skin.keys() != fat.keys() or any(skin[k] == fat[k] for k in skin):
        raise ValueError("Skin and fat disagree on shared triangles or boundary orientation")
    return len(skin)
