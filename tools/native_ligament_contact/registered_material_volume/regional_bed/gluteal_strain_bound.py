"""Upper-bound the registered skeletal normal reaction at fixed outer skin and patch rim."""

import numpy as np
from scipy import sparse
from scipy.optimize import linprog
from scipy.sparse.csgraph import dijkstra


def strain_limit(reference, opening, cells, free, force_gradient, max_iterations=12):
    # |x_i-x_j| <= sigma_max(F) |X_i-X_j| bounds distance to a fixed vertex
    # along any mesh path. This gives physical coordinate bounds for rounding
    # the LP dual residual, without a user-selected displacement radius.
    if max_iterations < 0:
        raise ValueError("The iteration count must be nonnegative")
    dm = reference[cells[:, 1:]] - reference[cells[:, :1]]
    ds = opening[cells[:, 1:]] - opening[cells[:, :1]]
    inv = np.linalg.inv(dm)
    initial = inv @ ds
    cap = np.maximum(1.5, np.linalg.svd(initial, compute_uv=False)[:, 0])
    gradients = np.concatenate((-inv.sum(axis=2, keepdims=True), inv), axis=2)
    n = len(opening)
    edges = np.array([[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]])
    i, j = cells[:, edges].transpose(2, 0, 1)
    lengths = np.linalg.norm(reference[i] - reference[j], axis=-1) * cap[
        :, None
    ] + np.linalg.norm(opening[i] - opening[j], axis=-1)
    edges = np.sort(np.stack((i.ravel(), j.ravel()), axis=1), axis=1)
    pairs, index = np.unique(edges, axis=0, return_inverse=True)
    upper = np.full(len(pairs), np.inf)
    np.minimum.at(upper, index.ravel(), lengths.ravel())
    graph = sparse.csr_matrix((upper, pairs.T), shape=(n, n))
    bound = dijkstra(
        graph, directed=False, indices=np.flatnonzero(~free), min_only=True
    )[free]
    if not np.isfinite(bound).all():
        raise ValueError("Unanchored material component in strain bound")

    # Each fixed node bounds an individual port position by the shortest
    # deformed edge path from it. Sum independent directional bounds; enforcing
    # mutual compatibility can only lower the attainable reaction.
    length = cap[:, None] * np.linalg.norm(reference[i] - reference[j], axis=-1)
    metric = np.full(len(pairs), np.inf)
    np.minimum.at(metric, index.ravel(), length.ravel())
    metric = sparse.csr_matrix((metric, pairs.T), shape=(n, n))
    port = np.flatnonzero(free & np.any(force_gradient != 0, axis=1))
    fixed = np.flatnonzero(~free)
    paths = dijkstra(metric, directed=False, indices=port)[:, fixed]
    arm = opening[fixed][None, :, :] - opening[port][:, None, :]
    per_port = paths * np.linalg.norm(force_gradient[port], axis=1)[
        :, None
    ] + np.einsum("pij,pj->pi", arm, force_gradient[port])
    shortest_upper = float(np.maximum(0, np.min(per_port, axis=1)).sum())
    if max_iterations == 0:
        return dict(
            upper_incremental_normal_N=shortest_upper,
            port_nodes=len(port),
            free_nodes=int(free.sum()),
            cells=len(cells),
            scope="Optimistic geometric force bound from paths to fixed exterior and rim, valid for all interior displacement directions at the existing maximum principal stretch limits.",
        )
    free_ids = np.flatnonzero(free)
    g = np.asarray(force_gradient)[free].ravel()
    bounds = np.repeat(bound, 3)
    layers = []
    rhs = []
    upper_history = []

    def add(ids, left, right):
        # For every pair of unit vectors, left^T F^T right <= sigma_max(F).
        coeff = np.einsum("ni,nij->nj", left, gradients[ids])
        c = (coeff[:, :, None] * right[:, None, :]).reshape(len(ids), 12)
        col = (cells[ids, :, None] * 3 + np.arange(3)).reshape(-1)
        a = sparse.csr_matrix(
            (c.ravel(), (np.repeat(np.arange(len(ids)), 12), col)),
            shape=(len(ids), 3 * n),
        )
        layers.append(a[:, (free_ids[:, None] * 3 + np.arange(3)).ravel()])
        rhs.append(cap[ids] - np.einsum("ni,nij,nj->n", left, initial[ids], right))

    # Start with coordinate-axis bounds on spatial derivatives.
    row = np.arange(len(cells))
    for ax in np.eye(3):
        v = np.broadcast_to(ax, (len(cells), 3))
        for bx in np.eye(3):
            b = np.broadcast_to(bx, v.shape)
            add(row, v, b)
            add(row, v, -b)
    for it in range(max_iterations):
        A = sparse.vstack(layers, format="csr")
        b = np.concatenate(rhs)
        res = linprog(
            -g,
            A_ub=A,
            b_ub=b,
            bounds=np.stack((-bounds, bounds), axis=1),
            method="highs",
        )
        if not res.success:
            raise ValueError(res.message)
        # Any nonnegative multiplier yields an objective upper bound. A finite
        # physical radius handles both optimizer stationarity error and box multipliers.
        dual = np.maximum(0.0, -res.ineqlin.marginals)
        remainder = g - A.T @ dual
        upper_value = float(dual @ b + np.abs(remainder) @ bounds)
        upper_history.append(upper_value)
        delta = np.zeros_like(opening)
        delta[free] = res.x.reshape(-1, 3)
        F = initial + inv @ (delta[cells[:, 1:]] - delta[cells[:, :1]])
        U, sv, V = np.linalg.svd(F)
        excess = sv[:, 0] - cap
        bad = np.flatnonzero(excess > 2e-5)
        if not len(bad) or it + 1 == max_iterations:
            break
        add(bad, U[bad, :, 0], V[bad, 0, :])
    return dict(
        path_upper_N=shortest_upper,
        upper_incremental_normal_N=min(shortest_upper, min(upper_history)),
        upper_history_N=upper_history,
        last_relaxation_objective_N=float(-res.fun),
        last_maximum_stretch_excess=float(excess.max()),
        free_nodes=int(free.sum()),
        cells=len(cells),
        inequalities=A.shape[0],
        maximum_path_bound_m=float(bound.max()),
        peak_existing_stretch=float(cap.max()),
        scope="Necessary upper bound on the linear native port force increment for a fixed skeleton, exterior and perimeter in the specified patch. All displacement components are free in the interior. Omitting nonpenetration and lower stretch enlarges the domain.",
    )
