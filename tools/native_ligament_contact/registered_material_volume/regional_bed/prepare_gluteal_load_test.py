"""Prepare a reversible compression of the registered deep-fat ports for a native release."""

import argparse
import json
import re
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.linalg import cholesky
from scipy.sparse.linalg import spsolve
from scipy.spatial import cKDTree

from audit_native_wall_crossings import wall_cortex_intersections
from audit_registered_cortical_occupancy import banks
from registered_cavity_materials import apply_registered_cavities
from solve_connected_normal_transfer import digest, material_parameters, normal_tangent
from torso_cell_geometry import geom


def minimum_energy_direction(operator, response, free):
    """Minimize 0.5 q^T K q at unit measured reaction with fixed boundary rows."""
    direction = np.zeros(len(free))
    reduced = operator[free][:, free].tocsc()
    if reduced.shape[0] == 0:
        raise ValueError("No mobile tissue in the registration")
    # This is the small, local preparation system. A positive compliance
    # along one load vector alone cannot certify a minimum of the energy.
    block = reduced.toarray()
    if not np.allclose(block, block.T, rtol=1e-6, atol=1e-5):
        raise ValueError("Asymmetric local material tangent")
    try:
        cholesky((block + block.T) * 0.5, lower=True)
    except np.linalg.LinAlgError as error:
        raise ValueError("Indefinite local registration energy") from error
    direction[free] = spsolve(reduced, response[free])
    gain = float(response @ direction)
    if not np.isfinite(direction).all() or not np.isfinite(gain) or gain <= 0:
        raise ValueError("No positive energy load path to the anatomical ports")
    residual = (operator @ direction - response)[free]
    if np.linalg.norm(residual) > 1e-7 * np.linalg.norm(response[free]):
        raise ValueError("Uncertified free-node equilibrium")
    return direction / gain


def preserve_cell_shapes(operator, response, free, protected):
    """Recompute the registration direction with zero added strain in witnessed cells."""
    from scipy.sparse.csgraph import connected_components

    count = len(free)
    edges = sparse.csr_matrix(
        (
            np.ones(3 * len(protected)),
            (np.repeat(protected[:, 0], 3), protected[:, 1:].ravel()),
        ),
        shape=(count, count),
    )
    groups, label = connected_components(edges, directed=False)
    basis = sparse.csr_matrix(
        (np.ones(count), (np.arange(count), label)), shape=(count, groups)
    )
    mobile = np.ones(groups, dtype=bool)
    mobile[label[~free]] = False
    return basis @ minimum_energy_direction(
        basis.T @ operator @ basis, basis.T @ response, mobile
    )


def cell_failures(reference, positions, cells):
    volume, shape = geom(positions, cells)
    dm = reference[cells[:, 1:]] - reference[cells[:, :1]]
    ds = positions[cells[:, 1:]] - positions[cells[:, :1]]
    F = np.linalg.solve(dm, ds)
    J = np.linalg.det(F)
    stretch = np.linalg.svd(F, compute_uv=False)
    return np.stack(
        (
            volume <= 0,
            volume <= 1e-18,
            shape < 1e-5,
            (J < 0.4) | (J > 2.5),
            (stretch[:, -1] < 2 / 3) | (stretch[:, 0] > 1.5),
        )
    )


def prepare(
    case,
    out,
    bound_only=False,
    muscle_assets=None,
    protect_cells=False,
    bound_iterations=0,
):
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        raise FileExistsError(f"Use an empty output directory: {out}")
    src = case / "launch.json"
    cfg = json.loads(src.read_bytes())
    env = cfg["environment"]

    def verified(path, pinned=True):
        p = Path(path)
        if pinned and cfg["pins"].get(str(p)) != digest(p):
            raise ValueError(f"Changed input {p}")
        return p

    prefix = "NUMI_HUMAN_PHYSICAL_SKIN_REGISTERED_VOLUME_PREFLIGHT_TETGEN_"
    source = verified(env["NUMI_HUMAN_CURRENT_MATERIAL_TETGEN_NODE"])
    x = np.loadtxt(source, skiprows=1, usecols=(1, 2, 3))
    ref = (
        np.loadtxt(verified(env[prefix + "NODE"]), skiprows=1, usecols=(1, 2, 3))
        .astype("f4")
        .astype(float)
    )
    elements = verified(env[prefix + "ELEMENTS"])
    raw = np.loadtxt(elements, skiprows=1, usecols=(1, 2, 3, 4, 5), dtype=np.int32)
    with np.load(verified(env["NUMI_HUMAN_SKIN_FAT_FIXED_CAVITIES_NPZ"])) as cavity:
        t, tags = apply_registered_cavities(raw[:, :4] - 1, raw[:, 4], cavity)

    parent = verified(
        Path(env["NUMI_HUMAN_GLUTEAL_FAT_MASS_PREFLIGHT"]).parent
        / "material/parents.npz"
    )
    with np.load(parent) as geometry:
        ports = geometry["fat"]
        donors = geometry["donors"]
        origins = geometry["origins"]
        rotation = geometry["pelvis_rotation"]
    from scipy.spatial.transform import Rotation

    poses = json.loads((case / "native-initial-bodies.json").read_bytes())["all_bodies"]
    poses = {p["body_index"]: p["current"] for p in poses}
    actual = np.array([poses[int(b)]["position_world_m"] for b in donors])
    orientation = Rotation.from_quat(
        poses[int(donors[0])]["orientation_world_xyzw"]
    ).as_matrix()
    if (
        np.max(abs(actual - origins)) > 1e-7
        or np.max(abs(orientation - rotation)) > 1e-7
    ):
        raise ValueError("Unmatched native gluteal donor frame")
    n = np.fromstring(
        re.search(
            r" normal=(\S+)",
            next(
                r
                for r in (case / "stdout.log").read_text().splitlines()
                if r.startswith("resting_fem_skin_bed_source=")
            ),
        )[1],
        sep=",",
    )
    if abs(np.linalg.norm(n) - 1) > 1e-7:
        raise ValueError("Invalid bed normal")
    matrix = verified(env["NUMI_HUMAN_GLUTEAL_MATRIX"])
    nf = 3 * len(ports)
    nd = nf + 6 * len(donors)
    assembly = (
        np.fromfile(matrix, "<f4")
        .reshape(nd, nd)[:nf, :nf]
        .reshape(len(ports), 3, len(ports), 3)
    )
    port_K = np.einsum("i,aibj,j->ab", n, assembly.astype(float), n)
    if not np.allclose(port_K, port_K.T, rtol=1e-6, atol=1e-5):
        raise ValueError("Nonreciprocal gluteal operator")
    wall_path = elements.with_name("material-walls.npz")
    with np.load(wall_path) as walls:
        outer = np.unique(walls["O"])
        radius = 0.030
        near = cKDTree(x[ports]).query(x, k=1)[0] <= radius
        rows = np.flatnonzero(near[t].any(axis=1))
        ids, cells = np.unique(t[rows], return_inverse=True)
        cells = cells.reshape(-1, 4)
        # Include faces on both sides of the patch perimeter for the geometry gate.
        moving = ids[near[ids]]
        local_walls = {}
        for role in "OIDC":
            faces = walls[role]
            local_walls[role] = faces[np.isin(faces, moving).any(axis=1)]
        np.savez(out / "local-walls.npz", **local_walls)
    build = json.loads(verified(case / "runtime/build.json").read_bytes())
    header = Path(build["commands"][0][-1]).parent / "NumiHumanLoadedSkinPoseData.inc"
    text = (
        verified(header, False)
        .read_text()
        .split("constexpr Anchor anchors[]={")[1]
        .split("};")[0]
    )
    anchors = np.array(
        [int(a) for a in re.findall(r"\{[0-9]+u?,([0-9]+)u?,[0-9]+u?,\{", text)]
    )
    if (
        not len(anchors)
        or np.min(anchors) < 0
        or np.max(anchors) >= len(x)
        or not np.isfinite(assembly).all()
        or np.any((tags[rows] != 15) & (tags[rows] != 16))
        or len(np.unique(ports)) != len(ports)
        or np.intersect1d(outer, ports).size
    ):
        raise ValueError("Invalid deep port or exterior identity")
    free = near[ids] & ~np.isin(ids, np.union1d(outer, anchors))
    prop = material_parameters(cfg, verified)
    shear, bulk = np.where((tags[rows] == 15)[:, None], prop[15], prop[16]).T
    local = normal_tangent(ref[ids], x[ids], cells, n, shear, bulk)
    ii = np.broadcast_to(cells[:, :, None], local.shape).ravel()
    jj = np.broadcast_to(cells[:, None, :], local.shape).ravel()
    K = sparse.csr_matrix((local.ravel(), (ii, jj)), shape=(len(ids), len(ids)))
    pi = np.searchsorted(ids, ports)
    K += sparse.csr_matrix(
        (port_K.ravel(), (np.repeat(pi, len(pi)), np.tile(pi, len(pi)))), shape=K.shape
    )
    response = np.zeros(len(ids))
    response[pi] = port_K.sum(axis=0)
    if bound_only:
        from gluteal_strain_bound import strain_limit

        gradient = np.zeros((len(ids), 3))
        gradient[pi] = np.einsum("i,aibj->bj", n, assembly.astype(float))
        bound = strain_limit(ref[ids], x[ids], cells, free, gradient, bound_iterations)
        bound.update(
            launch_sha256=digest(src),
            source_matrix_sha256=digest(matrix),
            radius_m=radius,
        )
        (out / "strain-bound.json").write_text(json.dumps(bound, indent=2) + "\n")
        return bound
    direction = minimum_energy_direction(K, response, free)
    check = None
    if muscle_assets is not None:
        from qualify_gluteal_preload import PreloadCheck

        check = PreloadCheck(parent.parent, muscle_assets, assembly, ports, n, x)
    base_flags = cell_failures(ref[ids], x[ids], cells)
    receipt = case / "native-traces/accepted-geometry/step-2.receipt.json"
    body_poses = {
        b["body_index"]: b
        for b in json.loads(receipt.read_bytes())["initial_anatomical_registration"][
            "body_poses"
        ]
    }
    cortical = banks(verified(cfg["argv"][3]))

    def crossings(points):
        _, _, pairs, _ = wall_cortex_intersections(
            points, out / "local-walls.npz", cortical, body_poses
        )
        return {tuple(p[:5]) for p in pairs if p[5]}

    opening = crossings(x)
    trials = []
    for half in range(18):
        force = 8.0 / 2**half
        protected = set()
        mobile = free.copy()
        mode = direction
        success = False
        for retry in range(5 if protect_cells else 1):
            if protected or not np.array_equal(free, mobile):
                zz = cells[np.asarray(sorted(protected), dtype=int)]
                try:
                    mode = preserve_cell_shapes(K, response, mobile, zz)
                except ValueError as error:
                    trials.append(
                        dict(target_N=force, unavailable_direction=str(error))
                    )
                    break
            z = x[ids] + force * mode[:, None] * n
            change = z - ref[ids]
            hi = change.astype("f4").astype(float)
            z = ref[ids] + (hi + (change - hi).astype("f4").astype(float))
            z[~mobile] = x[ids[~mobile]]
            max_m = float(np.linalg.norm(z - x[ids], axis=1).max())
            trial = dict(
                target_N=force,
                maximum_displacement_m=max_m,
                preserved_cells=len(protected),
                preserved_wall_nodes=int(np.sum(free & ~mobile)),
            )
            trials.append(trial)
            if check is None and max_m > 0.0001:
                break
            failures = cell_failures(ref[ids], z, cells) & ~base_flags
            trial["new_cell_failures"] = failures.sum(1).tolist()
            bad = np.flatnonzero(failures.any(axis=0))
            if len(bad):
                protected.update(bad.tolist())
                continue
            if check is not None:
                try:
                    trial["source_material"] = check.compare(z[pi] - x[ports])
                except ValueError as error:
                    trial["nonlinear_rejection"] = str(error)
                    break
                result = trial["source_material"]
                if (
                    result["introduced_cell_failures"]
                    or result["relative_nodal_error"] > 0.01
                    or result["relative_normal_error"] > 0.01
                ):
                    break
            proposed = x.copy()
            proposed[ids] = z
            hit = crossings(proposed)
            trial.update(
                added_pairs=len(hit - opening), cleared_pairs=len(opening - hit)
            )
            if hit == opening:
                success = True
                break
            # Hold just the tissue faces whose exact relation to a cortical face
            # changed, then distribute the target using the remaining material.
            for _, _, role, row, _ in hit ^ opening:
                face = local_walls["OIDC"[role]][row]
                mobile[np.searchsorted(ids, face[np.isin(face, ids)])] = False
        if not success:
            continue
        changed = ids[np.any(z != x[ids], axis=1)]
        if np.intersect1d(changed, np.union1d(outer, anchors)).size:
            raise ValueError("Changed exterior or anatomical attachment")
        keep = set(changed.tolist())
        path = out / "posterior-current.node"
        with source.open() as original, path.open("w") as target:
            target.write(original.readline())
            for index, line in enumerate(original):
                if index in keep:
                    line = (
                        f"{index + 1} "
                        + " ".join(map(repr, proposed[index].tolist()))
                        + "\n"
                    )
                target.write(line)
        result = dict(
            launch=digest(src),
            reference=digest(source),
            candidate=digest(path),
            ports_sha256=digest(parent),
            matrix_sha256=digest(matrix),
            walls_sha256=digest(wall_path),
            attachment_header_sha256=digest(header),
            donor_poses_sha256=digest(case / "native-initial-bodies.json"),
            source_receipt=digest(receipt),
            radius_m=radius,
            port_nodes=len(ports),
            donors=donors.tolist(),
            tissue_nodes=len(ids),
            free_nodes=int(free.sum()),
            affected_cells=len(cells),
            changed_nodes=len(keep),
            directional_work_J=float(0.5 * force**2 * (mode @ (K @ mode))),
            expected_incremental_skeletal_normal_N=float(response @ ((z - x[ids]) @ n)),
            local_opening_pairs=len(opening),
            trials=trials,
        )
        if check is not None:
            result["nonlinear_sources"] = check.inputs
        (out / "posterior-registration.json").write_text(
            json.dumps(result, indent=2) + "\n"
        )
        return result
    (out / "rejected.json").write_text(json.dumps(trials, indent=2) + "\n")
    raise ValueError("No admissible registered load")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native_run", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--strain-bound",
        action="store_true",
        help="bound support with all three material displacement components free",
    )
    parser.add_argument(
        "--nonlinear-muscle-atlas",
        type=Path,
        help="replace the fixed displacement cap by full source-force and strain checks",
    )
    parser.add_argument(
        "--protect-witness-cells",
        action="store_true",
        help="redistribute the preparation displacement around measured cell failures",
    )
    parser.add_argument(
        "--bound-iterations",
        type=int,
        default=0,
        help="optional number of linear relaxation refinements of the path bound",
    )
    args = parser.parse_args()
    result = prepare(
        args.native_run.resolve(),
        args.output.resolve(),
        args.strain_bound,
        args.nonlinear_muscle_atlas,
        args.protect_witness_cells,
        args.bound_iterations,
    )
    if args.strain_bound:
        print(result["upper_incremental_normal_N"], "N upper bound")
    else:
        print(
            result["expected_incremental_skeletal_normal_N"],
            "N;",
            result["changed_nodes"],
            "changed nodes",
        )
