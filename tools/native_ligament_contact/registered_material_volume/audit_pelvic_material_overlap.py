"""Measure registered dermal and adipose mass inside registered cortical solids (the pelvis by default)."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from igl.copyleft import cgal

from audit_registered_cortical_occupancy import banks, digest, read_material_capture
from measure_registered_overlap_mass import overlap_mass


def signed_volume(points, faces):
    if not len(faces):
        return 0.0
    # Boolean output can reorder faces and rotate the starting corner. Anchor
    # the sum geometrically so these equivalent representations replay exactly.
    order = np.lexsort(points.T[::-1])
    rank = np.empty_like(order)
    rank[order] = np.arange(len(order))
    start = np.argmin(rank[faces], axis=1)
    corners = np.take_along_axis(faces, (start[:, None] + np.arange(3)) % 3, axis=1)
    t = points[corners] - points[order[0]]
    terms = np.einsum("ij,ij->i", t[:, 0], np.cross(t[:, 1], t[:, 2]))
    return math.fsum(terms) / 6


def patch_boundary(cells):
    oriented = cells[:, [(1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1)]].reshape(-1, 3)
    _, first, count = np.unique(
        np.sort(oriented, axis=1), axis=0, return_index=True, return_counts=True
    )
    if np.max(count) > 2:
        raise ValueError("Selected cell face has more than two owners")
    return oriented[first[count == 1]]


def oriented_solid_faces(points, faces):
    edges = faces[:, [(0, 1), (1, 2), (2, 0)]].reshape(-1, 2)
    _, index, count = np.unique(
        np.sort(edges, axis=1), axis=0, return_inverse=True, return_counts=True
    )
    if np.any(count != 2) or np.any(
        np.bincount(index, weights=np.sign(edges[:, 1] - edges[:, 0])) != 0
    ):
        raise ValueError("Cortical bank is not a closed edge-oriented boundary")
    return faces if signed_volume(points, faces) > 0 else faces[:, ::-1].copy()


def audit(run, output, cortical_bank=None, *, prepare_clearance_m=None):
    if prepare_clearance_m is not None and (
        cortical_bank is None or not np.isfinite(prepare_clearance_m) or prepare_clearance_m <= 0
    ):
        raise ValueError("Preparing a cavity requires one cortical bank and a positive clearance")
    cfg = json.loads((run / "launch.json").read_bytes())
    env = cfg["environment"]
    pre = "NUMI_HUMAN_PHYSICAL_SKIN_REGISTERED_VOLUME_PREFLIGHT_"
    elements, reference, labels = (
        Path(env[pre + k]) for k in ("TETGEN_ELEMENTS", "TETGEN_NODE", "CHILD_LABELS")
    )
    raw = np.loadtxt(elements, skiprows=1, usecols=(1, 2, 3, 4, 5), dtype=np.int64)
    lab = np.loadtxt(labels, delimiter=",", skiprows=1, usecols=(1,), dtype=np.int64)
    if set(np.unique(lab)) != {15, 16} or not np.array_equal(raw[:, 4], lab):
        raise ValueError("Unmatched source material labels")
    source = Path(cfg["argv"][3])
    x, poses, cells, tags, receipt, obs = read_material_capture(
        run, source, reference, elements, labels, raw[:, :4] - 1, lab
    )
    mass = np.empty(len(raw))
    sources = {}
    for material, name in ((15, "SKIN"), (16, "FAT")):
        path = Path(
            env[
                "NUMI_HUMAN_PHYSICAL_SKIN_REGISTERED_VOLUME_RECORDED_ALLOCATION_"
                + name
                + "_CHILD_MASS_CSV"
            ]
        )
        if cfg["pins"].get(str(path)) != digest(path):
            raise ValueError("Changed material mass allocation")
        mass[lab == material] = np.loadtxt(
            path, skiprows=1, delimiter=",", usecols=(2,)
        )
        sources[name] = digest(path)
    if "NUMI_HUMAN_SKIN_FAT_FIXED_CAVITIES_NPZ" in env:
        with np.load(env["NUMI_HUMAN_SKIN_FAT_FIXED_CAVITIES_NPZ"]) as change:
            mass = np.r_[
                mass[change["retained_input_cell_rows"]], change["replacement_mass_kg"]
            ]
    if len(mass) != len(cells) or not np.isfinite(mass).all() or mass.min() <= 0:
        raise ValueError("Missing accepted cell mass")
    source_banks = banks(source)
    manifest = source.with_suffix(".manifest.json")
    anchors = json.loads(manifest.read_bytes())["source"]["anchors"]
    if cortical_bank is None:
        owners = {row["core_body_index"] for row in anchors if row["myosim_body"] == "pelvis"}
        if len(owners) != 1:
            raise ValueError("Pelvic owner is ambiguous")
        body = owners.pop()
        selected = [key for key in source_banks if key[0] == body]
        if len(selected) != 2:
            raise ValueError("Expected both registered pelvic banks")
        prefix = "pelvic"
    else:
        body, bank_id = cortical_bank
        if (body, bank_id) not in source_banks:
            raise ValueError(f"Unknown registered cortical bank {body}/{bank_id}")
        selected = [(body, bank_id)]
        prefix = f"cortex-{body}-{bank_id}"
    rot, translation = poses[body]
    solids = []
    for key in selected:
        faces, vertices, _ = source_banks[key]
        v, ix = np.unique(vertices, axis=0, return_inverse=True)
        v = rot.apply(v) + translation
        solids.append((key[1], v, oriented_solid_faces(v, ix[faces])))
    if len(solids) == 2:
        _, v0, f0 = solids[0]
        _, v1, f1 = solids[1]
        union, face, _ = cgal.mesh_boolean(v0, f0, v1, f1, "intersect")
        if len(face) and abs(signed_volume(union, face)) > 1e-18:
            raise ValueError("Pelvic volumes overlap")
    output.mkdir(parents=True, exist_ok=True)
    reports = []
    owned = {}
    cavity_layers = {}
    if prepare_clearance_m is not None:
        from form_cortical_material_cavity import guarded_cortex, material_cavity, check_emitted_layers, condition_emitted_faces
        from embed_cortical_material_cavity import embed_surface, share_interface, verify_interface_faces

        _, accepted_cortex, cortex_faces = solids[0]
        from scipy.spatial.transform import Rotation

        # read_material_capture already matched the opening node rows to their
        # pinned source and authenticated the final positions, bone poses and time.
        opening_path = Path(env["NUMI_HUMAN_CURRENT_MATERIAL_TETGEN_NODE"])
        opening = np.loadtxt(opening_path, skiprows=1, usecols=(1, 2, 3))
        opening_poses = json.loads(receipt.read_bytes())["initial_anatomical_registration"]["body_poses"]
        opening_pose, = [p for p in opening_poses if p["body_index"] == body]
        source_cortex = (Rotation.from_quat(opening_pose["quaternion_xyzw"]).apply(
            np.unique(source_banks[selected[0]][1], axis=0))
                         + opening_pose["position_m"])
        guard, guard_faces = guarded_cortex(source_cortex, cortex_faces, prepare_clearance_m)
    for material in (15, 16):
        rows = np.flatnonzero(tags == material)
        tet = x[cells[rows]]
        low = tet.min(1)
        high = tet.max(1)
        if prepare_clearance_m is not None:
            # Include a collar so the guard can never cut the artificial selection boundary.
            collar = 5 * prepare_clearance_m
            opening_cells = opening[cells[rows]]
            local = rows[((opening_cells.min(1) <= guard.max(0) + collar)
                          & (opening_cells.max(1) >= guard.min(0) - collar)).all(1)]
            del opening_cells
            if not len(local):
                raise ValueError("No material in the selected cortical neighborhood")
            verts, faces, ancestry, old_faces, volumes = material_cavity(
                opening, cells[local], source_cortex, guard, guard_faces)
            parents, w = embed_surface(verts, opening, cells, local)
            cut_rows, fractions, kg, bary = overlap_mass(
                opening, cells[local], mass[local], guard, guard_faces, volumes[2])
            cavity_layers[material] = dict(
                points=verts, faces=faces, original_boundary=old_faces,
                source_face=ancestry, cortical_faces=guard_faces, source_cell=parents,
                node_rows=cells[parents].copy(), weights=w, displaced_cell_rows=local[cut_rows],
                displaced_fraction=fractions, displaced_kg=kg, displaced_parent_barycentric=bary,
            )
        for bank, v, f in solids:
            local = rows[((low <= v.max(0)) & (high >= v.min(0))).all(1)]
            if not len(local):
                reports.append(
                    {
                        "bank": bank,
                        "material": material,
                        "cells": 0,
                        "volume_ml": 0.0,
                        "mass_g": 0.0,
                    }
                )
                continue
            z = cells[local]
            surface = patch_boundary(z)
            nodes, idx = np.unique(surface, return_inverse=True)
            clipped, cf, _ = cgal.mesh_boolean(
                x[nodes], idx.reshape(-1, 3), v, f, "intersect"
            )
            volume = signed_volume(clipped, cf)
            ids, share, kg, bary = overlap_mass(x, z, mass[local], v, f, volume)
            ids = local[ids]
            key = f"{bank}_{material}"
            if len(ids):
                owned.update(
                    {
                        key + "_cell_rows": ids,
                        key + "_node_rows": cells[ids],
                        key + "_volume_fraction": share,
                        key + "_mass_kg": kg,
                        key + "_parent_barycentric": bary,
                    }
                )
            reports.append(
                {
                    "bank": bank,
                    "material": material,
                    "cells": len(ids),
                    "volume_ml": volume * 1e6,
                    "mass_g": kg.sum() * 1000,
                }
            )
    dest = output / f"{prefix}-cell-mass.npz"
    np.savez_compressed(dest, **owned)
    result = {
        "native_launch_sha256": digest(run / "launch.json"),
        "accepted_receipt_sha256": obs["receipt_sha256"],
        "physical_nodes_sha256": obs["accepted_node_sha256"],
        "anatomy_sha256": digest(source),
        "anatomical_identity_sha256": digest(manifest),
        "mass_allocation_sha256": sources,
        "cell_ledger_sha256": digest(dest),
        "regions": reports,
    }
    if cavity_layers:
        layers = [cavity_layers[k] for k in (15, 16)]
        shared = share_interface(opening, [layer["points"] for layer in layers],
                                 [(layer["node_rows"], layer["weights"]) for layer in layers])
        flips = {str(k): condition_emitted_faces(layer, opening, x, cortical_poses=(source_cortex, accepted_cortex)) for k, layer in cavity_layers.items()}
        shared_faces = verify_interface_faces(layers)
        frames = {}
        for name, points, bone in (("opening", opening, source_cortex), ("accepted", x, accepted_cortex)):
            for narrow in (False, True):
                key = f"{name}_{'float32' if narrow else 'compensated'}"
                frames[key] = check_emitted_layers(cavity_layers, points, bone, cortex_faces,
                                                   float32=narrow)
        if not all(frame["passed"] for frame in frames.values()):
            rejected = output / f"{prefix}-cavity-rejected.json"
            rejected.write_text(json.dumps(frames, indent=2) + "\n")
            raise ValueError(f"Material cavity failed its endpoint geometry check: {rejected}")
        outputs = {}
        for material, layer in cavity_layers.items():
            path = output / f"{prefix}-material-{material}-cavity.npz"
            np.savez_compressed(path, **layer)
            outputs[str(material)] = dict(sha256=digest(path), displaced_kg=float(layer["displaced_kg"].sum()))
        result["prepared_cavity"] = dict(clearance_m=prepare_clearance_m, shared_vertices=shared, shared_triangles=shared_faces,
                                         layers=outputs, endpoint_geometry=frames, within_facet_flips=flips, mass_reallocated=False)
    if cortical_bank is not None:
        result["cortical_body"] = body
        result["cortical_bank"] = bank_id
    (output / f"{prefix}-material.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("accepted_run", type=Path)
    parser.add_argument("output_directory", type=Path)
    parser.add_argument("--cortical-bank", nargs=2, type=int, metavar=("BODY", "BANK"))
    parser.add_argument("--prepare-cavity-um", type=float,
                        help="Prepare a source-bound cavity at opening and check it through the accepted endpoint")
    args = parser.parse_args()
    result = audit(args.accepted_run.resolve(), args.output_directory.resolve(), args.cortical_bank,
                   prepare_clearance_m=None if args.prepare_cavity_um is None else 1e-6 * args.prepare_cavity_um)
    print(
        "Registered cortical overlap",
        sum(r["volume_ml"] for r in result["regions"]),
        "mL,",
        sum(r["mass_g"] for r in result["regions"]),
        "g",
    )
