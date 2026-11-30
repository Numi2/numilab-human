"""Prepare a local, face-attributed material boundary outside a registered cortical solid."""

import numpy as np
from igl.copyleft import cgal

from audit_pelvic_material_overlap import oriented_solid_faces, patch_boundary, signed_volume


def guarded_cortex(points, faces, clearance_m):
    """Offset an oriented cortex and prove that its closed solid contains the original."""
    points = np.asarray(points, dtype=float)
    faces = oriented_solid_faces(points, np.asarray(faces, dtype=np.int64))
    if not np.isfinite(clearance_m) or clearance_m <= 0:
        raise ValueError("Expected a positive cortical registration clearance")
    tri = points[faces]
    normals = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    normal = np.zeros_like(points)
    for indices in faces.T:
        np.add.at(normal, indices, normals)
    length = np.linalg.norm(normal, axis=1)
    if not np.isfinite(length).all() or np.any(length == 0):
        raise ValueError("Degenerate cortical vertex normal")
    guard = points + clearance_m * normal / length[:, None]
    oriented_solid_faces(guard, faces)
    if len(cgal.intersect_other(points, faces, guard, faces, detect_only=True, first_only=True)[0]):
        raise ValueError("Guard crosses the original cortex")
    remnant, remainder, _ = cgal.mesh_boolean(points, faces, guard, faces, "minus")
    if len(remainder) or signed_volume(remnant, remainder):
        raise ValueError("Cortical guard misses part of the original bone")
    return guard, faces


def material_cavity(points, cells, cortex, guard, cortical_faces):
    """Clip a connected material patch; return its surface and parent face for every triangle.

    A parent index below len(original_boundary) refers to the material. Larger
    indices identify a specific face of the guarded cortex. Points are in metres.
    """
    boundary = patch_boundary(cells)
    nodes, indices = np.unique(boundary, return_inverse=True)
    local, face = points[nodes], indices.reshape(-1, 3)
    # Auditing local connectivity does not assume that different material layers
    # share the same orientation at their internal interface.
    if signed_volume(local, face) <= 0:
        raise ValueError("Material boundary orientation or volume is invalid")
    result, triangles, ancestry = cgal.mesh_boolean(local, face, guard, cortical_faces, "minus")
    cut, cut_faces, _ = cgal.mesh_boolean(local, face, guard, cortical_faces, "intersect")
    if not len(triangles) or not len(cut_faces):
        raise ValueError("Missing retained or displaced material")
    ancestry = np.asarray(ancestry).ravel()
    if ancestry.shape != (len(triangles),) or np.any(ancestry < 0) or np.any(ancestry >= len(face) + len(cortical_faces)):
        raise ValueError("Missing face ancestry")
    original = signed_volume(local, face)
    retained = signed_volume(result, triangles)
    displaced = signed_volume(cut, cut_faces)
    if min(retained, displaced) <= 0 or abs(retained + displaced - original) > original * 1e-8:
        raise ValueError("Clipped volumes do not close")
    if len(cgal.intersect_other(result, triangles, cortex, cortical_faces, detect_only=True, first_only=True)[0]):
        raise ValueError("Retained material surface crosses the registered bone")
    remnant, residual_faces, _ = cgal.mesh_boolean(result, triangles, cortex, cortical_faces, "intersect")
    if len(residual_faces) or signed_volume(remnant, residual_faces):
        raise ValueError("Retained material occupies the registered bone")
    # CGAL may cyclically permute a triangle across runs. Select a stable
    # starting vertex without reversing its orientation or changing its parent.
    columns = (np.argmin(triangles, axis=1)[:, None] + np.arange(3)) % 3
    triangles = np.take_along_axis(triangles, columns, axis=1)
    return result, triangles, ancestry, boundary, (original, retained, displaced)


def parent_normals(parents, material_faces, material_points, bone_faces, bone_points):
    """Use outward tissue-face normals and inward cortex normals for the cavity."""
    tissue = parents < len(material_faces)
    reference = np.empty((len(parents), 3))
    tri = material_points[material_faces[parents[tissue]]]
    reference[tissue] = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    tri = bone_points[bone_faces[parents[~tissue] - len(material_faces)]]
    reference[~tissue] = np.cross(tri[:, 2] - tri[:, 0], tri[:, 1] - tri[:, 0])
    return reference


def parent_orientation_failures(vertices, faces, parents, material_faces, material_points, bone_faces, bone_points):
    reference = parent_normals(parents, material_faces, material_points, bone_faces, bone_points)
    tri = vertices[faces]
    child = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    return int(np.count_nonzero(~(np.einsum("ij,ij->i", child, reference) > 0)))


def check_emitted_layers(layers, material_points, cortex, cortex_faces, *, float32):
    """Certify the same embedded triangles at the supplied physical state."""
    surfaces = []
    reports = {}
    bone = cortex.astype("f4").astype(float) if float32 else cortex
    for label, layer in layers.items():
        x = np.einsum("ij,ijk->ik", layer["weights"], material_points[layer["node_rows"]])
        y = x.astype("f4").astype(float) if float32 else x
        faces = layer["faces"]
        normals = []
        for xyz in (x, y):
            tri = xyz[faces]
            normals.append(np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]))
        flipped = int((np.einsum("ij,ij->i", *normals) <= 0).sum())
        parent_failures = parent_orientation_failures(
            y, faces, layer["source_face"], layer["original_boundary"], material_points,
            cortex_faces, cortex)
        self_pairs = cgal.remesh_self_intersections(y, faces, detect_only=True)[2]
        cortex_pairs = cgal.intersect_other(y, faces, bone, cortex_faces, detect_only=True)[0]
        _, overlap, _ = cgal.mesh_boolean(y, faces, bone, cortex_faces, "intersect")
        reports[str(label)] = dict(orientation_failures=flipped, parent_orientation_failures=parent_failures,
                                   self_pairs=len(self_pairs),
                                   cortex_pairs=len(cortex_pairs), inside_faces=len(overlap))
        surfaces.extend((y, faces))
    _, overlap, _ = cgal.mesh_boolean(*surfaces, "intersect")
    return dict(layers=reports, shared_volume_faces=len(overlap),
                passed=not len(overlap) and all(not any(r.values()) for r in reports.values()))


def condition_emitted_faces(layer, opening, endpoint, *, cortical_poses=None):
    """Retriangulate a common source facet when world Float32 reverses a triangle.

    Only a convex two-triangle patch on the same original facet may change.
    The four vertices, material parents, cavity boundary and opening volume stay fixed.
    """
    faces = layer["faces"].copy()
    parents = layer["source_face"]
    positions = [np.einsum("ij,ijk->ik", layer["weights"], x[layer["node_rows"]])
                 for x in (opening, endpoint)]

    def normals(x, f):
        tri = x[f]
        return np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])

    reference = None
    if cortical_poses is not None:
        reference = [
            parent_normals(parents, layer["original_boundary"], state, layer["cortical_faces"], bone)
            for state, bone in zip((opening, endpoint), cortical_poses, strict=True)
        ]

    def failures(f, rows):
        bad = np.zeros(len(f), dtype=bool)
        for k, x in enumerate(positions):
            raw = normals(x, f)
            emitted = normals(x.astype("f4").astype(float), f)
            bad |= ~(np.einsum("ij,ij->i", raw, emitted) > 0)
            if reference is not None:
                for normal in (raw, emitted):
                    bad |= ~(np.einsum("ij,ij->i", normal, reference[k][rows]) > 0)
        return bad

    flips = 0
    while True:
        failing = failures(faces, slice(None))
        if not failing.any():
            break
        changed = False
        for i in np.flatnonzero(failing):
            for j in range(3):
                a, b, c = np.roll(faces[i], -j)
                neighbor = np.flatnonzero(np.isin(faces, [a, b]).sum(1) == 2)
                if len(neighbor) != 2:
                    continue
                other = neighbor[neighbor != i][0]
                if parents[other] != parents[i]:
                    continue
                neighbor_face = np.roll(faces[other], -int(np.flatnonzero(faces[other] == b)[0]))
                if neighbor_face[1] != a:
                    continue
                d = neighbor_face[2]
                if c == d or np.any(np.isin(faces, [c, d]).sum(1) == 2):
                    continue
                new = np.array([[c, a, d], [d, b, c]])
                old = faces[[i, other]]
                n0 = normals(positions[0], old)
                n1 = normals(positions[0], new)
                area = np.linalg.norm(n0, axis=1).sum()
                if (np.any(n1 @ n0.sum(0) <= 0) or
                        abs(np.linalg.norm(n1, axis=1).sum() - area) > 1e-9 * area):
                    continue
                if failures(new, [i, other]).any():
                    continue
                faces[[i, other]] = new
                flips += 1
                changed = True
                break
            if changed:
                break
        if not changed:
            break
    layer["faces"] = faces
    return flips
