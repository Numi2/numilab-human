import unittest

import numpy as np

from audit_pelvic_material_overlap import patch_boundary
from form_cortical_material_cavity import guarded_cortex, material_cavity


class RegisteredCavityTests(unittest.TestCase):
    def test_embedded_solid_and_crossed_face(self):
        v = np.array([[0., 0., 0.], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
        t = np.array([[0, 1, 2, 3]])
        for offset in [.10, -.04]:
            cortex = .2 * v + np.array([offset, .12, .12])
            g, f = guarded_cortex(cortex, patch_boundary(t), .001)
            _, tri, src, walls, vol = material_cavity(v, t, cortex, g, f)
            self.assertEqual(len(tri), len(src))
            self.assertGreater(np.sum(src >= len(walls)), 0)
            self.assertAlmostEqual(vol[0], vol[1] + vol[2], places=13)
            self.assertLess(vol[1], vol[0])

    def test_same_material_moves_with_physical_nodes(self):
        from embed_cortical_material_cavity import embed_surface
        v = np.array([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]])
        t = np.array([[0,1,2,3]])
        p = np.array([[.2,.3,.1],[0,.5,.25]])
        rows, w = embed_surface(p,v,t,np.array([0]))
        A = np.array([[1., .1, 0.],[0., .98,0.],[.05,0.,1.2]])
        np.testing.assert_allclose(np.einsum('ij,ijk->ik', w, (v@A+.3)[t[rows]]), p@A+.3)
        with self.assertRaises(ValueError):
            embed_surface(np.array([[1.,1.,1.]]),v,t,np.array([0]))

    def test_bonded_interface_uses_identical_parent_weights(self):
        from embed_cortical_material_cavity import share_interface
        p = np.array([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[0.,0.,1.],[0.,0.,-1.]])
        v = np.array([[.2,.3,0.]])
        a = (np.array([[0,1,2,3]]), np.array([[.5,.2,.3,0.]]))
        b = (np.array([[2,0,1,4]]), np.array([[.3,.5,.2,0.]]))
        self.assertEqual(share_interface(p, [v, v.copy()], [a,b]), 1)
        for x, y in zip(a, b, strict=True):
            np.testing.assert_array_equal(x, y)
        np.testing.assert_allclose(a[1][0] @ p[a[0][0]], v[0])

    def test_orientation_follows_native_tissue_and_inward_cortex(self):
        from form_cortical_material_cavity import parent_orientation_failures

        p = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]])
        boundary = np.array([[0, 1, 2]])
        faces = np.array([[0, 1, 2], [2, 1, 0]])
        parents = np.array([0, 1])
        for pose in (p, p * np.array([1., -1., -1.])):
            self.assertEqual(parent_orientation_failures(
                pose, faces, parents, boundary, pose, boundary, pose), 0)
            self.assertEqual(parent_orientation_failures(
                pose, faces[:, ::-1], parents, boundary, pose, boundary, pose), 2)

    def test_identical_interface_faces_require_opposite_winding(self):
        from embed_cortical_material_cavity import verify_interface_faces

        points = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [.25, .25, 0.]])
        surface = dict(points=points, faces=np.array([[0, 1, 3], [1, 2, 3], [2, 0, 3]]),
                       source_face=np.array([0, 0, 0]), original_boundary=np.array([[0, 1, 2]]))
        opposite = dict(surface, faces=surface["faces"][:, ::-1])
        self.assertEqual(verify_interface_faces([surface, opposite]), 3)
        with self.assertRaises(ValueError):
            verify_interface_faces([surface, surface])
        with self.assertRaises(ValueError):
            verify_interface_faces([surface, dict(opposite, faces=np.array([[2, 1, 0]]),
                                                  source_face=np.array([0]))])

    def test_float32_fold_repaired_on_one_source_facet(self):
        from form_cortical_material_cavity import condition_emitted_faces
        origin = np.array([.26361256040828357, -.7892640285712372, .11975675574584321])
        u = np.array([.73, .52, .33])
        v = np.cross(u, [0., 0., 1.])
        p = origin + np.array([0*u, .001*u, .00033*u + 1e-10*v, .0005*u - .0004*v])
        layer = dict(faces=np.array([[0,1,2], [1,0,3]]), source_face=np.array([5,5]),
                     node_rows=np.tile(np.arange(4)[:, None], (1,4)),
                     weights=np.tile([1.,0.,0.,0.], (4,1)))
        original = layer["faces"].copy()
        layer["source_face"][1] = 6
        self.assertEqual(condition_emitted_faces(layer, p, p), 0)
        np.testing.assert_array_equal(original, layer["faces"])
        layer["source_face"][1] = 5
        self.assertEqual(condition_emitted_faces(layer, p, p), 1)
        self.assertEqual(set(layer["faces"].ravel()), {0,1,2,3})
        self.assertEqual(condition_emitted_faces(layer, p, p), 0)
