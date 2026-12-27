import random
import sys
import unittest
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from smoothpoly.model import (
    Polytope, box, cayley, census, cross_polytope, lawrence, prism,
    reeve, simplex, smooth_polygon, stellar_triangulation,
    tetra_volume, truncated_box,
)


class TestSmooth(unittest.TestCase):
    def test_box_always_smooth(self):
        for a, b, c in product(range(1, 5), repeat=3):
            self.assertTrue(box(a, b, c).is_smooth())

    def test_simplex_smooth_iff_c1(self):
        for a, b, c in product(range(-2, 3), range(-2, 3), range(1, 4)):
            self.assertEqual(simplex(a, b, c).is_smooth(), c == 1)

    def test_lawrence_always_smooth(self):
        for p, q in product(range(-3, 4), repeat=2):
            self.assertTrue(lawrence(p, q).is_smooth())

    def test_cayley_always_smooth(self):
        for a, b, c in product(range(1, 4), repeat=3):
            self.assertTrue(cayley(a, b, c).is_smooth())

    def test_octagon_prism_smooth_with_octagonal_facet(self):
        P = prism(smooth_polygon(3))
        self.assertTrue(P.is_smooth())
        self.assertEqual(max(P.facet_sizes()), 8)
        self.assertEqual(len(P.lattice_points()), 24)

    def test_cross_polytope_not_simple(self):
        P = cross_polytope()
        self.assertFalse(P.is_simple())
        self.assertFalse(P.is_smooth())

    def test_reeve_not_smooth(self):
        for r in range(2, 7):
            self.assertFalse(reeve(r).is_smooth())
        self.assertTrue(reeve(1).is_smooth())


class TestEhrhart(unittest.TestCase):
    def test_box_ehrhart(self):
        P = box(2, 2, 2)
        self.assertEqual(P.ehrhart_values(3), [1, 27, 125, 343])
        self.assertEqual([str(c) for c in P.ehrhart_coefficients()],
                         ["8", "12", "6", "1"])
        self.assertEqual(P.h_star(), (1, 23, 23, 1))

    def test_reeve_h_star(self):
        for r in range(1, 8):
            P = reeve(r)
            self.assertEqual(len(P.lattice_points()), 4)  # empty
            self.assertEqual(P.normalized_volume(), r)
            self.assertEqual(P.h_star(), (1, 0, r - 1, 0))

    def test_reciprocity_census(self):
        cen = census(list(product((0, 1), repeat=3)))
        self.assertEqual(len(cen), 151)
        for _, P in cen:
            c3, c2, c1, c0 = P.ehrhart_coefficients()
            self.assertEqual(-c3 + c2 - c1 + c0,
                             -len(P.interior_points()))
            self.assertEqual(sum(P.h_star()), P.normalized_volume())

    def test_no_negative_ehrhart_in_families(self):
        fams = [box(3, 2, 1), lawrence(2, -1), cayley(3, 2, 4),
                prism(smooth_polygon(4), 2),
                truncated_box(3, {(0, 0, 0): 1, (3, 3, 3): 2})]
        for P in fams:
            self.assertTrue(all(c >= 0
                                for c in P.ehrhart_coefficients()))

    def test_codegree(self):
        self.assertEqual(simplex(0, 0, 1).codegree(), 4)
        self.assertEqual(box(1, 1, 1).codegree(), 2)
        self.assertEqual(reeve(3).codegree(), 2)


class TestCensus(unittest.TestCase):
    def test_cube_census(self):
        cen = census(list(product((0, 1), repeat=3)))
        smooth = [P for _, P in cen if P.is_smooth()]
        self.assertEqual(len(smooth), 69)
        self.assertTrue(all(max(P.facet_sizes()) <= 4 for P in smooth))

    def test_truncated_cube_smooth_octagon_facet(self):
        corners = list(product((0, 3), repeat=3))
        cuts = {c: 1 for c in corners}
        P = truncated_box(3, cuts)
        self.assertTrue(P.is_smooth())
        self.assertEqual(max(P.facet_sizes()), 8)


class TestTriangulation(unittest.TestCase):
    def test_stellar_volume_conserved(self):
        for P in [box(2, 2, 2), prism(smooth_polygon(3)), reeve(3),
                  cross_polytope(), lawrence(1, 1)]:
            tets = stellar_triangulation(P)
            self.assertEqual(sum(tetra_volume(t) for t in tets),
                             P.normalized_volume())

    def test_stellar_box_unimodular(self):
        tets = stellar_triangulation(box(2, 2, 2))
        self.assertTrue(all(tetra_volume(t) == 1 for t in tets))
        self.assertEqual(len(tets), 48)

    def test_stellar_reeve_stuck(self):
        tets = stellar_triangulation(reeve(3))
        self.assertEqual([tetra_volume(t) for t in tets], [3])

    def test_stellar_octagon_prism_stuck(self):
        P = prism(smooth_polygon(3))
        pts = P.lattice_points()
        for apex in P.vertices[:4]:
            for seed in range(3):
                order = pts[:]
                random.Random(seed).shuffle(order)
                tets = stellar_triangulation(P, apex=apex,
                                             point_order=order)
                self.assertGreater(
                    max(tetra_volume(t) for t in tets), 1)


if __name__ == "__main__":
    unittest.main()
