"""Exact small-scale model of smooth lattice 3-polytopes.

Standard library only.  All arithmetic is exact (integers and
``fractions.Fraction``); floating point is never used.

A lattice 3-polytope is *smooth* when at every vertex exactly three
edges meet and the three primitive edge vectors form a Z-basis
(determinant +-1).  The lab computes, exactly:

* facets (primitive integer normals), vertices and edges of the convex
  hull of a finite set of lattice points, by enumerating supporting
  planes through triples of points;
* smoothness at every vertex;
* lattice points, interior points, the Ehrhart polynomial (by counting
  lattice points in dilations and interpolating exactly), the h*-vector,
  normalized volume, codegree and delta;
* a stellar-subdivision ("pulling-style") unimodular triangulation
  attempt: fan-triangulate from a vertex, then repeatedly split any
  tetrahedron that contains a lattice point other than its vertices.
  The process ends with unimodular tetrahedra, or with empty
  tetrahedra of normalized volume > 1 (an obstruction, e.g. Reeve
  tetrahedra).  Regularity of the triangulation is *not* checked.

Inspired by the abstract of arXiv:2612.37894, "Smooth 3-polytopes"
(Christian Haase, Kyle Huang, submitted 22 Dec 2026), which classifies
all 12,589 smooth 3-polytopes with at most 50 lattice points, reports
that all of them satisfy Oda's conjecture with a regular unimodular
triangulation, produces the smallest smooth polytope with a negative
Ehrhart coefficient, and states a combinatorial proof that a smooth
3-polytope must have triangular or quadrilateral faces.  This lab only
read the abstract; it does not reproduce the classification or proofs.
It formalizes the mechanisms exactly at small scale and checks them on
exhaustive small censuses and parametric families.
"""

from fractions import Fraction
from itertools import combinations, product
from math import gcd


# ---------------------------------------------------------------- vectors

def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0])


def det3(a, b, c):
    return dot(a, cross(b, c))


def primitive(v):
    g = gcd(gcd(abs(v[0]), abs(v[1])), abs(v[2]))
    if g == 0:
        raise ValueError("zero vector has no primitive direction")
    return (v[0] // g, v[1] // g, v[2] // g)


def rank3(vecs):
    """Rank (capped at 3) of a list of integer 3-vectors, exact."""
    rows = [list(v) for v in vecs if any(v)]
    rank = 0
    for col in range(3):
        piv = None
        for i in range(rank, len(rows)):
            if rows[i][col] != 0:
                piv = i
                break
        if piv is None:
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        pv = rows[rank][col]
        for i in range(len(rows)):
            if i != rank and rows[i][col] != 0:
                f = rows[i][col]
                rows[i] = [pv * rows[i][j] - f * rows[rank][j]
                           for j in range(3)]
        rank += 1
        if rank == 3:
            break
    return rank


# ---------------------------------------------------------------- polytope

class Polytope:
    """Convex hull of lattice points, assumed full-dimensional."""

    def __init__(self, points):
        pts = sorted(set(points))
        if len(pts) < 4:
            raise ValueError("need at least 4 points")
        self.input_points = pts
        facets = {}
        for a, b, c in combinations(pts, 3):
            n = cross(sub(b, a), sub(c, a))
            if n == (0, 0, 0):
                continue
            d = dot(n, a)
            vals = [dot(n, p) - d for p in pts]
            if all(v <= 0 for v in vals):
                pass
            elif all(v >= 0 for v in vals):
                n = (-n[0], -n[1], -n[2])
                d = -d
            else:
                continue
            pn = primitive(n)
            g = gcd(gcd(abs(n[0]), abs(n[1])), abs(n[2]))
            facets[(pn, d // g)] = True
        if len(facets) < 4:
            raise ValueError("points are not full-dimensional")
        # A supporting plane through triples is a facet only if the
        # points on it span the plane (rank 2); drop degenerate planes.
        self.facets = []
        for (n, d) in sorted(facets):
            on = [p for p in pts if dot(n, p) == d]
            base = on[0]
            if rank3([sub(p, base) for p in on[1:]]) >= 2:
                self.facets.append((n, d))
        if len(self.facets) < 4:
            raise ValueError("points are not full-dimensional")
        # Vertices: input points whose incident facet normals span R^3.
        self.vertices = []
        for p in pts:
            normals = [n for (n, d) in self.facets if dot(n, p) == d]
            if rank3(normals) == 3:
                self.vertices.append(p)
        # Edges: vertex pairs sharing at least two facets lie on the
        # intersection line of those facet planes, i.e. on one edge.
        self.edges = []
        for u, v in combinations(self.vertices, 2):
            shared = sum(1 for (n, d) in self.facets
                         if dot(n, u) == d and dot(n, v) == d)
            if shared >= 2:
                self.edges.append((u, v))
        self._neighbours = {v: [] for v in self.vertices}
        for u, v in self.edges:
            self._neighbours[u].append(v)
            self._neighbours[v].append(u)
        self._lattice_cache = {}

    # -- basic data -----------------------------------------------------
    def neighbours(self, v):
        return list(self._neighbours[v])

    def facet_vertices(self, facet):
        n, d = facet
        return [v for v in self.vertices if dot(n, v) == d]

    def facet_sizes(self):
        return sorted(len(self.facet_vertices(f)) for f in self.facets)

    def is_simple(self):
        return all(len(self._neighbours[v]) == 3 for v in self.vertices)

    def vertex_determinants(self):
        """|det| of primitive edge vectors at each simple vertex."""
        out = {}
        for v in self.vertices:
            nb = self._neighbours[v]
            if len(nb) == 3:
                vecs = [primitive(sub(w, v)) for w in nb]
                out[v] = abs(det3(*vecs))
            else:
                out[v] = None
        return out

    def is_smooth(self):
        return all(d == 1 for d in self.vertex_determinants().values())

    # -- lattice points and Ehrhart theory ------------------------------
    def lattice_points(self, t=1):
        """Lattice points of the t-th dilation tP (t >= 0)."""
        if t in self._lattice_cache:
            return self._lattice_cache[t]
        if t == 0:
            pts = [(0, 0, 0)]
            self._lattice_cache[t] = pts
            return pts
        lo = [t * min(v[i] for v in self.vertices) for i in range(3)]
        hi = [t * max(v[i] for v in self.vertices) for i in range(3)]
        pts = []
        for x in range(lo[0], hi[0] + 1):
            for y in range(lo[1], hi[1] + 1):
                for z in range(lo[2], hi[2] + 1):
                    p = (x, y, z)
                    if all(dot(n, p) <= t * d for (n, d) in self.facets):
                        pts.append(p)
        self._lattice_cache[t] = pts
        return pts

    def interior_points(self, t=1):
        return [p for p in self.lattice_points(t)
                if all(dot(n, p) < t * d for (n, d) in self.facets)]

    def ehrhart_values(self, tmax=4):
        return [len(self.lattice_points(t)) for t in range(tmax + 1)]

    def ehrhart_coefficients(self):
        """Coefficients (c3, c2, c1, c0) of the Ehrhart polynomial.

        Interpolated exactly from L(0..3) and verified against L(4).
        """
        vals = self.ehrhart_values(4)
        # Solve Vandermonde for t = 0..3 by exact Gaussian elimination.
        rows = []
        for t in range(4):
            rows.append([Fraction(t ** 3), Fraction(t ** 2),
                         Fraction(t), Fraction(1), Fraction(vals[t])])
        for col in range(4):
            piv = next(i for i in range(col, 4) if rows[i][col] != 0)
            rows[col], rows[piv] = rows[piv], rows[col]
            pv = rows[col][col]
            rows[col] = [x / pv for x in rows[col]]
            for i in range(4):
                if i != col and rows[i][col] != 0:
                    f = rows[i][col]
                    rows[i] = [rows[i][j] - f * rows[col][j]
                               for j in range(5)]
        coeffs = tuple(rows[i][4] for i in range(4))
        check = sum(coeffs[i] * Fraction(4) ** (3 - i) for i in range(4))
        if check != vals[4]:
            raise ArithmeticError("Ehrhart interpolation failed at t=4")
        return coeffs

    def h_star(self):
        """h*-vector (h0..h3): L(t) = sum_i h_i * C(t+3-i, 3)."""
        vals = self.ehrhart_values(3)
        # C(t+3-i, 3) for t, i in 0..3, exact integers.
        def binom3(m):
            return Fraction(m * (m - 1) * (m - 2), 6)
        rows = []
        for t in range(4):
            rows.append([binom3(t + 3 - i) for i in range(4)]
                        + [Fraction(vals[t])])
        for col in range(4):
            piv = next(i for i in range(col, 4) if rows[i][col] != 0)
            rows[col], rows[piv] = rows[piv], rows[col]
            pv = rows[col][col]
            rows[col] = [x / pv for x in rows[col]]
            for i in range(4):
                if i != col and rows[i][col] != 0:
                    f = rows[i][col]
                    rows[i] = [rows[i][j] - f * rows[col][j]
                               for j in range(5)]
        h = tuple(rows[i][4] for i in range(4))
        if any(x.denominator != 1 for x in h):
            raise ArithmeticError("h* is not integral")
        return tuple(int(x) for x in h)

    def normalized_volume(self):
        vol = 6 * self.ehrhart_coefficients()[0]
        if vol.denominator != 1:
            raise ArithmeticError("normalized volume is not integral")
        return int(vol)

    def codegree(self):
        """Smallest t >= 1 with an interior lattice point in tP."""
        for t in range(1, 9):
            if self.interior_points(t):
                return t
        return None

    def delta(self):
        """Degree = 4 - codegree (for lattice 3-polytopes)."""
        c = self.codegree()
        return None if c is None else 4 - c


# ------------------------------------------------------- triangulation

def tetra_volume(tet):
    a, b, c, d = tet
    return abs(det3(sub(b, a), sub(c, a), sub(d, a)))


def _barycentric(tet, p):
    """Exact barycentric coordinates of p w.r.t. tetrahedron tet."""
    a, b, c, d = tet
    m = [sub(b, a), sub(c, a), sub(d, a)]
    rhs = sub(p, a)
    det = det3(*m)
    if det == 0:
        return None
    coords = []
    for i in range(3):
        cols = list(m)
        cols[i] = rhs
        coords.append(Fraction(det3(*cols), det))
    return (1 - sum(coords), coords[0], coords[1], coords[2])


def _ordered_facet_vertices(poly, facet):
    """Facet vertices in cyclic order (exact angular sort)."""
    from functools import cmp_to_key
    vs = poly.facet_vertices(facet)
    n, _ = facet
    axis = min(range(3), key=lambda i: abs(n[i]))
    e = tuple(1 if i == axis else 0 for i in range(3))
    u = primitive(cross(n, e))
    w = cross(n, u)
    centre = tuple(Fraction(sum(v[i] for v in vs), len(vs))
                   for i in range(3))

    def coords(v):
        rel = tuple(Fraction(v[i]) - centre[i] for i in range(3))
        return (sum(rel[i] * u[i] for i in range(3)),
                sum(rel[i] * w[i] for i in range(3)))

    def half(xy):
        x, y = xy
        return 0 if (y > 0 or (y == 0 and x > 0)) else 1

    def cmp(a, b):
        xa, ya = coords(a)
        xb, yb = coords(b)
        if half((xa, ya)) != half((xb, yb)):
            return -1 if half((xa, ya)) < half((xb, yb)) else 1
        cr = xa * yb - ya * xb
        if cr != 0:
            return -1 if cr > 0 else 1
        return 0

    return sorted(vs, key=cmp_to_key(cmp))


def fan_triangulation(poly, apex=None):
    """Fan from a vertex over facets not containing it."""
    if apex is None:
        apex = poly.vertices[0]
    tets = []
    for facet in poly.facets:
        n, d = facet
        if dot(n, apex) == d:
            continue
        vs = _ordered_facet_vertices(poly, facet)
        for i in range(1, len(vs) - 1):
            tets.append((apex, vs[0], vs[i], vs[i + 1]))
    return tets


def stellar_triangulation(poly, apex=None, point_order=None):
    """Refine the fan triangulation by stellar subdivision.

    Repeatedly split a tetrahedron at a lattice point of P that lies in
    it but is not one of its vertices.  Returns the final list of
    tetrahedra; their normalized volumes sum to the normalized volume
    of P.  All volumes 1 means a unimodular triangulation was found.
    """
    points = (list(point_order) if point_order is not None
              else poly.lattice_points(1))
    tets = [t for t in fan_triangulation(poly, apex)
            if tetra_volume(t) > 0]
    changed = True
    while changed:
        changed = False
        new_tets = []
        for tet in tets:
            split = None
            for p in points:
                if p in tet:
                    continue
                bary = _barycentric(tet, p)
                if bary is not None and all(x >= 0 for x in bary):
                    split = p
                    break
            if split is None:
                new_tets.append(tet)
                continue
            changed = True
            for i in range(4):
                piece = tuple(split if j == i else tet[j]
                              for j in range(4))
                if tetra_volume(piece) > 0:
                    new_tets.append(piece)
        tets = new_tets
    return tets


# ---------------------------------------------------------------- families

def box(a, b, c):
    return Polytope(list(product((0, a), (0, b), (0, c))))


def simplex(a, b, c):
    """conv{0, e1, e2, (a, b, c)}; smooth iff c == 1 (checked)."""
    return Polytope([(0, 0, 0), (1, 0, 0), (0, 1, 0), (a, b, c)])


def reeve(r):
    """Reeve tetrahedron conv{(0,0,0),(1,0,0),(0,1,0),(1,1,r)}."""
    return Polytope([(0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, r)])


def prism(polygon, height=1):
    """Prism over a lattice polygon given by its vertices in order."""
    pts = [(x, y, 0) for (x, y) in polygon]
    pts += [(x, y, height) for (x, y) in polygon]
    return Polytope(pts)


def smooth_polygon(m):
    """Delzant polygon: [0,m]x[0,m] with corners cut by 1 (octagon)."""
    return [(1, 0), (m - 1, 0), (m, 1), (m, m - 1),
            (m - 1, m), (1, m), (0, m - 1), (0, 1)]


def lawrence(p, q):
    """Twisted triangular prism: top triangle shifted by (p, q)."""
    base = [(0, 0, 0), (1, 0, 0), (0, 1, 0)]
    top = [(p, q, 1), (1 + p, q, 1), (p, 1 + q, 1)]
    return Polytope(base + top)


def cayley(a, b, c):
    """Cayley polytope of three segments of lengths a, b, c."""
    return Polytope([(0, 0, 0), (a, 0, 0), (0, 1, 0), (b, 1, 0),
                     (0, 0, 1), (c, 0, 1)])


def truncated_box(n, cuts):
    """[0,n]^3 with corner cuts: dict corner -> depth s.

    Keeps points x whose distance sum to each cut corner is at least
    s.  Vertices lie on cube edges; on each edge only the endpoints of
    the surviving segment can be vertices, so only those are passed
    to the hull construction.
    """
    def ok(p):
        return all(sum(abs(p[i] - corner[i]) for i in range(3)) >= s
                   for corner, s in cuts.items())
    pts = set()
    for axis in range(3):
        others = [i for i in range(3) if i != axis]
        for a in (0, n):
            for b in (0, n):
                seg = []
                for t in range(n + 1):
                    p = [0, 0, 0]
                    p[axis] = t
                    p[others[0]] = a
                    p[others[1]] = b
                    if ok(tuple(p)):
                        seg.append(tuple(p))
                if seg:
                    pts.add(seg[0])
                    pts.add(seg[-1])
    return Polytope(sorted(pts))


def cross_polytope(r=1):
    pts = []
    for i in range(3):
        for s in (r, -r):
            p = [0, 0, 0]
            p[i] = s
            pts.append(tuple(p))
    return Polytope(pts)


def census(grid_points):
    """All full-dimensional hulls of subsets of grid_points.

    Returns list of (subset, Polytope).  Subsets of size < 4 and
    lower-dimensional subsets are skipped.
    """
    out = []
    pts = list(grid_points)
    for mask in range(1 << len(pts)):
        subset = [pts[i] for i in range(len(pts)) if mask >> i & 1]
        if len(subset) < 4:
            continue
        try:
            out.append((subset, Polytope(subset)))
        except ValueError:
            continue
    return out
