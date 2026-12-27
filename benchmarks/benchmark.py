"""Exact benchmark tables for smoothpoly-lab (standard library only)."""

import random
import sys
import time
from collections import Counter
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from smoothpoly.model import (
    Polytope, box, cayley, census, cross_polytope, lawrence, prism,
    reeve, simplex, smooth_polygon, stellar_triangulation,
    tetra_volume, truncated_box,
)


def neg(P):
    return any(c < 0 for c in P.ehrhart_coefficients())


def main():
    t0 = time.time()

    print("== 1. Census subsets: cube {0,1}^3 and 3x2x2 grid ==")
    censuses = {}
    for name, grid in [("cube", list(product((0, 1), repeat=3))),
                       ("3x2x2", list(product(range(3), (0, 1), (0, 1))))]:
        cen = census(grid)
        smooth = [P for _, P in cen if P.is_smooth()]
        censuses[name] = (cen, smooth)
        types = Counter(tuple(P.facet_sizes()) for P in smooth)
        print(f"{name}: full-dim {len(cen)}, smooth {len(smooth)}, "
              f"types {sorted(types.items())}")

    print("\n== 2. Facet sizes: smooth census vs octagonal facet ==")
    _, smooth = censuses["3x2x2"]
    print("max facet size, smooth census:",
          max(max(P.facet_sizes()) for P in smooth))
    octp = prism(smooth_polygon(3))
    print("prism over smooth octagon: smooth", octp.is_smooth(),
          "facet sizes", octp.facet_sizes(),
          "points", len(octp.lattice_points()))

    print("\n== 3. Truncated cube [0,3]^3, corner depths 0..2 ==")
    corners = list(product((0, 3), repeat=3))
    total = sm = ng = 0
    maxfacet = Counter()
    for depths in product((0, 1, 2), repeat=8):
        cuts = {corners[i]: depths[i] for i in range(8) if depths[i]}
        if not cuts:
            continue
        try:
            P = truncated_box(3, cuts)
        except ValueError:
            continue
        total += 1
        if P.is_smooth():
            sm += 1
            maxfacet[max(P.facet_sizes())] += 1
            ng += neg(P)
    print(f"total {total}, smooth {sm}, negative Ehrhart {ng}, "
          f"max-facet distribution {sorted(maxfacet.items())}")

    print("\n== 4. Parametric families: all smooth, no negative Ehrhart ==")
    fams = []
    for a, b, c in product(range(1, 6), repeat=3):
        fams.append(box(a, b, c))
        fams.append(cayley(a, b, c))
    for p, q in product(range(-4, 5), repeat=2):
        fams.append(lawrence(p, q))
    for m in range(3, 9):
        for h in range(1, 5):
            fams.append(prism(smooth_polygon(m), h))
    print(f"families {len(fams)}, smooth "
          f"{sum(P.is_smooth() for P in fams)}, negative Ehrhart "
          f"{sum(neg(P) for P in fams)}")

    print("\n== 5. Simplex conv{0,e1,e2,(a,b,c)} and Reeve tetrahedra ==")
    sm_c = Counter()
    for a, b, c in product(range(-3, 4), range(-3, 4), range(1, 5)):
        if simplex(a, b, c).is_smooth():
            sm_c[c] += 1
    print("smooth simplex count by c:", sorted(sm_c.items()), "of 196")
    for r in range(1, 9):
        P = reeve(r)
        print(f"Reeve r={r}: points {len(P.lattice_points())}, "
              f"vol {P.normalized_volume()}, h* {P.h_star()}, "
              f"smooth {P.is_smooth()}, codegree {P.codegree()}")

    print("\n== 6. Scaled Lawrence prisms ==")
    total = sm = ng = 0
    for a, b, p, q in product(range(1, 4), range(1, 4),
                              range(-2, 3), range(-2, 3)):
        P = Polytope([(0, 0, 0), (1, 0, 0), (0, 1, 0),
                      (p, q, 1), (p + a, q, 1), (p, q + b, 1)])
        total += 1
        if P.is_smooth():
            sm += 1
            ng += neg(P)
    print(f"total {total}, smooth {sm}, negative Ehrhart (smooth) {ng}")

    print("\n== 7. h*, codegree, volume vs points (smooth census) ==")
    print("codegree:", sorted(Counter(P.codegree()
                                       for P in smooth).items()))
    print("h* types:", Counter(P.h_star() for P in smooth).most_common(4))
    diffs = [P.normalized_volume() - len(P.lattice_points())
             for P in smooth]
    print(f"vol - points: min {min(diffs)}, max {max(diffs)}, "
          f"equality {sum(d == 0 for d in diffs)}/{len(diffs)}")
    print("h* palindromic:", sum(P.h_star() == P.h_star()[::-1]
                                  for P in smooth))

    print("\n== 8. Ehrhart reciprocity and h* sum checks (census) ==")
    cen, _ = censuses["3x2x2"]
    bad = 0
    for _, P in cen:
        c3, c2, c1, c0 = P.ehrhart_coefficients()
        if -c3 + c2 - c1 + c0 != -len(P.interior_points()):
            bad += 1
        if sum(P.h_star()) != P.normalized_volume():
            bad += 1
    print(f"polytopes {len(cen)}, reciprocity/h*-sum violations {bad}")

    print("\n== 9. Stellar triangulation: greedy gets stuck ==")
    uni = 0
    maxvol = Counter()
    for P in smooth:
        tets = stellar_triangulation(P)
        mv = max(tetra_volume(t) for t in tets)
        maxvol[mv] += 1
        uni += mv == 1
    print(f"smooth census {len(smooth)}, unimodular {uni}, "
          f"max piece volume {sorted(maxvol.items())}")
    pts = octp.lattice_points()
    succ = tries = 0
    best = 99
    for apex in octp.vertices:
        for seed in range(5):
            order = pts[:]
            random.Random(seed).shuffle(order)
            tets = stellar_triangulation(octp, apex=apex,
                                         point_order=order)
            tries += 1
            mv = max(tetra_volume(t) for t in tets)
            best = min(best, mv)
            succ += mv == 1
    print(f"octagon prism: tries {tries}, unimodular {succ}, "
          f"best max piece volume {best}, vol {octp.normalized_volume()}")

    print("\n== 10. Random larger truncations (seeded) ==")
    rng = random.Random(11)
    total = sm = ng = maxpts = 0
    for _ in range(500):
        n = rng.choice((4, 5, 6))
        corners = list(product((0, n), repeat=3))
        cuts = {c: rng.randint(0, 3) for c in corners}
        cuts = {c: s for c, s in cuts.items() if s}
        if not cuts:
            continue
        try:
            P = truncated_box(n, cuts)
        except ValueError:
            continue
        total += 1
        if P.is_smooth():
            sm += 1
            maxpts = max(maxpts, len(P.lattice_points()))
            ng += neg(P)
    print(f"total {total}, smooth {sm}, negative Ehrhart {ng}, "
          f"max points (smooth) {maxpts}")
    cross = cross_polytope()
    print("cross-polytope: smooth", cross.is_smooth(),
          "h*", cross.h_star(), "points", len(cross.lattice_points()))

    print(f"\nTotal time: {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
