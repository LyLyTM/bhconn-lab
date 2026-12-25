import random
import unittest
from collections import Counter

from bhconn.core import (
    analyze, arc_packing_number, bottleneck, branch_sharp, frontier,
    greedy_arc_packing, hull_visible, layered, max_packing, parallel_paths,
    paths_uv, relevant_arcs, simultaneous, undirected_frontier,
    undirected_simultaneous, vertex_packing_number,
)


class TestFrontier(unittest.TestCase):
    def test_no_path(self):
        lk, points = frontier(3, [(0, 1)], 0, 2)
        self.assertEqual(lk, [0, 0])
        self.assertEqual(points, [(0, 0)])

    def test_direct_arc_plateau(self):
        # Direct arc survives every vertex deletion: l_k = 1 for all k.
        lk, points = frontier(4, [(0, 3)], 0, 3)
        self.assertEqual(lk, [1, 1, 1])
        self.assertEqual(points, [(0, 1)])

    def test_single_path(self):
        lk, points = frontier(3, [(0, 1), (1, 2)], 0, 2)
        self.assertEqual(lk, [1, 0])
        self.assertEqual(points, [(0, 1), (1, 0)])

    def test_parallel_staircase(self):
        n, arcs, u, v = parallel_paths(4)
        lk, points = frontier(n, arcs, u, v)
        self.assertEqual(lk, [4, 3, 2, 1, 0])
        self.assertEqual(points, [(0, 4), (1, 3), (2, 2), (3, 1), (4, 0)])

    def test_bottleneck_drop(self):
        n, arcs, u, v = bottleneck(4)
        lk, points = frontier(n, arcs, u, v)
        self.assertEqual(lk[0], 4)
        self.assertEqual(lk[1], 0)
        self.assertEqual(points, [(0, 4), (1, 0)])

    def test_asymmetry(self):
        arcs = [(0, 1), (0, 2), (0, 3)]
        self.assertEqual(frontier(4, arcs, 0, 1)[1], [(0, 1)])
        self.assertEqual(frontier(4, arcs, 1, 0)[1], [(0, 0)])


class TestPacking(unittest.TestCase):
    def test_menger_numbers_triangle(self):
        # u->a->v plus direct u->v: A = V = 2, frontier (0,2),(1,1)
        arcs = [(0, 1), (1, 2), (0, 2)]
        info = analyze(3, arcs, 0, 2)
        self.assertEqual(info["points"], [(0, 2), (1, 1)])
        self.assertEqual(info["arc_packing"], 2)
        self.assertEqual(info["vertex_packing"], 2)
        self.assertTrue(simultaneous(3, arcs, 0, 2, 2, 2))

    def test_simultaneous_false(self):
        arcs = [(0, 1), (1, 2)]
        self.assertTrue(simultaneous(3, arcs, 0, 2, 1, 1))
        self.assertFalse(simultaneous(3, arcs, 0, 2, 1, 2))
        self.assertFalse(simultaneous(3, arcs, 0, 2, 2, 1))

    def test_l0_claim_always_fails_shape(self):
        # Point (1,0) of a single path: V = 1 < k+1 = 2.
        arcs = [(0, 1), (1, 2)]
        self.assertEqual(vertex_packing_number(3, arcs, 0, 2), 1)

    def test_nonpareto_counterexample(self):
        # Triangle plus direct arc: (0,3) is achievable (delete all
        # three arcs) but not Pareto-minimal; the claim's conclusion
        # (3 arc-disjoint paths) fails for it.
        arcs = [(0, 1), (1, 2), (0, 2)]
        lk, points = frontier(3, arcs, 0, 2)
        self.assertEqual(points, [(0, 2), (1, 1)])
        self.assertNotIn((0, 3), points)
        self.assertFalse(simultaneous(3, arcs, 0, 2, 3, 1))

    def test_flow_vs_enumeration_random(self):
        rng = random.Random(42)
        for _ in range(60):
            n = 7
            arcs = [(i, j) for i in range(n) for j in range(n)
                    if i != j and rng.random() < 0.3]
            ps = paths_uv(n, arcs, 0, n - 1)
            self.assertEqual(arc_packing_number(n, arcs, 0, n - 1),
                             max_packing([a for a, _ in ps]))
            self.assertEqual(vertex_packing_number(n, arcs, 0, n - 1),
                             max_packing([vm for _, vm in ps]))

    def test_greedy_counterexample_exists(self):
        # Dense random digraph found by search: greedy 2 < optimum 3.
        arcs = [(0, 2), (0, 3), (0, 5), (1, 0), (1, 5), (2, 0), (2, 1),
                (2, 3), (2, 4), (3, 1), (4, 2), (4, 5), (5, 0), (5, 2),
                (5, 3), (5, 4)]
        self.assertEqual(arc_packing_number(6, arcs, 0, 5), 3)
        self.assertEqual(greedy_arc_packing(6, arcs, 0, 5), 2)


class TestConstructions(unittest.TestCase):
    def test_layered_sharp(self):
        for k in range(3):
            for l in range(1, 4):
                n, arcs, u, v = layered(k, l)
                info = analyze(n, arcs, u, v)
                self.assertEqual(info["lk"][:k + 1],
                                 [k + l - j for j in range(k + 1)])
                self.assertEqual(info["lk"][k + 1], 0)
                self.assertIn((k, l), info["points"])
                self.assertEqual(info["arc_packing"], k + l)
                self.assertEqual(info["vertex_packing"], k + 1)
                self.assertTrue(simultaneous(n, arcs, u, v, k + l, k + 1))
                # neither bound can be raised
                self.assertFalse(simultaneous(n, arcs, u, v, k + l + 1, k + 1))
                self.assertFalse(simultaneous(n, arcs, u, v, k + l, k + 2))

    def test_branch_sharp_smaller(self):
        for l in range(1, 7):
            n, arcs, u, v = branch_sharp(l)
            self.assertEqual(n, 2 * l + 1)
            info = analyze(n, arcs, u, v)
            self.assertEqual(info["points"], [(0, l), (1, 0)])
            self.assertEqual(info["arc_packing"], l)
            self.assertEqual(info["vertex_packing"], 1)

    def test_hull_missed_layered(self):
        n, arcs, u, v = layered(1, 3)
        lk, points = frontier(n, arcs, u, v)
        self.assertEqual(lk[:3], [4, 3, 0])
        self.assertIn((1, 3), points)
        self.assertFalse(hull_visible(lk, 1))
        self.assertTrue(hull_visible(lk, 0))
        self.assertTrue(hull_visible(lk, 2))


class TestCensus(unittest.TestCase):
    def test_census_n3(self):
        n = 3
        pairs = [(i, j) for i in range(n) for j in range(n) if i != j]
        shapes = Counter()
        violations = 0
        for mask in range(1 << len(pairs)):
            arcs = [pairs[i] for i in range(len(pairs)) if mask >> i & 1]
            for u in range(n):
                for v in range(n):
                    if u == v:
                        continue
                    lk, points = frontier(n, arcs, u, v)
                    shapes[tuple(points)] += 1
                    for k, l in points:
                        if l >= 1 and not simultaneous(n, arcs, u, v,
                                                       k + l, k + 1):
                            violations += 1
        self.assertEqual(violations, 0)
        self.assertEqual(shapes[((0, 0),)], 144)
        self.assertEqual(shapes[((0, 2), (1, 1))], 48)

    def test_relevant_arcs_count(self):
        self.assertEqual(len(relevant_arcs(5, 0, 4)), 13)
        self.assertEqual(len(relevant_arcs(6, 0, 5)), 21)

    def test_claim_random(self):
        rng = random.Random(20261225)
        for n, p, trials in [(6, 0.3, 60), (7, 0.25, 40)]:
            for _ in range(trials):
                arcs = [(i, j) for i in range(n) for j in range(n)
                        if i != j and rng.random() < p]
                lk, points = frontier(n, arcs, 0, n - 1)
                for k, l in points:
                    if l >= 1:
                        self.assertTrue(
                            simultaneous(n, arcs, 0, n - 1, k + l, k + 1))

    def test_undirected_example(self):
        # Triangle u-a-v plus direct edge: same frontier as directed.
        edges = [(0, 1), (1, 2), (0, 2)]
        lk, points = undirected_frontier(3, edges, 0, 2)
        self.assertEqual(points, [(0, 2), (1, 1)])
        self.assertTrue(undirected_simultaneous(3, edges, 0, 2, 2, 2))
        self.assertFalse(undirected_simultaneous(3, edges, 0, 2, 3, 2))


if __name__ == "__main__":
    unittest.main()
