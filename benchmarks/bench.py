"""Benchmark / census tables for bhconn-lab.  Run: python3 -m benchmarks.bench"""

import random
import time
from collections import Counter

from itertools import combinations

from bhconn.core import (
    analyze, arc_packing_number, bottleneck, branch_sharp, frontier,
    greedy_arc_packing, hull_visible, layered, max_packing, min_arc_cut,
    parallel_paths, paths_uv, relevant_arcs, simultaneous,
    undirected_frontier, undirected_simultaneous, vertex_packing_number,
)


def table1_full_census():
    print("== 1. Full census n=3,4, all ordered pairs (u,v) ==")
    for n in (3, 4):
        pairs = [(i, j) for i in range(n) for j in range(n) if i != j]
        shapes = Counter()
        violations = 0
        checked = 0
        total = 0
        for mask in range(1 << len(pairs)):
            arcs = [pairs[i] for i in range(len(pairs)) if mask >> i & 1]
            for u in range(n):
                for v in range(n):
                    if u == v:
                        continue
                    total += 1
                    lk, points = frontier(n, arcs, u, v)
                    shapes[tuple(points)] += 1
                    for k, l in points:
                        if l >= 1:
                            checked += 1
                            if not simultaneous(n, arcs, u, v, k + l, k + 1):
                                violations += 1
        print(f"n={n}: {total} ordered pairs, {checked} pairs (k,l) with l>=1, "
              f"violations={violations}")
        for shape, count in shapes.most_common():
            print(f"   frontier {shape}: {count}")


def census_relevant_n5():
    """Shared census used by several tables.  Returns aggregate dict."""
    n, u, v = 5, 0, 4
    ra = relevant_arcs(n, u, v)
    agg = {
        "shapes": Counter(), "drops": Counter(), "tight_both": Counter(),
        "violations": 0, "checked": 0, "total": 0,
        "menger_arc_bad": 0, "menger_vertex_bad": 0,
        "greedy_fail": 0, "greedy_total": 0,
        "l0_fail": 0, "l0_total": 0,
        "nonpareto_fail": 0, "nonpareto_total": 0,
        "defect": Counter(), "hull_missed": 0, "points_total": 0,
        "plateau_direct": 0, "direct_total": 0,
    }
    for mask in range(1 << len(ra)):
        arcs = [ra[i] for i in range(len(ra)) if mask >> i & 1]
        info = analyze(n, arcs, u, v)
        lk, points = info["lk"], info["points"]
        big_a, big_v = info["arc_packing"], info["vertex_packing"]
        agg["total"] += 1
        agg["shapes"][tuple(points)] += 1
        if big_a != lk[0]:
            agg["menger_arc_bad"] += 1
        if (u, v) in arcs:
            agg["direct_total"] += 1
            if lk[-1] >= 1:
                agg["plateau_direct"] += 1
            rest = [a for a in arcs if a != (u, v)]
            if big_v != 1 + vertex_packing_number(n, rest, u, v):
                agg["menger_vertex_bad"] += 1
        else:
            k_cut = min(k for k, l in enumerate(lk) if l == 0)
            if big_v != k_cut:
                agg["menger_vertex_bad"] += 1
        for i in range(len(lk) - 1):
            agg["drops"][lk[i] - lk[i + 1]] += 1
        ps = paths_uv(n, arcs, u, v)
        if ps:
            agg["greedy_total"] += 1
            if greedy_arc_packing(n, arcs, u, v) < big_a:
                agg["greedy_fail"] += 1
        point_set = set(points)
        for k, l in points:
            agg["points_total"] += 1
            agg["defect"][lk[0] - k - l] += 1
            if not hull_visible(lk, k):
                agg["hull_missed"] += 1
            if l >= 1:
                agg["checked"] += 1
                if not simultaneous(n, arcs, u, v, k + l, k + 1):
                    agg["violations"] += 1
                if big_a == k + l and big_v == k + 1:
                    agg["tight_both"][(k, l)] += 1
            else:
                agg["l0_total"] += 1
                if not (big_a >= k and big_v >= k + 1):
                    agg["l0_fail"] += 1
        # Achievable exactly: some X, |X|=k, with cut(D-X) <= l <=
        # number of arcs remaining in D-X.
        internal = [x for x in range(n) if x not in (u, v)]
        xdata = []
        for k in range(n - 1):
            for x in combinations(internal, k):
                banned = frozenset(x)
                remaining = sum(1 for a, b in arcs
                                if a not in banned and b not in banned)
                xdata.append((k, min_arc_cut(n, arcs, u, v, banned),
                              remaining))
        for k in range(n - 1):
            for l in range(max(1, lk[k]), 7):
                if (k, l) in point_set:
                    continue
                if not any(kk == k and cut <= l <= rem
                           for kk, cut, rem in xdata):
                    continue
                agg["nonpareto_total"] += 1
                if not simultaneous(n, arcs, u, v, k + l, k + 1):
                    agg["nonpareto_fail"] += 1
    return agg


def table2_relevant_census(agg):
    print("== 2. Relevant-arc census n=5, u=0, v=4 (13 arcs, 8192 digraphs) ==")
    print(f"violations={agg['violations']} of {agg['checked']} pairs (k,l), l>=1; "
          f"Menger arc mismatches={agg['menger_arc_bad']}, "
          f"vertex mismatches={agg['menger_vertex_bad']}")
    for shape, count in agg["shapes"].most_common():
        print(f"   frontier {shape}: {count}")
    print(f"   drops l_k - l_(k+1): {sorted(agg['drops'].items())}")
    print(f"   defect l_0 - k - l at connectivity pairs: "
          f"{sorted(agg['defect'].items())}")
    print(f"   both bounds tight at (k,l): {sorted(agg['tight_both'].items())}")


def table3_undirected():
    print("== 3. Undirected analogue census (relevant edges) ==")
    for n in (5, 6):
        u, v = 0, n - 1
        internal = list(range(1, n - 1))
        edges = ([(u, v)] + [(u, x) for x in internal] + [(x, v) for x in internal]
                 + [(internal[i], internal[j])
                    for i in range(len(internal))
                    for j in range(i + 1, len(internal))])
        shapes = Counter()
        violations = checked = total = 0
        for mask in range(1 << len(edges)):
            es = [edges[i] for i in range(len(edges)) if mask >> i & 1]
            lk, points = undirected_frontier(n, es, u, v)
            total += 1
            shapes[tuple(points)] += 1
            for k, l in points:
                if l >= 1:
                    checked += 1
                    if not undirected_simultaneous(n, es, u, v, k + l, k + 1):
                        violations += 1
        print(f"n={n}: {total} graphs, {checked} pairs (k,l) l>=1, "
              f"violations={violations}, frontier shapes={len(shapes)}")
        for shape, count in shapes.most_common():
            print(f"   frontier {shape}: {count}")


def table4_layered():
    print("== 4. Layered sharpness construction (k,l) ==")
    for k in range(3):
        for l in range(1, 4):
            n, arcs, u, v = layered(k, l)
            info = analyze(n, arcs, u, v)
            sim = simultaneous(n, arcs, u, v, k + l, k + 1)
            print(f"k={k} l={l}: n={n} lk={info['lk']} points={info['points']} "
                  f"A={info['arc_packing']} V={info['vertex_packing']} "
                  f"simultaneous={sim}")


def table5_families():
    print("== 5. Bottleneck / branch-sharp / parallel families ==")
    for l in range(1, 7):
        n, arcs, u, v = bottleneck(l)
        info = analyze(n, arcs, u, v)
        print(f"bottleneck l={l}: n={n} lk={info['lk']} "
              f"A={info['arc_packing']} V={info['vertex_packing']}")
    for l in range(1, 7):
        n, arcs, u, v = branch_sharp(l)
        info = analyze(n, arcs, u, v)
        print(f"branch_sharp l={l}: n={n} lk={info['lk']} "
              f"A={info['arc_packing']} V={info['vertex_packing']}")
    for m in range(1, 7):
        n, arcs, u, v = parallel_paths(m)
        info = analyze(n, arcs, u, v)
        print(f"parallel m={m}: n={n} lk={info['lk']} "
              f"A={info['arc_packing']} V={info['vertex_packing']}")


def table6_random():
    print("== 6. Random digraph verification ==")
    rng = random.Random(20261225)
    for n, p, trials in [(6, 0.30, 300), (7, 0.25, 200), (8, 0.20, 100),
                         (9, 0.18, 40)]:
        violations = checked = 0
        slack_a = Counter()
        slack_v = Counter()
        sizes = Counter()
        for _ in range(trials):
            arcs = [(i, j) for i in range(n) for j in range(n)
                    if i != j and rng.random() < p]
            info = analyze(n, arcs, 0, n - 1)
            sizes[len(info["points"])] += 1
            for k, l in info["points"]:
                if l >= 1:
                    checked += 1
                    if not simultaneous(n, arcs, 0, n - 1, k + l, k + 1):
                        violations += 1
                    slack_a[info["arc_packing"] - (k + l)] += 1
                    slack_v[info["vertex_packing"] - (k + 1)] += 1
        print(f"n={n} p={p}: trials={trials} checked={checked} "
              f"violations={violations} frontier sizes={sorted(sizes.items())} "
              f"slackA={sorted(slack_a.items())} slackV={sorted(slack_v.items())}")


def table7_ablations(agg):
    print("== 7. Ablations (census n=5 relevant) ==")
    print(f"l=0 pairs: claim would need A>=k and V>=k+1; fails "
          f"{agg['l0_fail']}/{agg['l0_total']}")
    print(f"non-Pareto achievable (k,l), l>=1: claim fails "
          f"{agg['nonpareto_fail']}/{agg['nonpareto_total']}")
    print(f"direct arc present: {agg['direct_total']} digraphs, "
          f"l_(n-2)>=1 in {agg['plateau_direct']} of them (plateau)")


def table8_hull(agg):
    print("== 8. Lagrangian (single vertex price) visibility ==")
    print(f"census n=5: {agg['hull_missed']}/{agg['points_total']} "
          f"connectivity pairs are not on the lower convex hull")
    for k, l in [(1, 2), (1, 3), (2, 2), (2, 3)]:
        n, arcs, u, v = layered(k, l)
        lk, points = frontier(n, arcs, u, v)
        missed = [(kk, ll) for kk, ll in points if not hull_visible(lk, kk)]
        print(f"layered k={k} l={l}: lk={lk} hull-missed points={missed}")


def table9_greedy(agg):
    print("== 9. Shortest-path-first greedy arc packing ==")
    print(f"census n=5: greedy below optimum in "
          f"{agg['greedy_fail']}/{agg['greedy_total']} digraphs with a path")
    rng = random.Random(99)
    for n, p, trials in [(6, 0.50, 3000), (7, 0.45, 3000), (8, 0.40, 2000),
                         (9, 0.35, 1000)]:
        fails = total = 0
        worst = 0
        for _ in range(trials):
            arcs = [(i, j) for i in range(n) for j in range(n)
                    if i != j and rng.random() < p]
            if not paths_uv(n, arcs, 0, n - 1):
                continue
            total += 1
            opt = arc_packing_number(n, arcs, 0, n - 1)
            got = greedy_arc_packing(n, arcs, 0, n - 1)
            if got < opt:
                fails += 1
                worst = max(worst, opt - got)
        print(f"random n={n} p={p}: greedy fails {fails}/{total}, "
              f"worst gap {worst}")


def table10_asymmetry():
    print("== 10. Frontier asymmetry (u,v) vs (v,u), census n=4 ==")
    n = 4
    pairs = [(i, j) for i in range(n) for j in range(n) if i != j]
    asym = total = 0
    example = None
    for mask in range(1 << len(pairs)):
        arcs = [pairs[i] for i in range(len(pairs)) if mask >> i & 1]
        _, p1 = frontier(n, arcs, 0, 1)
        _, p2 = frontier(n, arcs, 1, 0)
        total += 1
        if p1 != p2:
            asym += 1
            if example is None and len(arcs) >= 3:
                example = (arcs, p1, p2)
    print(f"frontier(0,1) != frontier(1,0) in {asym}/{total} digraphs")
    print(f"example arcs={example[0]} frontier(0,1)={example[1]} "
          f"frontier(1,0)={example[2]}")


def main():
    start = time.time()
    table1_full_census()
    agg = census_relevant_n5()
    table2_relevant_census(agg)
    table3_undirected()
    table4_layered()
    table5_families()
    table6_random()
    table7_ablations(agg)
    table8_hull(agg)
    table9_greedy(agg)
    table10_asymmetry()
    print(f"total {time.time() - start:.1f}s")


if __name__ == "__main__":
    main()
