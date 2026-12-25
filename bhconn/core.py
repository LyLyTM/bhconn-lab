"""Beineke--Harary mixed connectivity: exact small-digraph laboratory.

Inspired by Hongxi Liu and Leilei Zhang, "Packing paths in digraphs and
the Beineke--Harary conjecture" (arXiv:2612.40711, submitted 24 Dec 2026).
Only the abstract was read.  It defines a connectivity pair (k, l) for
distinct vertices u, v: deleting k other vertices and l remaining edges
separates u from v, and neither count can be reduced without increasing
the other.  The authors claim that for every such pair with l >= 1 there
are k + l pairwise edge-disjoint (u, v)-paths, of which k + 1 are
pairwise internally vertex-disjoint, and that both bounds are
simultaneously sharp.

This lab formalises the abstract definition exactly for simple digraphs
(no loops, no parallel arcs; "edges" are arcs).  For each k let

    l_k = min over sets X of k internal vertices of the minimum number
          of arcs whose deletion separates u from v in D - X.

A pair (k, l) is achievable iff l >= l_k (delete an optimal X and any
l_k of the cut arcs, plus arbitrary extra arcs), so the connectivity
pairs are exactly the Pareto-minimal points (k, l_k): those with
l_k < min_{j < k} l_j.  Everything here is exact integer arithmetic,
standard library only: subset enumeration for cuts and frontiers,
bitmask path enumeration for packing, and an independent Dinic max-flow
implementation used to cross-check the Menger numbers.
"""

from collections import deque
from fractions import Fraction
from itertools import combinations


# ---------------------------------------------------------------- cuts

def min_arc_cut(n, arcs, u, v, banned=frozenset()):
    """Minimum arcs to delete to separate u from v, vertices in
    ``banned`` already removed.  Exact subset enumeration over the
    u-side S of a cut."""
    internal = [x for x in range(n) if x not in (u, v) and x not in banned]
    best = None
    for r in range(len(internal) + 1):
        for sub in combinations(internal, r):
            side = set(sub) | {u}
            cut = sum(1 for a, b in arcs
                      if a in side and b not in side and b not in banned)
            if best is None or cut < best:
                best = cut
                if best == 0:
                    return 0
    return best


def frontier(n, arcs, u, v):
    """Return (l_k list, connectivity pairs) for the ordered pair (u, v).

    l_k is defined for k = 0 .. n-2 (delete k internal vertices).
    Connectivity pairs are the Pareto-minimal points (k, l_k)."""
    internal = [x for x in range(n) if x not in (u, v)]
    lk = []
    for k in range(len(internal) + 1):
        lk.append(min(min_arc_cut(n, arcs, u, v, frozenset(x))
                      for x in combinations(internal, k)))
    points = []
    best = None
    for k, l in enumerate(lk):
        if best is None or l < best:
            points.append((k, l))
            best = l
    return lk, points


# ---------------------------------------------------------------- paths

def paths_uv(n, arcs, u, v):
    """All simple directed u->v paths as (arc_mask, internal_mask).

    arc_mask indexes into ``arcs``; internal_mask has bit x set for each
    internal vertex x of the path (empty for the direct arc u->v)."""
    adj = {x: [] for x in range(n)}
    arc_id = {}
    for i, (a, b) in enumerate(arcs):
        adj[a].append(b)
        arc_id[(a, b)] = i
    result = []

    def dfs(cur, visited, arc_mask, internal_mask):
        for w in adj[cur]:
            bit = 1 << arc_id[(cur, w)]
            if w == v:
                result.append((arc_mask | bit, internal_mask))
            elif w not in visited:
                dfs(w, visited | {w}, arc_mask | bit, internal_mask | (1 << w))

    dfs(u, {u}, 0, 0)
    return result


def max_packing(masks):
    """Maximum number of pairwise disjoint masks (branch and bound).

    Zero masks are disjoint from everything and always all taken."""
    zero = sum(1 for m in masks if m == 0)
    ms = sorted((m for m in masks if m), key=lambda m: bin(m).count("1"))
    used = 0
    greedy = 0
    for m in ms:
        if not used & m:
            used |= m
            greedy += 1
    best = [greedy]

    def dfs(i, used_mask, count):
        if count + len(ms) - i <= best[0]:
            return
        if i == len(ms):
            if count > best[0]:
                best[0] = count
            return
        if not used_mask & ms[i]:
            dfs(i + 1, used_mask | ms[i], count + 1)
        dfs(i + 1, used_mask, count)

    dfs(0, 0, 0)
    return best[0] + zero


# ---------------------------------------------------------------- flow

def max_flow(n_nodes, cap_arcs, source, sink):
    """Dinic max flow with integer capacities.

    cap_arcs is a list of (a, b, capacity).  Independent implementation
    used to cross-check Menger numbers obtained by enumeration."""
    adj = [[] for _ in range(n_nodes)]

    def add(a, b, c):
        adj[a].append([b, c, len(adj[b])])
        adj[b].append([a, 0, len(adj[a]) - 1])

    for a, b, c in cap_arcs:
        if c:
            add(a, b, c)
    flow = 0
    while True:
        level = [-1] * n_nodes
        level[source] = 0
        queue = deque([source])
        while queue:
            x = queue.popleft()
            for to, cap, _ in adj[x]:
                if cap and level[to] < 0:
                    level[to] = level[x] + 1
                    queue.append(to)
        if level[sink] < 0:
            return flow
        it = [0] * n_nodes

        def dfs(x, pushed):
            if x == sink:
                return pushed
            while it[x] < len(adj[x]):
                edge = adj[x][it[x]]
                to, cap, rev = edge
                if cap and level[to] == level[x] + 1:
                    sent = dfs(to, min(pushed, cap))
                    if sent:
                        edge[1] -= sent
                        adj[to][rev][1] += sent
                        return sent
                it[x] += 1
            return 0

        while True:
            sent = dfs(source, 1 << 30)
            if not sent:
                break
            flow += sent


def arc_packing_number(n, arcs, u, v):
    """Max number of pairwise arc-disjoint u->v paths (max flow)."""
    return max_flow(n, [(a, b, 1) for a, b in arcs], u, v)


def vertex_packing_number(n, arcs, u, v):
    """Max number of pairwise internally vertex-disjoint u->v paths.

    Vertex splitting: internal vertex x becomes x_in -> x_out with
    capacity 1; every arc has capacity 1 (two internally disjoint paths
    can share an arc only if it is the direct arc u->v, which then
    correctly counts once)."""
    def node_in(x):
        return 2 * x

    def node_out(x):
        return 2 * x + 1

    cap = []
    for x in range(n):
        cap.append((node_in(x), node_out(x), 1 if x not in (u, v) else n + 1))
    for a, b in arcs:
        cap.append((node_out(a), node_in(b), 1))
    return max_flow(2 * n, cap, node_out(u), node_in(v))


def simultaneous(n, arcs, u, v, total, internal_disjoint):
    """True iff some family of >= ``total`` pairwise arc-disjoint u->v
    paths contains >= ``internal_disjoint`` pairwise internally
    vertex-disjoint paths.

    Enumerates the internally disjoint subfamily (arc-disjoint as well,
    as it must be inside the family), then extends it to a maximum
    arc-disjoint family by max flow on the remaining arcs."""
    if internal_disjoint == 0:
        return arc_packing_number(n, arcs, u, v) >= total
    ps = sorted(paths_uv(n, arcs, u, v), key=lambda t: bin(t[0]).count("1"))
    chosen = []

    def dfs(start, arc_mask, internal_mask):
        if len(chosen) == internal_disjoint:
            rest = [(a, b, 1) for i, (a, b) in enumerate(arcs)
                    if not arc_mask >> i & 1]
            return internal_disjoint + max_flow(n, rest, u, v) >= total
        # prune: not enough paths left
        if len(chosen) + len(ps) - start < internal_disjoint:
            return False
        for i in range(start, len(ps)):
            a_mask, v_mask = ps[i]
            if arc_mask & a_mask or internal_mask & v_mask:
                continue
            chosen.append(i)
            if dfs(i + 1, arc_mask | a_mask, internal_mask | v_mask):
                return True
            chosen.pop()
        return False

    return dfs(0, 0, 0)


def analyze(n, arcs, u, v):
    """Frontier, connectivity pairs and the two Menger numbers."""
    lk, points = frontier(n, arcs, u, v)
    return {
        "lk": lk,
        "points": points,
        "arc_packing": arc_packing_number(n, arcs, u, v),
        "vertex_packing": vertex_packing_number(n, arcs, u, v),
    }


def greedy_arc_packing(n, arcs, u, v):
    """Shortest-path-first greedy arc-disjoint packing size."""
    ps = sorted(paths_uv(n, arcs, u, v), key=lambda t: bin(t[0]).count("1"))
    used = 0
    count = 0
    for arc_mask, _ in ps:
        if not used & arc_mask:
            used |= arc_mask
            count += 1
    return count


# ------------------------------------------------------- convex hull

def hull_visible(lk, k):
    """True iff the frontier point (k, lk[k]) minimises l + lambda*k
    over all j for some lambda >= 0 (exact Fraction interval).

    Points that are not hull-visible can never be found by a parametric
    (Lagrangian) mixed-cut search with a single vertex price lambda."""
    lo = Fraction(0)
    hi = None
    l = lk[k]
    for j, lj in enumerate(lk):
        if j == k:
            continue
        # need l + lambda*k <= lj + lambda*j
        if k > j:
            bound = Fraction(lj - l, k - j)
            hi = bound if hi is None else min(hi, bound)
        else:
            bound = Fraction(l - lj, j - k)
            lo = max(lo, bound)
    return hi is None or lo <= hi


# ------------------------------------------------------- constructions

def layered(k, l):
    """Sharpness construction for the pair (k, l), l >= 1.

    Layers L1 (k+l vertices), L2 (k+1), L3 (k+l); arcs u->L1,
    L1->L2 complete bipartite, L2->L3 complete bipartite, L3->v.
    Frontier l_j = k+l-j for j <= k and l_{k+1} = 0 (delete all of
    L2); arc packing = k+l, internal vertex packing = k+1, so both
    bounds of the claim are tight at (k, l) simultaneously."""
    l1 = list(range(1, 1 + k + l))
    l2 = list(range(1 + k + l, 2 + 2 * k + l))
    l3 = list(range(2 + 2 * k + l, 2 + 3 * k + 2 * l))
    v = l3[-1] + 1
    arcs = [(0, x) for x in l1]
    arcs += [(x, a) for x in l1 for a in l2]
    arcs += [(a, y) for a in l2 for y in l3]
    arcs += [(y, v) for y in l3]
    return v + 1, arcs, 0, v


def bottleneck(l):
    """One bottleneck vertex a with l in-branches and l out-branches
    through distinct side vertices: u->x_j->a->y_j->v.

    Frontier is (0, l), (1, 0): deleting a drops l_0 = l to l_1 = 0,
    so the frontier slope is unbounded.  n = 2l + 3."""
    a = l + 1
    v = 2 * l + 2
    arcs = []
    for j in range(l):
        arcs += [(0, 1 + j), (1 + j, a), (a, l + 2 + j), (l + 2 + j, v)]
    return v + 1, arcs, 0, v


def branch_sharp(l):
    """Smaller sharp example for (0, l): u->a, u->b_j->a, a->v,
    a->c_j->v for j = 1..l-1.  Every u->v path uses a, so internal
    vertex packing is 1, while pairing distinct in/out branches gives
    l arc-disjoint paths.  n = 2l + 1."""
    a = 1
    bs = list(range(2, 1 + l))
    cs = list(range(1 + l, 2 * l))
    v = 2 * l
    arcs = [(0, a), (a, v)]
    arcs += [(0, b) for b in bs] + [(b, a) for b in bs]
    arcs += [(a, c) for c in cs] + [(c, v) for c in cs]
    return v + 1, arcs, 0, v


def parallel_paths(m):
    """m internally vertex-disjoint length-2 paths u->a_i->v.

    Frontier (j, m-j) for j = 0..m: a perfect staircase."""
    arcs = []
    for i in range(m):
        arcs += [(0, 1 + i), (1 + i, m + 1)]
    return m + 2, arcs, 0, m + 1


# ------------------------------------------------------- census helpers

def relevant_arcs(n, u, v):
    """Arcs that can influence u->v paths or cuts: u->v, u->x, x->v and
    x->y for internal x, y.  Arcs into u, out of v, and v->u never lie
    on a simple u->v path and never cross a u-side cut."""
    internal = [x for x in range(n) if x not in (u, v)]
    return ([(u, v)] + [(u, x) for x in internal] + [(x, v) for x in internal]
            + [(x, y) for x in internal for y in internal if x != y])


def undirected_frontier(n, edges, u, v):
    """Connectivity pairs for an undirected graph (delete k internal
    vertices and l edges).  Subset enumeration of the u-side."""
    internal = [x for x in range(n) if x not in (u, v)]

    def min_edge_cut(banned):
        others = [x for x in internal if x not in banned]
        best = None
        for r in range(len(others) + 1):
            for sub in combinations(others, r):
                side = set(sub) | {u}
                cut = sum(1 for a, b in edges
                          if (a in side) != (b in side)
                          and a not in banned and b not in banned)
                if best is None or cut < best:
                    best = cut
        return best

    lk = [min(min_edge_cut(frozenset(x)) for x in combinations(internal, k))
          for k in range(len(internal) + 1)]
    points = []
    best = None
    for k, l in enumerate(lk):
        if best is None or l < best:
            points.append((k, l))
            best = l
    return lk, points


def undirected_paths(n, edges, u, v):
    """Simple undirected u-v paths as (edge_mask, internal_mask)."""
    adj = {x: [] for x in range(n)}
    edge_id = {}
    for i, (a, b) in enumerate(edges):
        adj[a].append(b)
        adj[b].append(a)
        edge_id[(a, b)] = i
        edge_id[(b, a)] = i
    result = []

    def dfs(cur, visited, edge_mask, internal_mask):
        for w in adj[cur]:
            bit = 1 << edge_id[(cur, w)]
            if w == v:
                result.append((edge_mask | bit, internal_mask))
            elif w not in visited:
                dfs(w, visited | {w}, edge_mask | bit, internal_mask | (1 << w))

    dfs(u, {u}, 0, 0)
    return result


def undirected_simultaneous(n, edges, u, v, total, internal_disjoint):
    """Undirected analogue of ``simultaneous`` by path enumeration."""
    ps = undirected_paths(n, edges, u, v)
    # choose the internally disjoint subfamily, extend edge-disjointly
    chosen = []

    def extend(edge_mask):
        rest = [em for em, _ in ps if not em & edge_mask]
        return max_packing(rest)

    def dfs(start, edge_mask, internal_mask):
        if len(chosen) == internal_disjoint:
            return internal_disjoint + extend(edge_mask) >= total
        for i in range(start, len(ps)):
            e_mask, v_mask = ps[i]
            if edge_mask & e_mask or internal_mask & v_mask:
                continue
            chosen.append(i)
            if dfs(i + 1, edge_mask | e_mask, internal_mask | v_mask):
                return True
            chosen.pop()
        return False

    return dfs(0, 0, 0)
