"""Exact small-scale laboratory for forest phase alignment in 3-queue CQF.

Model formalised by this lab from the abstract of Ling et al.
(arXiv:2612.40188); the paper's exact delay model and proofs are not
reproduced.  A dependency is a directed edge ``u -> v`` with a phase gap
``g`` in ``[0, 1)`` (slot units) and a positive weight ``w`` (flow count).
Choosing a port offset ``x_v`` in ``[0, 1)`` per vertex gives the excess
queuing delay of the edge

    d_e(x) = frac(g_e + x_u - x_v)   in [0, 1),

so an edge is *aligned* (zero excess) iff ``x_v = x_u + g_e (mod 1)``.
Around any directed cycle the signed sum of the gaps modulo 1 is a residual
that offsets redistribute but cannot remove: the delays around the cycle
sum to a number congruent to that residual modulo 1.  The objective is the
weighted total excess ``sum_e w_e d_e(x)``.  All arithmetic is exact
(:class:`fractions.Fraction`) unless a function says otherwise.
"""

from fractions import Fraction
from itertools import combinations, product
from math import gcd
import random

F = Fraction


def frac(v):
    """Fractional part of a Fraction, in [0, 1)."""
    return v - (v.numerator // v.denominator)


class Instance:
    """Vertices 0..n-1 and directed edges (u, v, gap, weight)."""

    def __init__(self, n, edges):
        self.n = n
        self.edges = [(u, v, F(g), F(w)) for (u, v, g, w) in edges]
        for u, v, g, w in self.edges:
            assert 0 <= u < n and 0 <= v < n and u != v
            assert 0 <= g < 1 and w > 0

    @property
    def m(self):
        return len(self.edges)

    def delays(self, x):
        return [frac(g + x[u] - x[v]) for (u, v, g, w) in self.edges]

    def cost(self, x):
        return sum(w * d for (_, _, _, w), d in zip(self.edges, self.delays(x)))

    def total_weight(self):
        return sum(w for (_, _, _, w) in self.edges)

    def avg_delay(self, x):
        """Weighted average excess delay per flow-hop, in slots."""
        return self.cost(x) / self.total_weight()


# --------------------------------------------------------------------------
# Spanning forests and alignment
# --------------------------------------------------------------------------

def _components(n, edge_idx, edges):
    parent = list(range(n))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for i in edge_idx:
        u, v = edges[i][0], edges[i][1]
        ru, rv = find(u), find(v)
        if ru != rv:
            parent[ru] = rv
    return find


def is_forest(inst, edge_idx):
    """True iff the undirected edges contain no cycle."""
    parent = list(range(inst.n))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for i in edge_idx:
        u, v = inst.edges[i][0], inst.edges[i][1]
        ru, rv = find(u), find(v)
        if ru == rv:
            return False
        parent[ru] = rv
    return True


def spanning_forests(inst):
    """All maximal acyclic edge subsets (spanning forests), as tuples.

    Backtracking enumeration with union-find pruning: an edge is either
    taken (only if it creates no cycle) or skipped (only if enough edges
    remain to still reach a maximal forest).
    """
    find = _components(inst.n, range(inst.m), inst.edges)
    comps = len({find(v) for v in range(inst.n)})
    k = inst.n - comps
    out = []

    def rec(i, chosen, parent):
        if len(chosen) == k:
            out.append(tuple(chosen))
            return
        if i == inst.m or len(chosen) + (inst.m - i) < k:
            return

        def findp(a):
            while parent[a] != a:
                a = parent[a]
            return a

        u, v = inst.edges[i][0], inst.edges[i][1]
        ru, rv = findp(u), findp(v)
        if ru != rv:  # take edge i
            new_parent = list(parent)
            new_parent[ru] = rv
            rec(i + 1, chosen + [i], new_parent)
        rec(i + 1, chosen, parent)  # skip edge i

    rec(0, [], list(range(inst.n)))
    return out


def align_forest(inst, forest):
    """Offsets aligning every forest edge exactly (root offset 0 per tree)."""
    adj = [[] for _ in range(inst.n)]
    for i in forest:
        u, v, g, _ = inst.edges[i]
        adj[u].append((v, g))    # x_v = x_u + g
        adj[v].append((u, -g))   # x_u = x_v - g
    x = [None] * inst.n
    for root in range(inst.n):
        if x[root] is not None:
            continue
        x[root] = F(0)
        stack = [root]
        while stack:
            a = stack.pop()
            for b, delta in adj[a]:
                if x[b] is None:
                    x[b] = frac(x[a] + delta)
                    stack.append(b)
    return x


class _Scaled:
    """Integer-scaled evaluator: gaps/weights multiplied to integers so
    forest costs are computed with plain int arithmetic (exact)."""

    def __init__(self, inst):
        self.inst = inst
        d = 1
        for _, _, g, _ in inst.edges:
            d = d * g.denominator // gcd(d, g.denominator)
        wd = 1
        for _, _, _, w in inst.edges:
            wd = wd * w.denominator // gcd(wd, w.denominator)
        self.d, self.wd = d, wd
        self.g = [int(g * d) for _, _, g, _ in inst.edges]
        self.w = [int(w * wd) for _, _, _, w in inst.edges]

    def forest_cost(self, forest):
        inst, d = self.inst, self.d
        adj = [[] for _ in range(inst.n)]
        in_forest = [False] * inst.m
        for i in forest:
            in_forest[i] = True
            u, v = inst.edges[i][0], inst.edges[i][1]
            adj[u].append((v, self.g[i]))
            adj[v].append((u, -self.g[i]))
        x = [None] * inst.n
        for root in range(inst.n):
            if x[root] is not None:
                continue
            x[root] = 0
            stack = [root]
            while stack:
                a = stack.pop()
                for b, delta in adj[a]:
                    if x[b] is None:
                        x[b] = (x[a] + delta) % d
                        stack.append(b)
        num = 0
        for i, (u, v, _, _) in enumerate(inst.edges):
            if not in_forest[i]:
                num += self.w[i] * ((self.g[i] + x[u] - x[v]) % d)
        return F(num, self.wd * d)


def _scaled(inst):
    sc = getattr(inst, "_scaled_cache", None)
    if sc is None:
        sc = inst._scaled_cache = _Scaled(inst)
    return sc


def forest_cost(inst, forest):
    return _scaled(inst).forest_cost(forest)


def best_forest(inst):
    """Exact optimum over all spanning forests: (cost, forest, offsets)."""
    sc = _scaled(inst)
    best = None
    for forest in spanning_forests(inst):
        c = sc.forest_cost(forest)
        if best is None or c < best[0]:
            best = (c, forest, align_forest(inst, forest))
    return best


# --------------------------------------------------------------------------
# EPA-style greedy order, heuristics, local search (FPA-style)
# --------------------------------------------------------------------------

def epa_forest(inst, order=None):
    """Greedy port-by-port alignment: take edges in ``order``, align an edge
    iff it keeps the aligned set acyclic (Kruskal by arrival order)."""
    if order is None:
        order = range(inst.m)
    chosen = []
    for i in order:
        if is_forest(inst, chosen + [i]):
            chosen.append(i)
    return tuple(sorted(chosen))


def greedy_forest(inst, key, reverse=False):
    """Kruskal forest optimising a per-edge key (e.g. max weight = MST)."""
    order = sorted(range(inst.m), key=lambda i: key(inst.edges[i]),
                   reverse=reverse)
    return epa_forest(inst, order)


def random_forest(inst, rng):
    order = list(range(inst.m))
    rng.shuffle(order)
    return epa_forest(inst, order)


def _swap_neighbours(inst, forest):
    """All spanning forests one edge-swap away from ``forest``."""
    forest = set(forest)
    out = []
    for add in range(inst.m):
        if add in forest:
            continue
        for drop in forest:
            cand = tuple(sorted((forest - {drop}) | {add}))
            if is_forest(inst, cand) and len(cand) == len(forest):
                out.append(cand)
    return out


def local_search(inst, start):
    """Steepest-descent single-swap local search over spanning forests.

    Returns (cost, forest, evaluations).  Starting from the EPA forest this
    can only improve on EPA, mirroring the paper's FPA <= EPA claim in this
    lab's model.
    """
    cur, cur_cost, evals = tuple(sorted(start)), forest_cost(inst, start), 1
    while True:
        best_cand, best_cost = None, cur_cost
        for cand in _swap_neighbours(inst, cur):
            c = forest_cost(inst, cand)
            evals += 1
            if c < best_cost:
                best_cand, best_cost = cand, c
        if best_cand is None:
            return cur_cost, cur, evals
        cur, cur_cost = best_cand, best_cost


# --------------------------------------------------------------------------
# Brute-force oracle on an offset grid
# --------------------------------------------------------------------------

def grid_optimum(inst, q):
    """Min cost over offsets on the grid {0, 1/q, ..., (q-1)/q}^n.

    Exact when all gaps are multiples of 1/q and an optimal solution lies on
    the grid (in particular any forest-aligned solution does).  Vertex 0 is
    fixed at 0 (translation invariance; assumes a connected dependency
    graph).  Integer-scaled arithmetic.
    """
    sc = _scaled(inst)
    L = sc.d * q // gcd(sc.d, q)          # common denominator
    step = L // q                          # one grid step in L-units
    g = [gi * (L // sc.d) for gi in sc.g]  # gaps in L-units
    best = None
    for tail in product(range(q), repeat=inst.n - 1):
        x = [0] + [t * step for t in tail]
        num = 0
        for i, (u, v, _, _) in enumerate(inst.edges):
            num += sc.w[i] * ((g[i] + x[u] - x[v]) % L)
        if best is None or num < best[0]:
            best = (num, [F(v, L) for v in x])
    return F(best[0], sc.wd * L), best[1]


def cycle_residual(inst, cycle_edges):
    """Signed sum of gaps around a directed cycle, modulo 1."""
    return frac(sum(inst.edges[i][2] for i in cycle_edges))


# --------------------------------------------------------------------------
# Instance families
# --------------------------------------------------------------------------

def ring(n, gaps, weights=None):
    weights = weights or [1] * n
    return Instance(n, [(i, (i + 1) % n, gaps[i], weights[i])
                        for i in range(n)])


def complete(n, gap_fn, weight_fn=None):
    edges = []
    for u in range(n):
        for v in range(u + 1, n):
            w = weight_fn(u, v) if weight_fn else 1
            edges.append((u, v, gap_fn(u, v), w))
    return Instance(n, edges)


def random_regular(n, degree, rng, q=12, wmax=4):
    """Random (near-)regular undirected dependency graph, both directions
    present as separate directed edges with independent gaps/weights."""
    # configuration-model pairing with rejection of loops/multi-edges
    for _ in range(200):
        stubs = [v for v in range(n) for _ in range(degree)]
        rng.shuffle(stubs)
        pairs, ok = set(), True
        for a, b in zip(stubs[::2], stubs[1::2]):
            if a == b or (min(a, b), max(a, b)) in pairs:
                ok = False
                break
            pairs.add((min(a, b), max(a, b)))
        if ok:
            break
    else:
        raise RuntimeError("could not sample regular graph")
    edges = []
    for a, b in sorted(pairs):
        for u, v in ((a, b), (b, a)):
            edges.append((u, v, F(rng.randrange(q), q),
                          rng.randint(1, wmax)))
    return Instance(n, edges)


def random_instance(n, pairs, rng, q=12, wmax=4, both_directions=True):
    edges = []
    for a, b in pairs:
        dirs = ((a, b), (b, a)) if both_directions else ((a, b),)
        for u, v in dirs:
            edges.append((u, v, F(rng.randrange(q), q),
                          rng.randint(1, wmax)))
    return Instance(n, edges)


def ring_flows(n, flows, rng, q=60):
    """Ring of n ports; each of ``flows`` flows picks a random arc length and
    adds weight to every hop on its path; gaps uniform on a 1/q grid."""
    gaps = [F(rng.randrange(q), q) for _ in range(n)]
    weights = [0] * n
    for _ in range(flows):
        start = rng.randrange(n)
        length = rng.randint(1, n - 1)
        for k in range(length):
            weights[(start + k) % n] += 1
    weights = [max(w, 1) for w in weights]
    return ring(n, gaps, weights)


def circulant_pairs(n, jumps):
    """Undirected pairs of the circulant graph C_n(jumps)."""
    pairs = set()
    for i in range(n):
        for j in jumps:
            a, b = i, (i + j) % n
            if a != b:
                pairs.add((min(a, b), max(a, b)))
    return sorted(pairs)
