"""Benchmark tables for forestphase-lab (exact Fraction arithmetic).

Run: python3 -m benchmarks.bench
"""

import itertools
import random
import time
from fractions import Fraction as F

from forestphase.core import (
    Instance, align_forest, best_forest, circulant_pairs, complete,
    cycle_residual, epa_forest, forest_cost, grid_optimum, greedy_forest,
    local_search, random_forest, random_instance, random_regular, ring,
    ring_flows, spanning_forests,
)


def table1_census():
    print("== 1. Census: best forest vs brute-force grid optimum ==")
    cases = [
        ("triangle", 3, [(0, 1), (1, 2), (2, 0)], 4),
        ("square+diag", 4, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)], 3),
        ("K4", 4, [(i, j) for i in range(4) for j in range(i + 1, 4)], 3),
    ]
    for name, n, pairs, q in cases:
        bad = tot = 0
        for gaps in itertools.product(range(q), repeat=len(pairs)):
            for wpat in [(1,) * len(pairs),
                         tuple(1 + i % 3 for i in range(len(pairs)))]:
                inst = Instance(n, [(a, b, F(g, q), w) for (a, b), g, w
                                    in zip(pairs, gaps, wpat)])
                tot += 1
                if best_forest(inst)[0] != grid_optimum(inst, q)[0]:
                    bad += 1
        print(f"  {name}: {tot} instances, forest != grid optimum: {bad}")
    # bidirectional triangle
    pairs = [(0, 1), (1, 2), (2, 0)]
    bad = tot = 0
    for gaps in itertools.product(range(3), repeat=6):
        edges = []
        for (a, b), g1, g2 in zip(pairs, gaps[::2], gaps[1::2]):
            edges += [(a, b, F(g1, 3), 1), (b, a, F(g2, 3), 2)]
        inst = Instance(3, edges)
        tot += 1
        if best_forest(inst)[0] != grid_optimum(inst, 3)[0]:
            bad += 1
    print(f"  bidirectional triangle: {tot} instances, mismatches: {bad}")


def table2_ring():
    print("== 2. Ring: optimum = w_min * R, EPA order can be far off ==")
    inst = ring(5, [F(1, 3)] * 5, [1, 2, 3, 4, 100])
    print(f"  constructed ring: R={cycle_residual(inst, range(5))}, "
          f"optimum={best_forest(inst)[0]}, "
          f"EPA(in-order)={forest_cost(inst, epa_forest(inst))} "
          f"(ratio {forest_cost(inst, epa_forest(inst)) / best_forest(inst)[0]})")
    rng = random.Random(21)
    ratios = []
    for _ in range(200):
        n = rng.randint(4, 12)
        inst = ring(n, [F(rng.randrange(12), 12) for _ in range(n)],
                    [rng.randint(1, 9) for _ in range(n)])
        opt = best_forest(inst)[0]
        if opt > 0:
            ratios.append(float(forest_cost(inst, epa_forest(inst)) / opt))
    ratios.sort()
    print(f"  random rings: EPA/optimum median {ratios[len(ratios)//2]:.3f}, "
          f"p90 {ratios[int(0.9 * len(ratios))]:.3f}, max {ratios[-1]:.3f} "
          f"({len(ratios)} rings with R>0)")


def table3_local_search():
    print("== 3. Single-swap local search vs exact best forest ==")
    rng = random.Random(11)
    families = [
        ("regular n=6 d=3", lambda: random_regular(6, 3, rng), 60),
        ("K6", lambda: complete(6, lambda u, v: F(rng.randrange(12), 12),
                                lambda u, v: rng.randint(1, 4)), 40),
        ("K7", lambda: complete(7, lambda u, v: F(rng.randrange(12), 12),
                                lambda u, v: rng.randint(1, 4)), 25),
    ]
    for name, mk, trials in families:
        miss = {"epa": 0, "rand8": 0}
        rel = {"epa": [], "rand8": []}
        evals = []
        for _ in range(trials):
            inst = mk()
            opt = best_forest(inst)[0]
            c, _, ev = local_search(inst, epa_forest(inst))
            evals.append(ev)
            if c > opt:
                miss["epa"] += 1
                rel["epa"].append(float((c - opt) / opt) if opt else 0)
            c8 = min(local_search(inst, random_forest(inst, rng))[0]
                     for _ in range(8))
            if c8 > opt:
                miss["rand8"] += 1
                rel["rand8"].append(float((c8 - opt) / opt) if opt else 0)
        print(f"  {name}: EPA-start misses {miss['epa']}/{trials} "
              f"(max rel gap {max(rel['epa'], default=0):.3f}), "
              f"8 random starts miss {miss['rand8']}/{trials} "
              f"(max rel gap {max(rel['rand8'], default=0):.3f}), "
              f"mean evaluations {sum(evals)/len(evals):.0f}")


def table4_circulant():
    print("== 4. Circulant dependencies n=12 (both directions): "
          "mean avg excess delay (slots) ==")
    rng = random.Random(23)
    for jumps in [[1], [1, 2], [1, 2, 3], [1, 2, 3, 4]]:
        agg, trials = {}, 25
        for _ in range(trials):
            inst = random_instance(12, circulant_pairs(12, jumps), rng)
            vals = {
                "zero": inst.avg_delay([F(0)] * 12),
                "epa": inst.avg_delay(align_forest(inst, epa_forest(inst))),
                "mst": inst.avg_delay(align_forest(
                    inst, greedy_forest(inst, lambda e: e[3], reverse=True))),
                "rand": inst.avg_delay(
                    align_forest(inst, random_forest(inst, rng))),
                "fpa-local": min(
                    local_search(inst, s)[0]
                    for s in [epa_forest(inst)]
                    + [random_forest(inst, rng) for _ in range(4)]
                ) / inst.total_weight(),
            }
            for k, v in vals.items():
                agg[k] = agg.get(k, 0) + float(v) / trials
        print(f"  jumps {jumps} (degree {2*len(jumps)}): " +
              ", ".join(f"{k} {v:.4f}" for k, v in agg.items()))


def table5_ring_flows():
    print("== 5. Ring with flows (paper's ring setting, lab normalisation) ==")
    rng = random.Random(24)
    for n, flows in [(20, 100), (50, 500), (100, 1000)]:
        agg, trials = {}, 25
        for _ in range(trials):
            inst = ring_flows(n, flows, rng)
            vals = {
                "epa": inst.avg_delay(align_forest(inst, epa_forest(inst))),
                "best": best_forest(inst)[0] / inst.total_weight(),
                "zero": inst.avg_delay([F(0)] * n),
            }
            for k, v in vals.items():
                agg[k] = agg.get(k, 0) + float(v) / trials
        print(f"  n={n} flows={flows}: " +
              ", ".join(f"{k} {v:.5f}" for k, v in agg.items()) +
              f", EPA/best {agg['epa']/agg['best']:.3f}")


def table6_epa_order():
    print("== 6. EPA arrival-order sensitivity (regular n=6 d=3) ==")
    rng = random.Random(25)
    rows = []
    for _ in range(40):
        inst = random_regular(6, 3, rng)
        opt = best_forest(inst)[0]
        if opt == 0:
            continue
        costs = []
        for _ in range(30):
            order = list(range(inst.m))
            rng.shuffle(order)
            costs.append(forest_cost(inst, epa_forest(inst, order)))
        costs.sort()
        rows.append((float(costs[0] / opt), float(costs[15] / opt),
                     float(costs[-1] / opt)))
    means = [sum(r[i] for r in rows) / len(rows) for i in range(3)]
    print(f"  EPA/optimum over 30 orders per instance: mean min {means[0]:.3f}, "
          f"mean median {means[1]:.3f}, mean max {means[2]:.3f}, "
          f"worst max {max(r[2] for r in rows):.3f}")


def table7_quantisation():
    print("== 7. Offset quantisation penalty (ring n=5, gaps on 1/60 grid) ==")
    rng = random.Random(26)
    instances = [ring(5, [F(rng.randrange(60), 60) for _ in range(5)],
                      [rng.randint(1, 4) for _ in range(5)])
                 for _ in range(30)]
    base = [best_forest(inst)[0] for inst in instances]
    for q in [2, 3, 4, 6, 12]:  # q=60 penalty is exactly 0: forest offsets lie on the gap grid
        pen = sum(grid_optimum(inst, q)[0] - b
                  for inst, b in zip(instances, base)) / len(instances)
        print(f"  offsets on 1/{q} grid: mean extra cost {float(pen):.4f}")


def table8_residual():
    print("== 8. Cycle residual census (ring, gaps uniform on 1/q grid) ==")
    for n, q in [(3, 4), (4, 4), (5, 6)]:
        counts = {}
        for gaps in itertools.product(range(q), repeat=n):
            r = F(sum(gaps) % q, q)
            counts[r] = counts.get(r, 0) + 1
        total = q ** n
        mean_r = sum(r * c for r, c in counts.items()) / total
        print(f"  n={n} q={q}: P(R=0)={counts.get(F(0), 0)/total:.4f}, "
              f"E[R]={float(mean_r):.4f} (=(q-1)/(2q)={(q-1)/(2*q):.4f})")


def table9_forest_counts():
    print("== 9. Spanning-forest counts (exact enumeration size) ==")
    for n in range(4, 9):
        inst = complete(n, lambda u, v: F(0))
        print(f"  K{n}: {len(spanning_forests(inst))} forests "
              f"(Cayley n^(n-2) = {n ** (n - 2)})")
    rng = random.Random(27)
    for n, d in [(6, 3), (8, 3), (10, 3)]:
        inst = random_regular(n, d, rng)
        print(f"  regular n={n} d={d} both directions: "
              f"{len(spanning_forests(inst))} forests, {inst.m} edges")


def table10_weight_skew():
    print("== 10. Weight skew: EPA/optimum on rings vs w_max/w_min ==")
    rng = random.Random(28)
    for wmax in [1, 3, 9, 27, 81]:
        ratios = []
        for _ in range(200):
            n = 8
            weights = [rng.randint(1, wmax) for _ in range(n)]
            inst = ring(n, [F(rng.randrange(12), 12) for _ in range(n)],
                        weights)
            opt = best_forest(inst)[0]
            if opt > 0:
                ratios.append(float(forest_cost(inst, epa_forest(inst)) / opt))
        ratios.sort()
        print(f"  weights in [1,{wmax}]: EPA/optimum median "
              f"{ratios[len(ratios)//2]:.3f}, p90 "
              f"{ratios[int(0.9 * len(ratios))]:.3f}, max {ratios[-1]:.3f}")


def main():
    t0 = time.time()
    for fn in [table1_census, table2_ring, table3_local_search,
               table4_circulant, table5_ring_flows, table6_epa_order,
               table7_quantisation, table8_residual, table9_forest_counts,
               table10_weight_skew]:
        fn()
    print(f"total {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
