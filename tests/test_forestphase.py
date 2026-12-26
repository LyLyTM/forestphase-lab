import itertools
import random
import unittest
from fractions import Fraction as F

from forestphase.core import (
    Instance, align_forest, best_forest, circulant_pairs, complete,
    cycle_residual, epa_forest, forest_cost, frac, grid_optimum,
    greedy_forest, is_forest, local_search, random_forest, random_instance,
    random_regular, ring, ring_flows, spanning_forests,
)


class TestModel(unittest.TestCase):
    def test_frac(self):
        self.assertEqual(frac(F(7, 3)), F(1, 3))
        self.assertEqual(frac(F(-1, 3)), F(2, 3))
        self.assertEqual(frac(F(4)), F(0))

    def test_aligned_edge_zero_delay(self):
        inst = Instance(2, [(0, 1, F(1, 3), 5)])
        x = align_forest(inst, (0,))
        self.assertEqual(inst.delays(x), [F(0)])
        self.assertEqual(inst.cost(x), F(0))

    def test_forest_dependencies_zero_cost(self):
        # A tree of dependencies can be aligned exactly (paper: FPA reaches
        # time-synchronised delay when dependencies form a forest).
        rng = random.Random(1)
        edges = [(i, i + 1, F(rng.randrange(12), 12), rng.randint(1, 4))
                 for i in range(6)]
        inst = Instance(7, edges)
        self.assertEqual(best_forest(inst)[0], F(0))

    def test_cycle_residual_invariant(self):
        # Delays around a directed cycle sum to a number congruent to the
        # residual modulo 1, for every offset choice.
        inst = ring(4, [F(1, 3), F(1, 4), F(2, 5), F(1, 6)], [1, 2, 3, 4])
        r = cycle_residual(inst, range(4))
        rng = random.Random(2)
        for _ in range(50):
            x = [F(rng.randrange(12), 12) for _ in range(4)]
            self.assertEqual(frac(sum(inst.delays(x))), r)

    def test_ring_optimum_formula(self):
        # Ring optimum = w_min * R: put the whole residual on the lightest
        # edge; no spreading can beat it (sum of delays >= R).
        rng = random.Random(3)
        for _ in range(60):
            n = rng.randint(3, 8)
            gaps = [F(rng.randrange(12), 12) for _ in range(n)]
            weights = [rng.randint(1, 9) for _ in range(n)]
            inst = ring(n, gaps, weights)
            r = cycle_residual(inst, range(n))
            self.assertEqual(best_forest(inst)[0], min(weights) * r)

    def test_epa_ring_can_be_100x_optimum(self):
        inst = ring(5, [F(1, 3)] * 5, [1, 2, 3, 4, 100])
        self.assertEqual(best_forest(inst)[0], F(2, 3))
        self.assertEqual(forest_cost(inst, epa_forest(inst)), F(200, 3))

    def test_translation_invariance(self):
        rng = random.Random(4)
        inst = random_regular(6, 3, rng)
        x = [F(rng.randrange(12), 12) for _ in range(6)]
        y = [frac(v + F(5, 12)) for v in x]
        self.assertEqual(inst.cost(x), inst.cost(y))


class TestForests(unittest.TestCase):
    def test_spanning_forest_counts_complete(self):
        # Cayley: K_n has n^(n-2) spanning trees.
        for n in range(2, 7):
            inst = complete(n, lambda u, v: F(0))
            self.assertEqual(len(spanning_forests(inst)), n ** (n - 2))

    def test_epa_forest_is_maximal_acyclic(self):
        rng = random.Random(5)
        inst = random_regular(8, 3, rng)
        f = epa_forest(inst)
        self.assertTrue(is_forest(inst, f))
        self.assertEqual(len(f), 7)

    def test_parallel_directed_edges_form_cycle(self):
        inst = Instance(2, [(0, 1, F(1, 4), 1), (1, 0, F(1, 3), 1)])
        self.assertFalse(is_forest(inst, (0, 1)))
        self.assertEqual(len(spanning_forests(inst)), 2)

    def test_scaled_evaluator_matches_direct(self):
        rng = random.Random(6)
        inst = random_regular(7, 3, rng)
        for forest in spanning_forests(inst)[::37]:
            self.assertEqual(forest_cost(inst, forest),
                             inst.cost(align_forest(inst, forest)))

    def test_best_forest_beats_heuristics(self):
        rng = random.Random(7)
        for _ in range(15):
            inst = random_regular(6, 3, rng)
            opt = best_forest(inst)[0]
            self.assertLessEqual(opt, forest_cost(inst, epa_forest(inst)))
            self.assertLessEqual(
                opt, forest_cost(inst, greedy_forest(
                    inst, lambda e: e[3], reverse=True)))
            self.assertLessEqual(
                opt, forest_cost(inst, random_forest(inst, rng)))


class TestOracleAndSearch(unittest.TestCase):
    def test_forest_optimum_equals_grid_optimum_census(self):
        # Census: every gap assignment on small graphs, gaps on a 1/q grid.
        # The best forest-aligned cost equals the brute-force optimum over
        # all grid offsets (in this lab's model, an optimal solution aligns
        # a spanning forest, as the paper claims for its exact model).
        cases = [
            (3, [(0, 1), (1, 2), (2, 0)], 4),
            (4, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)], 3),
        ]
        for n, pairs, q in cases:
            for gaps in itertools.product(range(q), repeat=len(pairs)):
                inst = Instance(n, [(a, b, F(g, q), 1 + i % 3)
                                    for i, ((a, b), g)
                                    in enumerate(zip(pairs, gaps))])
                self.assertEqual(best_forest(inst)[0],
                                 grid_optimum(inst, q)[0])

    def test_local_search_never_worse_than_epa_start(self):
        rng = random.Random(8)
        for _ in range(20):
            inst = random_regular(7, 3, rng)
            start = epa_forest(inst)
            cost, _, _ = local_search(inst, start)
            self.assertLessEqual(cost, forest_cost(inst, start))
            self.assertGreaterEqual(cost, best_forest(inst)[0])

    def test_local_search_can_miss_optimum(self):
        # Single-swap local search from the EPA forest is not exact in this
        # model; multi-start random forests close most of the gap.
        rng = random.Random(11)
        miss_epa = miss_rand = 0
        trials = 60
        for _ in range(trials):
            inst = random_regular(6, 3, rng)
            opt = best_forest(inst)[0]
            if local_search(inst, epa_forest(inst))[0] > opt:
                miss_epa += 1
            best_rand = min(local_search(inst, random_forest(inst, rng))[0]
                            for _ in range(8))
            if best_rand > opt:
                miss_rand += 1
        self.assertGreater(miss_epa, trials // 4)
        self.assertLess(miss_rand, miss_epa)

    def test_offset_quantisation_penalty(self):
        # Gaps on a 1/60 grid: restricting offsets to a coarse grid costs
        # extra delay; at q=60 the forest optimum is reachable exactly.
        rng = random.Random(9)
        inst = ring(5, [F(rng.randrange(60), 60) for _ in range(5)],
                    [rng.randint(1, 4) for _ in range(5)])
        # forest-aligned offsets have denominators dividing 60, so the
        # q=60 grid contains the optimum (penalty exactly 0 by construction)
        _, _, x = best_forest(inst)
        self.assertTrue(all((v * 60).denominator == 1 for v in x))
        self.assertGreaterEqual(grid_optimum(inst, 3)[0],
                                best_forest(inst)[0])

    def test_ring_flows_best_beats_epa(self):
        rng = random.Random(10)
        for _ in range(10):
            inst = ring_flows(30, 200, rng)
            self.assertLessEqual(best_forest(inst)[0],
                                 forest_cost(inst, epa_forest(inst)))

    def test_circulant_instance(self):
        rng = random.Random(12)
        inst = random_instance(12, circulant_pairs(12, [1, 2]), rng)
        self.assertEqual(inst.m, 48)  # both directions
        cost, _, evals = local_search(inst, epa_forest(inst))
        self.assertGreater(evals, 1)
        self.assertLessEqual(cost, forest_cost(inst, epa_forest(inst)))


if __name__ == "__main__":
    unittest.main()
