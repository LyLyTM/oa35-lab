import unittest
from collections import Counter

from oa35lab.core import (
    GF,
    count_latin_cubes,
    count_linear_zv,
    count_linear_zv_brute,
    delete_column,
    derived_slice,
    distance_distribution,
    existence_status,
    greedy_partial,
    is_oa,
    linear_conflicts_best,
    linear_oa_prime_power,
    mate_count,
    max_partial_clique,
    mols,
    product_oa,
    projection_sizes,
    solve_oa,
    sum_cube_gf,
    sum_cube_zv,
)


class TestSolver(unittest.TestCase):
    def test_no_oa_v2_v3(self):
        for v in (2, 3):
            r = solve_oa(v, count=True)
            self.assertEqual(r["solutions"], 0)
            self.assertFalse(r["aborted"])

    def test_oa_v4_v5_found_and_verified(self):
        for v in (4, 5):
            r = solve_oa(v)
            self.assertEqual(r["solutions"], 1)
            self.assertTrue(is_oa(r["rows"], v))

    def test_census_v4(self):
        r = solve_oa(4, count=True, fix_first=True, collect_mateable=True)
        self.assertEqual(r["solutions"], 2592)
        self.assertEqual(r["solutions"] * 16, 41472)
        self.assertEqual(len(r["mateable"]), 216)
        self.assertEqual(Counter(r["mateable"].values()), Counter({12: 216}))

    def test_latin_cubes(self):
        self.assertEqual(count_latin_cubes(2)["solutions"], 1)
        self.assertEqual(count_latin_cubes(3)["solutions"], 8)
        self.assertEqual(count_latin_cubes(4)["solutions"], 13824)


class TestMols(unittest.TestCase):
    def test_normalised_counts(self):
        self.assertEqual(mols(2, count=True)["solutions"], 0)
        self.assertEqual(mols(3, count=True)["solutions"], 1)
        self.assertEqual(mols(4, count=True)["solutions"], 2)
        self.assertEqual(mols(5, count=True)["solutions"], 18)

    def test_no_mols_6_euler_obstruction(self):
        r = mols(6, count=True)
        self.assertEqual(r["solutions"], 0)
        self.assertEqual(r["nodes"], 1935180)


class TestConstructions(unittest.TestCase):
    def test_gf_arithmetic(self):
        gf = GF(4)
        for a in range(4):
            for b in range(4):
                self.assertEqual(gf.add(a, b), gf.add(b, a))
                self.assertEqual(gf.mul(a, b), gf.mul(b, a))
            self.assertEqual(gf.add(a, gf.neg(a)), 0)
        # every nonzero element of GF(9) has a multiplicative inverse
        gf9 = GF(9)
        for a in range(1, 9):
            self.assertTrue(any(gf9.mul(a, b) == 1 for b in range(1, 9)))

    def test_prime_power_construction(self):
        for q in (4, 5, 7, 8, 9, 11, 13):
            rows, _a = linear_oa_prime_power(q)
            self.assertTrue(is_oa(rows, q), q)

    def test_product_construction(self):
        r1, _ = linear_oa_prime_power(4)
        r2, _ = linear_oa_prime_power(5)
        self.assertTrue(is_oa(product_oa(r1, 4, r2, 5), 20))

    def test_derived_and_deleted(self):
        rows, _ = linear_oa_prime_power(5)
        self.assertTrue(is_oa(derived_slice(rows, 0, 0), 5, t=2))
        deleted = delete_column(rows, 4)
        self.assertEqual(len(deleted), 125)
        self.assertTrue(all(s == 125
                            for s in projection_sizes(deleted).values()))

    def test_existence_status(self):
        self.assertEqual(existence_status(6), "impossible")
        self.assertEqual(existence_status(9), "prime-power")
        self.assertEqual(existence_status(20), "product")
        self.assertEqual(existence_status(36), "product")
        self.assertEqual(existence_status(10),
                         "not-by-lab-constructions")
        self.assertEqual(existence_status(12),
                         "not-by-lab-constructions")


class TestMates(unittest.TestCase):
    def test_z4_sum_cube_has_no_mate(self):
        self.assertEqual(mate_count(4, sum_cube_zv(4))["solutions"], 0)

    def test_gf4_sum_cube_mates(self):
        self.assertEqual(mate_count(4, sum_cube_gf(4))["solutions"], 48)

    def test_z5_sum_cube_mates(self):
        self.assertEqual(mate_count(5, sum_cube_zv(5))["solutions"], 720)

    def test_z3_sum_cube_has_no_mate(self):
        self.assertEqual(mate_count(3, sum_cube_zv(3))["solutions"], 0)


class TestLinearZv(unittest.TestCase):
    def test_counts(self):
        expected = {2: 0, 3: 0, 4: 0, 5: 1536, 6: 0, 7: 25920, 8: 0,
                    9: 0, 10: 0, 11: 720000, 12: 0}
        for v, want in expected.items():
            self.assertEqual(count_linear_zv(v), want, v)

    def test_prime_formula(self):
        for p in (5, 7, 11, 13):
            self.assertEqual(count_linear_zv(p),
                             (p - 1) ** 3 * (p - 1) * (p - 2) * (p - 3))

    def test_closed_form_matches_brute(self):
        for v in range(2, 11):
            self.assertEqual(count_linear_zv(v),
                             count_linear_zv_brute(v), v)
        # prime-power lift p=5, e=2 and CRT product 5*7
        self.assertEqual(count_linear_zv(25),
                         20 ** 3 * 4 * 3 * 2 * 5 ** 3)
        self.assertEqual(count_linear_zv(35),
                         count_linear_zv(5) * count_linear_zv(7))

    def test_best_linear_conflicts(self):
        self.assertEqual(linear_conflicts_best(4)[0], 64)
        self.assertEqual(linear_conflicts_best(6)[0], 288)


class TestPartialAndMds(unittest.TestCase):
    def test_mds_distance(self):
        rows, _ = linear_oa_prime_power(5)
        dist = distance_distribution(rows)
        self.assertEqual(min(dist), 3)
        self.assertEqual(dist[3], 2500)
        self.assertEqual(dist[5], 2750)

    def test_max_partial_v2(self):
        size, proved, _nodes = max_partial_clique(2)
        self.assertEqual(size, 4)
        self.assertTrue(proved)

    def test_partial_v3_lower_bound(self):
        size, proved, _nodes = max_partial_clique(3, node_cap=20000)
        self.assertGreaterEqual(size, 18)
        self.assertFalse(proved)

    def test_greedy_partial_v6(self):
        rows = greedy_partial(6, seed=1, trials=30)
        self.assertEqual(len(rows), 115)
        # triple projections injective
        self.assertTrue(all(
            s == len(rows) for s in projection_sizes(rows).values()))


if __name__ == "__main__":
    unittest.main()
