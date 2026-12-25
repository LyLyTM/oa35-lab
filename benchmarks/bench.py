"""Benchmark tables for oa35-lab.  Run: python3 -m benchmarks.bench

Every number is exact (integer census / backtracking proof) except the
explicitly seeded greedy partial arrays, whose seeds are fixed so the
tables reproduce.
"""

import time
from collections import Counter

from oa35lab.core import (
    count_latin_cubes,
    count_linear_zv,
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


def table1_solver():
    print("== 1. Backtracking solver: existence for v=2..5 (exact) ==")
    for v in (2, 3, 4, 5):
        r = solve_oa(v)
        ok = is_oa(r["rows"], v) if r["rows"] else None
        print(f"v={v}: solutions>={r['solutions']} nodes={r['nodes']} "
              f"verified={ok}")


def table2_mols():
    print("== 2. Slice obstruction: normalised orthogonal Latin pairs ==")
    print("(an OA(3,5,v) slices to an OA(2,4,v), i.e. such a pair)")
    for v in (2, 3, 4, 5, 6):
        r = mols(v, count=True)
        print(f"v={v}: normalised pairs={r['solutions']} nodes={r['nodes']}")


def table3_prime_powers():
    print("== 3. Linear construction over GF(q), q prime power >= 4 ==")
    for q in (4, 5, 7, 8, 9, 11, 13):
        rows, a = linear_oa_prime_power(q)
        print(f"q={q}: a={a} rows={len(rows)} OA(3,5,{q})={is_oa(rows, q)}")


def table4_products():
    print("== 4. Direct products of prime-power arrays ==")
    for v1, v2 in ((4, 5), (5, 7), (4, 9), (5, 5)):
        r1, _ = linear_oa_prime_power(v1)
        r2, _ = linear_oa_prime_power(v2)
        rows = product_oa(r1, v1, r2, v2)
        print(f"OA(3,5,{v1}) x OA(3,5,{v2}) = OA(3,5,{v1*v2}): "
              f"rows={len(rows)} verified={is_oa(rows, v1 * v2)}")


def table5_census_v4():
    print("== 5. Census at v=4 (and Latin cubes at v=2,3) ==")
    for v in (2, 3, 4):
        r = count_latin_cubes(v)
        print(f"v={v}: Latin cubes with f(0,0,0)=0: {r['solutions']} "
              f"(total {r['solutions'] * v})")
    r = solve_oa(4, count=True, fix_first=True, collect_mateable=True)
    dist = Counter(r["mateable"].values())
    print(f"v=4: pairs (f,g) with f(0,0,0)=g(0,0,0)=0: {r['solutions']} "
          f"(total {r['solutions'] * 16}) nodes={r['nodes']}")
    print(f"v=4: mateable cubes {len(r['mateable'])} of 13824 "
          f"(=1/{13824 // len(r['mateable'])}), mates-with-g(0,0,0)=0 "
          f"distribution {sorted(dist.items())}, so every mateable cube "
          f"has exactly {4 * next(iter(dist))} mates")


def table6_mates():
    print("== 6. Mates of a fixed Latin cube f ==")
    cases = [
        ("v=3, f=x+y+z over Z_3", 3, sum_cube_zv(3)),
        ("v=4, f=x+y+z over Z_4", 4, sum_cube_zv(4)),
        ("v=4, f=x+y+z over GF(4)", 4, sum_cube_gf(4)),
        ("v=5, f=x+y+z over Z_5", 5, sum_cube_zv(5)),
    ]
    for name, v, F in cases:
        r = mate_count(v, F)
        print(f"{name}: mates={r['solutions']} nodes={r['nodes']}")


def table7_linear_zv():
    print("== 7. Linear forms over the ring Z_v ==")
    for v in range(2, 14):
        print(f"v={v}: linear coefficient pairs={count_linear_zv(v)}")
    print("prime p formula: (p-1)^3 (p-1)(p-2)(p-3); "
          "zero whenever 2|v or 3|v (units/differences argument)")
    for v in (4, 6, 9, 10):
        missing, failing, abc = linear_conflicts_best(v)
        print(f"v={v}: best f=x+y+z, g={abc}.x misses {missing} projected "
              f"triples over {failing} failing projections (full={v**3})")


def table8_mds():
    print("== 8. MDS-code view: rows as length-5 code, distance >= 3 ==")
    for q in (4, 5, 7):
        rows, _ = linear_oa_prime_power(q)
        dist = distance_distribution(rows)
        print(f"q={q}: rows={len(rows)} min distance={min(dist)} "
              f"distribution={sorted(dist.items())} "
              f"(Singleton bound {q**3} rows, tight)")


def table9_partial():
    print("== 9. Partial OA(3,5,v) (distance>=3 codes) ==")
    size, proved, nodes = max_partial_clique(2)
    print(f"v=2: maximum={size} proved={proved} nodes={nodes} (full=8)")
    size, proved, nodes = max_partial_clique(3, node_cap=20000)
    print(f"v=3: clique search found {size} proved={proved} "
          f"nodes={nodes} (full=27)")
    for v, trials in ((3, 30), (6, 30), (10, 3)):
        rows = greedy_partial(v, seed=1, trials=trials)
        print(f"v={v}: greedy partial rows={len(rows)} of {v**3} "
              f"(seed=1, trials={trials})")
    print("v=6 slice bound: each of 6 slices is a partial OA(2,4,6) "
          "<= 35 rows (36 would be an orthogonal pair), total <= 210")


def table10_status():
    print("== 10. Existence status by lab methods, v=2..36 ==")
    groups = {}
    for v in range(2, 37):
        groups.setdefault(existence_status(v), []).append(v)
    for status, vs in groups.items():
        print(f"{status}: {vs}")
    rows, _ = linear_oa_prime_power(5)
    print(f"derived slice of OA(3,5,5) is OA(2,4,5): "
          f"{is_oa(derived_slice(rows, 0, 0), 5, t=2)}")
    print(f"delete a column of OA(3,5,5) is OA(3,4,5): "
          f"{len(delete_column(rows, 4))} rows, projections "
          f"{sorted(set(projection_sizes(delete_column(rows, 4)).values()))}")
    rows6 = [(x, y, z, (x + y + z) % 6)
             for x in range(6) for y in range(6) for z in range(6)]
    print(f"ablation v=6: OA(3,4,6) exists (f=x+y+z): {is_oa(rows6, 6)}; "
          f"OA(2,4,6) does not (table 2), so OA(3,5,6) does not")


def main():
    t0 = time.time()
    for table in (table1_solver, table2_mols, table3_prime_powers,
                  table4_products, table5_census_v4, table6_mates,
                  table7_linear_zv, table8_mds, table9_partial,
                  table10_status):
        table()
        print()
    print(f"total {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
