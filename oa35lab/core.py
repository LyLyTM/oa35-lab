"""Exact laboratory for OA(3,5,v): orthogonal arrays of strength 3,
degree 5, index unity.

An OA(3,5,v) is a v^3 x 5 array over v symbols in which every choice of
3 columns contains each ordered triple exactly once.  Fixing the first
three columns to be all triples (x,y,z), the array is determined by two
functions f,g : V^3 -> V.  The ten triple projections say exactly:

* f and g are Latin cubes (bijective in each variable separately), and
* for each fixed coordinate, (f,g) is a bijection on the other two
  variables (so each coordinate slice is a pair of orthogonal Latin
  squares, an OA(2,4,v)).

Everything here is exact integer arithmetic with the Python standard
library only.  Solvers are bitmask backtracking; constructions are
finite-field linear forms and direct products; censuses enumerate all
solutions in small cases.
"""

import itertools
import random
import sys
from collections import Counter
from math import gcd

sys.setrecursionlimit(100000)


# --------------------------------------------------------------------------
# Verification
# --------------------------------------------------------------------------

def projection_sizes(rows, t=3):
    """Dict mapping each t-column subset to the number of distinct
    projected tuples."""
    k = len(rows[0])
    out = {}
    for cols in itertools.combinations(range(k), t):
        out[cols] = len({tuple(r[c] for c in cols) for r in rows})
    return out


def is_oa(rows, v, t=3):
    """True iff rows form an OA(t,k,v) of index unity."""
    if len(rows) != v ** t:
        return False
    return all(s == v ** t for s in projection_sizes(rows, t).values())


def rows_from_fg(v, F, G):
    cells = [(x, y, z) for x in range(v) for y in range(v) for z in range(v)]
    return [(x, y, z, F[i], G[i]) for i, (x, y, z) in enumerate(cells)]


def delete_column(rows, col):
    return [tuple(r[c] for c in range(len(rows[0])) if c != col) for r in rows]


def derived_slice(rows, col, value):
    """Rows with rows[col] == value, with that column deleted.  For an
    OA(3,5,v) this is an OA(2,4,v): a pair of orthogonal Latin squares."""
    return delete_column([r for r in rows if r[col] == value], col)


# --------------------------------------------------------------------------
# Finite fields GF(p^n) and linear constructions
# --------------------------------------------------------------------------

def _prime_power(q):
    """Return (p, n) with q = p^n, p prime, or None."""
    for p in range(2, q + 1):
        if all(p % d for d in range(2, int(p ** 0.5) + 1)):
            m, n = q, 0
            while m % p == 0:
                m //= p
                n += 1
            if m == 1 and n >= 1:
                return p, n
    return None


def _poly_mod_mul(a, b, mod, p):
    """Multiply polynomials over F_p (coefficient lists, low degree
    first) modulo `mod` (monic, degree n)."""
    n = len(mod) - 1
    tmp = [0] * (2 * n)
    for i, ca in enumerate(a):
        for j, cb in enumerate(b):
            tmp[i + j] = (tmp[i + j] + ca * cb) % p
    for d in range(2 * n - 2, n - 1, -1):
        if tmp[d]:
            coef = tmp[d]
            for j in range(n + 1):
                tmp[d - n + j] = (tmp[d - n + j] - coef * mod[j]) % p
    return tmp[:n]


def _irreducible_poly(p, n):
    """First monic irreducible polynomial of degree n over F_p, found by
    trial division against all monic polynomials of degree <= n/2."""
    if n == 1:
        return [0, 1]
    divisors = []
    for d in range(1, n // 2 + 1):
        for coeffs in itertools.product(range(p), repeat=d):
            divisors.append(list(coeffs) + [1])
    for coeffs in itertools.product(range(p), repeat=n):
        cand = list(coeffs) + [1]
        ok = True
        for div in divisors:
            # polynomial long division remainder
            rem = cand[:]
            dd = len(div) - 1
            for dgr in range(n, dd - 1, -1):
                coef = rem[dgr]  # div is monic
                if coef:
                    for j in range(dd + 1):
                        rem[dgr - dd + j] = (rem[dgr - dd + j]
                                              - coef * div[j]) % p
            if all(c % p == 0 for c in rem[:dd]):
                ok = False
                break
        if ok:
            return cand
    raise ValueError("no irreducible polynomial found")


class GF:
    """GF(p^n); elements are integers 0..p^n-1 read in base p."""

    def __init__(self, q):
        pp = _prime_power(q)
        if pp is None:
            raise ValueError(f"{q} is not a prime power")
        self.q = q
        self.p, self.n = pp
        self.mod = _irreducible_poly(self.p, self.n)
        self._digits = []
        for a in range(q):
            ds, m = [], a
            for _ in range(self.n):
                ds.append(m % self.p)
                m //= self.p
            self._digits.append(ds)

    def _from_digits(self, ds):
        return sum(d * self.p ** i for i, d in enumerate(ds))

    def add(self, a, b):
        return self._from_digits(
            [(x + y) % self.p
             for x, y in zip(self._digits[a], self._digits[b])])

    def mul(self, a, b):
        return self._from_digits(_poly_mod_mul(
            self._digits[a], self._digits[b], self.mod, self.p))

    def neg(self, a):
        return self._from_digits([(-x) % self.p for x in self._digits[a]])


def linear_oa_prime_power(q):
    """OA(3,5,q) for prime powers q >= 4 from five linear forms
    x, y, z, x+y+z, x+a*y+a^2*z over GF(q), where a is chosen with
    a != 0, 1, -1 so that every 3 of the 5 coefficient vectors are
    linearly independent (the 3x3 minors are, up to sign, 1, a, a^2,
    a-1, a^2-1, a^2-a).  Returns (rows, a)."""
    gf = GF(q)
    one = 1
    minus_one = gf.neg(one)
    a = next(e for e in range(q) if e not in (0, one, minus_one))
    a2 = gf.mul(a, a)
    rows = []
    for x in range(q):
        for y in range(q):
            for z in range(q):
                f = gf.add(gf.add(x, y), z)
                g = gf.add(gf.add(x, gf.mul(a, y)), gf.mul(a2, z))
                rows.append((x, y, z, f, g))
    return rows, a


def product_oa(rows1, v1, rows2, v2):
    """Direct product: OA(3,5,v1) x OA(3,5,v2) -> OA(3,5,v1*v2)."""
    return [tuple(a * v2 + b for a, b in zip(r1, r2))
            for r1 in rows1 for r2 in rows2]


def existence_status(v):
    """What this lab can say about OA(3,5,v):
    'impossible' (proved here for v = 2, 3, 6), 'prime-power',
    'product' (of prime powers >= 4), or 'not-by-lab-constructions'."""
    if v in (2, 3, 6):
        return "impossible"
    # factorise into prime powers p^e, one per prime
    m, factors = v, []
    p = 2
    while p * p <= m:
        if m % p == 0:
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            factors.append(p ** e)
        p += 1
    if m > 1:
        factors.append(m)
    if len(factors) == 1:
        return "prime-power"
    if all(f >= 4 for f in factors):
        return "product"
    return "not-by-lab-constructions"


# --------------------------------------------------------------------------
# Backtracking solver for (f, g)
# --------------------------------------------------------------------------

def solve_oa(v, count=False, fix_first=False, cap_nodes=None,
             collect_mateable=False):
    """Backtracking over cells (x,y,z) in lex order assigning (f,g).

    count=True enumerates all solutions; fix_first pins f(0,0,0)=g(0,0,0)=0
    (symbol relabelling, divides the count by v^2).
    Returns dict(solutions, nodes, rows, aborted, mateable) where rows is
    the first solution found (or None) and mateable, if requested, is a
    Counter over f-tuples of the number of g mates with g(0,0,0)=0."""
    full = (1 << v) - 1
    cells = [(x, y, z) for x in range(v) for y in range(v) for z in range(v)]
    li = [(y * v + z, x * v + z, x * v + y) for x, y, z in cells]
    mf = [[0] * (v * v) for _ in range(3)]
    mg = [[0] * (v * v) for _ in range(3)]
    pair = [[0] * v for _ in range(3)]
    F = [-1] * len(cells)
    G = [-1] * len(cells)
    state = {"nodes": 0, "solutions": 0, "rows": None, "aborted": False}
    mateable = Counter()

    def rec(i):
        if cap_nodes is not None and state["nodes"] > cap_nodes:
            state["aborted"] = True
            return True
        if i == len(cells):
            state["solutions"] += 1
            if state["rows"] is None:
                state["rows"] = rows_from_fg(v, F, G)
            if collect_mateable:
                mateable[tuple(F)] += 1
            return not count
        x, y, z = cells[i]
        a, b, c = li[i]
        fa = full & ~(mf[0][a] | mf[1][b] | mf[2][c])
        ga = full & ~(mg[0][a] | mg[1][b] | mg[2][c])
        if fix_first and i == 0:
            fa &= 1
            ga &= 1
        for f in range(v):
            if not fa >> f & 1:
                continue
            for g in range(v):
                if not ga >> g & 1:
                    continue
                bit = 1 << (f * v + g)
                if pair[0][x] & bit or pair[1][y] & bit or pair[2][z] & bit:
                    continue
                state["nodes"] += 1
                F[i], G[i] = f, g
                mf[0][a] |= 1 << f; mf[1][b] |= 1 << f; mf[2][c] |= 1 << f
                mg[0][a] |= 1 << g; mg[1][b] |= 1 << g; mg[2][c] |= 1 << g
                pair[0][x] |= bit; pair[1][y] |= bit; pair[2][z] |= bit
                if rec(i + 1):
                    return True
                mf[0][a] &= ~(1 << f); mf[1][b] &= ~(1 << f)
                mf[2][c] &= ~(1 << f)
                mg[0][a] &= ~(1 << g); mg[1][b] &= ~(1 << g)
                mg[2][c] &= ~(1 << g)
                pair[0][x] &= ~bit; pair[1][y] &= ~bit; pair[2][z] &= ~bit
        return False

    rec(0)
    state["mateable"] = mateable
    return state


def count_latin_cubes(v, fix_first=True):
    """Number of Latin cubes f : V^3 -> V (OA(3,4,v) with the first
    three columns fixed), optionally with f(0,0,0)=0."""
    cells = [(x, y, z) for x in range(v) for y in range(v) for z in range(v)]
    li = [(y * v + z, x * v + z, x * v + y) for x, y, z in cells]
    mf = [[0] * (v * v) for _ in range(3)]
    state = {"nodes": 0, "solutions": 0}

    def rec(i):
        if i == len(cells):
            state["solutions"] += 1
            return
        a, b, c = li[i]
        avail = ((1 << v) - 1) & ~(mf[0][a] | mf[1][b] | mf[2][c])
        if fix_first and i == 0:
            avail &= 1
        for f in range(v):
            if avail >> f & 1:
                state["nodes"] += 1
                mf[0][a] |= 1 << f; mf[1][b] |= 1 << f; mf[2][c] |= 1 << f
                rec(i + 1)
                mf[0][a] &= ~(1 << f); mf[1][b] &= ~(1 << f)
                mf[2][c] &= ~(1 << f)

    rec(0)
    return state


def mate_count(v, F, count=True, cap_nodes=None):
    """Number of g completing a fixed Latin cube F (list over lex cells)
    to an OA(3,5,v)."""
    cells = [(x, y, z) for x in range(v) for y in range(v) for z in range(v)]
    li = [(y * v + z, x * v + z, x * v + y) for x, y, z in cells]
    mg = [[0] * (v * v) for _ in range(3)]
    pair = [[0] * v for _ in range(3)]
    state = {"nodes": 0, "solutions": 0, "aborted": False}

    def rec(i):
        if cap_nodes is not None and state["nodes"] > cap_nodes:
            state["aborted"] = True
            return True
        if i == len(cells):
            state["solutions"] += 1
            return not count
        x, y, z = cells[i]
        a, b, c = li[i]
        f = F[i]
        ga = ((1 << v) - 1) & ~(mg[0][a] | mg[1][b] | mg[2][c])
        for g in range(v):
            if not ga >> g & 1:
                continue
            bit = 1 << (f * v + g)
            if pair[0][x] & bit or pair[1][y] & bit or pair[2][z] & bit:
                continue
            state["nodes"] += 1
            mg[0][a] |= 1 << g; mg[1][b] |= 1 << g; mg[2][c] |= 1 << g
            pair[0][x] |= bit; pair[1][y] |= bit; pair[2][z] |= bit
            if rec(i + 1):
                return True
            mg[0][a] &= ~(1 << g); mg[1][b] &= ~(1 << g); mg[2][c] &= ~(1 << g)
            pair[0][x] &= ~bit; pair[1][y] &= ~bit; pair[2][z] &= ~bit
        return False

    rec(0)
    return state


def sum_cube_zv(v):
    return [(x + y + z) % v
            for x in range(v) for y in range(v) for z in range(v)]


def sum_cube_gf(q):
    gf = GF(q)
    return [gf.add(gf.add(x, y), z)
            for x in range(q) for y in range(q) for z in range(q)]


# --------------------------------------------------------------------------
# Orthogonal Latin squares (the slice obstruction)
# --------------------------------------------------------------------------

def mols(v, count=False):
    """Pairs of orthogonal Latin squares of order v, normalised by
    L first row = M first row = identity, L first column = identity
    (row/column/symbol relabelling).  MRV backtracking with bitmask
    candidate-pair tables.  v=6 returning 0 is the Euler obstruction:
    an OA(3,5,6) would slice to such a pair."""
    full = (1 << v) - 1
    pm = [[0] * (1 << v) for _ in range(1 << v)]
    for la in range(1 << v):
        for ma in range(1 << v):
            mask = 0
            for l in range(v):
                if la >> l & 1:
                    for m in range(v):
                        if ma >> m & 1:
                            mask |= 1 << (l * v + m)
            pm[la][ma] = mask
    L = [[-1] * v for _ in range(v)]
    M = [[-1] * v for _ in range(v)]
    lr, lc, mr, mc = [0] * v, [0] * v, [0] * v, [0] * v
    pair = 0
    for j in range(v):
        L[0][j] = M[0][j] = j
        lr[0] |= 1 << j; lc[j] |= 1 << j; mr[0] |= 1 << j; mc[j] |= 1 << j
        pair |= 1 << (j * v + j)
    for i in range(1, v):
        L[i][0] = i
        lr[i] |= 1 << i; lc[0] |= 1 << i
    cells = [(i, j) for i in range(1, v) for j in range(v)]
    state = {"nodes": 0, "solutions": 0}

    def rec(rem, pair):
        if rem == 0:
            state["solutions"] += 1
            return not count
        best, bestmask, bestn = None, 0, 10 ** 9
        notpair = ~pair
        for i, j in cells:
            if M[i][j] != -1:
                continue
            la = (1 << i) if j == 0 else full & ~lr[i] & ~lc[j]
            ma = full & ~mr[i] & ~mc[j]
            mask = pm[la][ma] & notpair
            n = mask.bit_count()
            if n == 0:
                return False
            if n < bestn:
                bestn, best, bestmask = n, (i, j), mask
                if n == 1:
                    break
        i, j = best
        mask = bestmask
        while mask:
            bit = mask & -mask
            mask ^= bit
            l, m = divmod(bit.bit_length() - 1, v)
            state["nodes"] += 1
            if j == 0:
                M[i][j] = m
                mr[i] |= 1 << m; mc[j] |= 1 << m
                if rec(rem - 1, pair | bit):
                    return True
                M[i][j] = -1
                mr[i] &= ~(1 << m); mc[j] &= ~(1 << m)
            else:
                L[i][j], M[i][j] = l, m
                lr[i] |= 1 << l; lc[j] |= 1 << l
                mr[i] |= 1 << m; mc[j] |= 1 << m
                if rec(rem - 1, pair | bit):
                    return True
                L[i][j] = M[i][j] = -1
                lr[i] &= ~(1 << l); lc[j] &= ~(1 << l)
                mr[i] &= ~(1 << m); mc[j] &= ~(1 << m)
        return False

    rec(len(cells), pair)
    return state


# --------------------------------------------------------------------------
# Linear forms over Z_v (where the ring, not a field, kills the array)
# --------------------------------------------------------------------------

def count_linear_zv_brute(v):
    """Brute-force count of coefficient pairs (a,b) in (Z_v^3)^2 such
    that x,y,z,a.x,b.x is an OA(3,5,v): all a_i, b_i and all 2x2 minors
    a_i b_j - a_j b_i must be units mod v."""
    units = [u for u in range(v) if gcd(u, v) == 1]
    vecs = list(itertools.product(units, repeat=3))
    cnt = 0
    for a in vecs:
        for b in vecs:
            if all(gcd(a[i] * b[j] - a[j] * b[i], v) == 1
                   for i, j in ((0, 1), (0, 2), (1, 2))):
                cnt += 1
    return cnt


def count_linear_zv(v):
    """Closed form, by CRT over prime powers p^e || v.  Mod p^e the
    minor a_i b_j - a_j b_i is a unit iff the ratios r_i = a_i/b_i are
    pairwise distinct mod p; that needs three distinct elements of
    F_p^*, impossible for p = 2 or 3.  For p >= 5: b arbitrary unit
    vector (phi^3 choices), ordered distinct ratios mod p
    ((p-1)(p-2)(p-3) choices), each a_i then has p^(e-1) lifts.
    Hence the count is 0 iff 2|v or 3|v."""
    total = 1
    m, p = v, 2
    while p * p <= m:
        if m % p == 0:
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            if p in (2, 3):
                return 0
            phi = p ** e - p ** (e - 1)
            total *= phi ** 3 * (p - 1) * (p - 2) * (p - 3) * p ** (3 * (e - 1))
        p += 1
    if m > 1:
        if m in (2, 3):
            return 0
        total *= (m - 1) ** 3 * (m - 1) * (m - 2) * (m - 3)
    return total


def linear_conflicts_best(v):
    """Best (fewest missing projected triples, summed over the ten
    3-column projections) linear pair f=x+y+z, g=a.x over Z_v.
    Returns (missing, failing_projections, (a,b,c))."""
    cells = [(x, y, z) for x in range(v) for y in range(v) for z in range(v)]
    best = None
    for a, b, c in itertools.product(range(v), repeat=3):
        rows = [(x, y, z, (x + y + z) % v, (a * x + b * y + c * z) % v)
                for x, y, z in cells]
        missing = failing = 0
        for cols in itertools.combinations(range(5), 3):
            s = len({tuple(r[k] for k in cols) for r in rows})
            missing += v ** 3 - s
            failing += s < v ** 3
        if best is None or missing < best[0]:
            best = (missing, failing, (a, b, c))
    return best


# --------------------------------------------------------------------------
# MDS-code view and partial arrays
# --------------------------------------------------------------------------

def distance_distribution(rows):
    dist = Counter()
    for i in range(len(rows)):
        for j in range(i + 1, len(rows)):
            dist[sum(a != b for a, b in zip(rows[i], rows[j]))] += 1
    return dist


def greedy_partial(v, seed=1, trials=30):
    """Largest partial OA(3,5,v) found by randomised greedy: rows added
    while all ten triple projections stay injective.  Equivalently a
    code of length 5, distance >= 3 over v symbols."""
    rng = random.Random(seed)
    colsets = list(itertools.combinations(range(5), 3))
    allrows = list(itertools.product(range(v), repeat=5))
    best = []
    for _ in range(trials):
        rng.shuffle(allrows)
        used = [set() for _ in colsets]
        chosen = []
        for r in allrows:
            keys = [tuple(r[c] for c in cols) for cols in colsets]
            if any(keys[i] in used[i] for i in range(len(colsets))):
                continue
            chosen.append(r)
            for i, k in enumerate(keys):
                used[i].add(k)
        if len(chosen) > len(best):
            best = chosen
    return best


def max_partial_clique(v, node_cap=200000, seed=1):
    """Maximum partial OA(3,5,v) as a max clique in the distance->=3
    graph on V^5 (colouring branch-and-bound).  Returns
    (best_size, proved, nodes); proved=False if the node cap hit."""
    verts = list(itertools.product(range(v), repeat=5))
    n = len(verts)
    adj = []
    for i in range(n):
        mask = 0
        for j in range(n):
            if i != j and sum(a != b for a, b in zip(verts[i], verts[j])) >= 3:
                mask |= 1 << j
        adj.append(mask)
    rng = random.Random(seed)
    best = []
    for _ in range(200):
        order = list(range(n))
        rng.shuffle(order)
        cand = (1 << n) - 1
        clique = []
        for x in order:
            if cand >> x & 1:
                clique.append(x)
                cand &= adj[x]
        if len(clique) > len(best):
            best = clique
    state = {"nodes": 0, "proved": True}

    def color_sort(P):
        order, bounds = [], []
        uncolored = P[:]
        color = 0
        while uncolored:
            color += 1
            avail = uncolored[:]
            while avail:
                x = avail.pop()
                order.append(x)
                bounds.append(color)
                uncolored.remove(x)
                avail = [y for y in avail if not (adj[x] >> y) & 1]
        return order, bounds

    def expand(R, P):
        if state["nodes"] > node_cap:
            state["proved"] = False
            return
        order, bounds = color_sort(P)
        for idx in range(len(order) - 1, -1, -1):
            if len(R) + bounds[idx] <= len(best):
                return
            x = order[idx]
            state["nodes"] += 1
            new_p = [y for y in order[:idx] if (adj[x] >> y) & 1]
            R.append(x)
            if new_p:
                expand(R, new_p)
            elif len(R) > len(best):
                best[:] = R[:]
            R.pop()
            if not state["proved"]:
                return

    expand([], list(range(n)))
    return len(best), state["proved"], state["nodes"]
