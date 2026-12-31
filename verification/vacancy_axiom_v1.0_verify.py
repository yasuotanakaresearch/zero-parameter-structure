"""Exact checks for The Vacancy Axiom, Version 1.0 (integrated verification).

Python 3.10+, standard library. Run without -O to enable assertions.
Part I retains the original verifier. Part II adds independent review checks
and an exact rational example for the positive-weight convergence bound.
Finite checks complement, rather than replace, the proofs in the manuscript.
"""
from fractions import Fraction as Q
from itertools import product, combinations
from collections import Counter

if not __debug__:
    raise RuntimeError("Run without -O to enable assertions.")


def rank(rows):
    pivots = {}
    for row in rows:
        v = list(map(Q, row))
        for k in range(len(v)):
            x = v[k]
            if not x:
                continue
            if k not in pivots:
                pivots[k] = [y/x for y in v]
                break
            v = [y-x*z for y, z in zip(v, pivots[k])]
    return len(pivots)


def constraints(m, n, left=False, right=False):
    ij = list(product(range(m), range(n)))
    rows = [[i == k for i, j in ij] for k in range(m)] if right else []
    if left:
        rows += [[j == k for i, j in ij] for k in range(n)]
    return m*n-rank(rows)


def graph_rank(n, edges):
    return rank([[(i == a)-(i == b) for i in range(n)] for a, b in edges])


def diagonal_size(n):
    # The row sums of a constant-line preserver must all agree.
    rows = [[(i == k)-(i == 0) for i, j in product(range(n), repeat=2)]
            for k in range(1, n)]
    return n*n-rank(rows)


dims = [sum(constraints(m, n, l, r) for m, n in [(7, 2), (2, 7)])
        for l, r in [(0, 0), (0, 1), (1, 0), (1, 1)]]
assert dims == [28, 19, 19, 12]
print("Free / input / output / both:", dims)
for n in range(2, 10):
    path = [(i, i+1) for i in range(n-1)]
    assert graph_rank(n, path) == n-1
    assert graph_rank(n, path[1:]) == n-2
    assert diagonal_size(n) == n*n-n+1
# Count components by merging labels, independently of row reduction.
graphs = 0
for n in range(2, 6):
    edges = list(combinations(range(n), 2))
    for mask in range(1 << len(edges)):
        graph = [edge for i, edge in enumerate(edges) if mask >> i & 1]
        labels = list(range(n))
        for i, j in graph:
            labels = [labels[i] if x == labels[j] else x for x in labels]
        assert graph_rank(n, graph) == n-len(set(labels))
        graphs += 1
assert graphs == 1098
print("Labeled graphs checked:", graphs)
assert [(t, r) for t in range(2, 10) for r in range(2, 10)
        if t*t+r*r == 53 and 2*t*r-t-r == 19] == [(2, 7), (7, 2)]
assert diagonal_size(7)+diagonal_size(2) == 46
# Matrix units (i,j). A right coordinate projection takes the difference
# E_ij - E_ik to E_ij, for j and k in the same parent block.
blocks = [range(7), range(7, 9)]
units = {(i, j) for block in blocks for i in block for j in block}
assert len(units) == 53
for children, parents in (blocks, blocks[::-1]):
    for i, j, k in product(children, parents, parents):
        if j != k:
            v = {(i, j): 1, (i, k): -1}
            proj = {key: x for key, x in v.items() if key[1] == j}
            assert proj == {(i, j): 1}
            units.update(proj)
assert len(units) == 81
print("Ordinary product: 46 + 19 = 65, generated algebra:", len(units))


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def mul(a, b):
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]


def tr(a):
    return sum(row[i] for i, row in enumerate(a))


def linear(a, d):
    mat = [[0]*19 for _ in range(19)]
    for off, block in [(0, a)]+[(7+2*i, d) for i in range(6)]:
        for i, row in enumerate(block):
            mat[off+i][off:off+len(row)] = row
    return mat


def apply(a, x):
    return [sum(c*y for c, y in zip(row, x)) for row in a]


def add(x, y):
    return [a+b for a, b in zip(x, y)]


def hom(a, d, e):
    return [row+[v] for row, v in zip(linear(a, d), e)]+[[0]*19+[1]]


def sample(n, k):
    return [[(3*i+j*k+i*j+k) % 7-3 for j in range(n)] for i in range(n)]


z = eye(20)
z[-1][-1] = -1
for k in range(1, 8):
    a, d = sample(7, k), sample(2, k+1)
    b, h = sample(7, k+2), sample(2, k+3)
    e = [i-k for i in range(19)]
    f = [i*k+1 for i in range(19)]
    assert mul(hom(a, d, e), hom(b, h, f)) == hom(
        mul(a, b), mul(d, h), add(apply(linear(a, d), f), e))
    assert mul(mul(z, hom(a, d, e)), z) == hom(a, d, [-v for v in e])
# Rational contraction, identity drift and a two-cycle.
x = [Q(i+1) for i in range(19)]
half = [[Q(c, 2) for c in row] for row in eye(19)]
assert add(apply(half, add(x, x)), x) == add(x, x)
assert add(apply(eye(19), x), x) != x
minus = [[-v for v in row] for row in eye(19)]
start = [Q(0)]*19
step = add(apply(minus, start), x)
assert step != start and add(apply(minus, step), x) == start
print("Affine checks passed: 53 + 19 = 72, trace 34, homogeneous size 20")

# Nonzero binary three-vectors are encoded by the integers 1,...,7.
flags = [(p, l) for p, l in product(range(1, 8), repeat=2)
         if (p & l).bit_count() % 2 == 0]
gens = [tuple((x ^ (p if (x & l).bit_count() % 2 else 0))-1
              for x in range(1, 8)) for p, l in flags]
assert len(set(gens)) == len(flags) == 21
identity = tuple(range(7))
group = {identity}
todo = [identity]
while todo:
    g = todo.pop()
    for h in gens:
        gh = tuple(g[i] for i in h)
        if gh not in group:
            group.add(gh)
            todo.append(gh)
assert len(group) == 168
assert len({(g[0], g[1]) for g in group}) == 42
fixed = [sum(i == j for i, j in enumerate(g)) for g in group]
for record, expected in [(True, 53), (False, 10)]:
    chars = [(7 if record else f)+2*(f-1) for f in fixed]
    assert sum(c*c for c in chars) == expected*len(group)
print("Flags / group / fixed dimensions:", len(flags), len(group), 53, 10)

# On ordered pairs, K is 21 times the average. Verify an annihilating
# polynomial and recover multiplicities from exact traces, without floats.
K = [[0]*49 for _ in range(49)]
for g in gens:
    assert tuple(g[i] for i in g) == identity
    for i, j in product(range(7), repeat=2):
        K[7*g[i]+g[j]][7*i+j] += 1
roots = (21, 7, 0, -3)
poly = eye(49)
for a in roots:
    shifted = [[v-a*(i == j) for j, v in enumerate(row)]
               for i, row in enumerate(K)]
    poly = mul(poly, shifted)
assert not any(map(any, poly))
mult = {a: 49-rank([[v-a*(i == j) for j, v in enumerate(row)]
                    for i, row in enumerate(K)]) for a in roots}
assert mult == {21: 2, 7: 24, 0: 16, -3: 7}
power = eye(49)
for j in range(4):
    assert tr(power) == sum(m*a**j for a, m in mult.items())
    power = mul(power, K)
# P tensor P = 1 + 2V + V tensor V. End(E) = 49 + 28V + 4(V tensor V).
vv = Counter(mult)
vv.subtract({21: 1, 7: 12})
end = {a: 4*m+(49 if a == 21 else 168 if a == 7 else 0)
       for a, m in vv.items()}
assert end == {21: 53, 7: 216, 0: 64, -3: 28}
assert sum(end.values()) == 361
print("Ordered-pair spectrum (scaled by 21):", mult)
print("Operator spectrum:", [(str(Q(a, 21)), m) for a, m in end.items()])
print("Original verification checks passed.")

# ---------------------------------------------------------------------------
# Part II. Independent review checks
# ---------------------------------------------------------------------------

def verify_review_additions():
    from itertools import combinations, product
    from fractions import Fraction as F
    from collections import Counter

    def rank(rows):
        a=[list(map(F,row)) for row in rows]
        if not a:return 0
        n=len(a[0]); k=0
        for j in range(n):
            p=next((i for i in range(k,len(a)) if a[i][j]),None)
            if p is None:continue
            a[k],a[p]=a[p],a[k]
            v=a[k][j]; a[k]=[x/v for x in a[k]]
            for i in range(k+1,len(a)):
                v=a[i][j]
                if v:a[i]=[x-v*y for x,y in zip(a[i],a[k])]
            k+=1
            if k==len(a):break
        return k

    # Local generation for all simple graphs on 2..5 vertices.
    ng=0
    for n in range(2,6):
        pairs=list(combinations(range(n),2))
        for mask in range(1<<len(pairs)):
            edges=[e for j,e in enumerate(pairs) if mask>>j&1]
            roots=list(range(n))
            def root(i):
                while roots[i]!=i:i=roots[i]
                return i
            rows=[]
            for a,b in edges:
                roots[root(a)]=root(b)
                rows.append([int(j==b)-int(j==a) for j in range(n)])
            c=len({root(i) for i in range(n)})
            assert rank(rows)==n-c
            ng+=1
    print("graph incidence-rank checks:",ng)

    # Adapted bases: first coordinate is the constant direction in each block.
    def pattern(t,r):
        n=t+r; const={0,t}
        block=lambda i:int(i>=t)
        a={(i,j) for i,j in product(range(n),repeat=2) if block(i)==block(j)}
        e={(i,j) for i,j in product(range(n),repeat=2) if block(i)!=block(j) and j not in const}
        a0={(i,j) for i,j in a if j not in const or i==j}
        s=a0|e
        assert all(i_l in s for i,j in s for k,l in s if j==k for i_l in [(i,l)])
        gen=a|e
        while True:
            more=gen|{(i,l) for i,j in gen for k,l in gen if j==k}
            if more==gen:break
            gen=more
        return len(a),len(e),len(a0),len(s),len(gen)
    assert pattern(7,2)==(53,19,46,65,81)
    for t,r in product(range(2,9),repeat=2):
        assert pattern(t,r)==(t*t+r*r,2*t*r-t-r,t*t+r*r-t-r+2,(t+r-1)*(t+r)-t-r+2,(t+r)**2)
    print("matrix-unit closure, 49 size pairs; t=7,r=2:",pattern(7,2))

    # Independent Fano permutations.
    pts=tuple(range(1,8)); identity=pts
    dot=lambda p,l:(p&l).bit_count()%2
    flags=[(p,l) for p,l in product(pts,repeat=2) if not dot(p,l)]
    g={(p,l):tuple(x^(p if dot(x,l) else 0) for x in pts) for p,l in flags}
    assert len(flags)==len(set(g.values()))==21
    comp=lambda a,b:tuple(a[x-1] for x in b)
    G={identity};front=[identity]
    while front:
        a=front.pop()
        for b in g.values():
            c=comp(a,b)
            if c not in G:G.add(c);front.append(c)
    assert len(G)==168
    # Character-average trace on End(E); relative and simultaneous actions.
    fix=lambda a:sum(x==y for x,y in zip(a,pts))
    assert F(sum((7+2*(fix(a)-1))**2 for a in G),len(G))==53
    assert F(sum((1+3*(fix(a)-1))**2 for a in G),len(G))==10
    print("group order and fixed dimensions:",len(G),53,10)

    # Direct exact ordered-pair matrix and nullities.
    pairs=list(product(pts,repeat=2));idx={x:i for i,x in enumerate(pairs)}
    K=[[0]*49 for _ in pairs]
    for a in g.values():
        for j,(x,y) in enumerate(pairs):
            K[idx[a[x-1],a[y-1]]][j]+=1
    null={s:49-rank([[K[i][j]-int(i==j)*s for j in range(49)] for i in range(49)]) for s in [21,7,0,-3]}
    assert null=={21:2,7:24,0:16,-3:7}
    assert all(sum(row)==21 for row in K)
    joint={s:4*(null[s]-(1 if s==21 else 12 if s==7 else 0))+(49 if s==21 else 168 if s==7 else 0) for s in null}
    # In End(E), 28 copies of six-dimensional V contribute 168 dimensions.
    assert joint=={21:53,7:216,0:64,-3:28}
    assert sum(joint.values())==361
    print("ordered-pair nullities:",null)
    print("full operator multiplicities:",{str(F(s,21)):m for s,m in joint.items()})
    # For every point the three transvections with that center have product identity.
    for p in pts:
        a,b,c=[g[f] for f in flags if f[0]==p]
        assert comp(comp(a,b),c)==identity
    print("odd identity relations checked for all seven centers")
    # The weighted-average norm bound follows from convexity and the uniform 1/3 bound.
    print("positive-weight rate bound: 1 - 14*min(weights)")
    print("Independent review checks passed.")

verify_review_additions()
# ---------------------------------------------------------------------------
# Part III. Exact rational sample of the positive-weight convergence bound
# (Sec. 10.2 in the reviewed manuscript).
# ---------------------------------------------------------------------------

def is_psd_fraction(matrix):
    """Exact positive-semidefiniteness test by symmetric Schur complements."""
    a = [list(map(Q, row)) for row in matrix]
    n = len(a)
    assert all(len(row) == n for row in a)
    assert all(a[i][j] == a[j][i] for i in range(n) for j in range(n))
    for k in range(n):
        pivot = a[k][k]
        if pivot < 0:
            return False
        if pivot == 0:
            if any(a[k][j] for j in range(k+1, n)):
                return False
            continue
        for i in range(k+1, n):
            for j in range(i, n):
                a[i][j] -= a[i][k]*a[k][j]/pivot
                a[j][i] = a[i][j]
    return True


def verify_positive_weights():
    """Test a nonuniform positive rational weighting on P and P tensor P.

    The theorem for all fixed positive weights follows analytically from
    the uniform norm 1/3 and convexity, not from this finite example.
    """
    weights = [Q(i, 231) for i in range(1, 22)]
    assert sum(weights) == 1
    assert min(weights) > 0
    eta = 21*min(weights)
    bound = 1-14*min(weights)
    assert eta == Q(1, 11) and bound == Q(31, 33)
    residual = [(w-min(weights))/(1-eta) for w in weights]
    assert all(w >= 0 for w in residual) and sum(residual) == 1
    assert all(w == eta/21+(1-eta)*v for w, v in zip(weights, residual))

    # Point and ordered-pair permutation representations contain all
    # nontrivial sectors occurring in End(E).
    for power in (1, 2):
        words = list(product(range(7), repeat=power))
        idx = {word: i for i, word in enumerate(words)}
        n = len(words)
        weighted = [[Q(0)]*n for _ in words]
        for g, w in zip(gens, weights):
            for j, word in enumerate(words):
                i = idx[tuple(g[x] for x in word)]
                weighted[i][j] += w
        # Uniform projection onto the group-orbit constants. On ordered
        # pairs the two orbits are the equal and distinct pairs.
        orbit = [0 if power == 1 or word[0] == word[1] else 1 for word in words]
        sizes = Counter(orbit)
        pi = [[Q(1, sizes[orbit[i]]) if orbit[i] == orbit[j] else Q(0)
               for j in range(n)] for i in range(n)]
        assert mul(weighted, pi) == pi == mul(pi, weighted)
        assert mul(pi, pi) == pi
        assert rank([[int(i == j)-weighted[i][j] for j in range(n)]
                     for i in range(n)]) == n-len(sizes)

        # -bound*(I-Pi) <= weighted-Pi <= bound*(I-Pi).
        # Both inequalities are checked exactly, with rational arithmetic.
        for sign in (1, -1):
            matrix = [[bound*(int(i == j)-pi[i][j])
                       + sign*(weighted[i][j]-pi[i][j])
                       for j in range(n)] for i in range(n)]
            assert is_psd_fraction(matrix)
    print("Nonuniform positive-weight example: exact contraction bound =", bound)


verify_positive_weights()
print("All exact checks passed.")
