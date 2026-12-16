"""Exhaustive search in the model of Remark 4.1 (independent second run of the completeness count).

Model: four grids V_i = {i} x F_7^2 (7x7 rook graphs). For i < j the link joins (i,a) and (j,b) iff
B_ij(a - s_ij(b)) = 1, where s_0j = id and s_ij(x,y) = (-x,y) for 1 <= i < j <= 3, and every B_ij is a
binary 7x7 array with all row and column sums 3. Assumptions (as in the second author's search):
  * the autocorrelation C_ij(d) = sum_s B_ij(s) B_ij(s-d) of every link is invariant under (dx,dy) -> (-dx,dy);
  * opposite links have equal autocorrelation: C_01 = C_23, C_02 = C_13, C_03 = C_12.
Normalization: translating grids 1, 2, 3 translates B_01, B_02, B_03 independently, so these are taken
as fixed representatives of their translation classes; B_12, B_13, B_23 range over all arrays.

Usage: python search.py kept.bin      (kept.bin written by ./enum)
Everything is exact integer arithmetic; strong regularity is decided by A^2 = 45I - 4A + 30J.
"""
import sys, itertools, collections, hashlib
from pathlib import Path
import numpy as np
import igraph

HERE = Path(__file__).resolve().parent
GRAPHS = HERE.parent.parent / 'graphs'
D = [(dx, dy) for dx in range(7) for dy in range(7)]

def unpack(codes):
    bits = ((codes[:, None] >> np.arange(49, dtype=np.uint64)) & np.uint64(1)).astype(np.int64)
    return bits.reshape(-1, 7, 7)          # B[x, y], bit 7x+y

def pack(B):
    return int((B.reshape(-1).astype(np.uint64) << np.arange(49, dtype=np.uint64)).sum())

def autocorr(B):                          # B: (n,7,7) -> (n,7,7), C(d) = sum_s B(s) B(s-d)
    C = np.empty_like(B)
    for dx, dy in D:
        C[:, dx, dy] = (B * np.roll(B, (dx, dy), axis=(1, 2))).sum(axis=(1, 2))
    return C

def conv(B1, B2):                         # (B1 * B2)(e) = sum_s B1(s) B2(e - s); B1 (7,7), B2 (n,7,7)
    out = np.zeros_like(B2)
    for x, y in zip(*np.nonzero(B1)):
        out += np.roll(B2, (x, y), axis=(1, 2))
    return out

def dc(K):                                # double centering x 49: zero iff K = f(x) + g(y)
    return 49 * K - 7 * K.sum(axis=2, keepdims=True) - 7 * K.sum(axis=1, keepdims=True) + K.sum(axis=(1, 2), keepdims=True)

IX = np.arange(7)
negall = lambda B: B[..., (-IX) % 7, :][..., :, (-IX) % 7]   # B(-s)
negy = lambda B: B[..., :, (-IX) % 7]                         # B(x,-y)
negx = lambda B: B[..., (-IX) % 7, :]                         # B(-x,y)

def key(a):
    return hashlib.blake2b(np.ascontiguousarray(a, dtype=np.int64).tobytes(), digest_size=16).digest()

def adjacency(B):                         # B: dict (i,j) -> (7,7) array for i<j
    A = np.zeros((196, 196), dtype=np.int64)
    idx = lambda i, x, y: 49 * i + 7 * x + y
    for i in range(4):
        for x, y, z, w in itertools.product(range(7), repeat=4):
            if (x, y) != (z, w) and (x == z or y == w):
                A[idx(i, x, y), idx(i, z, w)] = 1
    for (i, j), M in B.items():
        sgn = 1 if i == 0 else -1
        for x, y, z, w in itertools.product(range(7), repeat=4):
            if M[(x - sgn * z) % 7, (y - w) % 7]:
                A[idx(i, x, y), idx(j, z, w)] = A[idx(j, z, w), idx(i, x, y)] = 1
    return A

ROOK = adjacency({})
_x, _y, _z, _w = np.meshgrid(IX, IX, IX, IX, indexing='ij')
FLAT = {sgn: (((_x - sgn * _z) % 7) * 7 + (_y - _w) % 7).reshape(49, 49) for sgn in (1, -1)}
def adjacency_fast(B):
    A = ROOK.copy()
    for (i, j), M in B.items():
        sgn = 1 if i == 0 else -1
        blk = M.reshape(-1)[FLAT[sgn]]
        A[49 * i:49 * i + 49, 49 * j:49 * j + 49] = blk
        A[49 * j:49 * j + 49, 49 * i:49 * i + 49] = blk.T
    return A

TARGET = lambda A: np.array_equal(A @ A, 45 * np.eye(196, dtype=np.int64) - 4 * A + 30)

def canon(A):
    g = igraph.Graph.Adjacency((A > 0).tolist(), mode='undirected')
    p = g.canonical_permutation()        # bliss
    h = g.permute_vertices(p)
    return key(np.array(h.get_adjacency().data, dtype=np.int64))

def read_g6(path):
    out = []
    for line in Path(path).read_bytes().split(b'\n'):
        if not line: continue
        data = [c - 63 for c in line]
        if data[0] == 63:
            n = (data[1] << 12) | (data[2] << 6) | data[3]; data = data[4:]
        else:
            n = data[0]; data = data[1:]
        bits = [(d >> (5 - k)) & 1 for d in data for k in range(6)]
        A = np.zeros((n, n), dtype=np.int64); t = 0
        for j in range(n):
            for i in range(j):
                A[i, j] = A[j, i] = bits[t]; t += 1
        out.append(A)
    return out

def links_of(A):                          # recover B_ij(s) = adj((i,s),(j,0,0))
    return {(i, j): A[49 * i:49 * i + 49, 49 * j].reshape(7, 7).copy() for i in range(4) for j in range(i + 1, 4)}

K_TARGET = np.array([[28 - 7 * (dx == 0) - 7 * (dy == 0) + 49 * (dx == 0 and dy == 0) for dy in range(7)] for dx in range(7)])

def conditions(B):                        # the three linear conditions (0,1),(0,2),(0,3) and the three (1,2),(1,3),(2,3)
    c = {}
    c['01'] = dc(conv(B[0, 2], negy(B[1, 2])[None]) + conv(B[0, 3], negy(B[1, 3])[None]))
    c['02'] = dc(conv(B[0, 1], B[1, 2][None]) + conv(B[0, 3], negy(B[2, 3])[None]))
    c['03'] = dc(conv(B[0, 1], B[1, 3][None]) + conv(B[0, 2], B[2, 3][None]))
    c['12'] = dc(conv(negall(B[0, 1]), B[0, 2][None]) + conv(B[1, 3], negall(B[2, 3])[None]))
    c['13'] = dc(conv(negall(B[0, 1]), B[0, 3][None]) + conv(B[1, 2], negx(B[2, 3])[None]))
    c['23'] = dc(conv(negall(B[0, 2]), B[0, 3][None]) + conv(negy(B[1, 2]), negx(B[1, 3])[None]))
    return {k: not v.any() for k, v in c.items()}

def main():
    kept = np.fromfile(sys.argv[1] if len(sys.argv) > 1 else 'kept.bin', dtype=np.uint64)
    B = unpack(kept)
    assert (B.sum(1) == 3).all() and (B.sum(2) == 3).all()
    C = autocorr(B)
    assert (C == C[:, (-IX) % 7, :]).all()
    print(f'arrays with row/column sums 3 and reflection-invariant autocorrelation: {len(B)}')

    # translation classes
    code = {int(c): k for k, c in enumerate(kept)}
    cls = np.full(len(B), -1)
    reps = []
    for k in range(len(B)):
        if cls[k] >= 0: continue
        orbit = {pack(np.roll(B[k], d, axis=(0, 1))) for d in D}
        assert all(o in code for o in orbit)
        r = min(orbit)
        for o in orbit: cls[code[o]] = len(reps)
        reps.append(code[r])
    print(f'translation classes: {len(reps)}')

    ckey = [key(C[k]) for k in range(len(B))]
    by_ac = collections.defaultdict(list)          # autocorrelation -> all arrays
    for k in range(len(B)): by_ac[ckey[k]].append(k)
    cls_by_ac = collections.defaultdict(list)      # autocorrelation -> class representatives
    for r in reps: cls_by_ac[ckey[r]].append(r)

    # controls: the six graphs of the note lie in the model and satisfy every derived condition
    six = read_g6(GRAPHS / 'six_75.g6')
    six_canon = []
    for n_, A in enumerate(six, 1):
        L = links_of(A)
        assert np.array_equal(adjacency_fast(L), A), 'link convention'
        assert TARGET(A)
        for M in L.values():
            assert (M.sum(0) == 3).all() and (M.sum(1) == 3).all()
            cm = autocorr(M[None])[0]
            assert (cm == cm[(-IX) % 7, :]).all(), 'reflection-invariant autocorrelation'
        ac = {ij: autocorr(M[None])[0] for ij, M in L.items()}
        assert np.array_equal(ac[0, 1], ac[2, 3]) and np.array_equal(ac[0, 2], ac[1, 3]) and np.array_equal(ac[0, 3], ac[1, 2])
        assert np.array_equal(ac[0, 1] + ac[0, 2] + ac[0, 3], K_TARGET)
        assert all(conditions(L).values())
        six_canon.append(canon(A))
    assert len(set(six_canon)) == 6
    print('controls: all six graphs of the note satisfy the model assumptions and all six link conditions')

    # ordered triples of classes at grid 0
    rep_C = {r: C[r] for r in reps}
    triples = []
    for r1, r2 in itertools.product(reps, repeat=2):
        need = K_TARGET - rep_C[r1] - rep_C[r2]
        if need.min() < 0: continue
        for r3 in cls_by_ac.get(key(need), []):
            triples.append((r1, r2, r3))
    print(f'ordered triples of classes at grid 0: {len(triples)}')
    print(f'unordered triples of classes at grid 0: {len({tuple(sorted(t)) for t in triples})}')
    if '--stop-after-triples' in sys.argv: return

    solutions = 0; srg = 0; canon_count = collections.Counter(); nodes = 0
    for r1, r2, r3 in triples:
        B01, B02, B03 = B[r1], B[r2], B[r3]
        c12 = by_ac[ckey[r3]]; c13 = by_ac[ckey[r2]]; c23 = by_ac[ckey[r1]]
        X12, X13, X23 = B[c12], B[c13], B[c23]
        # (0,1): dc(B02 * B12(x,-y)) + dc(B03 * B13(x,-y)) = 0
        k12 = dc(conv(B02, negy(X12))); k13 = dc(conv(B03, negy(X13)))
        h13 = collections.defaultdict(list)
        for t in range(len(c13)): h13[key(-k13[t])].append(t)
        # (0,2): dc(B01 * B12) + dc(B03 * B23(x,-y)) = 0 ; (0,3): dc(B01 * B13) + dc(B02 * B23) = 0
        a12 = dc(conv(B01, X12)); a13 = dc(conv(B01, X13))
        b23 = dc(conv(B03, negy(X23))); e23 = dc(conv(B02, X23))
        h23 = collections.defaultdict(list)
        for t in range(len(c23)): h23[key(np.stack([b23[t], e23[t]]))].append(t)
        for s in range(len(c12)):
            for t in h13.get(key(k12[s]), []):
                for u in h23.get(key(np.stack([-a12[s], -a13[t]])), []):
                    nodes += 1
                    L = {(0, 1): B01, (0, 2): B02, (0, 3): B03, (1, 2): X12[s], (1, 3): X13[t], (2, 3): X23[u]}
                    solutions += 1
                    A = adjacency_fast(L)
                    if TARGET(A):
                        srg += 1
                        canon_count[canon(A)] += 1
    print(f'link sextuples passing the three linear conditions: {solutions}')
    print(f'of these strongly regular (exact A^2 test): {srg}')
    print(f'isomorphism classes (bliss canonical forms): {len(canon_count)}')
    print(f'equal to the six graphs of the note: {set(canon_count) == set(six_canon)}')
    for n_, c in enumerate(six_canon, 1):
        print(f'  Gamma_{n_}: {canon_count[c]} solutions')

if __name__ == '__main__':
    main()
