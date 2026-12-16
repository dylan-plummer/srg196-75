"""Independent audit of srg(196,75,26,30) (written from proof.tex only; imports none of the package code).
Usage: audit_indep.py <dir with six_75.g6 srg196_75.g6>"""
import sys, itertools
import numpy as np, networkx as nx
from pathlib import Path
D = sys.argv[1] if len(sys.argv) > 1 else str(Path(__file__).resolve().parent.parent / "graphs")
F = ["0100101","0101100","0110010","1000011","1000101","1011000","0011010"]
F = [[int(c) for c in row] for row in F]
pairs = ['01','02','03','12','13','23']
p = dict(zip(pairs, [1,4,2,5,3,6])); q = dict(zip(pairs, [1,4,6,4,1,3])); eps = dict(zip(pairs, [1,1,1,-1,-1,-1]))
def lab(i, x, y): return 49 * i + 7 * x + y
def build(cross):
    A = np.zeros((196, 196), dtype=np.int64)
    for i in range(4):
        for x, y, z, w in itertools.product(range(7), repeat=4):
            if (x, y) != (z, w) and (x == z or y == w):
                A[lab(i, x, y), lab(i, z, w)] = 1
    for ij in pairs:
        i, j = int(ij[0]), int(ij[1])
        for x, y, z, w in itertools.product(range(7), repeat=4):
            if cross(ij, (x - eps[ij] * z) % 7, (y - w) % 7):
                A[lab(i, x, y), lab(j, z, w)] = A[lab(j, z, w), lab(i, x, y)] = 1
    return A
A_text = build(lambda ij, u, v: F[(p[ij] * u) % 7][(q[ij] * v) % 7] == 1)
masks = {
 'A': ["082 026 038 097 081 013 044","038 035 070 081 028 088 041","074 100 011 052 088 007 049","038 081 041 070 088 035 028","082 097 044 038 013 026 081","100 026 011 069 021 056 098"],
 'B': ["104 088 022 050 041 069 007","022 042 073 104 081 052 007","088 035 044 082 049 076 007","056 037 026 069 104 019 070","035 082 098 073 028 013 052","035 019 044 104 081 084 014"],
 'C': ["044 084 097 049 026 074 007","021 041 100 050 070 088 011","049 070 073 038 056 088 007","112 076 049 007 026 076 035","022 050 041 076 041 070 081","037 007 098 082 013 088 056"],
 'D': ["021 112 104 069 042 026 007","021 041 100 050 070 088 011","049 076 112 035 076 026 007","022 097 044 081 050 073 014","081 042 019 042 076 069 052","013 088 082 097 052 042 007"],
 'E': ["042 084 112 067 056 013 007","019 084 100 042 041 082 013","044 019 076 073 112 050 007","056 050 100 019 013 076 067","042 019 041 084 082 100 013","097 014 082 028 011 037 112"],
 'F': ["041 014 112 097 084 026 007","019 084 100 042 041 082 013","056 073 081 050 076 038 007","100 076 007 019 056 098 025","013 100 082 084 041 019 042","056 067 022 028 074 037 097"]}
def from_masks(lines):
    B = {ij: [int(t) for t in line.split()] for ij, line in zip(pairs, lines)}
    return build(lambda ij, u, v: (B[ij][u] >> v) & 1 == 1)
mats = {g: from_masks(masks[g]) for g in 'ABCDEF'}
assert (mats['A'] == A_text).all(), 'masks A != pattern F'
print('masks of A agree with F(p x, q y)')
I = np.eye(196, dtype=np.int64); J = np.ones((196, 196), dtype=np.int64)
for g, A in mats.items():
    assert (A == A.T).all() and A.trace() == 0 and (A.sum(1) == 75).all()
    assert (A @ A == 45 * I - 4 * A + 30 * J).all(), g
print('all six satisfy A^2 = 45 I - 4 A + 30 J  (srg(196,75,26,30))')
files = nx.read_graph6(f'{D}/six_75.g6')
for g, Gf in zip('ABCDEF', files):
    Af = nx.to_numpy_array(Gf, nodelist=range(196), dtype=np.int64)
    assert (Af == mats[g]).all(), g
one = nx.to_numpy_array(nx.read_graph6(f'{D}/srg196_75.g6'), nodelist=range(196), dtype=np.int64)
assert (one == mats['A']).all()
comp = nx.read_graph6(f'{D}/six_120.g6')
for g, Gc in zip('ABCDEF', comp):
    Ac = nx.to_numpy_array(Gc, nodelist=range(196), dtype=np.int64)
    assert (Ac == J - I - mats[g]).all(), g
print('graph6 files (one, six, six complements) agree with the rebuilt matrices')
# four-cliques: sum over edges of edges in common neighbourhood / 6
for g, A in mats.items():
    A2 = A @ A
    tri_edges = (A * A2)
    k4 = 0
    nb = [np.nonzero(A[i])[0] for i in range(196)]
    for i in range(196):
        for j in nb[i]:
            if j > i:
                c = np.nonzero(A[i] & A[j])[0]
                k4 += int(A[np.ix_(c, c)].sum() // 2)
    print(g, 'K4 =', k4 // 6)
import pynauty
cert = {}
for g, A in mats.items():
    adj = {i: list(map(int, np.nonzero(A[i])[0])) for i in range(196)}
    G = pynauty.Graph(196, adjacency_dict=adj)
    gens, grpsize1, grpsize2, orbits, numorb = pynauty.autgrp(G)
    cert[g] = pynauty.certificate(G)
    from collections import Counter
    print(g, '|Aut| =', int(round(grpsize1 * 10 ** grpsize2)), 'orbit sizes', sorted(Counter(Counter(orbits).values()).items()))
print('pairwise nonisomorphic:', len(set(cert.values())) == 6)
