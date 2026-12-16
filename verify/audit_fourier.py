"""Check the numerical claims of the direct proof (proof.tex p.2) and the group structure."""
import cmath, itertools, sys
from math import gcd
import numpy as np
F = [[int(c) for c in r] for r in ["0100101","0101100","0110010","1000011","1000101","1011000","0011010"]]
chi = {t: (1 if t in (1, 2, 4) else -1) for t in range(1, 7)}
inv = {t: pow(t, 5, 7) for t in range(1, 7)}
h = [-2, -1, 2, 0, 0, 2, -1]
assert all(sum(r) == 3 for r in F) and all(sum(F[x][y] for x in range(7)) == 3 for y in range(7))
d = {t: (inv[t] + 5 * t * chi[t]) % 7 for t in range(1, 7)}
assert [d[t] for t in range(1, 7)] == [6, 0, 4, 1, 6, 4], d
for t in range(1, 7):
    for z in range(7):
        cnt = sum(F[x][y] for x in range(7) for y in range(7) if (x + t * y) % 7 == z)
        assert cnt == 3 + chi[t] * h[(z - d[t]) % 7], (t, z)
print('line counts  sum_{x+ty=z} F = 3 + chi(t) h(z - d(t))  and d(t) = 6,0,4,1,6,4: OK')
zeta = cmath.exp(2j * cmath.pi / 7)
R = {u: sum(h[z] * zeta ** (u * z) for z in range(7)) for u in range(7)}
assert all(abs(R[u].imag) < 1e-12 for u in R) and all(abs(R[u] - R[(-u) % 7]) < 1e-12 for u in R)
for u in range(1, 7):
    s = sum(abs(R[(c * u) % 7]) ** 2 for c in (1, 2, 4))
    assert abs(s - 49) < 1e-9, s
print('R real, even; R(u)^2 + R(2u)^2 + R(4u)^2 = 49 for all u != 0: OK')
for u, v in itertools.product(range(1, 7), repeat=2):
    Fh = sum(F[x][y] * zeta ** (u * x + v * y) for x in range(7) for y in range(7))
    t = (v * inv[u]) % 7
    pred = chi[t] * R[u] * zeta ** ((u * u * inv[v] + 5 * v * chi[t]) % 7)
    assert abs(Fh - pred) < 1e-9, (u, v)
print('F-hat(u,v) = chi(v/u) R(u) zeta^(u^2/v + 5 v chi(v/u)) for uv != 0: OK')
pairs = ['01','02','03','12','13','23']; p = [1,4,2,5,3,6]; q = [1,4,6,4,1,3]; eps = [1,1,1,-1,-1,-1]
T = [0, 1, 2, 5]; W = [6, 1, 3, 1]
for ij, pp, qq, e in zip(pairs, p, q, eps):
    i, j = int(ij[0]), int(ij[1])
    assert (qq * inv[pp] ** 2) % 7 == (T[j] - T[i]) % 7, ij
    assert (5 * chi[(pp * qq) % 7] * inv[qq]) % 7 == (W[i] - e * W[j]) % 7, ij
print('phase table q/p^2 = T_j - T_i and 5 chi(pq)/q = W_i - eps W_j: OK')
Z = np.array([[1, 0], [0, -1]]); L = np.array([[0, 1], [-1, 0]]); O = np.zeros((2, 2))
for u in range(1, 7):
    a, b, c = (R[u].real, R[(2 * u) % 7].real, R[(4 * u) % 7].real)
    M = np.block([[O, a*Z, b*Z, -c*Z], [a*Z, O, -c*L, -b*L], [b*Z, c*L, O, a*L], [-c*Z, b*L, -a*L, O]])
    assert np.allclose(M @ M, 49 * np.eye(8)), u
print('8x8 block squares to 49 I: OK')
