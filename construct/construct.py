"""Four grids over F_7. Standard library only. Run with Python 3."""
from itertools import combinations, product
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent/'graphs'
SEED = (
    '0100101',
    '0101100',
    '0110010',
    '1000011',
    '1000101',
    '1011000',
    '0011010',
)
SCALE = {(0,1):(1,1), (0,2):(4,4), (0,3):(2,6),
         (1,2):(5,4), (1,3):(3,1), (2,3):(6,3)}
V = list(product(range(4),range(7),range(7)))

def edge(u,v):
    i,x,y = u
    j,z,w = v
    if i == j:
        return (x == z) ^ (y == w)
    if i > j:
        return edge(v,u)
    p,q = SCALE[i,j]
    return SEED[p*(x-z if i==0 else x+z)%7][q*(y-w)%7] == '1'

def g6(A):
    """Graph6 with the 18-bit order prefix and no optional header."""
    n = len(A)
    bits = [int(A[i][j]) for j in range(n) for i in range(j)]
    bits.extend([0]*(-len(bits)%6))
    nums = [63, n>>12, (n>>6)&63, n&63]
    nums.extend(sum(bits[i+d]<<(5-d) for d in range(6))
                for i in range(0,len(bits),6))
    return bytes(63+x for x in nums) + b'\n'

def check(A, k, lam, mu):
    N = [{j for j,e in enumerate(row) if e} for row in A]
    if len(N)!=196 or any(len(s)!=k or i in s for i,s in enumerate(N)):
        raise ValueError('order, degree or loop error')
    pairs = [0,0]
    for i,j in combinations(range(196),2):
        e = j in N[i]
        if (i in N[j]) != e or len(N[i] & N[j]) != (lam if e else mu):
            raise ValueError((i,j))
        pairs[e] += 1
    print(f'SRG(196,{k},{lam},{mu}) verified for {pairs[1]} edges and {pairs[0]} nonedges')

def main():
    A = [[edge(i,j) for j in V] for i in V]
    B = [[not e and i!=j for j,e in enumerate(row)] for i,row in enumerate(A)]
    check(A,75,26,30)
    check(B,120,74,72)
    (HERE/'srg196_75.g6').write_bytes(g6(A))
    (HERE/'srg196_120.g6').write_bytes(g6(B))
    (HERE/'adjacency.txt').write_bytes(b''.join(
        bytes(48+e for e in row)+b'\n' for row in A))

if __name__=='__main__':
    main()
