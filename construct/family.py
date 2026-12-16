"""Regenerate all six graphs and count K4s. Python 3.10 or newer."""
from itertools import combinations
from construct import HERE, g6, check

def family():
    records = (HERE/'masks.txt').read_text().strip().split('\n\n')
    if len(records)!=6:
        raise ValueError('need six records')
    for label,record in zip('ABCDEF',records):
        masks = [list(map(int,line.split())) for line in record.splitlines()]
        if len(masks)!=6 or any(len(r)!=7 for r in masks):
            raise ValueError('mask shape')
        M = [[0]*196 for _ in range(196)]
        for i,j in combinations(range(196),2):
            if i//49==j//49 and (i//7==j//7 or i%7==j%7):
                M[i][j]=M[j][i]=1
        for (a,b),m in zip(combinations(range(4),2),masks):
            if any(v<0 or v>127 or v.bit_count()!=3 for v in m):
                raise ValueError('row sum')
            if any(sum((v>>y)&1 for v in m)!=3 for y in range(7)):
                raise ValueError('column sum')
            for i in range(49):
                for j in range(49):
                    x = (i//7 + (1 if a else -1)*(j//7))%7
                    y = (i-j)%7
                    M[49*a+i][49*b+j]=M[49*b+j][49*a+i]=(m[x]>>y)&1
        yield label, M

def cliques(M):
    # Build a clique in increasing order, counting all choices of the last member together.
    later = [sum(1<<j for j in range(i+1,196) if row[j]) for i,row in enumerate(M)]
    count = 0
    for i,j in combinations(range(196),2):
        if M[i][j]:
            common = later[i]&later[j]
            while common:
                k = (common & -common).bit_length()-1
                common &= common-1
                count += (later[k]&common).bit_count()
    return count

if __name__=='__main__':
    graphs,comps = [],[]
    counts = set()
    for label,A in family():
        B = [[int(i!=j and not v) for j,v in enumerate(r)] for i,r in enumerate(A)]
        check(A,75,26,30)
        check(B,120,74,72)
        n4 = cliques(A)
        print(label,'K4 count',n4)
        counts.add(n4)
        graphs.append(g6(A))
        comps.append(g6(B))
    if len(counts)!=6:
        raise ValueError('invariants collide')
    if graphs[0]!=(HERE/'srg196_75.g6').read_bytes() or comps[0]!=(HERE/'srg196_120.g6').read_bytes():
        raise ValueError('record A disagrees with the single-seed construction')
    (HERE/'six_75.g6').write_bytes(b''.join(graphs))
    (HERE/'six_120.g6').write_bytes(b''.join(comps))
