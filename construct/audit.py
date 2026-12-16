"""Independent audit of the files on disk. Imports no construction code."""
from pathlib import Path
import networkx as nx
import numpy as np
from itertools import combinations

base = Path(__file__).resolve().parent.parent/'graphs'

def require(test, msg):
    if not test:
        raise RuntimeError(msg)

def graphs(name):
    G = nx.read_graph6(base/name)
    if not isinstance(G,list):
        G = [G]
    return [nx.to_numpy_array(g,nodelist=list(range(196)),dtype=np.int64) for g in G]

def test(M,k,r,s):
    require(M.shape==(196,196) and np.array_equal(M,M.T),'shape or symmetry')
    require(not M.diagonal().any() and ((M==0)|(M==1)).all(),'not simple')
    require((M.sum(axis=1)==k).all(),'degree')
    expected=np.full_like(M,s)
    expected[M==1]=r
    np.fill_diagonal(expected,k)
    require(np.array_equal(M@M,expected),'matrix identity')
    return M.sum()//2

def rook_check(M):
    # Recover the six arrays directly from the links into (j,0,0).
    for i in range(4):
        ix=slice(49*i,49*(i+1))
        for r,c in np.ndindex(49,49):
            require(M[ix,ix][r,c]==((r//7==c//7)^(r%7==c%7)),'rook link')
        for j in range(i+1,4):
            W=M[ix,49*j:49*j+49]
            seed=W[:,0].reshape(7,7)
            require((seed.sum(0)==3).all() and (seed.sum(1)==3).all(),'unbalanced array')
            for u,v in np.ndindex(7,7):
                column=np.roll(seed,((1 if i==0 else -1)*u,v),axis=(0,1))
                require(np.array_equal(column.ravel(),W[:,7*u+v]),'translate')

def k4(M):
    a,b=np.triu(M,1).nonzero()
    C=M[a]*M[b]
    # For every edge count ordered edges in its common neighborhood.
    # Each K4 contributes 6 choices of first edge and two orientations of its opposite.
    n=int(((C@M)*C).sum())
    require(n%12==0,'divisibility')
    return n//12

def single(M):
    # Independent description of the first seed by its seven horizontal supports.
    seed = [{1,4,6},{1,3,4},{1,2,5},{0,5,6},{0,4,6},{0,2,3},{2,3,5}]
    h = [-2,-1,2,0,0,2,-1]
    for t in range(1,7):
        sign=1 if t in (1,2,4) else -1
        offset=(5*sign*t+pow(t,-1,7))%7
        for z in range(7):
            n=sum(1 for x,row in enumerate(seed) for y in row if (x+t*y-z)%7==0)
            require(n==3+sign*h[(z-offset)%7],'seed projections')
    t=[0,1,2,5]
    w=[6,1,3,1]
    for (i,j),p,q in zip(combinations(range(4),2),[1,4,2,5,3,6],[1,4,6,4,1,3]):
        eps=1 if i==0 else -1
        require((q*pow(p,-2,7) - (t[j]-t[i]))%7==0,'first phase')
        require((5*pow(p*q,3,7)*pow(q,-1,7) - (w[i]-eps*w[j]))%7==0,'second phase')
        for x,y in np.ndindex(7,7):
            require(M[49*i+7*x+y,49*j]==(q*y%7 in seed[p*x%7]),'seed dilation')

def main():
    positive,negative=graphs('six_75.g6'),graphs('six_120.g6')
    require(len(positive)==len(negative)==6,'record count')
    lines=(base/'adjacency.txt').read_bytes().splitlines()
    A=np.array([list(row) for row in lines],dtype=np.int64)-48
    require(np.array_equal(positive[0],A),'plain matrix')
    require(np.array_equal(graphs('srg196_75.g6')[0],A),'single graph')
    require(np.array_equal(graphs('srg196_120.g6')[0],negative[0]),'single complement')
    single(A)
    print('Seed, line projections, six dilations, phase identities and plain matrix verified')
    ns=[]
    for label,M,N in zip('ABCDEF',positive,negative):
        edges=test(M,75,26,30)
        other=test(N,120,74,72)
        require((M+N+np.eye(196,dtype=np.int64)==1).all(),'wrong complement')
        rook_check(M)
        ns.append(k4(M))
        print(label,'degrees 75 and 120, edges',edges,other,'both identities OK, K4',ns[-1])
    require(len(set(ns))==6,'K4 collision')
    print('Six distinct graphs and their six distinct complements verified')

if __name__=='__main__':
    main()
