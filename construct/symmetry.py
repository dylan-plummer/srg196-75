"""Optional independent automorphism checks with nauty and Bliss."""
from pathlib import Path
import networkx as nx
import igraph as ig
import pynauty as pn
from sympy.combinatorics import Permutation, PermutationGroup

for label,G in zip('ABCDEF',nx.read_graph6(Path(__file__).resolve().parent.parent/'graphs'/'six_75.g6')):
    U = ig.Graph(n=196,edges=list(G.edges()))
    order = U.count_automorphisms()
    p = pn.Graph(196,adjacency_dict={i:list(G[i]) for i in G})
    generators,m,e,orbits,total = pn.autgrp(p)
    group = PermutationGroup([Permutation(g) for g in generators])
    if order != m*10**e or group.order()!=order:
        raise ValueError(label)
    if any(any(not G.has_edge(g[i],g[j]) for i,j in G.edges) for g in generators):
        raise ValueError('generator')
    if group.is_transitive():
        raise ValueError('transitive')
    if total!=len(group.orbits()):
        raise ValueError('orbits')
    from collections import Counter
    print(label, "order",order, "abelian",group.is_abelian,"cyclic",group.is_cyclic,"orbit sizes",dict(Counter(map(len,group.orbits()))),"element orders",dict(Counter(int(g.order()) for g in group.generate())),flush=True)
