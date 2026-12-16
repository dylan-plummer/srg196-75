"""Write the two TikZ figures of the note from the construction itself (standard library only):

    python3 note/figures/mkfigs.py

fig_grids.tikz  the four rook grids, the six links labeled by (p, q), plain links from grid 0 and reflected links
                among grids 1, 2, 3; one vertex of grid 0 with its 12 rook neighbours.
fig_twist.tikz  the pattern F, and the neighbours of two adjacent vertices (1,0,0), (1,1,0) in grid 0 (plain link:
                the set moves with the vertex) and in grid 2 (reflected link: it moves the other way).

All drawn neighbourhoods are computed from the adjacency rule and checked (sizes 12 and 21, shift directions).
"""
from pathlib import Path

HERE = Path(__file__).resolve().parent
F = [[int(c) for c in r] for r in ["0100101", "0101100", "0110010", "1000011", "1000101", "1011000", "0011010"]]
PAIRS = ['01', '02', '03', '12', '13', '23']
P = dict(zip(PAIRS, [1, 4, 2, 5, 3, 6])); Q = dict(zip(PAIRS, [1, 4, 6, 4, 1, 3]))
EPS = dict(zip(PAIRS, [1, 1, 1, -1, -1, -1]))
COLORS = '\\definecolor{pZ}{HTML}{0072B2}\\definecolor{pA}{HTML}{D55E00}\\definecolor{pG}{HTML}{009E73}\n'


def adjacent(i, x, y, j, z, w):
    if i == j:
        return (x, y) != (z, w) and (x == z or y == w)
    if i > j:
        i, x, y, j, z, w = j, z, w, i, x, y
    ij = f'{i}{j}'
    return F[(P[ij] * (x - EPS[ij] * z)) % 7][(Q[ij] * (y - w)) % 7] == 1


def nbrs(v, j):
    i, x, y = v
    return {(z, w) for z in range(7) for w in range(7) if adjacent(i, x, y, j, z, w)}


def grid_cells(L, ox, oy, s, fill=None, draw='gray!45'):
    """7x7 cells; cell (x, y): column x, row y (y upwards)."""
    for x in range(7):
        for y in range(7):
            f = fill(x, y) if fill else None
            st = f'fill={f},' if f else ''
            L.append(f'\\draw[{st}draw={draw},line width=0.3pt] ({ox + x * s:.3f},{oy + y * s:.3f}) rectangle ++({s:.3f},{s:.3f});\n')


# ---- Figure 1: the four grids --------------------------------------------------------------------------------
def fig_grids():
    import math
    L = [COLORS, '\\begin{tikzpicture}[x=1cm,y=1cm,font=\\small]\n']
    s = 0.22; W = 7 * s
    R = 3.6
    centers = {0: (0.0, 0.0)}
    for k, i in enumerate((1, 2, 3)):
        a = math.radians(90 + 120 * k)
        centers[i] = (R * math.cos(a), R * math.sin(a))
    # links first (behind the grids)
    for ij in PAIRS:
        i, j = int(ij[0]), int(ij[1])
        (x1, y1), (x2, y2) = centers[i], centers[j]
        style = 'pZ,line width=1.1pt' if EPS[ij] == 1 else 'pA,line width=1.1pt,dashed'
        L.append(f'\\draw[{style}] ({x1:.2f},{y1:.2f}) -- ({x2:.2f},{y2:.2f});\n')
        mx, my = (x1 + x2) / 2, (y1 + y2) / 2
        if i == 0:     # label beside the spoke, 40% of the way out from V_0 (clear of the triangle)
            mx, my = x1 + 0.4 * (x2 - x1), y1 + 0.4 * (y2 - y1)
            dx, dy = -(y2 - y1), (x2 - x1); n = math.hypot(dx, dy)
            mx += 0.38 * dx / n; my += 0.38 * dy / n
        else:          # label outside the triangle edge
            n = math.hypot(mx, my); mx += 0.55 * mx / n; my += 0.55 * my / n
        col = 'pZ' if EPS[ij] == 1 else 'pA'
        L.append(f'\\node[{col},fill=white,inner sep=1pt,font=\\footnotesize] at ({mx:.2f},{my:.2f}) {{$({P[ij]},{Q[ij]})$}};\n')
    # grids, with one vertex of grid 0 and its rook neighbours
    v = (0, 2, 4)
    rook = {(z, w) for z in range(7) for w in range(7) if adjacent(0, 2, 4, 0, z, w)}
    assert len(rook) == 12
    for i, (cx, cy) in centers.items():
        ox, oy = cx - W / 2, cy - W / 2
        L.append(f'\\fill[white] ({ox - 0.06:.3f},{oy - 0.06:.3f}) rectangle ++({W + 0.12:.3f},{W + 0.12:.3f});\n')
        if i == 0:
            fill = lambda x, y: 'black' if (x, y) == (v[1], v[2]) else ('pG!70' if (x, y) in rook else None)
        else:
            fill = None
        grid_cells(L, ox, oy, s, fill)
        lab = f'$V_{i}$'
        pos = (cx, cy - W / 2 - 0.28) if i != 1 else (cx, cy + W / 2 + 0.28)
        L.append(f'\\node at ({pos[0]:.2f},{pos[1]:.2f}) {{{lab}}};\n')
    # legend
    lx, ly = 3.2, 3.4
    L.append(f'\\draw[pZ,line width=1.1pt] ({lx},{ly}) -- ++(0.6,0) node[right,black,font=\\footnotesize] {{$x-z$: plain link}};\n')
    L.append(f'\\draw[pA,line width=1.1pt,dashed] ({lx},{ly - 0.45}) -- ++(0.6,0) node[right,black,font=\\footnotesize] {{$x+z$: reflected link}};\n')
    L.append(f'\\fill[pG!70] ({lx + 0.15},{ly - 1.05}) rectangle ++(0.22,0.22); \\node[right,font=\\footnotesize] at ({lx + 0.5},{ly - 0.94}) {{12 rook neighbors}};\n')
    L.append('\\end{tikzpicture}\n')
    (HERE / 'fig_grids.tikz').write_text(''.join(L))


# ---- Figure 2: the pattern and the twist ---------------------------------------------------------------------
def fig_twist():
    L = [COLORS, '\\begin{tikzpicture}[x=1cm,y=1cm,font=\\small]\n']
    s = 0.36; W = 7 * s
    # (a) the pattern F, same convention as (b), (c): cell (x, y) in column x, row y from the bottom
    ox = 0.0
    for x in range(7):
        for y in range(7):
            f = 'black!80' if F[x][y] else None
            st = f'fill={f},' if f else ''
            L.append(f'\\draw[{st}draw=gray!50,line width=0.3pt] ({ox + x * s:.3f},{y * s:.3f}) rectangle ++({s:.3f},{s:.3f});\n')
    for k in range(7):
        L.append(f'\\node[font=\\tiny,gray] at ({ox + k * s + s / 2:.3f},{W + 0.14:.3f}) {{{k}}};\n')
        L.append(f'\\node[font=\\tiny,gray] at ({ox - 0.16:.3f},{k * s + s / 2:.3f}) {{{k}}};\n')
    L.append(f'\\node[font=\\scriptsize,gray] at ({ox + W / 2:.3f},{W + 0.46:.3f}) {{$x$}};\n')
    L.append(f'\\node[font=\\scriptsize,gray] at ({ox - 0.46:.3f},{W / 2:.3f}) {{$y$}};\n')
    L.append(f'\\node[align=center] at ({ox + W / 2:.2f},{-0.55:.2f}) {{(a) the pattern $F$\\\\[-1pt]\\footnotesize row and column sums $3$}};\n')
    # (b), (c): neighbours of u1 = (1,0,0) and u2 = (1,1,0) in grid 0 (plain) and grid 2 (reflected)
    u1, u2 = (1, 0, 0), (1, 1, 0)
    panels = [(0, 'plain link $V_1$--$V_0$', 4.0, 1), (2, 'reflected link $V_1$--$V_2$', 8.0, -1)]
    for j, title, oxp, direction in panels:
        N1, N2 = nbrs(u1, j), nbrs(u2, j)
        assert len(N1) == len(N2) == 21
        # check the shift direction: N2 = N1 shifted by direction in the first coordinate
        assert N2 == {((z + direction) % 7, w) for z, w in N1}, (j, direction)
        for x in range(7):
            for y in range(7):
                L.append(f'\\draw[draw=gray!50,line width=0.3pt] ({oxp + x * s:.3f},{y * s:.3f}) rectangle ++({s:.3f},{s:.3f});\n')
                cx, cy = oxp + x * s + s / 2, y * s + s / 2
                if (x, y) in N1:
                    L.append(f'\\fill[pZ] ({cx - s * 0.32:.3f},{cy - s * 0.32:.3f}) rectangle ++({s * 0.64:.3f},{s * 0.64:.3f});\n')
                if (x, y) in N2:
                    L.append(f'\\draw[pA,line width=1.1pt] ({cx:.3f},{cy:.3f}) circle ({s * 0.27:.3f});\n')
        arrow = '\\rightarrow' if direction == 1 else '\\leftarrow'
        L.append(f'\\node[align=center] at ({oxp + W / 2:.2f},{-0.55:.2f}) {{({"b" if j == 0 else "c"}) {title}\\\\[-1pt]\\footnotesize {"shifts by $+1$ in $x$" if direction == 1 else "shifts by $-1$ in $x$"}}};\n')
        L.append(f'\\draw[->,thick,gray!70!black] ({oxp + W / 2 - 0.45 * direction:.2f},{W + 0.25:.2f}) -- ({oxp + W / 2 + 0.45 * direction:.2f},{W + 0.25:.2f});\n')
    # legend
    lx = 11.2
    L.append(f'\\fill[pZ] ({lx},{1.7}) rectangle ++(0.23,0.23); \\node[right,font=\\footnotesize] at ({lx + 0.3},{1.81}) {{neighbors of $(1,0,0)$}};\n')
    L.append(f'\\draw[pA,line width=1.1pt] ({lx + 0.115},{1.1}) circle (0.1); \\node[right,font=\\footnotesize] at ({lx + 0.3},{1.1}) {{neighbors of $(1,1,0)$}};\n')
    L.append('\\end{tikzpicture}\n')
    (HERE / 'fig_twist.tikz').write_text(''.join(L))


if __name__ == '__main__':
    fig_grids()
    fig_twist()
    print('wrote fig_grids.tikz, fig_twist.tikz')
