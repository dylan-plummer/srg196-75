# Strongly regular graphs with parameters (196,75,26,30)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25301633.svg)](https://doi.org/10.5281/zenodo.25301633)

Dylan Plummer and Anton Kovaľ. Version 1.0, 16 December 2026. Archived at [doi:10.5281/zenodo.25301633](https://doi.org/10.5281/zenodo.25301633). Preprint: [`note/srg196_75.pdf`](note/srg196_75.pdf).

## Results

- **Six pairwise nonisomorphic strongly regular graphs with parameters (196,75,26,30)**, and their complements with
  parameters (196,120,74,72). [Brouwer's table](https://aeb.win.tue.nl/graphs/srg/srgtab151-200.html) listed this pair
  as open on 15 December 2026.
- These are the parameters of negative Latin square type NL₅(14). By De Winter–Wang (2016) no abelian group of order 196
  contains a partial difference set of this type, so the standard constructions do not apply.
- **Within the four-grid model these are all.** If every link has overlaps invariant under the reflection and
  opposite links have equal overlaps, every strongly regular graph in the model is one of the six (Proposition 4.2;
  exhaustive search, run independently by both authors).
- None of the six is vertex-transitive (so none is a Cayley graph). Their automorphism groups are C₂₁, C₂₁, C₇, C₇,
  C₇⋊C₃ and C₇⋊C₃.

## Construction

Four 7×7 rook graphs on {i}×F₇², i = 0..3. Between grids i < j, (i,x,y) ~ (j,z,w) iff
F(p(x − εz), q(y − w)) = 1 for a fixed binary 7×7 pattern F with all row and column sums 3, with ε = 1 on the
links from grid 0 and ε = −1 (a reflection of the first coordinate) on the links among grids 1, 2, 3. On the
144-dimensional space of functions with zero row and column sums in every grid, the reflection pairs opposite
frequencies, and on each pair the off-diagonal part squares to 49 times the identity; this gives
A² = 45I − 4A + 30J directly for the first example. The other five examples are given by explicit binary data.

Γ₁,…,Γ₆ in the note are A–F in the files.

| graph | 4-cliques | Aut | vertex orbits |
|---|---:|---|---|
| A | 118069 | C₂₁ | 7, 21⁹ |
| B | 117712 | C₂₁ | 7, 21⁹ |
| C | 118587 | C₇ | 7²⁸ |
| D | 118440 | C₇ | 7²⁸ |
| E | 117985 | C₇⋊C₃ | 7, 21⁹ |
| F | 118293 | C₇⋊C₃ | 7, 21⁹ |

## Contents

| path | contents |
|---|---|
| `note/` | `srg196_75.tex` and the compiled PDF |
| `note/figures/mkfigs.py` | writes the two TikZ figures (the four grids and their links; the pattern and the reflection twist) from the construction, checking every drawn neighborhood (standard library) |
| `graphs/srg196_75.g6`, `graphs/srg196_120.g6` | example A and its complement |
| `graphs/six_75.g6`, `graphs/six_120.g6` | all six examples (A to F, in this order) and their complements |
| `graphs/adjacency.txt` | the 196 rows of A; vertex (i,x,y) has label 49i + 7x + y |
| `graphs/masks.txt` | the binary data of Table 1: six blocks (A to F) of six lines (01, 02, 03, 12, 13, 23) |
| `construct/construct.py`, `construct/family.py` | generate all graph files from the pattern and the data (standard library) |
| `construct/audit.py` | checks the files, both parameter identities, the seed projections and phases, 4-cliques (NetworkX, NumPy) |
| `construct/symmetry.py` | automorphism groups and orbits (pynauty, python-igraph, SymPy) |
| `verify/audit_indep.py` | independent rebuild from the text, comparison with the files, exact A² identity, 4-cliques, nauty groups and canonical forms |
| `verify/audit_fourier.py` | the numerical facts used in the direct proof (line counts, Parseval, phase table, the 8×8 block) |
| `verify/complete/enum.c` | enumerates the 68,938,800 binary 7×7 arrays with row and column sums 3 and keeps the 32,340 with reflection-invariant overlaps (`kept.bin`) |
| `verify/complete/search.py` | the search of Proposition 4.2: controls on the six graphs, 660 orbits, 97,152 ordered triples, 20,160 solutions, all strongly regular, exactly the six classes (NumPy, python-igraph); output `search.txt` |

## Run

```
./verify_all.sh             # regenerates the graphs in a temporary copy and compares every recorded output
./verify_all.sh --complete  # also reruns the search of Proposition 4.2 (C compiler; about 75 minutes on one core)
```

## Credit

GPT 6.3 Astra (OpenAI) found the construction and the six examples and wrote a first note with the programs in `construct/`.
Claude Opus 5.5 (Anthropic) audited the construction, wrote the independent checks in `verify/` and drafted the note.
The construction, the six examples and the proofs are due to the first author (found with GPT 6.3 Astra). The second
author contributed the record of earlier attempts on this parameter set and an independent rebuild of all six graphs
from the text of the note (formula (1) and Table 1, with separate code written with Claude Opus 5.5, without using
the first author's programs), including the exact A² test, the 4-clique counts and the automorphism groups (separate
individualization-refinement code and nauty). The second author's search, also written with Claude Opus 5.5, found
the completeness count of Proposition 4.2 (3,360 solutions up to the order of the three links from grid 0, split
336, 336, 1008, 1008, 336, 336 over the six graphs); `verify/complete/` is the first author's independent second run
(20,160 = 6 × 3,360 ordered solutions, the same six classes).

## License

CC BY 4.0 (`LICENSE`, `LICENSE-CC-BY-4.0.txt`).
