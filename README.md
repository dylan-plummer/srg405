# Strongly regular graphs with parameters (405, 96, 18, 24) from lines and pencils of PG(3,q)

This repository holds the code, graphs and a draft paper for the result below (Dylan Plummer, draft, November 2026).
The paper is in `paper/`.

## Results

For every prime power q there is a strongly regular graph with parameters

    v = (q+2) q^4,   k = (q^2-1)(q^2+q),   lambda = q(q^2-3),   mu = q(q^2-1),

with eigenvalues r = q^2 - q and s = -q^2 - q. These are the parameters of a pseudo-geometric graph for
pg(q^2-1, q^2+q-1, q-1).

| q | parameters | status before this work |
|---|---|---|
| 2 | (64, 18, 2, 6) | known: GQ(3,5) parameters, 167 graphs (Haemers–Spence) |
| **3** | **(405, 96, 18, 24)**, complement (405, 308, 235, 231) | **open** in Brouwer's table ("pg(8,11,2)?"; checked 18 Nov 2026) |
| 4 | (1536, 300, 52, 60) | v > 1300, not in the table |
| 5 | (4375, 720, 110, 120) | not in the table |
| 7, 8, 9 | (21609, 2688, 322, 336), (40960, 4536, 488, 504), (72171, 7200, 702, 720) | not in the table |

- **Literature check.** We found no earlier construction for any q ≥ 3. The families compared were
  Wallis, Fon-Der-Flaass, Muzychuk, the known partial geometries, the GQ(q−1,q+1) graphs, Cayley graphs on F_q^n,
  and polar graphs. The parameters have λ − μ = −2q, and for odd q, v is odd and not a prime power. Section 6 of the
  paper gives the details.
- **Many non-isomorphic graphs.** The construction has many free choices. For q = 3, 1000 random members gave 1000
  pairwise non-isomorphic graphs: 991 have trivial automorphism group and 9 have |Aut| = 3
  (`checks/logs/prolific405.jsonl`).
- **Not a partial geometry.** For q = 3, 4 (all cross edges) and q = 5 (a sample of cross edges), no edge between
  fibres lies in a Delsarte q²-clique. So the graphs are not geometric, and the existence of pg(8,11,2) is still open.
- **Unique input for q = 3.** The required partition of PG(3,3) is unique up to PGL(4,3), with stabiliser of order 144.

## Construction

1. **Line–pencil partition.** Partition the points of PG(3,q) into
   - q pairwise skew lines (the *single lines*), and
   - q+1 *pencils*, each consisting of q−1 lines through a common point.

   Such a partition exists for every q. Take a hyperbolic quadric with reguli R, R', and fix m ∈ R'.
   - The single lines are R' \ {m}.
   - For each ℓ ∈ R, the pencil consists of the lines through ℓ∩m in the plane ⟨ℓ, m⟩, other than ℓ and m.
2. **Vertices.** Take q+2 fibres, each a copy of V = F_q^4. Points of PG(3,q) are 1-spaces of linear forms on V.
3. **Edges inside a fibre.** u ~ u' when u − u' is annihilated by one of the single lines. Each fibre is then a net
   graph LS_q(q²).
4. **Edges between fibres.** Each fibre assigns its q+1 other fibres bijectively to the q+1 pencils. Fibres x < y
   are joined using the pencils they assign to each other:
   - s_x and s_y are forms spanning the two pencil centres;
   - the lines of each pencil are labelled by a ∈ F_q \ {c};
   - t_{x,a} is a form on line a, independent of s_x (likewise t_{y,a}).

   Then u ∈ x is adjacent to v ∈ y iff s_y(v) − s_x(u) = a and t_{y,a}(v) = t_{x,a}(u) for some label a.
5. **Proof.** In the character basis, each nontrivial character of a fibre is either
   - an eigenvector with eigenvalue q² − q (single lines), or
   - coupled to exactly one character of exactly one other fibre, by a Hermitian 2×2 block with diagonal −q and
     off-diagonal entries of modulus q².

   The free choices (pencil assignment, labels, scalars, forms) never matter.

## Layout

| path | contents |
|---|---|
| `graphs/` | graph6 files, all verified on every pair by `verify_all.sh` |
| `code/fibre_srg.py` | the construction for any prime power q (F_p and F_{p^e}), with the explicit odd-q partition and the quadric partition for all q; random free choices via a seed |
| `code/verify_srg.py` | independent numpy verifier (A² identity on all pairs); reads multi-graph graph6 files |
| `code/check_large.py` | q = 5, 7 (all pairs) and q = 8, 9 (complete rows of A² at sampled vertices) |
| `code/partitions_pg33.py` | enumeration and classification of line–pencil partitions of PG(3,3) |
| `code/delsarte_cliques.py` | largest clique through a cross-fibre edge |
| `code/invariants405.py`, `code/prolific405.py` | automorphism groups (bliss), 4-cliques, canonical forms, isomorphism-class count |
| `code/export_graphs.py` | regenerates the graph files in `graphs/` |
| `original/` | the original search and rebuild scripts (exact cover of PG(3,3) by CP-SAT, with certificate) |
| `checks/` | logs of every check cited in the paper; see `CHECKS.md` |
| `paper/` | draft preprint `srg405.tex` |

### Graph files

| file | graph |
|---|---|
| `srg405_96_18_24_search.g6` | first graph found (exact-cover search); \|Aut\| = 3; 72,738 four-cliques |
| `srg405_308_235_231_search_complement.g6` | its complement |
| `srg405_96_18_24_formula.g6` | explicit odd-q partition with fixed choices (original script); \|Aut\| = 3; 71,685 four-cliques |
| `srg405_96_18_24_quadric.g6` | quadric partition, canonical choices of `fibre_srg.py`; \|Aut\| = 1 |
| `srg405_96_18_24_family_seeds0-19.g6` | 20 pairwise non-isomorphic members with random choices (one graph per line) |
| `srg64_18_2_6_quadric.g6`, `srg1536_300_52_60_quadric.g6` | q = 2 and q = 4 |

## Reproduce

Python 3.10+, with numpy. The partition and invariant scripts also need python-igraph and OR-Tools.

```sh
./verify_all.sh                                    # all graph files, all pairs
cd code
python check_large.py 5 full                       # srg(4375,720,110,120)
python check_large.py 7 full 0 3 --quadric         # srg(21609,...), random choices, quadric partition
python check_large.py 9 sample 30 5 --quadric      # GF(9), sampled rows
python partitions_pg33.py                          # PG(3,3): 1 partition up to PGL(4,3)
python delsarte_cliques.py 4 canon --quadric       # no cross edge in a 16-clique
cd ../original
python -B construct_405.py --output /tmp/out       # original rebuild of the two 405 witnesses
python -B five_fibres405.py --certificate five_fibres405.json --output /tmp/out
```
