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
- **Not geometric; fibres recoverable (proved).** For q ≥ 3, when the single lines lie in a regulus (always for
  q = 3, and for the quadric partition for every q), every clique that meets two fibres has at most q² − 2 vertices
  (Lemma 5.2). So the Delsarte q²-cliques are exactly the lines inside the fibres, no graph of the construction is
  geometric, and every isomorphism between two of them maps fibres to fibres. The existence of pg(8,11,2) is still open.
- **More than 7.7·10²¹ non-isomorphic srg(405,96,18,24)** (Theorem 5.6). The construction also works with a free
  constant τ_a added to each equation t_{y,a}(v) = t_{x,a}(u) (Remark 4.3, "offsets"). For q = 3, one pair of
  fibres can be joined in exactly 4320 ways (7776 with offsets) for each pair of pencils. Dividing the number of
  labelled graphs by 5!·|Aut Δ|⁵, with |Aut Δ| = 23328, gives at least 2³⁷3²⁴/5 ≈ 7.76·10²¹ isomorphism classes
  (≈ 2.17·10¹⁹ without offsets). In a sample, 1000 random members are pairwise non-isomorphic, and 991 of them
  have trivial automorphism group (`checks/logs/prolific405.jsonl`).
- **q = 2: exactly six graphs.** For q = 2 the fibres are not recoverable (4-cliques can meet all four fibres).
  An exhaustive enumeration with offsets finds exactly six isomorphism classes of srg(64,18,2,6), including the
  GQ(3,5) collinearity graph (Remark 5.7).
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
| `code/fibre_srg.py` | the construction for any prime power q (F_p and F_{p^e}), with the explicit odd-q partition and the quadric partition for all q; random free choices via a seed; `offsets=True` for Remark 4.3 |
| `code/verify_srg.py` | independent numpy verifier (A² identity on all pairs); reads multi-graph graph6 files |
| `code/check_large.py` | q = 5, 7 (all pairs) and q = 8, 9 (complete rows of A² at sampled vertices) |
| `code/partitions_pg33.py` | enumeration and classification of line–pencil partitions of PG(3,3) |
| `code/delsarte_cliques.py` | largest clique through a cross-fibre edge |
| `code/invariants405.py`, `code/prolific405.py` | automorphism groups (bliss), 4-cliques, canonical forms, isomorphism-class count |
| `code/count405.py` | checks behind the isomorphism count (Section 5): pair counts, the steps of Lemma 5.2 on every pair, Lemma 5.1, Aut Δ, offsets, the bounds |
| `code/classes_q2.py` | all isomorphism classes of the graphs with offsets for q = 2 (Remark 5.7) |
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
python count405.py bound net aut srg members       # Section 5 checks (minutes)
python count405.py pairs local                     # pair tables for q = 2, 3 and Lemma 5.2 on every pair (~30 min)
python classes_q2.py 8                             # q = 2 classes with offsets (needs pairs_q2.npz; ~30 min on 8 cores)
cd ../original
python -B construct_405.py --output /tmp/out       # original rebuild of the two 405 witnesses
python -B five_fibres405.py --certificate five_fibres405.json --output /tmp/out
```
