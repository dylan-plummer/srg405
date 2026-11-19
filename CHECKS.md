# Checks

Each claim in the paper and the log that supports it (`checks/logs/`). All checks were run on 18 November 2026 with
the srg conda environment (Python 3.12, numpy 2.3, python-igraph 1.0, OR-Tools 9.15).

The verification code in `code/` is independent of the original search code in `original/`. It was written from the
mathematical description only and shares no code with the original scripts. In `code/fibre_srg.py`, all free choices
of the construction can be drawn at random from a seed.

## Strong regularity

| claim | check | log |
|---|---|---|
| The three original 405 graph files are SRGs | `verify_all.sh` (all 81,810 pairs each) | `checks/verify_all.out` |
| 20 random q=3 members, the quadric member, q=2 and q=4 | `verify_all.sh` | `checks/verify_all.out` |
| q=5 (4,375 vertices): explicit partition with canonical choices; quadric partition with random choices (seed 7) | all 9,568,125 pairs | `q5_full.log`, `q5_quadric_seed7_full.log` |
| q=7 (21,609 vertices): explicit partition with canonical choices; quadric partition with random choices (seed 3) | all 233,463,636 pairs | `q7_full.log`, `q7_quadric_seed3_full.log` |
| q=7, random choices (seed 11) | 30 full rows of A² | `q7_sample_seed11.log` |
| q=8 (40,960 vertices), quadric | 30 full rows of A² (at least one per fibre) | `q8_quadric_sample.log` |
| q=9 (72,171 vertices, F_9), explicit; and quadric with random choices | 40 or 30 full rows of A² | `q9_sample.log`, `q9_quadric_seed5_sample.log` |
| The original search witness is rebuilt from its certificate | `original/five_fibres405.py --certificate`, byte-identical graph6 | (interactive) |

## Structure

| claim | check | log |
|---|---|---|
| The quadric partition is valid for q ∈ {2,3,4,5,7,8,9}; the explicit partition for q ∈ {3,5,7,9,27} | `check_partition` | (interactive) |
| PG(3,3) has exactly one line–pencil partition up to PGL(4,3), with stabiliser of order 144; the quadric and explicit partitions are in that class | `partitions_pg33.py` (CP-SAT enumeration with the skew triple fixed; bliss canonical forms with colours) | `partitions_pg33.log` |
| No cross edge lies in a q²-clique: q=3 (all three witnesses), q=4 (all 184,320 cross edges), q=5 (20,000 sampled) | `delsarte_cliques.py` | `delsarte_q3.log`, `delsarte_q4.log`, `delsarte_q5_sample.log` |
| For q=2, cross edges do lie in 4-cliques (GQ(3,5) case) | `delsarte_cliques.py` | `delsarte_q2.log` |
| \|Aut\|, four-clique counts and ω of the 405 graphs | `invariants405.py` (bliss) | `invariants405.log` |
| 1000 random q=3 members are pairwise non-isomorphic (991 with \|Aut\| = 1, 9 with \|Aut\| = 3) | `prolific405.py` (bliss canonical form; self-test under random relabelling) | `prolific405.jsonl` |

## Isomorphism count and Delsarte cliques (Section 5, Remark 4.3), 19 November 2026

Logs: `count405_quick.log`, `count405_pairs_local.log`, `classes_q2.log`.

| claim | check | log |
|---|---|---|
| Graphs with offsets are SRGs (Remark 4.3) | 20 members each for q = 2, 3, 2 for q = 4, 1 for q = 5, all pairs (`count405.py srg`); `offsets=False` reproduces all 21 published 405 graphs seed by seed | `count405_quick.log` |
| Prop. 5.5: one pair gives exactly 4320 bipartite graphs (7776 with offsets) for each of the 16 pencil pairs; no graph arises from two pencil pairs | exhaustive over the 3·144² choices (× 9 offsets), `count405.py pairs`; independently re-implemented by a reviewer from the paper's text, same numbers | `count405_pairs_local.log` |
| Lemma 5.2, conclusions of steps (i) and (ii), on every one of the 16·7776 bipartite graphs, both sides | common neighbours of an internal edge in the other fibre: ≤ 3, no internal edge among them; a vertex has ≤ 2 neighbours on a block (`count405.py local`) | `count405_pairs_local.log` |
| Lemma 5.1: cliques of Δ not in a block have ≤ q vertices | all maximal cliques through 0: max 3 (q = 3, both partitions), 5 (q = 5) | `count405_quick.log` |
| \|Aut Δ\| = 23328, all affine | bliss order; 288 linear maps permuting the three subspaces counted directly, 81 · 288 = 23328 | `count405_quick.log` |
| Theorem 5.6 arithmetic | exact fractions: 2³⁷3²⁴/5 ≈ 7.76·10²¹ and 2³⁷3⁴5⁹ ≈ 2.17·10¹⁹ | `count405_quick.log` |
| Prop. 5.4 (with offsets): largest clique through a cross edge 5; exactly 135 9-cliques | 5 random q = 3 members with offsets, every cross edge | `count405_quick.log` |
| Remark 5.7: q = 2 gives exactly 6 classes (with or without offsets) | `classes_q2.py`: 5,308,416 translation-normalised graphs, bliss canonical forms (self-tested); 3000 + 3000 random members from `fibre_srg.py` fall into these 6 classes and meet all of them | `classes_q2.log` |

The proofs of Lemmas 5.1, 5.2, Corollary 5.3 and Theorem 5.6 were checked by an independent reviewer (no errors; the
wording fixes it suggested are in the text).

## Bugs found and fixed while checking

- In the first version of `partitions_pg33.py`, the colour vector was carried incorrectly through the canonical
  permutation, so isomorphic coloured graphs got different hashes. It now attaches the colours as a vertex attribute,
  which `permute_vertices` carries along; the fix was tested by hashing under random relabelling. The uncoloured hash
  in `invariants405.py` and `prolific405.py` was not affected (`prolific405.py` self-tests this at start-up).
- A late-binding generator in the same script passed the wrong pencil centres. It was fixed before any result was
  recorded.

## Dimension remark (Section 4)

The point count for the eigenvalue case m = q^{d-1} − 2 was scanned for prime powers q < 2000 and d ≤ 11; it is an
integer only for (q, d) = (2, 2) (six fibres F_2^4, srg(96,20,4,4)). The case m = q^{d-1} gives
(q^d − 1)/(q^{d−1} − 1) pencils, an integer only for d = 2. (One-off scan, recorded here.)
