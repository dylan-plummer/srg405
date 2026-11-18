# Original scripts

These are copied unchanged from `work/construction_frontier_20261117/` (17 Nov 2026). The one exception is
`spread_delete.py`, which keeps only the `verify()` function that `five_fibres405.py` imports. The full file reads
unrelated third-party data.

- `five_fibres405.py`: the exact-cover search (CP-SAT) for a partition of the 40 points of PG(3,3) into 3 lines and
  4 pairs of intersecting lines, followed by the five-fibre lift. `five_fibres405.json` is the certificate of the
  first graph found (`graphs/srg405_96_18_24_search.g6`, reproduced byte for byte).
- `construct_405.py`: standard-library rebuild and all-pairs check of the search witness and its complement.
- `construct_family.py`: the explicit odd-prime family (`graphs/srg405_96_18_24_formula.g6` for q = 3).
