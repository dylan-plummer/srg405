#!/bin/sh
# Verify every graph file in graphs/ with the independent numpy checker (all pairs).
set -e
cd "$(dirname "$0")/code"
PY=${PYTHON:-python3}
$PY verify_srg.py 405,96,18,24 ../graphs/srg405_96_18_24_search.g6 ../graphs/srg405_96_18_24_formula.g6 \
    ../graphs/srg405_96_18_24_quadric.g6 ../graphs/srg405_96_18_24_family_seeds0-19.g6
$PY verify_srg.py 405,308,235,231 ../graphs/srg405_308_235_231_search_complement.g6
$PY verify_srg.py 64,18,2,6 ../graphs/srg64_18_2_6_quadric.g6
$PY verify_srg.py 1536,300,52,60 ../graphs/srg1536_300_52_60_quadric.g6
