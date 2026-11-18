"""Write the graph files in ../graphs (each graph is verified before it is written).
  srg405_96_18_24_family_seeds0-19.g6 : 20 members with random free choices (seeds 0..19; pairwise non-isomorphic,
                                        see ../checks/logs/prolific405.jsonl)
  srg405_96_18_24_quadric.g6          : canonical member over the quadric partition
  srg64_18_2_6_quadric.g6, srg1536_300_52_60_quadric.g6 : q = 2 and q = 4 (canonical choices)"""
import random
from fibre_srg import Construction, parameters, dense, graph6
from verify_srg import check_srg, read_graph6
import numpy as np
def build(q, seed=None):
    A = dense(Construction(q, None if seed is None else random.Random(seed), partition='quadric' if seed is None else None).adjacency_lists(), parameters(q)[0])
    check_srg(A, parameters(q)); return A
with open('../graphs/srg405_96_18_24_family_seeds0-19.g6', 'w') as f:
    for sd in range(20):
        f.write(graph6(build(3, sd)))
for q, name in ((3, 'srg405_96_18_24_quadric.g6'), (2, 'srg64_18_2_6_quadric.g6'), (4, 'srg1536_300_52_60_quadric.g6')):
    A = build(q); s = graph6(A); open('../graphs/' + name, 'w').write(s)
    assert np.array_equal(read_graph6('../graphs/' + name), A)       # round trip through the independent decoder
print('written and verified')
