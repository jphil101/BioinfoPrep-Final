# Hybrid UPGMA from UNALIGNED sequences: pyfamsa aligns them (MSA), then the distance matrix and
# UPGMA (WPGMA, as taught) are done by hand, then Biopython draws the tree.

# ---------------------------------------------------------------- Part 0: multiple sequence alignment (library)
try: import pyfamsa
except ImportError: import os, sys; os.system(f'"{sys.executable}" -m pip install pyfamsa')   # install if missing

from pyfamsa import Aligner, Sequence

seqs = ["ACGTACGTAC", "ACGTCGTTC", "ACGAACGATCG", "TCGAACCATC", "TCGTTCCATG"]   # unaligned, any lengths
names = [f"Seq{i + 1}" for i in range(len(seqs))]

msa = Aligner().align([Sequence(name.encode(), seq.encode()) for name, seq in zip(names, seqs)])
aligned = {s.id.decode(): s.sequence.decode() for s in msa}   # the aligner may reorder them,
seqs = [aligned[name] for name in names]                    # so put them back in our order
for name, seq in zip(names, seqs):
    print(name, seq)                                       # the alignment ("-" = gap)

# ---------------------------------------------------------------- Part 1: by hand

# distance matrix: the number of positions where two sequences differ (a gap against a letter counts)
d = []
for s in seqs:
    row = []
    for t in seqs:
        count = 0
        for i in range(len(s)):
            if s[i] != t[i]:
                count += 1
        row.append(count)
    d.append(row)

height = [0] * len(names)                      # how high each node sits above its taxa

while len(names) > 1:
    n = len(names)

    # find the closest pair (a, b)
    a, b = 0, 1
    for i in range(n):
        for j in range(i+1, n):
            if d[i][j] < d[a][b]:
                a, b = i, j

    # branch lengths: new node sits at d/2
    h = d[a][b] / 2
    la = h - height[a]
    lb = h - height[b]

    # join a and b (stored in a)
    names[a] = f"({names[a]}:{la},{names[b]}:{lb})"
    height[a] = h

    # new distances (stored in row/column a)
    for k in range(n):
        if k != a and k != b:
            d[a][k] = (d[a][k] + d[b][k]) / 2
            d[k][a] = d[a][k]

    # remove b
    del names[b], height[b], d[b]
    for row in d:
        del row[b]

newick = names[0] + ";"

# ---------------------------------------------------------------- Part 2: Biopython draws the tree
try: import Bio, matplotlib
except ImportError: import os, sys; os.system(f'"{sys.executable}" -m pip install biopython matplotlib')   # install if missing

from Bio import Phylo
from io import StringIO

tree = Phylo.read(StringIO(newick), "newick")


def branch_label(clade):                                           # text written on each branch
    if clade.branch_length:                                        # skip the root (None) and zero-length branches
        return round(clade.branch_length, 4)


Phylo.draw(tree, branch_labels=branch_label)
