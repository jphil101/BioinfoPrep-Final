# Hybrid neighbour joining from aligned sequences: joining by hand, then Biopython draws the tree.

# ---------------------------------------------------------------- Part 1: by hand
seqs = ["ACGTACGTAC", "ACGTACGTTC", "ACGAACGATC", "TCGAACCATC", "TCGTTCCATG"]   # aligned, same length
names = [f"Seq{i + 1}" for i in range(len(seqs))]

# distance matrix: the number of positions where two sequences differ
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

while len(names) > 3:
    n = len(names)

    # 1. net divergence: r[i] = sum of row i / (n-2)
    r = [sum(row) / (n-2) for row in d]

    # 2. adjusted distances: M(i, j) = d(i, j) - r[i] - r[j]
    m = [[0]*n for i in range(n)]
    for i in range(n):
        for j in range(n):
            m[i][j] = d[i][j] - r[i] - r[j]

    #    find the smallest M: pair (a, b)
    a, b = 0, 1
    for i in range(n):
        for j in range(i+1, n):
            if m[i][j] < m[a][b]:
                a, b = i, j

    # 3. branch lengths: V = 0.5*d(a, b) + 0.5*(r[a] - r[b])
    la = 0.5*d[a][b] + 0.5*(r[a] - r[b])
    lb = 0.5*d[a][b] + 0.5*(r[b] - r[a])

    #    join a and b (stored in a)
    names[a] = f"({names[a]}:{la},{names[b]}:{lb})"

    # 4. distance from the others: d(ab, k) = (d(a, k) + d(b, k) - d(a, b)) / 2  (stored in row/column a)
    for k in range(n):
        if k != a and k != b:
            d[a][k] = (d[a][k] + d[b][k] - d[a][b]) / 2
            d[k][a] = d[a][k]

    # 5. new matrix: remove b, then repeat 1-4 until n = 3
    del names[b], d[b]
    for row in d:
        del row[b]

# the last three meet at one node (3-point formula)
x = (d[0][1] + d[0][2] - d[1][2]) / 2
y = (d[0][1] + d[1][2] - d[0][2]) / 2
z = (d[0][2] + d[1][2] - d[0][1]) / 2
newick = f"({names[0]}:{x},{names[1]}:{y},{names[2]}:{z});"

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
