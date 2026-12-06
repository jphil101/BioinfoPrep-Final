# Hybrid Fitch-Margoliash: clustering by hand, then Biopython draws the tree.

# ---------------------------------------------------------------- Part 1: by hand
names = ["A", "B", "C", "D"]
d = [[0,  22, 39, 39],
     [22,  0, 41, 41],
     [39, 41,  0, 18],
     [39, 41, 18,  0]]

height = [0] * len(names)                      # how high each node sits above its taxa (on average)

while len(names) > 3:
    n = len(names)

    # 0. find the smallest distance: pair (a, b) to club
    a, b = 0, 1
    for i in range(n):
        for j in range(i+1, n):
            if d[i][j] < d[a][b]:
                a, b = i, j

    # 1. distance of each component to the Remaining (average over the others)
    others = [k for k in range(n) if k != a and k != b]
    dAR = sum(d[a][k] for k in others) / len(others)
    dBR = sum(d[b][k] for k in others) / len(others)

    # 2. branch lengths: 3-point formula
    ha = (d[a][b] + dAR - dBR) / 2
    hb = (d[a][b] + dBR - dAR) / 2

    # 5. a branch into a merged group: subtract the length already inside it
    la = ha - height[a]
    lb = hb - height[b]

    #    join a and b (stored in a)
    names[a] = f"({names[a]}:{la},{names[b]}:{lb})"
    height[a] = (ha + hb) / 2

    # 3. distance from the others: simple average, denominator 2 (stored in row/column a)
    for k in range(n):
        if k != a and k != b:
            d[a][k] = (d[a][k] + d[b][k]) / 2
            d[k][a] = d[a][k]

    # 4. new matrix: remove b, then repeat 0-3 until n = 3
    del names[b], height[b], d[b]
    for row in d:
        del row[b]

# the last three meet at one node (3-point formula, minus the height already inside each)
x = (d[0][1] + d[0][2] - d[1][2]) / 2 - height[0]
y = (d[0][1] + d[1][2] - d[0][2]) / 2 - height[1]
z = (d[0][2] + d[1][2] - d[0][1]) / 2 - height[2]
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
