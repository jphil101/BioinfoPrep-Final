# fitchtree

Fitch–Margoliash distance trees for [Biopython](https://biopython.org).

Biopython builds UPGMA and neighbour-joining trees (`DistanceTreeConstructor`), but has no
Fitch–Margoliash method. `fitchtree` adds one, returning an ordinary `Bio.Phylo` tree that you can
draw, print or save like any other.

```bash
pip install fitchtree
```

## Usage

```python
from Bio import Phylo
from fitchtree import fitch_margoliash

tree = fitch_margoliash.sequences(["ACGTACGTAC", "ACGTACGTTC", "ACGAACGATC", "TCGAACCATC"])   # aligned sequences
# or
tree = fitch_margoliash.fullmat([[0, 22, 39, 39],                                            # a full square matrix
                                 [22, 0, 41, 41],
                                 [39, 41, 0, 18],
                                 [39, 41, 18, 0]], names=["A", "B", "C", "D"])

print(tree.format("newick"))     # (A:10,B:12,(C:9,D:9):20):0;
Phylo.draw(tree, branch_labels=lambda c: c.branch_length and round(c.branch_length, 4))
```

- `fitch_margoliash.sequences(seqs)`: aligned sequences, all the same length. The distance between two
  sequences is the number of positions where they differ.
- `fitch_margoliash.fullmat(matrix)`: a full square distance matrix (list of lists or NumPy array).
- `fitch_margoliash(distances)`: a Biopython `DistanceMatrix` (e.g. from `DistanceCalculator`) or a square
  matrix, as in version 0.1.

All three take `names=[...]` (default `Seq1`, `Seq2`, …) and `average=` (see below).

`percent_standard_deviation(tree, distances, names=None)` gives Fitch & Margoliash's goodness-of-fit
score: 0 means the tree reproduces every distance exactly; lower is better.

## Method

This is the sequential clustering procedure from Fitch & Margoliash (1967), as presented in
textbooks such as Mount, *Bioinformatics: Sequence and Genome Analysis*:

1. Join the closest pair of clusters A and B.
2. Treat every other taxon as one group R and use the three-point formulas
   `a = (d(A,B) + d(A,R) − d(B,R)) / 2` and `b = d(A,B) − a` for the branches to A and B.
3. Subtract the average branch depth already inside A and B, merge them, and repeat.
4. Join the last three clusters at one central node (the tree is unrooted).

**Averaging** (`average=`):

- `"simple"` (the default since 0.2): the new cluster's distance to every other node is the plain average of its
  two halves, `(d(A,k) + d(B,k)) / 2`, and R's distance is the plain average over the remaining nodes. This is the
  method in most course notes.
- `"taxa"` (the only behaviour in 0.1): averages are taken over the member taxa, so a big cluster counts more.

The two agree on up to 4 taxa and can differ from 5 on. When the distances fit a
clock-like tree, the method recovers it exactly (topology and branch lengths). Like UPGMA, it
always joins the closest pair first, so when the two closest taxa are not true neighbours (very
unequal rates of change) the topology can be wrong; `percent_standard_deviation` will show a
poor fit. Use neighbour joining for such data.

Branch lengths can come out negative when the distances are far from tree-like; that is a
property of the method, not an error.

This package does **not** perform the weighted least-squares search over topologies used by
PHYLIP's `fitch` program; it builds one tree by the clustering procedure above.

## License

MIT
