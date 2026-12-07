# njalign

A neighbour-joining tree from an aligned FASTA file in one call: K80 distances, rooting, bootstrap support
and a plot with a scale bar.

```bash
pip install njalign
```

```python
from njalign import njbuild

result = njbuild("aln.fasta", 80, 1000)     # model K80 (also "K80"), 1000 bootstrap replicates
result.show()                               # prints the distance matrix, draws the tree
```

This is the Python version of the usual R/ape recipe (`read.dna`, `dist.dna(model = "K80")`, `nj`, `root`,
`boot.phylo`, `plot` + `nodelabels` + `add.scale.bar`).

## Options

`njbuild(fasta, model="K80", replicates=1000, outgroup=None, seed=None)`

- `model`: `"K80"` / `80` (Kimura 2-parameter), `"JC69"` / `69` (Jukes–Cantor) or `"p"` (proportion of
  differing sites). "K80" is the model's name (Kimura, 1980), not a number you tune.
- `replicates`: bootstrap replicates (alignment columns resampled with replacement); `0` for none.
- `outgroup`: a sequence name or list of names to root on; without one the tree is rooted at its midpoint.
- `seed`: makes the bootstrap repeatable.

`result.show(file="tree.png")` saves the picture instead of opening a window. `result.tree` is a Biopython
tree (each group's `confidence` is its bootstrap %), `result.distances` the distance matrix, and
`result.support` the bootstrap % of every group.

## Details

- **Columns** with a gap or an ambiguous base (N, R, Y, …) in any sequence are left out of every distance,
  like `dist.dna`'s default.
- **K80:** `d = −½ ln(1 − 2P − Q) − ¼ ln(1 − 2Q)`, with P the proportion of transitions (A↔G, C↔T) and
  Q of transversions. If two sequences are too different for the formula, `njbuild` says which; a bootstrap
  replicate where that happens is skipped and counted in the summary.
- **Bootstrap %** is the share of replicate trees that contain the same group (split), shown on the branch
  leading to that group.

njalign is a front door to [njswalig](https://pypi.org/project/njswalig/) (`from njswalig import njbuild`
is the same function). MIT licensed.
