"""fitchtree -- Fitch-Margoliash distance trees for Biopython.

Builds a phylogenetic tree from a distance matrix with the Fitch-Margoliash
(1967) sequential clustering method, as taught in most bioinformatics courses:

1. join the closest pair of clusters A and B;
2. treat every other taxon as one composite group R and use the three-point
   formulas  a = (AB + AR - BR) / 2,  b = AB - a  for the branches to A and B;
3. subtract the average depth already inside A and B, merge, and repeat;
4. finish by joining the last three clusters at a single node (unrooted tree).

By default the distance from a new cluster to the others is the simple average of its two halves
(divide by 2), and "everything else" R is the simple average over the remaining clusters, as in most
course notes. ``average="taxa"`` instead averages over the member taxa (the behaviour of version 0.1).

    >>> from fitchtree import fitch_margoliash
    >>> tree = fitch_margoliash.fullmat([[0, 22, 39, 39],
    ...                                  [22, 0, 41, 41],
    ...                                  [39, 41, 0, 18],
    ...                                  [39, 41, 18, 0]], names=["A", "B", "C", "D"])
    >>> print(tree.format("newick").strip())
    (A:10,B:12,(C:9,D:9):20):0;
    >>> tree = fitch_margoliash.sequences(["ACGTACGTAC", "ACGTACGTTC", "ACGAACGATC", "TCGAACCATC"])
    >>> sorted(c.name for c in tree.get_terminals())
    ['Seq1', 'Seq2', 'Seq3', 'Seq4']
"""

from Bio.Phylo.BaseTree import Clade, Tree
from Bio.Phylo.TreeConstruction import DistanceMatrix

__all__ = ["fitch_margoliash", "FitchMargoliash", "percent_standard_deviation"]
__version__ = "0.2.0"


def _to_distance_matrix(distances, names=None):
    """Accept a Biopython DistanceMatrix or a square matrix (list of lists / NumPy array)."""
    if isinstance(distances, DistanceMatrix):
        return distances
    rows = [[float(x) for x in row] for row in distances]
    n = len(rows)
    names = list(names) if names is not None else [f"Seq{i + 1}" for i in range(n)]
    if any(len(row) != n for row in rows):
        raise ValueError("distance matrix must be square")
    if len(names) != n or len(set(names)) != n:
        raise ValueError(f"need {n} unique names, got {names!r}")
    for i in range(n):
        for j in range(i):
            if abs(rows[i][j] - rows[j][i]) > 1e-9:
                raise ValueError(f"distance matrix is not symmetric at ({names[i]}, {names[j]})")
    return DistanceMatrix(names, [row[:i + 1] for i, row in enumerate(rows)])


class FitchMargoliash:
    """``fitch_margoliash`` itself. Three ways to call it, all returning a ``Bio.Phylo`` tree:

    - ``fitch_margoliash.sequences(seqs)``: aligned sequences (same length); the distance between two
      sequences is the number of positions where they differ.
    - ``fitch_margoliash.fullmat(matrix)``: a full square distance matrix (list of lists or NumPy array).
    - ``fitch_margoliash(distances)``: a Biopython ``DistanceMatrix`` or a square matrix (as in 0.1).

    Each takes ``names`` (default Seq1, Seq2, ...) and ``average``: ``"simple"`` (default: the new
    cluster's distance is the plain average of its two halves) or ``"taxa"`` (average over member taxa).
    The tree is unrooted. Branch lengths can be negative when the distances are far from tree-like;
    that is a property of the method.
    """

    def sequences(self, seqs, names=None, average="simple"):
        if isinstance(seqs, str) or not all(isinstance(s, str) for s in seqs):
            raise ValueError("seqs must be a list of aligned sequences (strings)")
        seqs = [s.strip().upper() for s in seqs]
        if len({len(s) for s in seqs}) > 1:
            raise ValueError(f"sequences must be aligned (all the same length); got lengths {[len(s) for s in seqs]}")
        matrix = [[sum(x != y for x, y in zip(s, t)) for t in seqs] for s in seqs]
        return self.fullmat(matrix, names, average)

    def fullmat(self, matrix, names=None, average="simple"):
        if isinstance(matrix, DistanceMatrix):
            raise ValueError("fullmat takes a square list of lists; pass a DistanceMatrix to fitch_margoliash(...)")
        return _fitch_margoliash(_to_distance_matrix(matrix, names), average)

    def __call__(self, distances, names=None, average="simple"):
        return _fitch_margoliash(_to_distance_matrix(distances, names), average)

    def __repr__(self):
        return "<fitch_margoliash: .sequences(seqs), .fullmat(matrix) or fitch_margoliash(distances)>"


fitch_margoliash = FitchMargoliash()


def _fitch_margoliash(dm, average):
    if average not in ("simple", "taxa"):
        raise ValueError(f"average must be 'simple' or 'taxa', got {average!r}")
    if len(dm.names) < 2:
        raise ValueError("need at least 2 taxa")
    if any(dm[i, j] < 0 for i in dm.names for j in dm.names):
        raise ValueError("distances must be non-negative")

    # each cluster: a key -> [Clade, number of taxa, average depth from its node to its taxa]
    clusters = {name: [Clade(name=name), 1, 0.0] for name in dm.names}
    dist = {a: {b: dm[a, b] for b in dm.names if b != a} for a in dm.names}   # average cluster distances

    def size(k):                                       # how much a cluster counts in an average
        return clusters[k][1] if average == "taxa" else 1

    def dist_to_rest(k, exclude):
        """Average distance from cluster k to every cluster outside k and `exclude`."""
        others = [x for x in clusters if x not in (k, exclude)]
        return sum(size(x) * dist[k][x] for x in others) / sum(size(x) for x in others)

    if len(clusters) == 2:
        a, b = dm.names
        for k in (a, b):
            clusters[k][0].branch_length = dm[a, b] / 2
        return _tree([clusters[a][0], clusters[b][0]])

    next_id = 0
    while len(clusters) > 3:
        keys = list(clusters)
        A, B = min(((x, y) for i, x in enumerate(keys) for y in keys[i + 1:]), key=lambda p: dist[p[0]][p[1]])
        dAB, dAR, dBR = dist[A][B], dist_to_rest(A, B), dist_to_rest(B, A)
        a = (dAB + dAR - dBR) / 2                      # node -> taxa of A (average)
        b = dAB - a                                    # node -> taxa of B (average)
        wa, wb = size(A), size(B)
        (ca, na, ha), (cb, nb, hb) = clusters.pop(A), clusters.pop(B)
        ca.branch_length, cb.branch_length = _clean(a - ha), _clean(b - hb)
        AB = f"_node{next_id}"
        next_id += 1
        dist[AB] = {}
        for x in clusters:                             # simple: (dA + dB) / 2 · taxa: weighted by taxa
            dist[AB][x] = dist[x][AB] = (wa * dist[A][x] + wb * dist[B][x]) / (wa + wb)
        for x in clusters:
            del dist[x][A], dist[x][B]
        del dist[A], dist[B]
        clusters[AB] = [Clade(clades=[ca, cb]), na + nb, (wa * a + wb * b) / (wa + wb)]

    A, B, C = clusters                                 # last three meet at one node
    for x, y, z in ((A, B, C), (B, A, C), (C, A, B)):
        clade, _, depth = clusters[x]
        clade.branch_length = _clean((dist[x][y] + dist[x][z] - dist[y][z]) / 2 - depth)
    return _tree([clusters[k][0] for k in (A, B, C)])


def percent_standard_deviation(tree, distances, names=None):
    """Fitch & Margoliash's goodness of fit (lower is better; 0 = tree fits exactly).

    PSD = 100 * sqrt( mean over pairs of ((observed - tree) / observed)^2 ).
    Pairs with an observed distance of 0 are skipped.
    """
    dm = _to_distance_matrix(distances, names)
    terms = [((dm[x, y] - tree.distance(x, y)) / dm[x, y]) ** 2
             for i, x in enumerate(dm.names) for y in dm.names[:i] if dm[x, y] != 0]
    return 100 * (sum(terms) / len(terms)) ** 0.5 if terms else 0.0


def _clean(x):
    """Drop floating-point noise like 2.8e-17."""
    return round(x, 12) + 0.0


def _tree(children):
    return Tree(root=Clade(clades=children), rooted=False)
