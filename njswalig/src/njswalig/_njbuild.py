"""njbuild: aligned FASTA -> K80 (or JC69 / p) distances -> rooted neighbour-joining tree with bootstrap support.

The Python counterpart of the usual ape recipe in R:

    aln  <- read.dna("aln.fasta", format = "fasta")
    tree <- root(nj(dist.dna(aln, model = "K80")), outgroup = ..., resolve.root = TRUE)
    bs   <- boot.phylo(tree, aln, function(x) root(nj(dist.dna(x, model = "K80")), ...), B = 1000)
    plot(tree); nodelabels(bs); add.scale.bar()

Needs Biopython and matplotlib (``pip install "njswalig[tree]"``).
"""
import io
import math

import numpy as np
from Bio import Phylo, SeqIO
from Bio.Phylo.BaseTree import Clade
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

_MODELS = {"K80": "K80", "80": "K80", "K2P": "K80",
           "JC69": "JC69", "69": "JC69", "JC": "JC69",
           "P": "p", "RAW": "p"}
_PURINES = set("AG")


class NJResult:
    """What :func:`njbuild` returns.

    - ``tree``: the rooted NJ tree (``Bio.Phylo`` tree); each internal clade's ``confidence`` is its
      bootstrap support in percent.
    - ``distances``: the distance matrix (Biopython ``DistanceMatrix``).
    - ``names``, ``model``, ``replicates`` (asked for), ``used`` (replicates that worked), ``skipped``,
      ``sites`` (alignment columns used), ``rooted_at``.
    - ``support``: {frozenset of taxa on one side of a split: percent of replicates containing it}.
    """

    def __init__(self, tree, distances, names, model, replicates, used, sites, total_sites, rooted_at, support, skipped):
        self.tree, self.distances, self.names, self.model = tree, distances, names, model
        self.replicates, self.used, self.sites, self.total_sites = replicates, used, sites, total_sites
        self.rooted_at, self.support, self.skipped = rooted_at, support, skipped

    def __str__(self):
        lines = [f"Neighbour-joining tree: {self.model} distances, {self.replicates} bootstrap replicates, "
                 f"rooted {self.rooted_at}",
                 f"{len(self.names)} sequences, {self.sites} of {self.total_sites} alignment columns used "
                 f"(columns with a gap or ambiguous base in any sequence are left out)"]
        if self.skipped:
            lines.append(f"({self.skipped} replicates skipped because some distance was too large for {self.model}; "
                         f"support is out of the {self.used} that worked)")
        lines += ["", f"{self.model} distance matrix:", _matrix_text(self.distances), "",
                  "Tree (Newick, bootstrap % after each group):", _newick(self.tree)]
        return "\n".join(lines)

    def show(self, file=None):
        """Print the summary and draw the tree with bootstrap values and a scale bar.
        ``file="tree.png"`` saves the picture instead of opening a window."""
        import matplotlib.pyplot as plt
        print(self)
        fig, ax = plt.subplots(figsize=(8, 0.45 * len(self.names) + 1.6))
        Phylo.draw(self.tree, axes=ax, do_show=False, show_confidence=True)
        _scale_bar(ax, self.tree, len(self.names))
        ax.set_title(f"NJ tree ({self.model}), bootstrap % from {self.replicates} replicates")
        fig.tight_layout()
        if file:
            fig.savefig(file, dpi=200)
            plt.close(fig)
        else:
            plt.show()

    def __repr__(self):
        return f"<NJResult {self.model} {len(self.names)} taxa, {self.replicates} replicates>"


def njbuild(fasta, model="K80", replicates=1000, outgroup=None, seed=None):
    """Build a rooted neighbour-joining tree with bootstrap support from an aligned FASTA file.

    ``model``: ``"K80"`` (Kimura 2-parameter; ``80`` also works), ``"JC69"`` (``69``) or ``"p"``
    (proportion of differing sites). ``replicates``: number of bootstrap replicates (0 for none).
    ``outgroup``: name (or list of names) of the outgroup to root on; without one the tree is rooted at
    its midpoint. ``seed``: makes the bootstrap repeatable. Returns an :class:`NJResult`; call ``.show()``.
    """
    key = str(model).upper()
    if key not in _MODELS:
        raise ValueError(f"model must be 'K80' (or 80), 'JC69' (or 69) or 'p'; got {model!r}")
    model = _MODELS[key]
    if isinstance(replicates, bool) or not isinstance(replicates, int) or replicates < 0:
        raise ValueError(f"replicates must be a whole number >= 0, got {replicates!r}")

    names, seqs = _read_fasta(fasta)
    total = len(seqs[0])
    columns = [i for i in range(len(seqs[0])) if all(s[i] in "ACGT" for s in seqs)]
    if not columns:
        raise ValueError("no alignment column is free of gaps and ambiguous bases in every sequence")
    seqs = [[s[i] for i in columns] for s in seqs]

    pairs = [(i, j) for i in range(len(names)) for j in range(i)]
    ts, tv = _differences(seqs, pairs)                 # per pair, per column: transition? transversion?
    dist = _distances(ts.mean(axis=1), tv.mean(axis=1), model)
    if np.isnan(dist).any():
        i, j = pairs[int(np.flatnonzero(np.isnan(dist))[0])]
        raise ValueError(f"{names[i]} and {names[j]} are too different for the {model} model "
                         "(the formula takes the log of a number <= 0)")
    tree = _nj(names, pairs, dist)

    counts, done, skipped = {}, 0, 0
    rng = np.random.default_rng(seed)
    for _ in range(replicates):
        cols = rng.integers(0, len(columns), len(columns))
        d = _distances(ts[:, cols].mean(axis=1), tv[:, cols].mean(axis=1), model)
        if np.isnan(d).any():
            skipped += 1
            continue
        for split in _splits(_nj(names, pairs, d), names):
            counts[split] = counts.get(split, 0) + 1
        done += 1

    rooted_at = _root(tree, outgroup)
    support = {}
    for clade in tree.get_nonterminals():
        clade.name = None                              # drop Biopython's "Inner1"... labels
        split = _split_of(clade, names)
        if split is not None and done:
            clade.confidence = support[split] = round(100 * counts.get(split, 0) / done)
    dm = DistanceMatrix(names, [[_lookup(dist, pairs, i, j) for j in range(i)] + [0.0] for i in range(len(names))])
    return NJResult(tree, dm, names, model, replicates, done, len(columns), total, rooted_at, support, skipped)


# ---------------------------------------------------------------- helpers

def _read_fasta(fasta):
    records = list(SeqIO.parse(fasta, "fasta"))
    if len(records) < 3:
        raise ValueError(f"need at least 3 sequences, found {len(records)} in {fasta!r}")
    names = [r.id for r in records]
    if len(set(names)) != len(names):
        raise ValueError("sequence names in the FASTA file must be unique")
    seqs = [str(r.seq).upper().replace("U", "T") for r in records]
    if len({len(s) for s in seqs}) > 1:
        raise ValueError(f"the sequences must be aligned (all the same length); got lengths {[len(s) for s in seqs]}")
    return names, seqs


def _differences(seqs, pairs):
    """Two boolean arrays (pairs x columns): is the column a transition / a transversion for that pair."""
    arr = np.array(seqs)
    purine = np.isin(arr, list(_PURINES))
    ts = np.array([(arr[i] != arr[j]) & (purine[i] == purine[j]) for i, j in pairs])
    tv = np.array([purine[i] != purine[j] for i, j in pairs])
    return ts, tv


def _distances(P, Q, model):
    """Distance for every pair from the proportions of transitions P and transversions Q (nan if undefined)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        if model == "K80":
            d = -0.5 * np.log(1 - 2 * P - Q) - 0.25 * np.log(1 - 2 * Q)
        elif model == "JC69":
            d = -0.75 * np.log(1 - 4 / 3 * (P + Q))
        else:
            d = P + Q
    d = np.where(np.isfinite(d), d, np.nan)
    return d + 0.0                                     # -0.0 -> 0.0


def _lookup(dist, pairs, i, j):
    return float(dist[pairs.index((i, j))])


def _nj(names, pairs, dist):
    lower = [[float(dist[pairs.index((i, j))]) for j in range(i)] + [0.0] for i in range(len(names))]
    return DistanceTreeConstructor().nj(DistanceMatrix(list(names), lower))


def _split_of(clade, names):
    """The split a clade defines, as the side without names[0]; None for trivial splits."""
    side = {c.name for c in clade.get_terminals()}
    if names[0] in side:
        side = set(names) - side
    if len(side) < 2 or len(side) > len(names) - 2:
        return None
    return frozenset(side)


def _splits(tree, names):
    return {s for s in (_split_of(c, names) for c in tree.get_nonterminals()) if s is not None}


def _root(tree, outgroup):
    """Root the (unrooted) NJ tree in place: at an outgroup, or at the midpoint of the longest path."""
    nb = _neighbours(tree)
    tips = [c for c in tree.get_terminals()]
    if outgroup is None:
        a, b = max(((x, y) for i, x in enumerate(tips) for y in tips[:i]), key=lambda p: _dist(nb, *p))
        path = _path(nb, a, b)                         # [(node, next node, branch length), ...] from a to b
        half, walked = _dist(nb, a, b) / 2, 0.0
        for u, v, length in path:
            if walked + length >= half:
                _reroot(tree, nb, u, v, length, half - walked)
                return "at the midpoint"
            walked += length
    group = {outgroup} if isinstance(outgroup, str) else set(outgroup)
    known = {t.name for t in tips}
    if group - known:
        raise ValueError(f"outgroup {sorted(group - known)} not found; the sequences are {sorted(known)}")
    if group == known:
        raise ValueError("the outgroup cannot be every sequence")
    for u in nb:
        for v, length in nb[u]:
            if _tips_beyond(nb, v, u) == group:        # this branch separates the outgroup from the rest
                _reroot(tree, nb, u, v, length, length / 2)
                return f"on the outgroup {', '.join(sorted(group))}"
    raise ValueError(f"the outgroup {sorted(group)} does not form one group in this tree")


def _neighbours(tree):
    """The tree as an undirected network: {clade: [(neighbouring clade, branch length), ...]}."""
    nb = {}
    for parent in tree.find_clades():
        nb.setdefault(parent, [])
        for child in parent.clades:
            length = child.branch_length or 0.0
            nb[parent].append((child, length))
            nb.setdefault(child, []).append((parent, length))
    return nb


def _path(nb, a, b):
    """Branches from tip a to tip b, as (from, to, length)."""
    came_from, todo = {a: None}, [a]
    while todo:
        u = todo.pop()
        for v, length in nb[u]:
            if v not in came_from:
                came_from[v] = (u, length)
                todo.append(v)
    path, node = [], b
    while came_from[node] is not None:
        u, length = came_from[node]
        path.append((u, node, length))
        node = u
    return path[::-1]


def _dist(nb, a, b):
    return sum(length for _, _, length in _path(nb, a, b))


def _tips_beyond(nb, v, u):
    """Names of the tips reached from v without going back through u."""
    names, todo, seen = set(), [(v, u)], {u}
    while todo:
        node, back = todo.pop()
        seen.add(node)
        if not node.clades and node.name is not None and len(nb[node]) == 1:
            names.add(node.name)
        todo += [(w, node) for w, _ in nb[node] if w not in seen]
    return names


def _reroot(tree, nb, u, v, length, offset):
    """Put the root on the branch u-v, `offset` away from u, and rebuild the tree below it."""
    def build(node, back, branch_length):
        kids = [build(w, node, l) for w, l in nb[node] if w is not back]
        return Clade(branch_length=branch_length, name=node.name if not kids else None, clades=kids)
    tree.root = Clade(clades=[build(u, v, offset), build(v, u, length - offset)])
    tree.rooted = True


def _scale_bar(ax, tree, n):
    """Replace the x axis with a scale bar of a round length, under the tree."""
    depth = max(tree.distance(t) for t in tree.get_terminals()) or 1.0
    raw = depth / 5
    step = 10 ** math.floor(math.log10(raw))
    length = min((m * step for m in (1, 2, 5, 10)), key=lambda v: abs(v - raw))
    y = n + 0.6
    ax.plot([0, length], [y, y], color="black", linewidth=2)
    ax.text(length / 2, y + 0.15, f"{length:g}", ha="center", va="top")
    ax.set_ylim(n + 1.0, 0.2)
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.set_xticks([])
    ax.set_yticks([])
    for side in ("top", "right", "left", "bottom"):
        ax.spines[side].set_visible(False)


def _newick(tree):
    out = io.StringIO()
    Phylo.write(tree, out, "newick", format_branch_length="%1.4f", format_confidence="%d")
    return out.getvalue().strip()


def _matrix_text(dm):
    w = max(len(n) for n in dm.names)
    head = " " * (w + 2) + " ".join(f"{n:>8}" for n in dm.names)
    rows = [f"{a:<{w}}  " + " ".join(f"{dm[a, b]:8.4f}" for b in dm.names) for a in dm.names]
    return "\n".join([head] + rows)
