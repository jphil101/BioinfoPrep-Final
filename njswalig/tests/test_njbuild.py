"""Tests for njbuild: aligned FASTA -> K80 / JC69 / p distances -> rooted NJ tree with bootstrap support."""
import math
import os
import random
from itertools import combinations

os.environ.setdefault("MPLBACKEND", "Agg")

import numpy as np
import pytest
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

import njswalig
from njswalig import njalign, njbuild, swalign


def write_fasta(path, seqs):
    path.write_text("".join(f">{name}\n{seq}\n" for name, seq in seqs.items()))
    return str(path)


def simulate(seed=1, length=400):
    """Sequences evolved along ((A,B),(C,D)),E with transitions twice as likely as transversions."""
    rng = random.Random(seed)
    root = [rng.choice("ACGT") for _ in range(length)]

    def mutate(seq, rate):
        out = []
        for b in seq:
            if rng.random() < rate:
                ts = {"A": "G", "G": "A", "C": "T", "T": "C"}[b]
                b = ts if rng.random() < 0.67 else rng.choice([x for x in "ACGT" if x not in (b, ts)])
            out.append(b)
        return out

    ab, cd = mutate(root, .08), mutate(root, .08)
    seqs = {"A": mutate(ab, .04), "B": mutate(ab, .05), "C": mutate(cd, .04), "D": mutate(cd, .06), "E": mutate(root, .25)}
    return {k: "".join(v) for k, v in seqs.items()}


def k80(a, b):
    """K80 written out by hand: P = transitions / L, Q = transversions / L."""
    purine = set("AG")
    sites = [(x, y) for x, y in zip(a, b) if x in "ACGT" and y in "ACGT"]
    P = sum(x != y and (x in purine) == (y in purine) for x, y in sites) / len(sites)
    Q = sum((x in purine) != (y in purine) for x, y in sites) / len(sites)
    if 1 - 2 * P - Q <= 0 or 1 - 2 * Q <= 0:
        return None                                                 # too divergent for K80
    return -0.5 * math.log(1 - 2 * P - Q) - 0.25 * math.log(1 - 2 * Q)


def splits(tree, names):
    out = set()
    for clade in tree.get_nonterminals():
        side = {c.name for c in clade.get_terminals()}
        if names[0] in side:
            side = set(names) - side
        if 2 <= len(side) <= len(names) - 2:
            out.add(frozenset(side))
    return out


# ---------------------------------------------------------------- distances

def test_k80_by_hand(tmp_path):
    # 10 sites: 1 transition (A<->G) and 1 transversion (C<->A) between x and y -> P = 0.1, Q = 0.1
    f = write_fasta(tmp_path / "a.fasta", {"x": "AACCGGTTAC", "y": "GACCGGTTAA", "z": "AACCGGTTAC"})
    r = njbuild(f, "K80", 0)
    assert r.distances["x", "y"] == pytest.approx(-0.5 * math.log(0.7) - 0.25 * math.log(0.8))
    assert r.distances["x", "z"] == 0


@pytest.mark.parametrize("model,expected", [("JC69", -0.75 * math.log(1 - 4 / 3 * 0.2)), ("p", 0.2), (69, -0.75 * math.log(1 - 4 / 3 * 0.2))])
def test_other_models(tmp_path, model, expected):
    f = write_fasta(tmp_path / "a.fasta", {"x": "AACCGGTTAC", "y": "GACCGGTTAA", "z": "AACCGGTTAC"})
    assert njbuild(f, model, 0).distances["x", "y"] == pytest.approx(expected)


@pytest.mark.parametrize("model", ["K80", "k80", 80, "80", "K2P"])
def test_k80_spellings(tmp_path, model):
    f = write_fasta(tmp_path / "a.fasta", simulate())
    assert njbuild(f, model, 0).model == "K80"


def test_k80_matches_formula_on_every_pair(tmp_path):
    seqs = simulate(seed=3)
    r = njbuild(write_fasta(tmp_path / "a.fasta", seqs), "K80", 0)
    for a, b in combinations(seqs, 2):
        assert r.distances[a, b] == pytest.approx(k80(seqs[a], seqs[b]))


def test_columns_with_gaps_or_ambiguity_dropped_everywhere(tmp_path):
    seqs = {"x": "ACGT-A", "y": "ACGTTN", "z": "ACGAAA"}
    r = njbuild(write_fasta(tmp_path / "a.fasta", seqs), "p", 0)
    assert (r.sites, r.total_sites) == (4, 6)                     # columns 5 and 6 go for every pair
    assert r.distances["x", "z"] == pytest.approx(1 / 4)


def test_lowercase_and_rna(tmp_path):
    a = njbuild(write_fasta(tmp_path / "a.fasta", {"x": "acgu", "y": "ACGT", "z": "AGGT"}), "p", 0)
    assert a.distances["x", "y"] == 0


# ---------------------------------------------------------------- tree, rooting, bootstrap

def test_nj_tree_matches_biopython(tmp_path):
    seqs = simulate(seed=5)
    r = njbuild(write_fasta(tmp_path / "a.fasta", seqs), "K80", 0)
    names = list(seqs)
    dm = DistanceMatrix(names, [[k80(seqs[a], seqs[b]) for b in names[:i]] + [0] for i, a in enumerate(names)])
    bio = DistanceTreeConstructor().nj(dm)
    for a, b in combinations(names, 2):
        assert r.tree.distance(a, b) == pytest.approx(bio.distance(a, b))


def test_true_groups_get_full_support(tmp_path):
    r = njbuild(write_fasta(tmp_path / "a.fasta", simulate()), "K80", 300, seed=1)
    # a group is stored as the side of the split without the first sequence (A): {A,B} | {C,D,E} -> {C,D,E}
    assert r.support[frozenset("CDE")] == 100 and r.support[frozenset("CD")] == 100


def test_bootstrap_matches_an_independent_implementation(tmp_path):
    """Same random column draws, everything else redone here from scratch."""
    seqs = simulate(seed=9, length=60)                              # short: support well below 100 somewhere
    names = list(seqs)
    r = njbuild(write_fasta(tmp_path / "a.fasta", seqs), "K80", 200, seed=42)
    rng = np.random.default_rng(42)
    L = len(seqs["A"])
    counts, done = {}, 0
    for _ in range(200):
        cols = rng.integers(0, L, L)
        boot = {n: "".join(seqs[n][c] for c in cols) for n in names}
        rows = [[k80(boot[a], boot[b]) for b in names[:i]] for i, a in enumerate(names)]
        if any(v is None for row in rows for v in row):
            continue                                                # too divergent: skipped, like njbuild
        dm = DistanceMatrix(names, [row + [0] for row in rows])
        for s in splits(DistanceTreeConstructor().nj(dm), names):
            counts[s] = counts.get(s, 0) + 1
        done += 1
    expected = {s: round(100 * counts.get(s, 0) / done) for s in splits(r.tree, names)}
    assert (r.replicates, r.used, r.skipped) == (200, done, 200 - done)
    assert r.support == expected


def test_support_shown_on_internal_branches_only(tmp_path):
    r = njbuild(write_fasta(tmp_path / "a.fasta", simulate()), "K80", 50, seed=2)
    assert all(c.confidence is None for c in r.tree.get_terminals())
    assert all(c.name is None for c in r.tree.get_nonterminals())
    assert sorted(c.confidence for c in r.tree.get_nonterminals() if c.confidence is not None) == sorted(r.support.values())


def test_seed_makes_it_repeatable(tmp_path):
    f = write_fasta(tmp_path / "a.fasta", simulate(seed=9, length=60))
    assert njbuild(f, "K80", 100, seed=7).support == njbuild(f, "K80", 100, seed=7).support


def test_no_bootstrap(tmp_path):
    r = njbuild(write_fasta(tmp_path / "a.fasta", simulate()), "K80", 0)
    assert r.replicates == r.used == 0 and r.support == {}


def test_outgroup_root(tmp_path):
    r = njbuild(write_fasta(tmp_path / "a.fasta", simulate()), "K80", 0, outgroup="E")
    assert "E" in {c.name for c in r.tree.root.clades}
    r = njbuild(write_fasta(tmp_path / "b.fasta", simulate()), "K80", 0, outgroup=["C", "D"])
    assert any({t.name for t in c.get_terminals()} == {"C", "D"} for c in r.tree.root.clades)


def test_outgroup_not_a_group(tmp_path):
    with pytest.raises(ValueError, match="does not form one group"):
        njbuild(write_fasta(tmp_path / "a.fasta", simulate()), "K80", 0, outgroup=["A", "C"])


@pytest.mark.parametrize("seed", range(6))
def test_midpoint_root_random(tmp_path, seed):
    seqs = simulate(seed=seed + 20)
    r = njbuild(write_fasta(tmp_path / "a.fasta", seqs), "K80", 0)
    names = list(seqs)
    longest = max(r.tree.distance(a, b) for a, b in combinations(names, 2))
    sides = [max(r.tree.distance(t) for t in c.get_terminals()) for c in r.tree.root.clades]
    assert len(sides) == 2 and sides[0] == pytest.approx(longest / 2) and sides[1] == pytest.approx(longest / 2)


def test_midpoint_root(tmp_path):
    r = njbuild(write_fasta(tmp_path / "a.fasta", simulate()), "K80", 0)
    left, right = r.tree.root.clades
    deepest = lambda clade: max(r.tree.distance(t) for t in clade.get_terminals())
    assert deepest(left) == pytest.approx(deepest(right))         # the longest path is cut in half
    assert r.rooted_at == "at the midpoint"


# ---------------------------------------------------------------- output

def test_show_prints_and_draws(tmp_path, capsys):
    r = njbuild(write_fasta(tmp_path / "a.fasta", simulate()), 80, 100, seed=1)
    png = tmp_path / "tree.png"
    r.show(file=str(png))
    out = capsys.readouterr().out
    assert "K80 distances, 100 bootstrap replicates, rooted at the midpoint" in out
    assert "K80 distance matrix:" in out and "Tree (Newick" in out and "100:" in out
    assert png.exists() and png.stat().st_size > 10_000


# ---------------------------------------------------------------- errors

def test_errors(tmp_path):
    good = write_fasta(tmp_path / "a.fasta", simulate())
    with pytest.raises(ValueError, match="aligned"):
        njbuild(write_fasta(tmp_path / "b.fasta", {"x": "ACGT", "y": "ACG", "z": "ACGT"}))
    with pytest.raises(ValueError, match="at least 3"):
        njbuild(write_fasta(tmp_path / "c.fasta", {"x": "ACGT", "y": "ACGA"}))
    with pytest.raises(ValueError, match="model"):
        njbuild(good, "HKY", 10)
    with pytest.raises(ValueError, match="replicates"):
        njbuild(good, "K80", -1)
    with pytest.raises(ValueError, match="outgroup"):
        njbuild(good, "K80", 0, outgroup="Z")
    with pytest.raises(ValueError, match="too different"):
        njbuild(write_fasta(tmp_path / "d.fasta", {"x": "AAAA", "y": "CCCC", "z": "AAAA"}), "K80", 0)
    with pytest.raises(ValueError, match="no alignment column"):
        njbuild(write_fasta(tmp_path / "e.fasta", {"x": "A-", "y": "-C", "z": "AC"}))


@pytest.mark.parametrize("outgroup", [None, "E", "A", ["C", "D"], ["A", "B"]])
@pytest.mark.parametrize("seed", range(4))
def test_rooting_never_changes_distances(tmp_path, outgroup, seed):
    seqs = simulate(seed=seed + 40)
    r = njbuild(write_fasta(tmp_path / "a.fasta", seqs), "K80", 0, outgroup=outgroup)
    names = list(seqs)
    dm = DistanceMatrix(names, [[k80(seqs[a], seqs[b]) for b in names[:i]] + [0] for i, a in enumerate(names)])
    bio = DistanceTreeConstructor().nj(dm)
    for a, b in combinations(names, 2):
        assert r.tree.distance(a, b) == pytest.approx(bio.distance(a, b))
    assert len(r.tree.root.clades) == 2


def test_skipped_replicates_reported(tmp_path, capsys):
    seqs = {"A": "ACGTACGTACGTACGTACGT", "B": "ACGTACGTACGTACGTACGA", "C": "ACGAACGTTCGTACGAACGT",
            "D": "ACGAACGTTCGTACGAACCT", "E": "TCGATCGTTGGTACCAACCA"}               # short and E very different
    r = njbuild(write_fasta(tmp_path / "a.fasta", seqs), "K80", 1000, seed=0)
    assert r.replicates == 1000 and r.used + r.skipped == 1000 and r.skipped > 0
    r.show(file=str(tmp_path / "t.png"))
    out = capsys.readouterr().out
    assert "1000 bootstrap replicates" in out and f"support is out of the {r.used} that worked" in out


# ---------------------------------------------------------------- njalign(...) as a shortcut (0.3.1)

def test_three_ways_give_the_same_tree(tmp_path):
    f = write_fasta(tmp_path / "a.fasta", simulate(seed=9, length=80))
    results = [njbuild(f, 80, 200, seed=3), njswalig.njbuild(f, 80, 200, seed=3),
               njswalig.njalign(f, 80, 200, seed=3), njalign(f, 80, 200, seed=3)]
    for r in results[1:]:
        assert r.support == results[0].support
        assert r.tree.format("newick") == results[0].tree.format("newick")
        assert str(r) == str(results[0])


def test_njalign_shortcut_defaults_and_show(tmp_path, capsys):
    r = njalign(write_fasta(tmp_path / "a.fasta", simulate()))
    assert (r.model, r.replicates) == ("K80", 1000)
    r.show(file=str(tmp_path / "t.png"))
    assert "K80 distances, 1000 bootstrap replicates" in capsys.readouterr().out


def test_aligner_still_aligns():
    (pair,) = njalign.sequences(["GATTACA", "GCATGCU"], [1, -1, -1])
    assert pair.score == 0


def test_swalign_is_not_callable(tmp_path):
    with pytest.raises(TypeError, match="njbuild"):
        swalign(write_fasta(tmp_path / "a.fasta", simulate()), 80, 10)
