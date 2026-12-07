"""njalign -- a neighbour-joining tree from an aligned FASTA file in one call.

    from njalign import njbuild

    result = njbuild("aln.fasta", 80, 1000)     # K80 distances ("K80" works too), 1000 bootstrap replicates
    result.show()                               # prints the distance matrix, draws the rooted tree

It reads the alignment, computes K80 (Kimura 2-parameter) distances, builds the NJ tree, roots it
(``outgroup="name"``, or at the midpoint), puts bootstrap support on every group and draws the tree with
a scale bar. This is ``njswalig.njbuild``; installing njalign brings everything it needs.
"""

from njswalig import njbuild

__all__ = ["njbuild"]
__version__ = "0.1.0"
