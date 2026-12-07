# BioinfoPrep-Final

Hybrid scripts: the algorithm is done by hand in plain Python (Part 1), then a library finishes the job (Part 2).

| Script | Part 1 (by hand) | Part 2 (library) |
|---|---|---|
| `needleman_wunsch_hybrid.py` | global score matrix | `njswalig`: traceback matrix + every optimal alignment |
| `smith_waterman_hybrid.py` | local score matrix | `njswalig`: traceback matrix + every optimal alignment |
| `UPGMA_hybrid.py` | UPGMA (WPGMA, as taught) from a distance matrix | Biopython draws the tree |
| `NJ_hybrid.py` | neighbour joining (M matrix) from a distance matrix | Biopython draws the tree |
| `FitchMargoliash_hybrid.py` | Fitch–Margoliash (simple averages) from a distance matrix | Biopython draws the tree |
| `from_sequences/UPGMA_hybrid_seqs.py`, `NJ_hybrid_seqs.py`, `FitchMargoliash_hybrid_seqs.py` | the same, starting from **aligned sequences**: the distance matrix (number of differing positions) is built by hand first | Biopython draws the tree |
| `from_sequences/UPGMA_from_unaligned.py` | starts from **unaligned sequences**: `pyfamsa` aligns them (multiple alignment), then the distance matrix and UPGMA by hand | `pyfamsa` (alignment, at the start) and Biopython (drawing) |

Each script installs its library on first run if it is missing. Run with `python3 <script>`; the alignment
scripts ask for the sequences and scores, the tree scripts use the `names` / `d` (or `seqs`) written at their top.

**`Tree_methods_code_to_hand.pdf`**: for UPGMA, NJ and Fitch–Margoliash, the code colour-coded block by block,
then the same algorithm worked by hand on the script's example, each step in the colour of the code that does it.
Rebuild it after changing a tree script with `python docs/make_pdf.py` (needs biopython, matplotlib and Chrome).

**`fitchtree/`**: the `fitchtree` package (on PyPI). Version 0.2.0 adds `fitch_margoliash.sequences(seqs)` and
`fitch_margoliash.fullmat(matrix)`, and uses simple averaging by default (same trees as `FitchMargoliash_hybrid.py`).
See `fitchtree/PUBLISHING.md` to release it.

**`njswalig/`**: the `njswalig` package (on PyPI). Version 0.3.0 adds `njbuild`: aligned FASTA → K80 distances →
rooted neighbour-joining tree with bootstrap support, drawn with a scale bar. See `njswalig/PUBLISHING.md`.

**`njalign/`**: a new package so that `from njalign import njbuild` works (same function, installs everything it
needs). Publish it after njswalig 0.3.0; see `njalign/PUBLISHING.md`.
