# BioinfoPrep-Final

Hybrid scripts: the algorithm is done by hand in plain Python (Part 1), then a library finishes the job (Part 2).

| Script | Part 1 (by hand) | Part 2 (library) |
|---|---|---|
| `needleman_wunsch_hybrid.py` | global score matrix | `njswalig`: traceback matrix + every optimal alignment |
| `smith_waterman_hybrid.py` | local score matrix | `njswalig`: traceback matrix + every optimal alignment |
| `UPGMA_hybrid.py` | UPGMA (WPGMA, as taught) | Biopython draws the tree |
| `NJ_hybrid.py` | neighbour joining (M matrix) | Biopython draws the tree |
| `FitchMargoliash_hybrid.py` | Fitch–Margoliash (simple averages) | Biopython draws the tree |

Each script installs its library on first run if it is missing. Run with `python3 <script>`; the alignment
scripts ask for the sequences and scores, the tree scripts use the `names` / `d` written at their top.

**`Tree_methods_code_to_hand.pdf`**: for UPGMA, NJ and Fitch–Margoliash, the code colour-coded block by block,
then the same algorithm worked by hand on the script's example, each step in the colour of the code that does it.
Rebuild it after changing a tree script with `python docs/make_pdf.py` (needs biopython, matplotlib and Chrome).
