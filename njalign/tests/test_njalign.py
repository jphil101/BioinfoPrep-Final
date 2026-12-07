import os

os.environ.setdefault("MPLBACKEND", "Agg")

import njswalig
from njalign import njbuild


def test_same_function_as_njswalig():
    assert njbuild is njswalig.njbuild


def test_the_exam_call(tmp_path, capsys):
    fasta = tmp_path / "aln.fasta"
    a = "ACGTACGTTAGCCATGACCTGAAGTCCAGTTACGATCGATGCAAGCTTGCATCGGATCCATGCAGTCA"
    b = a[:20] + "C" + a[21:]
    c = a[:5] + "T" + a[6:40] + "G" + a[41:]
    d = c[:30] + "A" + c[31:50] + "T" + c[51:]
    e = "TC" + a[2:15] + "GG" + a[17:35] + "AT" + a[37:60] + "CC" + a[62:]
    fasta.write_text("".join(f">{n}\n{s}\n" for n, s in zip("ABCDE", (a, b, c, d, e))))
    result = njbuild(str(fasta), 80, 1000)
    result.show(file=str(tmp_path / "tree.png"))
    assert "K80 distances, 1000 bootstrap replicates" in capsys.readouterr().out
    assert (tmp_path / "tree.png").exists()
