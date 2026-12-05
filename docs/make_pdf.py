"""Builds Tree_methods_code_to_hand.pdf: each clustering hybrid's code, colour-coded, next to the same
algorithm done by hand, step by step, on the script's own example data.

    python docs/make_pdf.py            (needs biopython + matplotlib, and a Chromium/Chrome to print the PDF)

Every number in the PDF comes from a step-by-step copy of each script's logic, and the copy is checked
against the real script, so the document and the code cannot drift apart silently.
"""
import base64
import html
import re
import io
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio import Phylo

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "Tree_methods_code_to_hand.pdf"

# ---------------------------------------------------------------- colours (one per kind of step)
COLOURS = {
    "pair":    ("#1d4ed8", "#dbeafe", "Find the pair to join"),
    "helper":  ("#0f766e", "#ccfbf1", "Helper values (NJ: r and M · FM: distance to Remaining)"),
    "branch":  ("#15803d", "#dcfce7", "Branch lengths"),
    "join":    ("#7e22ce", "#f3e8ff", "Join the pair (write it into the tree)"),
    "update":  ("#c2410c", "#ffedd5", "New distances to the others"),
    "remove":  ("#4b5563", "#e5e7eb", "Remove b → smaller matrix, repeat"),
    "final":   ("#b91c1c", "#fee2e2", "Finish (root / last three)"),
    "library": ("#4338ca", "#e0e7ff", "Library part: read + draw"),
}


SHORT = {"pair": "find the pair", "helper": "helper values", "branch": "branch lengths", "join": "join",
         "update": "new distances", "remove": "remove b, repeat", "final": "finish", "library": "library part"}


def fmt(x):
    """Numbers as you would write them: 4 not 4.0, 10.333 not 10.333333333333334."""
    x = round(float(x), 9)
    if abs(x - round(x)) < 1e-9:
        return str(int(round(x)))
    return f"{x:.3f}".rstrip("0").rstrip(".")


def code(s):
    return f"<code>{html.escape(s)}</code>"


# ---------------------------------------------------------------- the three methods, step by step (same arithmetic as the scripts)

def upgma_steps(names, d):
    names, labels, d = names[:], names[:], [row[:] for row in d]
    height = [0] * len(names)
    rounds = []
    while len(names) > 1:
        n = len(names)
        a, b = 0, 1
        for i in range(n):
            for j in range(i+1, n):
                if d[i][j] < d[a][b]:
                    a, b = i, j
        rec = dict(n=n, labels=labels[:], d=[row[:] for row in d], a=a, b=b, height=height[:])
        h = d[a][b] / 2
        la = h - height[a]
        lb = h - height[b]
        names[a] = f"({names[a]}:{la},{names[b]}:{lb})"
        height[a] = h
        updates = []
        for k in range(n):
            if k != a and k != b:
                old_a, old_b = d[a][k], d[b][k]
                d[a][k] = (d[a][k] + d[b][k]) / 2
                d[k][a] = d[a][k]
                updates.append((labels[k], old_a, old_b, d[a][k]))
        rec.update(h=h, la=la, lb=lb, updates=updates, joined=labels[a] + labels[b])
        labels[a] = labels[a] + labels[b]
        del names[b], height[b], d[b], labels[b]
        for row in d:
            del row[b]
        rec["after"] = dict(labels=labels[:], d=[row[:] for row in d])
        rounds.append(rec)
    return dict(rounds=rounds, final=None, newick=names[0] + ";")


def nj_steps(names, d):
    names, labels, d = names[:], names[:], [row[:] for row in d]
    rounds = []
    while len(names) > 3:
        n = len(names)
        r = [sum(row) / (n-2) for row in d]
        m = [[0]*n for i in range(n)]
        for i in range(n):
            for j in range(n):
                m[i][j] = d[i][j] - r[i] - r[j]
        a, b = 0, 1
        for i in range(n):
            for j in range(i+1, n):
                if m[i][j] < m[a][b]:
                    a, b = i, j
        rec = dict(n=n, labels=labels[:], d=[row[:] for row in d], r=r, m=m, a=a, b=b)
        la = 0.5*d[a][b] + 0.5*(r[a] - r[b])
        lb = 0.5*d[a][b] + 0.5*(r[b] - r[a])
        names[a] = f"({names[a]}:{la},{names[b]}:{lb})"
        updates = []
        for k in range(n):
            if k != a and k != b:
                old_a, old_b = d[a][k], d[b][k]
                d[a][k] = (d[a][k] + d[b][k] - d[a][b]) / 2
                d[k][a] = d[a][k]
                updates.append((labels[k], old_a, old_b, d[a][k]))
        rec.update(la=la, lb=lb, updates=updates, joined=labels[a] + labels[b])
        labels[a] = labels[a] + labels[b]
        del names[b], d[b], labels[b]
        for row in d:
            del row[b]
        rec["after"] = dict(labels=labels[:], d=[row[:] for row in d])
        rounds.append(rec)
    x = (d[0][1] + d[0][2] - d[1][2]) / 2
    y = (d[0][1] + d[1][2] - d[0][2]) / 2
    z = (d[0][2] + d[1][2] - d[0][1]) / 2
    final = dict(labels=labels[:], d=[row[:] for row in d], xyz=(x, y, z), height=[0, 0, 0])
    return dict(rounds=rounds, final=final, newick=f"({names[0]}:{x},{names[1]}:{y},{names[2]}:{z});")


def fm_steps(names, d):
    names, labels, d = names[:], names[:], [row[:] for row in d]
    height = [0] * len(names)
    rounds = []
    while len(names) > 3:
        n = len(names)
        a, b = 0, 1
        for i in range(n):
            for j in range(i+1, n):
                if d[i][j] < d[a][b]:
                    a, b = i, j
        rec = dict(n=n, labels=labels[:], d=[row[:] for row in d], a=a, b=b, height=height[:])
        others = [k for k in range(n) if k != a and k != b]
        dAR = sum(d[a][k] for k in others) / len(others)
        dBR = sum(d[b][k] for k in others) / len(others)
        ha = (d[a][b] + dAR - dBR) / 2
        hb = (d[a][b] + dBR - dAR) / 2
        la = ha - height[a]
        lb = hb - height[b]
        names[a] = f"({names[a]}:{la},{names[b]}:{lb})"
        height[a] = (ha + hb) / 2
        updates = []
        for k in range(n):
            if k != a and k != b:
                old_a, old_b = d[a][k], d[b][k]
                d[a][k] = (d[a][k] + d[b][k]) / 2
                d[k][a] = d[a][k]
                updates.append((labels[k], old_a, old_b, d[a][k]))
        rec.update(others=[labels[k] for k in others], dA=[rec["d"][a][k] for k in others],
                   dB=[rec["d"][b][k] for k in others], dAR=dAR, dBR=dBR, ha=ha, hb=hb,
                   la=la, lb=lb, new_height=height[a], updates=updates, joined=labels[a] + labels[b])
        labels[a] = labels[a] + labels[b]
        del names[b], height[b], d[b], labels[b]
        for row in d:
            del row[b]
        rec["after"] = dict(labels=labels[:], d=[row[:] for row in d])
        rounds.append(rec)
    x = (d[0][1] + d[0][2] - d[1][2]) / 2 - height[0]
    y = (d[0][1] + d[1][2] - d[0][2]) / 2 - height[1]
    z = (d[0][2] + d[1][2] - d[0][1]) / 2 - height[2]
    final = dict(labels=labels[:], d=[row[:] for row in d], xyz=(x, y, z), height=height[:])
    return dict(rounds=rounds, final=final, newick=f"({names[0]}:{x},{names[1]}:{y},{names[2]}:{z});")


def run_script_part1(path):
    """Run a hybrid script's Part 1 (no libraries) and return its variables."""
    src = path.read_text()
    src = src[:src.index("# ---------------------------------------------------------------- Part 2")]
    g = {}
    exec(compile(src, str(path), "exec"), g)
    return g


# ---------------------------------------------------------------- HTML pieces

def colour_code(path):
    """The script, each block on its colour, with a tag where a block starts."""
    markers = [("find the closest pair", "pair"), ("find the smallest M", "pair"), ("find the smallest distance", "pair"),
               ("net divergence", "helper"), ("adjusted distances", "helper"), ("distance of each component", "helper"),
               ("branch lengths", "branch"), ("a branch into a merged group", "branch"),
               ("join a and b", "join"), ("new distances", "update"), ("distance from the others", "update"),
               ("remove b", "remove"), ("the last three meet", "final"), ("Part 2", "library"), ("Part 1", None)]
    rows, cat = [], None
    for line in path.read_text().splitlines():
        s = line.strip()
        new = cat
        if s.startswith("#"):
            for key, c in markers:
                if key in s:
                    new = c
                    break
        elif line.startswith("while"):
            new = None
        elif line.startswith("newick = names[0]"):
            new = "final"
        if new != cat and new:
            fg, bg, _ = COLOURS[new]
            rows.append(f'<div class="cl tagrow" style="border-left:5px solid {fg};background:{bg}">'
                        f'<span class="tag" style="background:{fg}">{SHORT[new]}</span></div>')
        cat = new
        style = f'border-left:5px solid {COLOURS[cat][0]};background:{COLOURS[cat][1]}' if cat else "border-left:5px solid transparent"
        rows.append(f'<div class="cl" style="{style}">{html.escape(line) or "&nbsp;"}</div>')
    return f'<div class="code">{"".join(rows)}</div>'


def matrix_html(labels, d, pair=None, title="", shade_pair=False, cell_fmt=fmt):
    a, b = pair if pair else (None, None)
    head = "".join(f"<th>{l}</th>" for l in labels)
    body = ""
    for i, l in enumerate(labels):
        cells = ""
        for j in range(len(labels)):
            cls = ""
            if pair and {i, j} == {a, b}:
                cls = ' class="hit"'
            elif shade_pair and pair and (i in (a, b) or j in (a, b)) and i != j:
                cls = ' class="lane"'
            cells += f"<td{cls}>{'·' if i == j else cell_fmt(d[i][j])}</td>"
        body += f"<tr><th>{l}</th>{cells}</tr>"
    cap = f'<div class="cap">{title}</div>' if title else ""
    return f'{cap}<table class="mx"><tr><th></th>{head}</tr>{body}</table>'


def box(cat, title, paper, code_lines):
    fg, bg, _ = COLOURS[cat]
    code_html = "<br>".join(code(c) for c in code_lines)
    label = title
    return (f'<div class="box" style="border-color:{fg};background:{bg}">'
            f'<div class="boxhead" style="color:{fg}">{label}</div>'
            f'<div class="cols"><div class="paper">{paper}</div><div class="incode">{code_html}</div></div></div>')


def tree_png(newick):
    tree = Phylo.read(io.StringIO(newick), "newick")
    fig, ax = plt.subplots(figsize=(6.2, 2.6), dpi=160)
    Phylo.draw(tree, axes=ax, do_show=False,
               branch_labels=lambda c: c.branch_length and fmt(c.branch_length))
    ax.set_yticks([])
    ax.set_ylabel("")
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    buf = io.BytesIO()
    fig.tight_layout()
    fig.savefig(buf, format="png")
    plt.close(fig)
    return "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode()


def newick_for_people(newick):
    """The script's Newick text with the lengths written like 10 or 2.5 instead of 10.0 or 2.5000000001."""
    return re.sub(r":(-?[0-9.]+(?:e-?[0-9]+)?)", lambda m: ":" + fmt(float(m.group(1))), newick)


def pair_name(labels, a, b):
    return labels[a], labels[b]


# ---------------------------------------------------------------- the three sections

def upgma_section(steps):
    out = []
    for k, rd in enumerate(steps["rounds"], 1):
        L, a, b, d = rd["labels"], rd["a"], rd["b"], rd["d"]
        A, B = pair_name(L, a, b)
        out.append(f'<div class="round"><h3>Round {k} &nbsp;<span class="dim">({rd["n"]} nodes in the table)</span></h3>')
        out.append(matrix_html(L, d, (a, b), "Current distance table — smallest value highlighted"))
        out.append(box("pair", "Find the smallest distance → join", f"Smallest distance: <b>d({A},{B}) = {fmt(d[a][b])}</b> → join <b>{A}</b> and <b>{B}</b>",
                       ["a, b = 0, 1", "... if d[i][j] < d[a][b]: a, b = i, j"]))
        hA, hB = rd["height"][a], rd["height"][b]
        out.append(box("branch", "Branch lengths: new node halfway up",
                       f"New node height h = d({A},{B}) / 2 = {fmt(d[a][b])} / 2 = <b>{fmt(rd['h'])}</b><br>"
                       f"Branch to {A} = h − height({A}) = {fmt(rd['h'])} − {fmt(hA)} = <b>{fmt(rd['la'])}</b><br>"
                       f"Branch to {B} = h − height({B}) = {fmt(rd['h'])} − {fmt(hB)} = <b>{fmt(rd['lb'])}</b>",
                       ["h = d[a][b] / 2", "la = h - height[a]", "lb = h - height[b]"]))
        out.append(box("join", "Join (write it into the tree)",
                       f"Draw {A} and {B} hanging from a new node <b>{rd['joined']}</b>: "
                       f"({A}:{fmt(rd['la'])}, {B}:{fmt(rd['lb'])}) &nbsp;·&nbsp; height({rd['joined']}) = {fmt(rd['h'])}",
                       ['names[a] = f"({names[a]}:{la},{names[b]}:{lb})"', "height[a] = h"]))
        if rd["updates"]:
            lines = "<br>".join(f"d({rd['joined']},{K}) = (d({A},{K}) + d({B},{K})) / 2 = ({fmt(x)} + {fmt(y)}) / 2 = <b>{fmt(v)}</b>"
                                for K, x, y, v in rd["updates"])
            out.append(box("update", "New distances: plain average of the two", lines, ["d[a][k] = (d[a][k] + d[b][k]) / 2", "d[k][a] = d[a][k]"]))
            out.append(box("remove", "Remove b → smaller table, repeat", f"Cross out row and column {B}; {A} becomes {rd['joined']}:<br>"
                           + matrix_html(rd["after"]["labels"], rd["after"]["d"]),
                           ["del names[b], height[b], d[b]", "for row in d: del row[b]"]))
        out.append("</div>")
    last = steps["rounds"][-1]
    out.append(box("final", "Finish: one node left = the root", f"One node left → it is the root. The tree is finished: <b>{html.escape(newick_for_people(steps['newick']))}</b>",
                   ['newick = names[0] + ";"']))
    return "".join(out)


def nj_section(steps):
    out = []
    for k, rd in enumerate(steps["rounds"], 1):
        L, a, b, d, r, m, n = rd["labels"], rd["a"], rd["b"], rd["d"], rd["r"], rd["m"], rd["n"]
        A, B = pair_name(L, a, b)
        out.append(f'<div class="round"><h3>Round {k} &nbsp;<span class="dim">(n = {n})</span></h3>')
        out.append(matrix_html(L, d, title="Current distance table"))
        rlines = "<br>".join(
            f"r<sub>{L[i]}</sub> = ({' + '.join(fmt(d[i][j]) for j in range(n) if j != i)}) / ({n}−2) = {fmt(sum(d[i]))} / {n-2} = <b>{fmt(r[i])}</b>"
            for i in range(n))
        out.append(box("helper", "① Net divergence r", rlines, ["r = [sum(row) / (n-2) for row in d]"]))
        out.append(box("helper", "② Adjusted distances M",
                       f"M(i,j) = d(i,j) − r<sub>i</sub> − r<sub>j</sub>, e.g. M({A},{B}) = {fmt(d[a][b])} − {fmt(r[a])} − {fmt(r[b])} = <b>{fmt(m[a][b])}</b>"
                       + matrix_html(L, m, (a, b), "M matrix — smallest value highlighted"),
                       ["m[i][j] = d[i][j] - r[i] - r[j]"]))
        out.append(box("pair", "② Find the smallest M → group", f"Smallest M: <b>M({A},{B}) = {fmt(m[a][b])}</b> → join <b>{A}</b> and <b>{B}</b>",
                       ["if m[i][j] < m[a][b]: a, b = i, j"]))
        out.append(box("branch", "③ Branch lengths V",
                       f"V<sub>{A}</sub> = 0.5·d({A},{B}) + 0.5·(r<sub>{A}</sub> − r<sub>{B}</sub>) = 0.5·{fmt(d[a][b])} + 0.5·({fmt(r[a])} − {fmt(r[b])}) = <b>{fmt(rd['la'])}</b><br>"
                       f"V<sub>{B}</sub> = 0.5·d({A},{B}) + 0.5·(r<sub>{B}</sub> − r<sub>{A}</sub>) = 0.5·{fmt(d[a][b])} + 0.5·({fmt(r[b])} − {fmt(r[a])}) = <b>{fmt(rd['lb'])}</b>",
                       ["la = 0.5*d[a][b] + 0.5*(r[a] - r[b])", "lb = 0.5*d[a][b] + 0.5*(r[b] - r[a])"]))
        out.append(box("join", "Join (write it into the tree)", f"Draw {A} and {B} hanging from a new node <b>{rd['joined']}</b>: ({A}:{fmt(rd['la'])}, {B}:{fmt(rd['lb'])})",
                       ['names[a] = f"({names[a]}:{la},{names[b]}:{lb})"']))
        lines = "<br>".join(f"d({rd['joined']},{K}) = (d({A},{K}) + d({B},{K}) − d({A},{B})) / 2 = ({fmt(x)} + {fmt(y)} − {fmt(d[a][b])}) / 2 = <b>{fmt(v)}</b>"
                            for K, x, y, v in rd["updates"])
        out.append(box("update", "④ Distance from the others", lines, ["d[a][k] = (d[a][k] + d[b][k] - d[a][b]) / 2", "d[k][a] = d[a][k]"]))
        out.append(box("remove", "⑤ Reformulate the matrix, repeat ①–④", f"Cross out row and column {B}; {A} becomes {rd['joined']}:<br>" + matrix_html(rd["after"]["labels"], rd["after"]["d"]),
                       ["del names[b], d[b]", "for row in d: del row[b]"]))
        out.append("</div>")
    out.append(final_three(steps, "⑤ n = 3: 3-point formula for the last three branches"))
    return "".join(out)


def fm_section(steps):
    out = []
    for k, rd in enumerate(steps["rounds"], 1):
        L, a, b, d = rd["labels"], rd["a"], rd["b"], rd["d"]
        A, B = pair_name(L, a, b)
        out.append(f'<div class="round"><h3>Round {k} &nbsp;<span class="dim">(n = {rd["n"]})</span></h3>')
        out.append(matrix_html(L, d, (a, b), "Current distance table — smallest value highlighted"))
        out.append(box("pair", "⓪ Find the min from the table → club", f"Smallest distance: <b>d({A},{B}) = {fmt(d[a][b])}</b> → club <b>{A}</b> and <b>{B}</b>",
                       ["if d[i][j] < d[a][b]: a, b = i, j"]))
        R = ", ".join(rd["others"])
        cnt = len(rd["others"])
        out.append(box("helper", "① Distance of the components to the Remaining",
                       f"Remaining R = {{{R}}} ({cnt} nodes)<br>"
                       f"d({A},R) = ({' + '.join(fmt(x) for x in rd['dA'])}) / {cnt} = <b>{fmt(rd['dAR'])}</b><br>"
                       f"d({B},R) = ({' + '.join(fmt(x) for x in rd['dB'])}) / {cnt} = <b>{fmt(rd['dBR'])}</b>",
                       ["others = [k for k in range(n) if k != a and k != b]",
                        "dAR = sum(d[a][k] for k in others) / len(others)",
                        "dBR = sum(d[b][k] for k in others) / len(others)"]))
        hA, hB = rd["height"][a], rd["height"][b]
        out.append(box("branch", "② Branch lengths: 3-point formula",
                       f"3-point formula on {A}, {B}, R:<br>"
                       f"{A} = (d({A},{B}) + d({A},R) − d({B},R)) / 2 = ({fmt(d[a][b])} + {fmt(rd['dAR'])} − {fmt(rd['dBR'])}) / 2 = <b>{fmt(rd['ha'])}</b><br>"
                       f"{B} = (d({A},{B}) + d({B},R) − d({A},R)) / 2 = ({fmt(d[a][b])} + {fmt(rd['dBR'])} − {fmt(rd['dAR'])}) / 2 = <b>{fmt(rd['hb'])}</b>",
                       ["ha = (d[a][b] + dAR - dBR) / 2", "hb = (d[a][b] + dBR - dAR) / 2"]))
        out.append(box("branch", "⑤ Merge trees: subtract what is already inside",
                       f"Subtract what is already inside each side (0 for a single taxon):<br>"
                       f"branch to {A} = {fmt(rd['ha'])} − {fmt(hA)} = <b>{fmt(rd['la'])}</b> &nbsp;·&nbsp; "
                       f"branch to {B} = {fmt(rd['hb'])} − {fmt(hB)} = <b>{fmt(rd['lb'])}</b>",
                       ["la = ha - height[a]", "lb = hb - height[b]"]))
        out.append(box("join", "Join (write it into the tree)",
                       f"Draw {A} and {B} hanging from a new node <b>{rd['joined']}</b>: ({A}:{fmt(rd['la'])}, {B}:{fmt(rd['lb'])})<br>"
                       f"height({rd['joined']}) = ({fmt(rd['ha'])} + {fmt(rd['hb'])}) / 2 = <b>{fmt(rd['new_height'])}</b> &nbsp;(used in step ⑤ later)",
                       ['names[a] = f"({names[a]}:{la},{names[b]}:{lb})"', "height[a] = (ha + hb) / 2"]))
        lines = "<br>".join(f"d({rd['joined']},{K}) = (d({A},{K}) + d({B},{K})) / 2 = ({fmt(x)} + {fmt(y)}) / 2 = <b>{fmt(v)}</b>"
                            for K, x, y, v in rd["updates"])
        out.append(box("update", "③ Distance from the others: simple average (÷ 2)", lines, ["d[a][k] = (d[a][k] + d[b][k]) / 2", "d[k][a] = d[a][k]"]))
        out.append(box("remove", "④ Reformulate the matrix, repeat ⓪–③", f"Cross out row and column {B}; {A} becomes {rd['joined']}:<br>" + matrix_html(rd["after"]["labels"], rd["after"]["d"]),
                       ["del names[b], height[b], d[b]", "for row in d: del row[b]"]))
        out.append("</div>")
    out.append(final_three(steps, "④ n = 3: 3-point formula for the rest (⑤ minus what is inside)", subtract=True))
    return "".join(out)


def final_three(steps, step, subtract=False):
    f = steps["final"]
    L, d, (x, y, z), h = f["labels"], f["d"], f["xyz"], f["height"]
    P, Q, S = L
    rows = []
    for name, (i, j, k), val, var in ((P, (0, 1, 2), x, "x"), (Q, (1, 0, 2), y, "y"), (S, (2, 0, 1), z, "z")):
        one, two = L[j], L[k]
        expr = f"(d({name},{one}) + d({name},{two}) − d({one},{two})) / 2"
        nums = f"({fmt(d[i][j])} + {fmt(d[i][k])} − {fmt(d[j][k])}) / 2"
        if subtract:
            rows.append(f"{var}: {name} = {expr} − height({name}) = {nums} − {fmt(h[i])} = <b>{fmt(val)}</b>")
        else:
            rows.append(f"{var}: {name} = {expr} = {nums} = <b>{fmt(val)}</b>")
    sub = " - height[0]" if subtract else ""
    code_lines = [f"x = (d[0][1] + d[0][2] - d[1][2]) / 2{sub}",
                  f"y = (d[0][1] + d[1][2] - d[0][2]) / 2{sub.replace('0', '1')}",
                  f"z = (d[0][2] + d[1][2] - d[0][1]) / 2{sub.replace('0', '2')}",
                  'newick = f"({names[0]}:{x},{names[1]}:{y},{names[2]}:{z});"']
    return ('<div class="round"><h3>Last three &nbsp;<span class="dim">(n = 3: they meet at one centre node)</span></h3>'
            + matrix_html(L, d, title="Final distance table")
            + box("final", step, "<br>".join(rows) + f"<br>Finished tree: <b>{html.escape(newick_for_people(steps['newick']))}</b>",
                  code_lines)
            + "</div>")


# ---------------------------------------------------------------- page

CSS = """
@page { size: A4; margin: 14mm 13mm; }
body { font-family: 'DejaVu Sans', sans-serif; font-size: 9.6pt; color: #111827; line-height: 1.35; }
h1 { font-size: 20pt; margin: 0 0 4px; } h2 { font-size: 15pt; margin: 0 0 6px; border-bottom: 2px solid #111827; padding-bottom: 3px; }
h3 { font-size: 11pt; margin: 10px 0 5px; } .dim { color: #6b7280; font-weight: normal; font-size: 9pt; }
.section { page-break-before: always; } p { margin: 4px 0 6px; }
code, .code { font-family: 'DejaVu Sans Mono', monospace; font-size: 8.3pt; }
.code { border: 1px solid #d1d5db; border-radius: 4px; padding: 3px 0; margin: 6px 0 10px; }
.cl { white-space: pre-wrap; padding: 0 6px 0 6px; min-height: 1.25em; padding-left: 4ch; text-indent: -3.4ch; }
.tagrow { min-height: 0; padding-top: 2px; }
.tag { color: white; font-family: 'DejaVu Sans', sans-serif; font-size: 6.8pt; padding: 0 5px; border-radius: 3px; }
.box { border: 1.5px solid; border-radius: 5px; padding: 4px 7px; margin: 5px 0; page-break-inside: avoid; }
.boxhead { font-weight: bold; font-size: 8.5pt; margin-bottom: 2px; }
.cols { display: flex; gap: 10px; } .paper { flex: 1.65; } .incode { flex: 1; border-left: 1px dashed #9ca3af; padding-left: 8px; font-size: 8pt; }
.incode code { background: rgba(255,255,255,.65); padding: 0 2px; }
table.mx { border-collapse: collapse; margin: 4px 0 6px; font-size: 8.6pt; page-break-inside: avoid; }
table.mx caption { caption-side: top; text-align: left; font-size: 8pt; color: #374151; padding-bottom: 2px; }
table.mx th, table.mx td { border: 1px solid #9ca3af; padding: 2px 7px; text-align: center; min-width: 26px; }
table.mx th { background: #f3f4f6; } td.hit { background: #1d4ed8; color: white; font-weight: bold; } td.lane { background: #eff6ff; }
.keep { page-break-inside: avoid; }
.cap { font-size: 8pt; color: #374151; margin-top: 4px; }
.round { page-break-inside: auto; border-top: 1px solid #e5e7eb; padding-top: 2px; }
.legend { display: grid; grid-template-columns: 1fr 1fr; gap: 4px 14px; margin: 6px 0 10px; }
.chip { display: flex; align-items: center; gap: 6px; } .sw { width: 22px; height: 13px; border-radius: 3px; border: 2px solid; }
table.cmp { border-collapse: collapse; width: 100%; font-size: 8.4pt; margin: 6px 0; }
table.cmp th, table.cmp td { border: 1px solid #9ca3af; padding: 3px 5px; vertical-align: top; text-align: left; }
table.cmp th { background: #f3f4f6; }
.tip { border: 1.5px solid #111827; border-radius: 6px; padding: 6px 10px; margin-top: 10px; background: #fafafa; }
img.tree { width: 100%; max-width: 165mm; display: block; margin: 6px auto; }
"""


def legend():
    return '<div class="legend">' + "".join(
        f'<div class="chip"><span class="sw" style="border-color:{fg};background:{bg}"></span>{name}</div>'
        for fg, bg, name in COLOURS.values()) + "</div>"


def front_page():
    def slot(cat, text):
        fg, bg, _ = COLOURS[cat]
        return f'<div class="cl" style="border-left:5px solid {fg};background:{bg}">{html.escape(text)}</div>'
    plain = lambda t: f'<div class="cl" style="border-left:5px solid transparent">{html.escape(t) or "&nbsp;"}</div>'
    skeleton = "".join([
        plain("names = [...];  d = [[...]]          # the data"),
        plain("height = [0] * len(names)            # UPGMA and FM only"),
        plain("while len(names) > STOP:             # UPGMA: 1 · NJ, FM: 3"),
        plain("    n = len(names)"),
        slot("helper", "    (NJ: r and the M matrix)"),
        slot("pair", "    a, b = 0, 1 ... if d[i][j] < d[a][b]: a, b = i, j      (NJ: m instead of d)"),
        slot("helper", "    (FM: dAR, dBR = average distance of a, b to the Remaining)"),
        slot("branch", "    la = ...;  lb = ...                                     ← the formulas differ"),
        slot("join", '    names[a] = f"({names[a]}:{la},{names[b]}:{lb})"          ← identical'),
        slot("update", "    for k ...: d[a][k] = ...;  d[k][a] = d[a][k]            ← the formula differs"),
        slot("remove", "    del names[b], ..., d[b];  for row in d: del row[b]      ← identical"),
        slot("final", '(UPGMA: names[0] + ";" · NJ/FM: x, y, z with the 3-point formula)'),
        slot("library", "Phylo.read(StringIO(newick), 'newick');  Phylo.draw(...)  ← identical"),
    ])
    table = """
<table class="cmp">
<tr><th></th><th>UPGMA (WPGMA, as taught)</th><th>Neighbour joining</th><th>Fitch–Margoliash</th></tr>
<tr><td>Stop when</td><td>1 node left (it is the root)</td><td>3 left</td><td>3 left</td></tr>
<tr><td>Pick the pair</td><td>smallest d</td><td>smallest M = d − r<sub>i</sub> − r<sub>j</sub>, &nbsp;r<sub>i</sub> = Σd / (n−2)</td><td>smallest d</td></tr>
<tr><td>Branch lengths</td><td>h = d/2; branch = h − height(child)</td><td>V = ½d + ½(r<sub>a</sub> − r<sub>b</sub>)</td><td>3-point formula with R, minus height(child)</td></tr>
<tr><td>New distance to k</td><td>(d<sub>ak</sub> + d<sub>bk</sub>) / 2</td><td>(d<sub>ak</sub> + d<sub>bk</sub> − d<sub>ab</sub>) / 2</td><td>(d<sub>ak</sub> + d<sub>bk</sub>) / 2 &nbsp;(same as UPGMA)</td></tr>
<tr><td>Finish</td><td>—</td><td>3-point formula</td><td>3-point formula − height</td></tr>
<tr><td>Tree</td><td>rooted, every leaf at the same height</td><td>unrooted</td><td>unrooted</td></tr>
</table>"""
    return f"""
<h1>Distance trees: from code to paper</h1>
<p>UPGMA (WPGMA, as taught), neighbour joining and Fitch–Margoliash. For each method: the hybrid script, colour-coded,
then the same algorithm done by hand on the script's own example, step by step. <b>Every box has the same colour as
the code block that does that step</b>: what you write on paper on the left, the code line that does it on the right.
Circled numbers (①②…) are the step numbers from the class notes.</p>
{legend()}
<h3>One template for all three</h3>
<div class="code">{skeleton}</div>
<h3>What differs</h3>
{table}
<div class="tip"><b>Every number in this document is computed from the scripts.</b> Running a script on its example data
draws exactly the tree shown at the end of its section.</div>
"""


def section(title, intro, script, steps, body):
    png = tree_png(steps["newick"])
    return (f'<div class="section"><h2>{title}</h2><p>{intro}</p>'
            f'<h3>The code ({script.name})</h3>{colour_code(script)}'
            f'<h3>By hand, on the same data</h3>{body}'
            f'<div class="keep"><h3>The tree the script draws</h3><img class="tree" src="{png}"></div></div>')


def find_chrome():
    for name in ("chromium", "chromium-browser", "google-chrome", "chrome"):
        if shutil.which(name):
            return shutil.which(name)
    for p in ("/opt/pw-browsers/chromium-1243/chrome-linux64/chrome",
              "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"):
        if os.path.exists(p):
            return p
    sys.exit("No Chrome/Chromium found to print the PDF.")


def main():
    parts = []
    specs = [
        ("UPGMA (WPGMA, as taught)", ROOT / "UPGMA_hybrid.py", upgma_steps, upgma_section,
         "Join the closest pair; the new node sits halfway up their distance; the new node's distance to every other "
         "node is the plain average of the two. Repeat until one node (the root) is left."),
        ("Neighbour joining", ROOT / "NJ_hybrid.py", nj_steps, nj_section,
         "Correct each distance by how far the two nodes are from everything else (net divergence r), join the pair "
         "with the smallest corrected distance M, and repeat until three nodes are left."),
        ("Fitch–Margoliash", ROOT / "FitchMargoliash_hybrid.py", fm_steps, fm_section,
         "Club the closest pair, treat everything else as one group R, and use the 3-point formula on A, B and R "
         "for the two branch lengths. Repeat until three nodes are left."),
    ]
    for title, script, stepper, render, intro in specs:
        data = {}                                            # the script's own example: everything before the loop
        exec(compile(script.read_text().split("\nwhile")[0], str(script), "exec"), data)
        steps = stepper(data["names"], data["d"])
        assert steps["newick"] == run_script_part1(script)["newick"], f"{script.name}: the worked example does not match the script"
        parts.append(section(title, intro, script, steps, render(steps)))

    doc = f"<!doctype html><html><head><meta charset='utf-8'><style>{CSS}</style></head><body>{front_page()}{''.join(parts)}</body></html>"
    with tempfile.TemporaryDirectory() as tmp:
        page = Path(tmp) / "doc.html"
        page.write_text(doc, encoding="utf-8")
        subprocess.run([find_chrome(), "--headless", "--no-sandbox", "--disable-gpu", "--no-pdf-header-footer",
                        f"--print-to-pdf={OUT}", page.as_uri()], check=True, capture_output=True, timeout=120)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
