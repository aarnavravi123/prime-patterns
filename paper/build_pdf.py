"""Typeset the paper as a PDF (xelatex).

The markdown source is paper/paper.md; to rebuild only the PDF run, from paper/:
    pandoc paper.md -o patterns-in-the-primes.pdf --pdf-engine=xelatex -H header.tex \
        -V mainfont="DejaVu Serif" -V fontsize=10pt -V geometry:margin=1in
The original pipeline below converted an HTML export of the draft (paper.html).
"""
import re, subprocess
h = open("paper.html").read()
figs = {"60481fa5-f2b2": "fig01_counting", "8af416f8-420f": "fig02_races", "f7178b26-3901": "fig03_gaps",
        "50cc920c-ff18": "fig04_records", "99285f8e-3000": "fig05_pairs", "6c88445a-ac10": "fig06_lastdigit",
        "bc36cce4-a7bd": "fig07_lambda", "abc37bd4-5167": "fig08_wheel", "be34100d-5603": "fig09_goldbach",
        "a67345bf-6f1c": "fig10_pmin", "1de771bd-b184": "fig11_ulam", "2a2680d7-1d03": "fig12_poly",
        "6d581c80-23b3": "fig13_explicit"}
for k, v in figs.items():
    h = re.sub(rf'<img src="blob/{k}" alt="[^"]*">', f'<img src="../figures/{v}.png" alt="">', h)
h = re.sub(r"<h1[^>]*>.*?</h1>\s*<p><time.*?</p>", "", h, count=1, flags=re.S)
open("paper_clean.html", "w").write(h)
md = subprocess.run(["pandoc", "paper_clean.html", "-f", "html", "-t", "markdown-raw_html-native_divs-native_spans",
                     "--wrap=none"], capture_output=True, text=True).stdout
# display math from ```latex blocks (pandoc writes them as ``` latex or ```{.latex})
md = re.sub(r"```\s*\{?\.?latex\}?\n(.*?)\n```", lambda m: "$$\n" + m.group(1).strip() + "\n$$", md, flags=re.S)
# inline clean-up outside code/math
parts = re.split(r"(\$\$.*?\$\$|```.*?```|`[^`]*`)", md, flags=re.S)
def fix(t):
    t = t.replace("𝔖", r"$\mathfrak{S}$").replace("∎", r"$\blacksquare$").replace("𝒫", r"$\mathcal{P}$").replace("≲", r"$\lesssim$")
    t = re.sub(r"(?<![\w.\\])(\d+)\\?\^(−?\d+)\b", lambda m: f"${m.group(1)}^{{{m.group(2).replace('−', '-')}}}$", t)
    t = re.sub(r"\)\\?\^(\d)\b", lambda m: f")$^{{{m.group(1)}}}$", t)
    return t
md = "".join(p if i % 2 else fix(p) for i, p in enumerate(parts))
yaml = """---
title: "Patterns in the Primes up to $2^{32}$: Races, Gaps, $k$-Tuples, and a Sieved Random Model for Consecutive-Prime Residues"
author: "Aarnav Ravi"
date: "November 2026"
---

"""
open("paper.md", "w").write(yaml + md)
header = r"""
\usepackage{amsmath,amssymb}
\usepackage{unicode-math}
\setmathfont{Latin Modern Math}
\setkeys{Gin}{width=0.92\linewidth,height=0.40\textheight,keepaspectratio}
\usepackage{fancyhdr}\pagestyle{fancy}\fancyhf{}\rfoot{\thepage}\lfoot{\small Patterns in the primes up to $2^{32}$}
\renewcommand{\headrulewidth}{0pt}
\setlength{\parskip}{4pt}
\setlength{\emergencystretch}{3em}
\usepackage{etoolbox}\AtBeginEnvironment{longtable}{\small}
"""
open("header.tex", "w").write(header)
cmd = ["pandoc", "paper.md", "-o", "paper.pdf", "--pdf-engine=xelatex",
       "-V", "mainfont=DejaVu Serif", "-V", "sansfont=DejaVu Sans", "-V", "monofont=DejaVu Sans Mono",
       "-V", "fontsize=10pt", "-V", "geometry:margin=1in", "-V", "colorlinks=true",
       "-H", "header.tex"]
r = subprocess.run(cmd, capture_output=True, text=True)
print(r.returncode, r.stderr[-2500:])
