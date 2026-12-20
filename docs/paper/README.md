# Paper draft

`cm1k_paper.tex` is a paper-style write-up of the port (design, verification, performance, giga-LES cost), drafted on
20 Dec 2026 from reports 00-11 at main `7ef1a65`, corrected for report 12. `cm1k_paper.pdf` is the compiled draft.

Build: `python3 figs.py fig && pdflatex cm1k_paper.tex` (twice). Figure 2 is `../reports/img/08_bomex_rico.png`; the
other figures are drawn by `figs.py` from numbers copied out of the reports. If a report changes, update the
number in the `.tex` and in `figs.py`.
