# cm1k technical description

`cm1k_techreport.pdf` describes what cm1k computes: the equations in the
discrete form the code uses, and for each one the file and function (and
kernel label) that implement it, so that a reader can go from a formula to the
loop. It also lists the namelist options that are accepted and refused, the
`cm1k_run` options, and how decomposition, output and restart work. Validation
and performance are short appendices that point to `docs/reports/`.

Written against `main` at 64b223f (25 Dec 2026). The title page has the commit it was last checked against.

## Build and check

```bash
cd docs/techreport
pdflatex cm1k_techreport.tex && pdflatex cm1k_techreport.tex   # twice, for the references
python3 check_refs.py     # every code reference must still exist in src/cm1k/
```

`check_refs.py` fails when a function or kernel named in the report is renamed
or removed, so run it after refactoring and update the section it names.

Sections are in `sec/`, one file per chapter. Needs TeX Live with `tikz`,
`longtable`, `enumitem` and `lmodern`.
