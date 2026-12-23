#!/usr/bin/env python3
"""check_private_inputs.py <private dir> [file or directory ...]: is anything of a private case in what is about to be published?
Run it before a push (docs/MAGPIE.md). Without files it checks every file of the git index and every blob and commit message that
is in HEAD but not in origin/main, so a file that was committed and removed again is found too; lines that the same file has in origin/main are skipped. It reports the place, never the values.

Errors (exit status 1): a copy of a private file;
- three lines in a row with two or more numbers of one row of a private profile, or twelve with four or more numbers of one column
  (numbers with at least 4 digits that are not round, such as 1500; also rounded to 4 digits, times 1000 or 1/1000, or with a suffix as in 1.234_r);
- a line with four numbers in a row, at least three of them different and not 0, that a private row has in a row, whatever their digits.
Netcdf and other binary files of any kind are errors when
they are not already in origin/main: the script cannot read them, so look at them and pass --binary-ok NAME for each that may go.
To review (no error): namelist settings with the value of the private namelist that the namelists in cm1-ucla do not have (--public DIR,
default externals/cm1-ucla)."""
import argparse, hashlib, pathlib, re, subprocess, sys
NUM = re.compile(r"(?<![\w.])[-+]?(?:\d+\.?\d*|\.\d+)(?:[eEdD][-+]?\d+)?(?:_\w+|[fFlL])?(?!\w)")
SET = re.compile(r"\b([a-zA-Z]\w*)\"?\s*[=,]\s*\"?([-+.\w]+)")

def number(s): return float(re.sub(r"(_\w+|[fl])$", "", s.lower()).replace("d", "e"))
def norm(s, factor=1, digits=4):
    """abs(s) to 4 digits; None for 0, for less than 4 digits as written, and for round numbers (at most 2 digits without the zeros)"""
    x = number(s)*factor
    written = re.sub(r"\D", "", re.split("[eEdD_]", s)[0]).lstrip("0")
    return f"{abs(x):.{digits - 1}e}" if x and abs(x) < 1e30 and len(written) >= digits and len(written.rstrip("0")) >= 3 else None
def runs(line):
    x = [abs(number(s)) for s in NUM.findall(line)]
    for i in range(len(x) - 3):
        r = tuple(f"{v:.3g}" for v in x[i:i + 4])
        if len(set(r) - {"0"}) >= 3 and sum(len(re.sub(r"\D", "", v.split("e")[0]).strip("0")) >= 2 for v in r) >= 2: yield r
def value(s):
    try: return float(s.lower().replace("d", "e"))
    except ValueError: return s.lower().strip("'\"")
def git(*a, text=True): return subprocess.run(["git", *a], check=True, capture_output=True, text=text).stdout

def base_text(name):
    r = subprocess.run(["git", "show", f"{a.base}:{name}"], capture_output=True)
    return r.stdout.decode(errors="replace") if r.returncode == 0 else ""

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("private"); p.add_argument("files", nargs="*"); p.add_argument("--binary-ok", action="append", default=[])
p.add_argument("--public", default="externals/cm1-ucla"); p.add_argument("--base", default="origin/main")
a = p.parse_args()
priv = [f for f in pathlib.Path(a.private).rglob("*") if f.is_file() and ".git" not in f.parts]
assert priv, "no files in the private directory"
md5 = {hashlib.md5(f.read_bytes()).hexdigest(): f.name for f in priv}
rows, columns, sequences, settings = {}, {}, {}, {}
for f in priv:
    text = f.read_text(errors="replace")
    if f.name.startswith("namelist"):
        for l in text.splitlines():
            m = re.match(r"\s*(\w+)\s*=\s*([^,!\s]+)", l)
            if m: settings[m[1].lower()] = value(m[2])
    elif f.name.lower() != "readme":
        for n, l in enumerate(text.splitlines()):
            for r in runs(l): sequences.setdefault(r, (f.name, n))
            for c, x in enumerate(NUM.findall(l)):
                for t in {norm(x, u) for u in (1, 1e3, 1e-3)} - {None}:
                    rows.setdefault(t, set()).add((f.name, n)); columns.setdefault(t, set()).add((f.name, c))
known = {}
for f in pathlib.Path(a.public).rglob("namelist.input"):
    for l in f.read_text(errors="replace").splitlines():
        m = re.match(r"\s*(\w+)\s*=\s*([^,!\s]+)", l)
        if m: known.setdefault(m[1].lower(), set()).add(value(m[2]))
special = {k: v for k, v in settings.items() if isinstance(v, float) and v not in known.get(k, set())}

items = []
if a.files:
    for f in map(pathlib.Path, a.files):
        items += [(str(x), x.read_bytes()) for x in ([f] if f.is_file() else sorted(y for y in f.rglob("*") if y.is_file()))]
else:
    old = set(git("ls-tree", "-r", "--format=%(objectname)", a.base).split())
    seen = {}
    for l in git("ls-files", "-s").splitlines():
        mode, blob, _, name = l.split(None, 3)
        if mode != "160000": seen.setdefault(blob, name)
    for l in git("rev-list", "--objects", f"{a.base}..HEAD").splitlines():
        sha, _, name = l.partition(" ")
        if git("cat-file", "-t", sha).strip() == "blob": seen.setdefault(sha, name + " (history)")
    items = [(n, git("cat-file", "blob", b, text=False)) for b, n in seen.items() if b not in old]
    items.append(("commit messages", git("log", "--format=%B", f"{a.base}..HEAD").encode()))
bad = review = 0
for name, data in items:
    if (h := hashlib.md5(data).hexdigest()) in md5: print(f"ERROR {name}: a copy of {md5[h]}"); bad += 1; continue
    try:
        if b"\0" in data: raise UnicodeDecodeError("utf-8", b"", 0, 1, "binary")
        text = data.decode()
    except UnicodeDecodeError:
        if name not in a.binary_ok: print(f"ERROR {name}: binary, not checked"); bad += 1
        continue
    if any(h in text for h in md5): print(f"ERROR {name}: the md5 of a private file"); bad += 1
    lines = text.splitlines(); last = -99
    old_lines = set() if a.files else set(base_text(name.removesuffix(" (history)")).splitlines())
    lines = ["" if l in old_lines else l for l in lines]
    tokens = [{norm(x) for x in NUM.findall(l)} - {None} for l in lines]
    def most(n, span, table):
        hits = {}
        for t in set().union(*tokens[n:n + span]):
            for r in table.get(t, ()): hits.setdefault(r, set()).add(t)
        return max(((len(v), r) for r, v in hits.items()), default=(0, None))
    for n in range(len(lines)):
        r = next((sequences[r] for r in runs(lines[n]) if r in sequences), None)
        if r and n > last + 2: print(f"ERROR {name}:{n + 1}: four numbers in a row as in row {r[1] + 1} of {r[0]}"); bad += 1; last = n
        count, r = most(n, 3, rows)
        if count >= 2 and n > last + 2: print(f"ERROR {name}:{n + 1}: {count} numbers of row {r[1] + 1} of {r[0]}"); bad += 1; last = n
        if tokens[n] and n > last + 11:
            count, r = most(n, 12, columns)
            if count >= 4: print(f"ERROR {name}:{n + 1}: {count} numbers of column {r[1] + 1} of {r[0]} within 12 lines"); bad += 1; last = n
    for n, l in enumerate(lines):
        for k, v in SET.findall(l):
            if k.lower() in special and value(v) == special[k.lower()]: print(f"review {name}:{n + 1}: {k} has the value of the private namelist"); review += 1
print(f"{len(items)} items checked against {len(priv)} private files: {bad} error(s), {review} to review")
sys.exit(bool(bad))
