#!/usr/bin/env python3
"""Tests of check_private_inputs.py with made-up numbers: what it must find, and what it must let pass."""
import pathlib, subprocess, sys, tempfile
script = pathlib.Path(__file__).with_name("check_private_inputs.py")
SOUNDING = "1013.27 298.654 16.843\n" + "".join(f"{25.5 + 61.3*k:.2f} {298.654 + 0.317*k:.3f} {16.843 - 0.2130*k:.4f} {-7.123 + 0.0871*k:.4f} {-1.377 - 0.0093*k:.4f}\n" for k in range(30))
SST = "title\n4\nt tsk\n0 299.13\n3600 299.27\n7200 299.38\n10800 299.46\n14400 299.61\n"
SHORT = "title\n0 0.5 1.2 -7.5 3.1\n100 0.6 1.4 -7.1 3.3\n"
rows = [l.split() for l in SOUNDING.splitlines()[1:]]
find = {
    "copy": SOUNDING, "rows": "x\n" + "\n".join(SOUNDING.splitlines()[5:7]), "C++ constants": "a = {298.971_r, 16.6300_r};", "float constants": "a = {298.971f, 16.6300f};",
    "rounded, ends in zero": "298.97 16.630", "one column": "\n".join(r[1] for r in rows[4:9]), "levels": ", ".join(r[0] for r in rows[4:9]),
    "kg/kg": f"298.971 {16.63/1000:.6f}", "edited SST": SST.replace("title", "other").replace("299.61", "300.11"), "short numbers": "100 0.6 1.4 -7.1 3.3 9.9",
}
let_pass = {"made up": "0 298 0.015 -8 -1\n1000 302 0.012 -7 -1\n2000 306 0.009 -6 -1\n", "grid": "2560 x 2560 x 400 points, 1500 m, 0.0 0.0 0.0 0.0", "one number": "it is 298.971 here",
            "code": "for (int k = 1; k <= 30; ++k) x(k) = 0.5_r*(y(k)+y(k + 1));"}
failed = 0
with tempfile.TemporaryDirectory() as d:
    d = pathlib.Path(d)
    (d/"private/sub").mkdir(parents=True)
    (d/"private/input_sounding").write_text(SOUNDING); (d/"private/sub/sst_tv.dat").write_text(SST); (d/"private/sub/rate.dat").write_text(SHORT)
    for want, cases in ((1, find), (0, let_pass)):
        for name, text in cases.items():
            (d/"public.txt").write_text(text)
            r = subprocess.run([sys.executable, script, d/"private", d/"public.txt", "--public", d], capture_output=True, text=True)
            if r.returncode != want or "Traceback" in r.stderr: failed += 1; print(f"FAILED {name}: exit status {r.returncode}, not {want}\n{r.stdout}{r.stderr}")
print(f"{len(find) + len(let_pass)} cases, {failed} failed")
sys.exit(bool(failed))
