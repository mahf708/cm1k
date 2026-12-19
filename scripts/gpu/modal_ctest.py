"""Run a CUDA build of cm1k on a cloud GPU (Modal), for CI.

GitHub-hosted runners have no GPU. The CUDA build is compiled on the runner
(nvidia/cuda container, .github/workflows/gpu.yml) and only the run happens on
Modal: the workspace (build tree and scripts, without object files, static
libraries or submodule sources) is mounted at the same absolute path, so the
absolute paths in CTestTestfile.cmake still hold, and scripts/gpu/gpu_check.sh
runs there.

    pip install modal          # needs MODAL_TOKEN_ID / MODAL_TOKEN_SECRET
    CM1K_MODAL_GPU=T4 modal run scripts/gpu/modal_ctest.py --build build --out gpu_out

CM1K_MODAL_GPU picks the GPU (T4, L4, A10G, A100, H100); the build's
Kokkos_ARCH must match it. The exit status is gpu_check.sh's.

Adapted from mahf708/CM1 (cxx/scripts/modal_gpu.py on claude/cross-check-gpu-dn4x22).
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import modal

# Modal re-imports this file inside the container (as /root/modal_ctest.py),
# where there is no checkout around it. The workspace path only matters
# locally, and check() is handed it as an argument.
_HERE = Path(__file__).resolve()
WS = Path(
    os.environ.get("GITHUB_WORKSPACE")
    or (_HERE.parents[2] if len(_HERE.parents) > 2 else _HERE.parent)
).resolve()
GPU = os.environ.get("CM1K_MODAL_GPU", "T4")
CUDA_IMAGE = os.environ.get("CM1K_CUDA_IMAGE", "nvidia/cuda:12.6.3-devel-ubuntu24.04")

image = (
    modal.Image.from_registry(CUDA_IMAGE, add_python="3.12")
    .apt_install("libopenmpi-dev", "openmpi-bin", "libpnetcdf-dev", "libgomp1")
    .pip_install("cmake")  # for ctest
    .add_local_dir(
        WS,
        remote_path=str(WS),
        ignore=[
            ".git",
            ".ccache",
            "externals/**",
            "**/*.o",
            "**/*.a",
            "**/CMakeFiles/**",
            "gpu_out/**",
        ],
    )
)

app = modal.App("cm1k-gpu-ctest", image=image)


@app.function(gpu=GPU, timeout=1800, cpu=2.0, memory=8192)
def check(ws: str, build: str, out: str) -> dict:
    wsp = Path(ws)
    env = dict(os.environ, OMP_PROC_BIND="false")
    cmd = ["bash", str(wsp / "scripts/gpu/gpu_check.sh"), str(wsp / build), out]
    rc = subprocess.run(cmd, env=env, cwd=ws, check=False).returncode
    files = {
        p.name: p.read_text(errors="replace")
        for p in Path(out).glob("*")
        if p.is_file()
    }
    return {"rc": rc, "files": files}


@app.local_entrypoint()
def main(build: str = "build", out: str = "gpu_out"):
    res = check.remote(str(WS), build, "/tmp/gpu_out")
    od = Path(out)
    od.mkdir(parents=True, exist_ok=True)
    for name, text in res["files"].items():
        (od / name).write_text(text)
    report = od / "report.md"
    print(report.read_text() if report.exists() else "no report")
    if res["rc"] != 0:
        sys.exit(res["rc"])
