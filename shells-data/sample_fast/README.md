# Parallel version of src/scripts/shells/sample.py

- `sample_fast.py`: same arguments (SNAPSHOT PARCELS FIRST OUT --workers N) and output; works on all levels in parallel (forked processes, shared memory) and imports the functions of `sample.py`. The path to `sample.py` near the top is that of the Frontier copy: change it. No `--swap-yz` and no `--closure`.
- `fasttest.sh`, `fasttest.log`: one 50 m snapshot (243 s, at least 293 GB of the node's memory left), and one 100 m snapshot (58 s) against the current `sample.py` (240 s).
- `ref50.sh`, `ref50.log`: the current `sample.py` on the same 50 m snapshot.
- `cmp50.txt`, `cmp100.txt`: comparison of the two outputs by `cmpnpz.py`: 12 of 12 arrays have the same bits, on both grids. One snapshot each, both of the wet season; a dry 100 m snapshot also gave the same bits in the 11 arrays its older sample file holds.
- `fastchunk.sh`: the job script for the 50 m chunks, then `check_samples.py`. With 8 nodes at once a snapshot took 242 to 438 s; two chunks (48 snapshots) need more than 36 min on 8 nodes, so use 12 nodes and 44 min, or 8 nodes and 50 min.
