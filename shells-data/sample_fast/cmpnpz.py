import sys, numpy as np
a, b = (np.load(f) for f in sys.argv[1:3])
print("keys", sorted(a.files) == sorted(b.files), sorted(set(a.files) ^ set(b.files)))
for n in a.files:
    if n in b.files:
        x, y = a[n], b[n]; same = x.dtype == y.dtype and x.tobytes() == y.tobytes()
        print(f"{n:6s} same bits {same}" + ("" if same else f"  differ {np.mean(x != y):.2e}, max diff {np.abs(x.astype(float)-y).max():.2e}, rms {x.astype(float).std():.2e}"))
