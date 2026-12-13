"""Checks the PyWGCNA environment; exits non-zero on any problem.

1. numpy / pandas / PyWGCNA versions match what was tested
2. numpy uses the system OpenBLAS 0.3.31 (not a bundled copy)
3. a small end-to-end PyWGCNA run (preprocess + findModules) on simulated data
   with 4 built-in gene modules finds modules
"""
import os, sys, tempfile, importlib.metadata as md
import numpy as np, pandas as pd, threadpoolctl

want = {"numpy": "2.3.5", "pandas": "2.3.3", "PyWGCNA": "2.2.1"}
have = {k: md.version(k) for k in want}
print("versions:", have)
bad = [k for k in want if have[k] != want[k]]

blas = [i for i in threadpoolctl.threadpool_info() if i["user_api"] == "blas"]
for i in blas:
    print("BLAS:", i["internal_api"], i["version"], os.path.realpath(i["filepath"]))
if not any(i["internal_api"] == "openblas" and i["version"].startswith("0.3.31")
           and os.path.realpath(i["filepath"]).startswith("/usr/lib/") for i in blas):
    bad.append("system OpenBLAS 0.3.31 not used by numpy")

import PyWGCNA
rng = np.random.default_rng(1)
n_samples, n_per_module, n_modules = 60, 150, 4
factors = rng.normal(size=(n_samples, n_modules))
cols = [factors[:, m:m + 1] + rng.normal(scale=1.0, size=(n_samples, n_per_module)) for m in range(n_modules)]
X = np.hstack(cols + [rng.normal(size=(n_samples, 100))]) + 8
expr = pd.DataFrame(X, index=[f"S{i}" for i in range(n_samples)],
                    columns=[f"G{i}" for i in range(X.shape[1])])
with tempfile.TemporaryDirectory() as out:
    w = PyWGCNA.WGCNA(name="check", species="homo sapiens", geneExp=expr,
                      outputPath=out + "/", save=False, minModuleSize=30,
                      powers=[6])  # fixed power: simulated data need not be scale-free
    w.preprocess(show=False)
    w.findModules()
    mods = w.datExpr.var["moduleColors"].value_counts()
print("modules found:", mods.to_dict())
if (mods.index != "grey").sum() < 3:
    bad.append("PyWGCNA found fewer than 3 modules in simulated data")

if bad:
    print("FAILED:", bad); sys.exit(1)
print("PyWGCNA environment OK")
