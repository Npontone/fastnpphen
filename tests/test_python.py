import os, sys, time, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
import npphen_fast as nf
import csv
rows = list(csv.DictReader(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "phents.csv"))))
d = np.array([r["dates"] for r in rows], dtype="datetime64[D]")
x = np.array([float(r["NDVI"]) if r["NDVI"] != "NA" else np.nan for r in rows])
days, v = nf.phen(x, d, 2, "16-days", (0, 10000))
print("phen", v[:3])                          # R: NA 4729.459 4709.419
a = nf.extreme_anom(x, d, 2, np.arange(1, 424), np.arange(424, 930), (0, 10000))
print("anom", a["anomalies"][:3], "rfd", a["rfd"][:6])   # R: 371.6212 -1171.3387 NA | 47 97 NA 69 81 93
X = np.repeat(x[:, None, None], 4, axis=1).repeat(4, axis=2) + np.random.default_rng(0).normal(0, 50, (929, 4, 4))
t = time.perf_counter(); _, m = nf.phen_map(X, d, 1, "16-days", (0, 10000)); print("phen_map", m.shape, f"{time.perf_counter()-t:.2f} s")
