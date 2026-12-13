"""
Turn overall_merfish.h5ad into a compact data file for the website hero.

Usage:
  python extract_heart.py /path/to/overall_merfish.h5ad ./public/data

Writes heart.json (columnar arrays, small enough to gzip well on GitHub Pages).
Nothing here is patient data. It is public MERFISH data from Farah et al., Nature 2024.
"""
import sys, json, numpy as np, anndata as ad

SRC = sys.argv[1]
OUT = sys.argv[2] if len(sys.argv) > 2 else "."
SAMPLE = "R78_4C12"      # SAN, AV ring and ventricular conduction system are clearest here
W = 1200                 # output width in SVG units; height follows the aspect ratio
N_OTHER = 14000          # cap on non-conduction cells kept (all conduction cells are kept)
SEED = 7
GENES = ["WT1","TTN","MYH6","HEY2","NPR3","BMP2"]   # one reveal gene per stage: epicardial, cardiomyocyte, atrial, ventricular, endocardial, conduction
CCS_COMMUNITIES = {"IFT/SAN", "AVN/AV Ring", "VCS"}

a = ad.read_h5ad(SRC)
a = a[a.obs["sample_id"] == SAMPLE].copy()
genes = [g for g in GENES if g in set(a.var_names)]

xy = np.asarray(a.obsm["spatial"], dtype=float)
x = xy[:, 0] - xy[:, 0].min()
y = xy[:, 1] - xy[:, 1].min()
s = W / x.max()
X = np.round(x * s).astype(int)
Y = np.round((y.max() - y) * s).astype(int)      # flip so the heart is upright
H = int(Y.max())

comm = a.obs["communities"].astype(str).values
is_ccs = np.isin(comm, list(CCS_COMMUNITIES))
rng = np.random.default_rng(SEED)
keep = np.where(is_ccs)[0]
other = np.where(~is_ccs)[0]
keep = np.concatenate([keep, rng.choice(other, size=min(N_OTHER, len(other)), replace=False)])
keep.sort()

pops = sorted(a.obs["populations"].astype(str).unique())
comms = sorted(set(comm))
pop_code = {p: i for i, p in enumerate(pops)}
comm_code = {c: i for i, c in enumerate(comms)}

expr = a[:, genes].X
expr = expr.toarray() if hasattr(expr, "toarray") else np.asarray(expr)
# per-gene 0..255, scaled to the 99th percentile so a few outliers do not wash everything out
q = np.percentile(expr, 99, axis=0); q[q == 0] = 1
E = np.clip(np.round(expr / q * 255), 0, 255).astype(int)

out = {
  "source": "Farah et al., Nature 2024 (CC BY 4.0). MERFISH, human fetal heart.",
  "sample": SAMPLE, "w": W, "h": H, "n": int(len(keep)),
  "populations": pops, "communities": comms, "genes": genes,
  "x": X[keep].tolist(), "y": Y[keep].tolist(),
  "pop": [pop_code[p] for p in a.obs["populations"].astype(str).values[keep]],
  "comm": [comm_code[c] for c in comm[keep]],
  "expr": {g: E[keep, i].tolist() for i, g in enumerate(genes)},
}
import os; os.makedirs(OUT, exist_ok=True)
path = os.path.join(OUT, "heart.json")
with open(path, "w") as f: json.dump(out, f, separators=(",", ":"))
print(f"wrote {path}: {len(keep)} cells, {len(genes)} genes, {os.path.getsize(path)/1e6:.2f} MB")
print("genes missing from the panel:", sorted(set(GENES) - set(genes)))
