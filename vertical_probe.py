"""EXPLORATORY (not pre-registered): where does the vertical part of the discrepancy come from?
At a given pose, take scan points matched (< 10 cm) to near-horizontal map surfaces (|n_z| > 0.9) and compute the signed
vertical residual e = (q - m)_z. Split by whether the point is below the sensor (ground, stairs) or above it (arches,
ceilings, overhangs).
  pose too low by d   -> e ~ -d for both groups (same sign)
  range over-read by b -> e < 0 below and e > 0 above (opposite signs)
usage: python vertical_probe.py <seq> <traj> <map_cache.npz> [--every 5]   -> results/vertical_<seq>.json"""
import sys, json, re, zipfile, argparse
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

ap = argparse.ArgumentParser(); ap.add_argument("seq"); ap.add_argument("traj"); ap.add_argument("cache"); ap.add_argument("--every", type=int, default=5)
ap.add_argument("--results-dir", type=Path, default=Path(__file__).parent / "results")
a = ap.parse_args(); H = Path(__file__).parent; D = H / "data"
z = np.load(a.cache); MP = z["pts"].astype(float); MN = z["nrm"].astype(float); tree = cKDTree(MP)
x = np.loadtxt(a.traj, comments="#"); ts = x[:, 0]
aud = {json.loads(l)["name"]: json.loads(l) for l in open(a.results_dir / f"audit_{a.seq}.jsonl")}
def pcd_xyz(buf):
    i = buf.index(b"DATA binary\n") + 12; h = buf[:i].decode(); g = lambda k: re.search(k + r" (.*)", h)[1].split()
    dt = np.dtype([(nm if nm != "_" else f"_p{j}", {"F": "f", "U": "u", "I": "i"}[ty] + sz, (int(cn),) if int(cn) > 1 else ())
                   for j, (nm, sz, ty, cn) in enumerate(zip(g("FIELDS"), g("SIZE"), g("TYPE"), g("COUNT")))])
    r = np.frombuffer(buf, dt, int(g("POINTS")[0]), i); p = np.stack([r["x"], r["y"], r["z"]], 1).astype(float); return p[np.isfinite(p).all(1)]
def vres(T, p):
    q = p @ T[:3, :3].T + T[:3, 3]; d, j = tree.query(q, distance_upper_bound=0.10, workers=-1); v = np.isfinite(d)
    q, m, n = q[v], MP[j[v]], MN[j[v]]; h = np.abs(n[:, 2]) > 0.9; e = (q - m)[h, 2]; zs = T[2, 3]
    lo, hi = q[h, 2] < zs - 0.5, q[h, 2] > zs + 0.5
    return e[lo], e[hi]
zf = zipfile.ZipFile(D / f"{a.seq}_undist-clouds.zip"); names = sorted(n for n in zf.namelist() if n.endswith(".pcd"))[:: a.every]
acc = {k: [] for k in ("gt_below", "gt_above", "aud_below", "aud_above")}; per_scan = []
for nm in names:
    r = aud.get(nm)
    if r is None or "skipped" in r: continue
    j = int(np.argmin(np.abs(ts - r["t"]))); T = np.eye(4); T[:3, :3] = Rotation.from_quat(x[j, 4:8]).as_matrix(); T[:3, 3] = x[j, 1:4]
    p = pcd_xyz(zf.read(nm)); rg = np.linalg.norm(p, axis=1); p = p[(rg > 1) & (rg < 40)]
    gb, ga = vres(T, p); ab, aa = vres(np.array(r["T_mine"]), p)
    for k, v in zip(acc, (gb, ga, ab, aa)): acc[k].append(v)
    per_scan.append(dict(name=nm, n_below=len(gb), n_above=len(ga), gt_below_med=float(np.median(gb)) if len(gb) else None,
                         gt_above_med=float(np.median(ga)) if len(ga) > 50 else None))
out = {k: dict(n_points=int(sum(len(v) for v in vs)), median_mm=1e3 * float(np.median(np.concatenate(vs))) if sum(len(v) for v in vs) else None)
       for k, vs in acc.items()}
out["n_scans"] = len(per_scan); out["scans_with_50plus_overhead_pts"] = sum(1 for s in per_scan if s["gt_above_med"] is not None)
pa = [s for s in per_scan if s["gt_above_med"] is not None]
out["paired_scans_gt"] = dict(n=len(pa), below_median_mm=1e3 * float(np.median([s["gt_below_med"] for s in pa])) if pa else None,
                              above_median_mm=1e3 * float(np.median([s["gt_above_med"] for s in pa])) if pa else None)
json.dump(dict(summary=out, per_scan=per_scan), open(a.results_dir / f"vertical_{a.seq}.json", "w"), indent=1)
print(a.seq, json.dumps(out))
