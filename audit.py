"""Per-scan audit of a map-registered ground-truth trajectory (see PREREGISTRATION.md).

usage: python audit.py --seq cc02 --traj data/cc02_gt-tum.txt [--every 1]
       python audit.py --seq cc01 --traj ../02_spires_cc01_gt/results/cc01_gt-tum_recovered.txt --every 2
First run builds cache/map_2cm.npz (TLS map cropped to both trajectories, 2 cm voxels, normals).
Appends one JSON line per scan to results/audit_<seq>.jsonl (resumable).

ICP: point-to-plane Gauss-Newton, left update T <- exp([dt, dw]) T in the map frame, Huber weights
(k = 1.345 x 1.4826 MAD), correspondence gates 0.5 / 0.25 / 0.12 / 0.06 m. Residual r = n . (R p + t - m),
Jacobian [n^T, (q x n)^T]. Fisher covariance sigma^2 H^-1 with sigma^2 = sum w r^2 / (sum w - 6).
"""
import argparse, json, re, time, zipfile
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

H = Path(__file__).parent; D = H / "data"; C = H / "cache"; C.mkdir(exist_ok=True)
ap = argparse.ArgumentParser(); ap.add_argument("--seq", required=True); ap.add_argument("--traj", required=True)
ap.add_argument("--every", type=int, default=1); ap.add_argument("--map", default="cc_merged-cloud-1cm.pcd"); ap.add_argument("--site", default="cc")
ap.add_argument("--crop_trajs", nargs="*", default=None, help="trajectories that define the map crop (default: christ-church 01+02)"); ap.add_argument("--n_fit", type=int, default=20000); ap.add_argument("--n_hold", type=int, default=10000)
a = ap.parse_args()
t0 = time.time(); log = lambda *s: print(f"[{time.time() - t0:6.0f}s]", *s, flush=True)

def tum(p):
    x = np.loadtxt(p, comments="#"); T = np.tile(np.eye(4), (len(x), 1, 1))
    T[:, :3, :3] = Rotation.from_quat(x[:, 4:8]).as_matrix(); T[:, :3, 3] = x[:, 1:4]; return x[:, 0], T

# ------------------------------------------------------------------ map cache
def build_map():
    import open3d as o3d
    f = D / a.map; head = open(f, "rb").read(2048); off = head.index(b"DATA binary\n") + 12
    n = int(re.search(rb"POINTS (\d+)", head)[1])
    h = head[:off].decode(); g = lambda k: re.search(k + r" (.*)", h)[1].split()  # build the record type from the header
    dt = np.dtype([(nm if nm != "_" else f"_p{j}", {"F": "f", "U": "u", "I": "i"}[ty] + sz, (int(cn),) if int(cn) > 1 else ())
                   for j, (nm, sz, ty, cn) in enumerate(zip(g("FIELDS"), g("SIZE"), g("TYPE"), g("COUNT")))])
    mm = np.memmap(f, mode="r", offset=off, shape=(n,), dtype=dt)
    crop = a.crop_trajs or [D / "cc02_gt-tum.txt", H / "cc01_recovery/results/cc01_gt-tum_recovered.txt"]
    P = np.concatenate([tum(c)[1][:, :3, 3] for c in crop])
    lo, hi = P.min(0) - [45, 45, 25], P.max(0) + [45, 45, 25]
    keep = []
    for s in range(0, n, 20_000_000):
        c = mm[s:s + 20_000_000]; x = np.stack([c["x"], c["y"], c["z"]], 1)
        x = x[np.all((x >= lo) & (x <= hi), 1)].astype(np.float64)
        p = o3d.geometry.PointCloud(); p.points = o3d.utility.Vector3dVector(x); keep.append(np.asarray(p.voxel_down_sample(0.02).points))
    p = o3d.geometry.PointCloud(); p.points = o3d.utility.Vector3dVector(np.concatenate(keep)); p = p.voxel_down_sample(0.02)
    p.estimate_normals(o3d.geometry.KDTreeSearchParamHybrid(radius=0.08, max_nn=20))
    np.savez(CACHE, pts=np.asarray(p.points, np.float32), nrm=np.asarray(p.normals, np.float32), lo=lo, hi=hi)
CACHE = C / ("map_2cm.npz" if a.site == "cc" else f"map_2cm_{a.site}.npz")
if not CACHE.exists(): log("building map cache"); build_map()
z = np.load(CACHE); MP, MN = z["pts"].astype(np.float64), z["nrm"].astype(np.float64)
log(f"map: {len(MP)} pts @2cm"); tree = cKDTree(MP); log("kd-tree built")

# ------------------------------------------------------------------ scans
def pcd_xyz(buf):
    i = buf.index(b"DATA binary\n") + 12; h = buf[:i].decode()
    g = lambda k: re.search(k + r" (.*)", h)[1].split()
    dt = np.dtype([(nm if nm != "_" else f"_p{j}", {"F": "f", "U": "u", "I": "i"}[ty] + sz, (int(cn),) if int(cn) > 1 else ())
                   for j, (nm, sz, ty, cn) in enumerate(zip(g("FIELDS"), g("SIZE"), g("TYPE"), g("COUNT")))])
    r = np.frombuffer(buf, dt, int(g("POINTS")[0]), i); x = np.stack([r["x"], r["y"], r["z"]], 1).astype(float); return x[np.isfinite(x).all(1)]

def exp_left(T, d):
    E = np.eye(4); E[:3, :3] = Rotation.from_rotvec(d[3:]).as_matrix(); E[:3, 3] = d[:3]; return E @ T

def icp(T, p, gates=(0.5, 0.25, 0.12, 0.06), iters=12):
    for g in gates:
        for _ in range(iters):
            q = p @ T[:3, :3].T + T[:3, 3]; dist, j = tree.query(q, distance_upper_bound=g, workers=-1); v = np.isfinite(dist)
            if v.sum() < 200: return T, None
            q, m, n = q[v], MP[j[v]], MN[j[v]]; r = np.einsum("ij,ij->i", n, q - m)
            s = max(1.4826 * np.median(np.abs(r)), 0.003); k = 1.345 * s; w = np.minimum(1.0, k / np.maximum(np.abs(r), 1e-12))
            J = np.c_[n, np.cross(q, n)]; Hm = (J * w[:, None]).T @ J; gr = (J * w[:, None]).T @ r
            d = -np.linalg.solve(Hm, gr); T = exp_left(T, d)
            if np.linalg.norm(d[:3]) < 1e-5 and np.linalg.norm(d[3:]) < 1e-6: break
    s2 = float((w * r ** 2).sum() / (w.sum() - 6)); Hn = Hm / w.sum()
    return T, dict(n=int(v.sum()), sigma2=s2, cov=(s2 * np.linalg.inv(Hm)).tolist(), eig_min=float(np.linalg.eigvalsh(Hn[:3, :3])[0]),
                   eig_all=np.linalg.eigvalsh(Hn).tolist(), mad_m=float(s))

def holdout_residual(T, p):
    q = p @ T[:3, :3].T + T[:3, 3]; dist, j = tree.query(q, distance_upper_bound=0.2, workers=-1); v = np.isfinite(dist)
    r = np.abs(np.einsum("ij,ij->i", MN[j[v]], q[v] - MP[j[v]])); return float(np.median(r)), float(np.mean(np.minimum(r, 0.05))), int(v.sum())

def dpose(A, B):  # translation (m, map frame, A - B) and rotation angle (deg) between two poses
    return (A[:3, 3] - B[:3, 3]).tolist(), float(np.rad2deg(Rotation.from_matrix(A[:3, :3] @ B[:3, :3].T).magnitude()))

ts, TG = tum(a.traj); zf = zipfile.ZipFile(D / f"{a.seq}_undist-clouds.zip")
names = sorted(n for n in zf.namelist() if n.endswith(".pcd"))[:: a.every]
out = H / f"results/audit_{a.seq}.jsonl"; done = {json.loads(l)["name"] for l in open(out)} if out.exists() else set()
fo = open(out, "a")
for k, nm in enumerate(names):
    if nm in done: continue
    mt = re.search(r"cloud_(\d+)_(\d+)", nm); t = int(mt[1]) + int(mt[2]) * 1e-9; j = int(np.argmin(np.abs(ts - t)))
    if abs(ts[j] - t) > 0.0005: fo.write(json.dumps(dict(name=nm, t=t, skipped="no GT pose within 0.5 ms")) + "\n"); continue
    x = pcd_xyz(zf.read(nm)); rg = np.linalg.norm(x, axis=1); x = x[(rg > 1) & (rg < 40)]
    rng = np.random.default_rng(k); x = x[rng.permutation(len(x))]
    hold, fit = x[: a.n_hold], x[a.n_hold: a.n_hold + a.n_fit]
    az = np.rad2deg(np.arctan2(fit[:, 1], fit[:, 0])) + 180; even = (az // 20).astype(int) % 2 == 0
    Tg = TG[j]; Tm, im = icp(Tg, fit)
    if im is None: fo.write(json.dumps(dict(name=nm, t=t, skipped="ICP lost")) + "\n"); continue
    Te, ie = icp(Tg, fit[even]); To, io = icp(Tg, fit[~even])
    pert = []
    for s in range(3):
        r2 = np.random.default_rng(1000 * k + s); dlt = np.r_[r2.normal(size=3), np.deg2rad(r2.normal(size=3))]
        dlt[:3] *= 0.10 / np.linalg.norm(dlt[:3]); dlt[3:] *= np.deg2rad(1.0) / np.linalg.norm(dlt[3:])
        Tp, _ = icp(exp_left(Tg, dlt), fit); pert.append(dpose(Tp, Tm))
    rec = dict(name=nm, t=t, idx=k, pos_gt=Tg[:3, 3].tolist(),
               d_mine_gt=dpose(Tm, Tg), d_even_odd=dpose(Te, To) if ie and io else None,
               d_even_gt=dpose(Te, Tg) if ie else None, d_odd_gt=dpose(To, Tg) if io else None,
               d_even_mine=dpose(Te, Tm) if ie else None, d_odd_mine=dpose(To, Tm) if io else None,
               pert_spread=pert, hold_gt=holdout_residual(Tg, hold), hold_mine=holdout_residual(Tm, hold),
               fisher=im, T_mine=Tm.tolist())
    fo.write(json.dumps(rec) + "\n"); fo.flush()
    if k % 25 == 0:
        dt_ = np.linalg.norm(rec["d_mine_gt"][0]); eo = np.linalg.norm(rec["d_even_odd"][0]) / 2 if rec["d_even_odd"] else np.nan
        log(f"{a.seq} {k}/{len(names)} |d|={100 * dt_:.2f}cm {rec['d_mine_gt'][1]:.3f}deg  sigma_split={100 * eo:.2f}cm  "
            f"hold med gt {1000 * rec['hold_gt'][0]:.1f}mm mine {1000 * rec['hold_mine'][0]:.1f}mm  pert max {100 * max(np.linalg.norm(p[0]) for p in pert):.2f}cm")
log("done", out)
