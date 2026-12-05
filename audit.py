"""Per-scan audit of a map-registered ground-truth trajectory (see PREREGISTRATION.md).

usage: python audit.py --seq cc02 --traj data/cc02_gt-tum.txt [--every 1]
       python audit.py --seq cc01 --traj ../02_spires_cc01_gt/results/cc01_gt-tum_recovered.txt --every 2
First run builds a content-addressed 2 cm TLS map cache.
Appends one JSON line per scan to runs/audit_<seq>.jsonl by default (manifest-checked resume).

ICP: point-to-plane Gauss-Newton, left update T <- exp([dt, dw]) T in the map frame, Huber weights
(k = 1.345 x 1.4826 MAD), correspondence gates 0.5 / 0.25 / 0.12 / 0.06 m. Residual r = n . (R p + t - m),
Jacobian [n^T, (q x n)^T]. Fisher covariance sigma^2 H^-1 with sigma^2 = sum w r^2 / (sum w - 6).
"""
import argparse, json, os, platform, re, tempfile, time, zipfile
from pathlib import Path
from importlib.metadata import version
import numpy as np
from run_manifest import bind_output, completed_names, file_identity, fingerprint, lock_output
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

H = Path(__file__).parent; D = H / "data"; C = H / "cache"; C.mkdir(exist_ok=True)
ap = argparse.ArgumentParser(); ap.add_argument("--seq", required=True); ap.add_argument("--traj", required=True)
ap.add_argument("--every", type=int, default=1); ap.add_argument("--map", default="cc_merged-cloud-1cm.pcd"); ap.add_argument("--site", default="cc")
ap.add_argument("--crop_trajs", nargs="*", default=None, help="trajectories that define the map crop (default: christ-church 01+02)"); ap.add_argument("--n_fit", type=int, default=20000); ap.add_argument("--n_hold", type=int, default=10000)
ap.add_argument('--output-dir', type=Path, default=H / 'runs', help='directory for new per-scan records and manifests')
a = ap.parse_args()
if min(a.every, a.n_fit, a.n_hold) < 1:
    ap.error('every, n_fit and n_hold must be positive')
if not re.fullmatch(r'[A-Za-z0-9_-]+', a.seq) or not re.fullmatch(r'[A-Za-z0-9_-]+', a.site):
    ap.error('seq and site must be simple identifiers')
a.output_dir.mkdir(parents=True, exist_ok=True)
out = a.output_dir / f'audit_{a.seq}.jsonl'
run_lock = lock_output(out)
if out.exists() and out.stat().st_size and not out.with_suffix('.manifest.json').exists():
    raise ValueError(f'Cannot resume historical records: {out}; choose a new --output-dir')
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
    P = np.concatenate([tum(c)[1][:, :3, 3] for c in crop_paths])
    lo, hi = P.min(0) - [45, 45, 25], P.max(0) + [45, 45, 25]
    keep = []
    for s in range(0, n, 20_000_000):
        c = mm[s:s + 20_000_000]; x = np.stack([c["x"], c["y"], c["z"]], 1)
        x = x[np.all((x >= lo) & (x <= hi), 1)].astype(np.float64)
        p = o3d.geometry.PointCloud(); p.points = o3d.utility.Vector3dVector(x); keep.append(np.asarray(p.voxel_down_sample(0.02).points))
    p = o3d.geometry.PointCloud(); p.points = o3d.utility.Vector3dVector(np.concatenate(keep)); p = p.voxel_down_sample(0.02)
    p.estimate_normals(o3d.geometry.KDTreeSearchParamHybrid(radius=0.08, max_nn=20))
    with tempfile.NamedTemporaryFile(dir=C, suffix='.npz', delete=False) as stream:
        tmp = Path(stream.name)
        try:
            np.savez(stream, pts=np.asarray(p.points, np.float32), nrm=np.asarray(p.normals, np.float32), lo=lo, hi=hi)
            stream.flush()
            os.fsync(stream.fileno())
            os.replace(tmp, CACHE)
        finally:
            tmp.unlink(missing_ok=True)

crop_paths = [Path(c) for c in (a.crop_trajs or [D / "cc02_gt-tum.txt", H / "cc01_recovery/results/cc01_gt-tum_recovered.txt"])]
log("hashing inputs and configuration")
runtime = {'python': platform.python_version(), **{name: version(name) for name in ('numpy', 'scipy', 'open3d')}}
implementation = [file_identity(H / name) for name in ('audit.py', 'run_manifest.py')]
map_contract = {'source': file_identity(D / a.map), 'crop': [file_identity(c) for c in crop_paths],
                'implementation': implementation, 'runtime': runtime, 'voxel_m': 0.02,
                'crop_margin_m': [45, 45, 25], 'normal_radius_m': 0.08, 'normal_max_nn': 20}
CACHE = C / f"map_2cm_{fingerprint(map_contract)}.npz"
with lock_output(CACHE):
    if not CACHE.exists():
        log("building map cache")
        build_map()
    cache_identity = file_identity(CACHE)
    with np.load(CACHE, allow_pickle=False) as z:
        MP, MN = z["pts"].astype(np.float64), z["nrm"].astype(np.float64)
if MP.ndim != 2 or MP.shape[1] != 3 or MN.shape != MP.shape or len(MP) == 0:
    raise ValueError("Invalid cached map shape")
contract = {'seq': a.seq, 'site': a.site, 'every': a.every, 'n_fit': a.n_fit, 'n_hold': a.n_hold,
            'trajectory': file_identity(Path(a.traj)), 'scan_archive': file_identity(D / f"{a.seq}_undist-clouds.zip"),
            'map': map_contract, 'cache': cache_identity, 'cache_path': str(CACHE.relative_to(H)),
            'implementation': implementation, 'runtime': runtime}
manifest = bind_output(out, contract)
log("run manifest", manifest, "cache", CACHE)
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
done = completed_names(out)
if not done.issubset(names):
    raise ValueError("Existing scan names do not belong to this configuration")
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
fo.close()
zf.close()
run_lock.close()
log("done", out)
