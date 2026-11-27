"""Step 2: recover the christ-church-01 ground truth in the public TLS-map frame, with a known-good control.

Hypothesis (from the maintainer, issue #55): the removed gt-tum.txt (rev cf9d44f) is correct up to ONE rigid transform
T_fix (old map frame -> public map frame). Then GT_new(t) = T_fix @ GT_old(t).
Refuted if any of these fail (thresholds fixed before running, see README):
  R1 residual: per-scan median point-to-map distance of cc01 placed by GT_new is within 1.5x of cc02's under its
     accepted GT (same scans type, same map, same code), median over scans.
  R2 rigidity: T_fix fitted on the first half of the scans and on the second half agree within 2 cm / 0.05 deg.
  R3 no residual drift: a per-scan ICP refinement starting at GT_new moves scans no more than it moves cc02's scans under
     the accepted GT (median correction within 1.5x).
Inputs in data/ (see README for sources and SHA256). Output: results/recover_gt.json, results/cc01_gt-tum_recovered.txt,
figs/residual_cdf.png.  usage: python recover_gt.py [--every 5]
"""
import argparse, json, re, zipfile, time
from pathlib import Path
import numpy as np
import open3d as o3d
from scipy.spatial.transform import Rotation, Slerp

ap = argparse.ArgumentParser(); ap.add_argument("--every", type=int, default=5); ap.add_argument("--crop", type=float, default=40.0)
a = ap.parse_args()
HERE = Path(__file__).parent; D = HERE / "data"; OUT = HERE / "results"; FIG = HERE / "figs"; OUT.mkdir(exist_ok=True); FIG.mkdir(exist_ok=True)
T_BASE_LIDAR = np.eye(4); T_BASE_LIDAR[:3, :3] = Rotation.from_quat([0, 0, 1, 0]).as_matrix(); T_BASE_LIDAR[2, 3] = 0.124  # sensor.yaml
t0 = time.time(); log = lambda *s: print(f"[{time.time() - t0:6.0f}s]", *s, flush=True)

# ---------------------------------------------------------------- inputs
def tum(p):
    x = np.loadtxt(p, comments="#"); T = np.tile(np.eye(4), (len(x), 1, 1))
    T[:, :3, :3] = Rotation.from_quat(x[:, 4:8]).as_matrix(); T[:, :3, 3] = x[:, 1:4]
    return x[:, 0], T

def interp(ts, T, tq, max_gap=0.06):  # pose at query times; NaN where GT has a gap or tq is outside
    j = np.clip(np.searchsorted(ts, tq), 1, len(ts) - 1); ok = (tq >= ts[0]) & (tq <= ts[-1]) & (ts[j] - ts[j - 1] <= max_gap)
    out = np.full((len(tq), 4, 4), np.nan)
    for k in np.nonzero(ok)[0]:
        i0, i1 = j[k] - 1, j[k]; w = (tq[k] - ts[i0]) / (ts[i1] - ts[i0])
        R = Slerp([0, 1], Rotation.from_matrix(T[[i0, i1], :3, :3]))(w).as_matrix()
        out[k] = np.eye(4); out[k][:3, :3] = R; out[k][:3, 3] = (1 - w) * T[i0, :3, 3] + w * T[i1, :3, 3]
    return out

def read_pcd_xyz(buf):  # minimal binary/ascii PCD reader for x y z (fields read from the header)
    head, i = {}, 0
    while True:
        j = buf.index(b"\n", i); line = buf[i:j].decode().strip(); i = j + 1
        if line and not line.startswith("#"): k, *v = line.split(); head[k] = v
        if line.startswith("DATA"): break
    f, sz, ty, cn = head["FIELDS"], list(map(int, head["SIZE"])), head["TYPE"], list(map(int, head.get("COUNT", ["1"] * len(head["FIELDS"]))))
    n = int(head["POINTS"][0])
    if head["DATA"][0] == "ascii":
        arr = np.loadtxt(buf[i:].decode().splitlines(), ndmin=2); idx = [f.index(c) for c in "xyz"]; return arr[:, idx].astype(np.float64)
    assert head["DATA"][0] == "binary", head["DATA"]
    dt = np.dtype([(nm if nm != "_" else f"_pad{q}", {"F": "f", "U": "u", "I": "i"}[t] + str(s), (c,) if c > 1 else ()) for q, (nm, s, t, c) in enumerate(zip(f, sz, ty, cn))])
    rec = np.frombuffer(buf, dtype=dt, count=n, offset=i)
    xyz = np.stack([rec["x"], rec["y"], rec["z"]], 1).astype(np.float64)
    return xyz[np.isfinite(xyz).all(1)]

def scans(zip_path, every):
    z = zipfile.ZipFile(zip_path); names = sorted(n for n in z.namelist() if n.endswith(".pcd"))
    out = []
    for n in names[::every]:
        m = re.search(r"cloud_(\d+)_(\d+)\.pcd$", n); assert m, n
        out.append((int(m[1]) + int(m[2]) * 1e-9, read_pcd_xyz(z.read(n))))
    return out, len(names)

def pcd(x): p = o3d.geometry.PointCloud(); p.points = o3d.utility.Vector3dVector(x); return p
def tf(x, T): return x @ T[:3, :3].T + T[:3, 3]

# ---------------------------------------------------------------- map (114 M points, memory-mapped, cropped)
log("loading map")
mbuf = open(D / "cc_merged-cloud-1cm.pcd", "rb").read(2048); hdr_end = mbuf.index(b"DATA binary\n") + len(b"DATA binary\n")
n_map = int(re.search(rb"POINTS (\d+)", mbuf)[1])
mm = np.memmap(D / "cc_merged-cloud-1cm.pcd", mode="r", offset=hdr_end,
               dtype=np.dtype([("i", "f4"), ("rgb", "f4"), ("x", "f4"), ("y", "f4"), ("z", "f4"), ("pad", "u1", (4,))]), shape=(n_map,))
ts2, T2 = tum(D / "cc02_gt-tum.txt"); ts1_old, T1_old = tum(D / "cc01_gt-tum_OLD_cf9d44f.txt")

sc2, n2_all = scans(D / "cc02_undist-clouds.zip", a.every); log(f"cc02: {len(sc2)}/{n2_all} scans")
sc1, n1_all = scans(D / "cc01_undist-clouds.zip", a.every); log(f"cc01: {len(sc1)}/{n1_all} scans")

# frame hypothesis for the undistorted clouds, decided on the control (cc02): base frame vs lidar frame
xyz = np.stack([mm["x"], mm["y"], mm["z"]], 1)  # float32, ~1.4 GB
lo, hi = T2[:, :3, 3].min(0) - a.crop, T2[:, :3, 3].max(0) + a.crop
lo1, hi1 = T1_old[:, :3, 3].min(0), T1_old[:, :3, 3].max(0)
log(f"map {n_map} pts, bbox {xyz.min(0).round(1)} .. {xyz.max(0).round(1)}; cc02 GT bbox {lo.round(1)}..{hi.round(1)}; cc01 OLD GT bbox {lo1.round(1)}..{hi1.round(1)}")
del xyz
# voxelise in chunks (keeps RAM bounded): 5 cm for evaluation, 30 cm for global registration
def voxel_map(v):
    keep = []
    for s in range(0, n_map, 20_000_000):
        c = mm[s:s + 20_000_000]; x = np.stack([c["x"], c["y"], c["z"]], 1).astype(np.float64)
        keep.append(np.asarray(pcd(x).voxel_down_sample(v).points))
    return pcd(np.concatenate(keep)).voxel_down_sample(v)
map05 = voxel_map(0.05); log(f"map @5cm: {len(map05.points)} pts")
map30 = map05.voxel_down_sample(0.30); map30.estimate_normals(o3d.geometry.KDTreeSearchParamHybrid(radius=1.0, max_nn=30))
map05.estimate_normals(o3d.geometry.KDTreeSearchParamHybrid(radius=0.25, max_nn=30))
from scipy.spatial import cKDTree
kd05 = cKDTree(np.asarray(map05.points))

def nn_dist(x, maxpts=4000, seed=0):
    if len(x) > maxpts: x = x[np.random.default_rng(seed).choice(len(x), maxpts, replace=False)]
    return kd05.query(x, k=1, workers=-1)[0]

def per_scan_stats(sc, Tw, frame):
    meds, fr10, used = [], [], []
    for k, ((t, x), T) in enumerate(zip(sc, Tw)):
        if not np.isfinite(T).all(): continue
        x = x[(np.linalg.norm(x, axis=1) > 1.0) & (np.linalg.norm(x, axis=1) < 30.0)]  # near range: map coverage + sensor accuracy
        d = nn_dist(tf(x, T @ (T_BASE_LIDAR if frame == "lidar" else np.eye(4))), seed=k)
        meds.append(np.median(d)); fr10.append((d < 0.10).mean()); used.append(k)
    return np.array(meds), np.array(fr10), used

Tw2 = interp(ts2, T2, np.array([t for t, _ in sc2]))
frames = {}
for fr in ("base", "lidar"):
    m, f10, _ = per_scan_stats(sc2[::4], Tw2[::4], fr); frames[fr] = dict(median_of_scan_medians_m=float(np.median(m)), inlier10=float(np.median(f10)))
    log(f"control cc02, clouds in {fr} frame: median scan residual {np.median(m):.3f} m, inliers<10cm {np.median(f10):.2f}")
FRAME = min(frames, key=lambda k: frames[k]["median_of_scan_medians_m"]); T_SC = T_BASE_LIDAR if FRAME == "lidar" else np.eye(4)
log("cloud frame chosen on control:", FRAME)

# ---------------------------------------------------------------- control and broken case
r2_med, r2_f10, _ = per_scan_stats(sc2, Tw2, FRAME)
Tw1_old = interp(ts1_old, T1_old, np.array([t for t, _ in sc1]))
r1o_med, r1o_f10, _ = per_scan_stats(sc1, Tw1_old, FRAME)
log(f"cc02 accepted GT: median {np.median(r2_med):.3f} m | cc01 OLD GT: median {np.median(r1o_med):.3f} m; cc01 scans without GT pose: {int((~np.isfinite(Tw1_old).all((1, 2))).sum())}")

# ---------------------------------------------------------------- fit T_fix: aggregate scans in the OLD frame, global + ICP
def aggregate(sc, Tw, sel, v):
    pts = [tf(x[(np.linalg.norm(x, axis=1) > 1) & (np.linalg.norm(x, axis=1) < 30)], T @ T_SC) for k, ((t, x), T) in enumerate(zip(sc, Tw)) if k in sel and np.isfinite(T).all()]
    return pcd(np.concatenate(pts)).voxel_down_sample(v)

def fit_fix(sel, init=None):
    src30 = aggregate(sc1, Tw1_old, sel, 0.30); src30.estimate_normals(o3d.geometry.KDTreeSearchParamHybrid(radius=1.0, max_nn=30))
    if init is None:
        feat = lambda p: o3d.pipelines.registration.compute_fpfh_feature(p, o3d.geometry.KDTreeSearchParamHybrid(radius=1.5, max_nn=100))
        g = o3d.pipelines.registration.registration_ransac_based_on_feature_matching(
            src30, map30, feat(src30), feat(map30), True, 0.9,
            o3d.pipelines.registration.TransformationEstimationPointToPoint(False), 3,
            [o3d.pipelines.registration.CorrespondenceCheckerBasedOnEdgeLength(0.9), o3d.pipelines.registration.CorrespondenceCheckerBasedOnDistance(0.9)],
            o3d.pipelines.registration.RANSACConvergenceCriteria(2_000_000, 0.9999))
        init = g.transformation; log(f"  global RANSAC fitness {g.fitness:.3f} rmse {g.inlier_rmse:.3f}")
    T = init
    for v, dmax in ((0.30, 2.0), (0.30, 0.8), (0.10, 0.3), (0.05, 0.12)):
        src = src30 if v == 0.30 else aggregate(sc1, Tw1_old, sel, v)
        tgt = map30 if v == 0.30 else map05
        if not src.has_normals(): src.estimate_normals(o3d.geometry.KDTreeSearchParamHybrid(radius=4 * v, max_nn=30))
        r = o3d.pipelines.registration.registration_icp(src, tgt, dmax, T, o3d.pipelines.registration.TransformationEstimationPointToPlane(),
                                                        o3d.pipelines.registration.ICPConvergenceCriteria(max_iteration=60))
        T = r.transformation; log(f"  ICP v={v} dmax={dmax}: fitness {r.fitness:.3f} rmse {r.inlier_rmse:.4f}")
    return np.asarray(T), r

allk = set(range(len(sc1)))
T_fix, r_all = fit_fix(allk)
half = len(sc1) // 2
T_A, _ = fit_fix(set(range(half)), init=T_fix); T_B, _ = fit_fix(set(range(half, len(sc1))), init=T_fix)
def dT(Ta, Tb): D_ = np.linalg.inv(Ta) @ Tb; return float(np.linalg.norm(D_[:3, 3])), float(np.rad2deg(Rotation.from_matrix(D_[:3, :3]).magnitude()))
R2 = dT(T_A, T_B)

Tw1_new = np.einsum("ij,njk->nik", T_fix, Tw1_old)
r1n_med, r1n_f10, _ = per_scan_stats(sc1, Tw1_new, FRAME)

# ---------------------------------------------------------------- R3: per-scan ICP correction from the GT pose (both sequences)
def corrections(sc, Tw, step=3):
    out = []
    for k in range(0, len(sc), step):
        T = Tw[k]
        if not np.isfinite(T).all(): continue
        x = sc[k][1]; x = x[(np.linalg.norm(x, axis=1) > 1) & (np.linalg.norm(x, axis=1) < 30)]
        s = pcd(tf(x, T @ T_SC)).voxel_down_sample(0.05); s.estimate_normals(o3d.geometry.KDTreeSearchParamHybrid(radius=0.25, max_nn=30))
        r = o3d.pipelines.registration.registration_icp(s, map05, 0.15, np.eye(4), o3d.pipelines.registration.TransformationEstimationPointToPlane(),
                                                        o3d.pipelines.registration.ICPConvergenceCriteria(max_iteration=40))
        out.append(dT(np.eye(4), np.asarray(r.transformation)))
    return np.array(out)
c2 = corrections(sc2, Tw2); c1 = corrections(sc1, Tw1_new)

res = dict(
    inputs=dict(map_points=n_map, map_eval_voxel_m=0.05, scans_used=dict(cc01=len(sc1), cc02=len(sc2)), scans_total=dict(cc01=n1_all, cc02=n2_all),
                every=a.every, range_m=[1, 30], cloud_frame_chosen=FRAME, frame_test=frames),
    T_fix=T_fix.tolist(), T_fix_translation_m=float(np.linalg.norm(T_fix[:3, 3])), T_fix_rotation_deg=float(np.rad2deg(Rotation.from_matrix(T_fix[:3, :3]).magnitude())),
    T_fix_euler_zyx_deg=Rotation.from_matrix(T_fix[:3, :3]).as_euler("zyx", degrees=True).tolist(),
    final_icp=dict(fitness=r_all.fitness, rmse=r_all.inlier_rmse),
    residual=dict(cc02_accepted=dict(median=float(np.median(r2_med)), p90=float(np.percentile(r2_med, 90)), inlier10=float(np.median(r2_f10))),
                  cc01_old=dict(median=float(np.median(r1o_med)), p90=float(np.percentile(r1o_med, 90)), inlier10=float(np.median(r1o_f10))),
                  cc01_recovered=dict(median=float(np.median(r1n_med)), p90=float(np.percentile(r1n_med, 90)), inlier10=float(np.median(r1n_f10)))),
    R2_halves=dict(dtrans_m=R2[0], drot_deg=R2[1]),
    R3_corrections=dict(cc02_median_m=float(np.median(c2[:, 0])), cc02_median_deg=float(np.median(c2[:, 1])),
                        cc01_median_m=float(np.median(c1[:, 0])), cc01_median_deg=float(np.median(c1[:, 1])),
                        cc02_p90_m=float(np.percentile(c2[:, 0], 90)), cc01_p90_m=float(np.percentile(c1[:, 0], 90))))
res["verdict"] = dict(R1=bool(np.median(r1n_med) <= 1.5 * np.median(r2_med)), R2=bool(R2[0] <= 0.02 and R2[1] <= 0.05),
                      R3=bool(np.median(c1[:, 0]) <= 1.5 * np.median(c2[:, 0])))
json.dump(res, open(OUT / "recover_gt.json", "w"), indent=1)

# recovered trajectory: every OLD pose, re-expressed in the public map frame (TUM, same timestamps, 9 decimals)
x = np.loadtxt(D / "cc01_gt-tum_OLD_cf9d44f.txt", dtype=str)
T1_new_all = np.einsum("ij,njk->nik", T_fix, T1_old); q = Rotation.from_matrix(T1_new_all[:, :3, :3]).as_quat()
with open(OUT / "cc01_gt-tum_recovered.txt", "w") as f:
    f.write(f"# christ-church-01 GT re-expressed in the public christ-church TLS frame: T_fix @ T_old (T_fix in recover_gt.json). UNOFFICIAL.\n")
    for s, T, qq in zip(x[:, 0], T1_new_all, q):
        f.write(f"{s} {T[0, 3]:.9f} {T[1, 3]:.9f} {T[2, 3]:.9f} {qq[0]:.12f} {qq[1]:.12f} {qq[2]:.12f} {qq[3]:.12f}\n")

import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig, ax = plt.subplots(figsize=(6.4, 3.8), constrained_layout=True)
for v, lab, col in ((r2_med, "christ-church-02, accepted GT (control)", "#2a78d6"), (r1n_med, "christ-church-01, recovered GT", "#1baf7a"),
                    (r1o_med, "christ-church-01, removed GT (old frame)", "#eb6834")):
    s = np.sort(v); ax.plot(s, np.arange(1, len(s) + 1) / len(s), lw=2, color=col, label=lab)
ax.set_xscale("log"); ax.set_xlabel("per-scan median distance to TLS map (m)", fontsize=9); ax.set_ylabel("fraction of scans", fontsize=9)
ax.grid(True, color="#e6e6e3", lw=0.6); [ax.spines[s].set_visible(False) for s in ("top", "right")]; ax.legend(fontsize=8, frameon=False)
fig.savefig(FIG / "residual_cdf.png", dpi=160, facecolor="#fcfcfb")
log(json.dumps(res["residual"]), json.dumps(res["R2_halves"]), json.dumps(res["R3_corrections"]), json.dumps(res["verdict"]))
