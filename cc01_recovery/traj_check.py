"""Step 1 (trajectories only): is the removed christ-church-01 GT internally consistent, i.e. plausibly correct up to one
rigid transform? Compares SE(3)-aligned ATE of the released VILENS-SLAM and HBA trajectories against
  cc01: the OLD gt-tum.txt (revision cf9d44f, removed in 5db07d0)   cc02: the current, accepted gt-tum.txt (control)
Rigid alignment leaves ATE unchanged under any world-frame offset, so similar ATE = the old GT's *shape* is as good as an
accepted GT's; it says nothing about the offset itself (step 2 does that against the TLS map).
usage: python traj_check.py   (reads data/, writes results/traj_check.json)"""
import json
from pathlib import Path
import numpy as np

D = Path(__file__).parent / "data"; OUT = Path(__file__).parent / "results"; OUT.mkdir(exist_ok=True)

def tum(p):
    a = np.loadtxt(p, comments="#")
    return a[:, 0], a[:, 1:4], a[:, 4:8]

def match(ts_q, ts_ref, tol):
    j = np.clip(np.searchsorted(ts_ref, ts_q), 1, len(ts_ref) - 1)
    j = np.where(np.abs(ts_ref[j - 1] - ts_q) < np.abs(ts_ref[j] - ts_q), j - 1, j)
    ok = np.abs(ts_ref[j] - ts_q) <= tol
    return np.nonzero(ok)[0], j[ok], np.abs(ts_ref[j] - ts_q)

def umeyama_se3(X, Y):  # R, t minimising |R X + t - Y|
    mx, my = X.mean(0), Y.mean(0); U, _, Vt = np.linalg.svd((Y - my).T @ (X - mx))
    S = np.diag([1, 1, np.sign(np.linalg.det(U @ Vt))]); R = U @ S @ Vt
    return R, my - R @ mx

res = {}
for seq, gt in (("cc01", "cc01_gt-tum_OLD_cf9d44f.txt"), ("cc02", "cc02_gt-tum.txt")):
    tg, pg, _ = tum(D / gt)
    assert np.all(np.diff(tg) > 0), f"{gt}: timestamps not strictly increasing"
    res[seq] = dict(gt_file=gt, gt_poses=len(tg), gt_rate_hz=float(1 / np.median(np.diff(tg))), gt_duration_s=float(tg[-1] - tg[0]),
                    gt_path_m=float(np.linalg.norm(np.diff(pg, axis=0), axis=1).sum()))
    for est in ("vilens-slam", "hba"):
        te, pe, _ = tum(D / f"{seq}_{est}-tum.txt")
        qi, gi, dt = match(te, tg, 0.005)
        R, t = umeyama_se3(pe[qi], pg[gi]); e = np.linalg.norm(pe[qi] @ R.T + t - pg[gi], axis=1)
        res[seq][est] = dict(n_matched=int(len(qi)), n_est=int(len(te)), max_dt_ms=float(dt[qi].max() * 1e3) if len(qi) else None,
                             ate_rmse_m=float(np.sqrt((e ** 2).mean())), ate_median_m=float(np.median(e)), ate_max_m=float(e.max()),
                             align_yaw_deg=float(np.rad2deg(np.arctan2(R[1, 0], R[0, 0]))), align_t_m=t.tolist())
json.dump(res, open(OUT / "traj_check.json", "w"), indent=1)
for s, r in res.items():
    print(f"{s}: GT {r['gt_poses']} poses, {r['gt_rate_hz']:.1f} Hz, {r['gt_duration_s']:.0f} s, {r['gt_path_m']:.0f} m")
    for est in ("vilens-slam", "hba"):
        x = r[est]; print(f"   {est:11s} matched {x['n_matched']}/{x['n_est']} (max dt {x['max_dt_ms']:.2f} ms)  ATE rmse {x['ate_rmse_m']:.3f} m  median {x['ate_median_m']:.3f}  max {x['ate_max_m']:.3f}")
