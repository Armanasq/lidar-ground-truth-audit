"""Analysis of the ground-truth audit. Section 1 applies PREREGISTRATION.md; the rest is reported as listed there or
marked exploratory. usage: python analyse.py cc02 data/cc02_gt-tum.txt [cc01 <traj>] -> results/summary_<seq>.json, figs/"""
import argparse, json
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation
from scipy.stats import spearmanr

H = Path(__file__).parent; D = H / "data"
def tum(p):
    x = np.loadtxt(p, comments="#"); T = np.tile(np.eye(4), (len(x), 1, 1))
    T[:, :3, :3] = Rotation.from_quat(x[:, 4:8]).as_matrix(); T[:, :3, 3] = x[:, 1:4]; return x[:, 0], T
def nearest(ts, t): j = np.clip(np.searchsorted(ts, t), 1, len(ts) - 1); return np.where(np.abs(ts[j - 1] - t) < np.abs(ts[j] - t), j - 1, j)
def umeyama(X, Y):
    mx, my = X.mean(0), Y.mean(0); U, _, Vt = np.linalg.svd((Y - my).T @ (X - mx)); S = np.diag([1, 1, np.sign(np.linalg.det(U @ Vt))]); R = U @ S @ Vt
    return R, my - R @ mx
def rpe(Tref, Test, k):  # translational RPE over index pairs (i, i+k)
    e = [np.linalg.norm((np.linalg.inv(np.linalg.inv(Tref[i]) @ Tref[i + k]) @ (np.linalg.inv(Test[i]) @ Test[i + k]))[:3, 3]) for i in range(len(Tref) - k)]
    return np.array(e)

def analyse(seq, traj):
    R = [json.loads(l) for l in open(results_dir / f"audit_{seq}.jsonl")]; skipped = [r for r in R if "skipped" in r]; R = sorted([r for r in R if "skipped" not in r], key=lambda r: r["t"])
    ts, TG = tum(traj); t = np.array([r["t"] for r in R]); Tg = TG[nearest(ts, t)]; Tm = np.array([r["T_mine"] for r in R])
    dW = Tm[:, :3, 3] - Tg[:, :3, 3]                                         # world-frame translation discrepancy
    dB = np.einsum("nji,nj->ni", Tg[:, :3, :3], dW)                           # same, in the body (base) frame
    rW = Rotation.from_matrix(Tm[:, :3, :3] @ np.transpose(Tg[:, :3, :3], (0, 2, 1))).as_rotvec()  # left (world) rotation discrepancy
    rB = Rotation.from_matrix(np.transpose(Tg[:, :3, :3], (0, 2, 1)) @ Tm[:, :3, :3]).as_rotvec()  # right (body) rotation discrepancy
    dn = np.linalg.norm(dW, axis=1)
    split = np.array([np.linalg.norm(r["d_even_odd"][0]) / 2 for r in R])
    eg = np.array([r["d_even_gt"][0] for r in R]); og = np.array([r["d_odd_gt"][0] for r in R])
    cos = np.einsum("ij,ij->i", eg, og) / (np.linalg.norm(eg, axis=1) * np.linalg.norm(og, axis=1) + 1e-12)
    em = np.array([np.linalg.norm(r["d_even_mine"][0]) for r in R]); om = np.array([np.linalg.norm(r["d_odd_mine"][0]) for r in R])
    hg = np.array([r["hold_gt"][0] for r in R]); hm = np.array([r["hold_mine"][0] for r in R])
    pert = np.array([max(np.linalg.norm(p[0]) for p in r["pert_spread"]) for r in R])
    fis = np.array([np.sqrt(np.trace(np.array(r["fisher"]["cov"])[:3, :3])) for r in R]); eig = np.array([r["fisher"]["eig_min"] for r in R])
    s = dict(seq=seq, n=len(R), n_skipped=len(skipped))
    # ---- 1. pre-registered decision
    a_ = float(np.median(dn)); b_ = float(np.median(dn / split)); c_ = float(np.mean(hm < hg)); d_ = float(np.mean(em + om < np.linalg.norm(eg, axis=1) + np.linalg.norm(og, axis=1)))
    s["prereg"] = dict(median_d_cm=100 * a_, median_d_over_split=b_, frac_holdout_better_mine=c_, frac_halves_closer_to_mine=d_,
                       H1=bool(a_ > 0.02 and b_ > 3 and c_ >= 0.8 and d_ >= 0.8), H0=bool(a_ <= 0.02 or b_ <= 3))
    s["prereg"]["verdict"] = "H1" if s["prereg"]["H1"] else ("H0" if s["prereg"]["H0"] else "inconclusive")
    # ---- 2. precision of the audit itself
    s["precision"] = dict(split_median_mm=1e3 * float(np.median(split)), split_p90_mm=1e3 * float(np.percentile(split, 90)),
                          fisher_median_mm=1e3 * float(np.median(fis)), split_over_fisher_median=float(np.median(split / fis)),
                          basin_spread_gt5cm_frac=float(np.mean(pert > 0.05)), halves_same_direction_frac=float(np.mean(cos > 0.5)),
                          halves_cos_median=float(np.median(cos)), holdout_median_gt_mm=1e3 * float(np.median(hg)), holdout_median_mine_mm=1e3 * float(np.median(hm)))
    # ---- 3. structure of the discrepancy: constant bias in which frame, and temporal smoothness
    def frame_stats(X):
        m = X.mean(0); return dict(mean=(1e2 * m).tolist(), std=(1e2 * X.std(0)).tolist(), frac_ms_explained_by_mean=float((m ** 2).sum() / (X ** 2).sum(1).mean()))
    s["bias_cm"] = dict(world=frame_stats(dW), body=frame_stats(dB))
    s["rot_bias_deg"] = dict(world=frame_stats(np.rad2deg(rW) / 100), body=frame_stats(np.rad2deg(rB) / 100))  # /100 undoes the cm scaling
    res = dW - dW.mean(0)
    lag = [float(np.corrcoef(res[:-1, i], res[1:, i])[0, 1]) for i in range(3)]
    s["structure"] = dict(lag1_autocorr_xyz=lag, residual_after_world_bias_median_cm=1e2 * float(np.median(np.linalg.norm(res, axis=1))),
                          rho_d_vs_eigmin=float(spearmanr(np.linalg.norm(res, axis=1), eig)[0]), rho_d_vs_basin=float(spearmanr(np.linalg.norm(res, axis=1), pert)[0]))
    # ---- 3b. EXPLORATORY: does the departure grow with motion or with weak geometric constraint?
    x = np.loadtxt(traj, comments="#"); tt_ = x[:, 0]; sm = lambda a, k=21: np.convolve(a, np.ones(k) / k, "same")
    spd = sm(np.linalg.norm(np.gradient(x[:, 1:4], tt_, axis=0), axis=1)); Rq = Rotation.from_quat(x[:, 4:8])
    trn = sm(np.r_[(Rq[1:] * Rq[:-1].inv()).magnitude() / np.diff(tt_), 0]); jj = nearest(tt_, t); rn = np.linalg.norm(res, axis=1)
    s["exploratory_mechanism"] = dict(rho_vs_speed=float(spearmanr(rn, spd[jj])[0]), rho_vs_turn_rate=float(spearmanr(rn, trn[jj])[0]),
                                      rho_vs_eig_min=float(spearmanr(rn, eig)[0]))
    # ---- 3c. audit noise floor of relative metrics (independent per-scan errors, split-scan precision)
    sr = np.deg2rad(np.median([r["d_even_odd"][1] / 2 for r in R])); st = float(np.median(split)); P = Tg[:, :3, 3]
    s["audit_noise_rpe_cm"] = {str(k): 1e2 * float(np.sqrt(2 * st ** 2 + 2 * (sr * np.linalg.norm(P[k:] - P[:-k], axis=1).mean()) ** 2)) for k in (1, 10, 50)}
    s["audit_rot_precision_deg"] = float(np.rad2deg(sr)); s["rot_discrepancy_median_deg"] = float(np.median([r["d_mine_gt"][1] for r in R]))
    # ---- 4. impact on benchmark metrics (released VILENS-SLAM / HBA, evaluated at the audited nodes)
    imp = {}
    for est in ("vilens-slam", "hba"):
        te, TE = tum(D / f"{seq}_{est}-tum.txt"); j = nearest(te, t); ok = np.abs(te[j] - t) < 0.0005
        E = TE[j[ok]]; G = Tg[ok]; Mn = Tm[ok]; row = dict(n=int(ok.sum()))
        for name, Ref in (("released", G), ("audited", Mn)):
            Rr, tt = umeyama(E[:, :3, 3], Ref[:, :3, 3]); row[f"ate_{name}_cm"] = 1e2 * float(np.sqrt(((E[:, :3, 3] @ Rr.T + tt - Ref[:, :3, 3]) ** 2).sum(1).mean()))
            for k in (1, 10, 50): row[f"rpe{k}_{name}_cm"] = 1e2 * float(np.mean(rpe(Ref, E, k)))
        imp[est] = row
    for k in (1, 10, 50):
        imp[f"gt_vs_audited_rpe{k}_cm"] = 1e2 * float(np.mean(rpe(Mn, G, k)))
        imp[f"released_gt_own_rpe{k}_cm_quadrature"] = float(np.sqrt(max(imp[f"gt_vs_audited_rpe{k}_cm"] ** 2 - s["audit_noise_rpe_cm"][str(k)] ** 2, 0)))
    s["impact"] = imp
    json.dump(s, open(results_dir / f"summary_{seq}.json", "w"), indent=1)
    print(json.dumps(s, indent=1))
    return dict(R=R, t=t, Tg=Tg, dW=dW, res=res, split=split, fis=fis, pert=pert, dn=dn)

import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
parser = argparse.ArgumentParser(description="Analyse existing audit records without rerunning registration")
parser.add_argument("pairs", nargs="+", help="sequence and trajectory pairs")
parser.add_argument("--results-dir", type=Path, default=H / "results")
parser.add_argument("--figures-dir", type=Path, default=H / "figs")
args = parser.parse_args()
if len(args.pairs) % 2:
    parser.error("provide sequence and trajectory pairs")
if any(seq not in {"cc01", "cc02", "kb02"} for seq in args.pairs[::2]):
    parser.error("expected a recorded Oxford Spires sequence: cc01, cc02 or kb02")
results_dir, figures_dir = args.results_dir, args.figures_dir
figures_dir.mkdir(parents=True, exist_ok=True)
out = {args.pairs[i]: analyse(args.pairs[i], args.pairs[i + 1]) for i in range(0, len(args.pairs), 2)}
for seq, o in out.items():
    fig, ax = plt.subplots(1, 3, figsize=(14, 4.2), constrained_layout=True, gridspec_kw=dict(width_ratios=[1.1, 1.4, 1]))
    P = o["Tg"][:, :3, 3]; sc = ax[0].scatter(P[:, 0], P[:, 1], c=1e2 * np.linalg.norm(o["res"], axis=1), s=8, cmap="viridis", vmin=0, vmax=3)
    fig.colorbar(sc, ax=ax[0], label="|discrepancy − constant bias| (cm)"); ax[0].set_aspect("equal"); ax[0].set_title(f"{seq}: where the released GT departs", fontsize=10, loc="left")
    tt = o["t"] - o["t"][0]; col = ["#2a78d6", "#eb6834", "#1baf7a"]
    for i, n in enumerate("xyz"): ax[1].plot(tt, 1e2 * o["dW"][:, i], color=col[i], lw=1.2, label=f"{n} (map frame)")
    ax[1].fill_between(tt, -1e2 * o["split"], 1e2 * o["split"], color="#999", alpha=.35, lw=0, label="± audit precision (split-scan)")
    ax[1].axhline(0, color="#666", lw=.6); ax[1].set(xlabel="time (s)", ylabel="audited − released position (cm)"); ax[1].legend(fontsize=8, frameon=False, ncol=2)
    ax[1].set_title("discrepancy over time vs the audit's own precision", fontsize=10, loc="left")
    for v, lab, c in ((o["dn"], "|audited − released|", "#eb6834"), (o["split"], "split-scan precision", "#2a78d6"), (o["fis"], "Fisher σ (Hessian)", "#1baf7a")):
        sv = np.sort(1e2 * v); ax[2].plot(sv, np.arange(1, len(sv) + 1) / len(sv), color=c, lw=2, label=lab)
    ax[2].axvspan(1, 2, color="#ddd", alpha=.6, lw=0); ax[2].text(1.05, 0.03, "stated\n1–2 cm", fontsize=8, color="#555")
    ax[2].set(xscale="log", xlabel="cm", ylabel="fraction of scans"); ax[2].legend(fontsize=8, frameon=False); ax[2].set_title("magnitudes", fontsize=10, loc="left")
    for a_ in ax[1:]: a_.grid(True, color="#e6e6e3", lw=.6); [a_.spines[k].set_visible(False) for k in ("top", "right")]
    fig.savefig(figures_dir / f"audit_{seq}.png", dpi=160, facecolor="#fcfcfb"); plt.close(fig)
