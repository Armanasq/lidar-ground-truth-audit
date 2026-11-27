# Auditing map-registered LiDAR ground truth without a better reference

Several large LiDAR and visual SLAM benchmarks obtain their "ground-truth" trajectory by registering each
motion-undistorted LiDAR scan to a terrestrial-laser-scanner (TLS) map: Oxford Spires, Newer College, and the ICCV-style
Hilti ground truth. The stated accuracy is inferred rather than measured:
- [Newer College](https://arxiv.org/abs/2003.05691) derives it from scanner specifications;
- [Oxford Spires](https://github.com/ori-drs/oxford_spires_dataset/wiki/Ground-Truth) states "approximately 1–2 cm";
- [Hilti 2023](https://arxiv.org/abs/2404.09765) puts this style of ground truth at about ±10 cm and abandoned it.

This repository measures such ground truth **per pose, from the released data alone**. It then asks what the
measured error does to benchmark metrics.

**Result on Oxford Spires (christ-church-02, all 583 scans; christ-church-01 as replication).**
- The released poses depart from the map-registration optimum they are defined by, by a median of **1.66 cm** and
  **0.092°**. That is 7.9× and 2.8× the audit's own precision.
- The stated 1–2 cm therefore holds as a magnitude (the pre-registered verdict is H0).
- The error is **smooth in time, not white**: lag-1 autocorrelation is 0.92–0.97.
- Its effect on relative metrics is quantifiable: about **0.3 cm per node, 1.6 cm over 10 m and 4.4 cm over ~38 m**.
  RPE differences below these values are not resolvable on this benchmark.

![audit of christ-church-02](figs/audit_cc02.png)

## Contents

- `audit.py`, `analyse.py`: the audit (this page).
- [`cc01_recovery/`](cc01_recovery/README.md): christ-church-01's ground truth was withdrawn by the maintainers because it
  was in an old map frame. It is recovered here as one rigid correction (59.01° yaw + 32 m), with a control sequence and
  three refutation tests. It serves as the replication sequence below.

## Method

For each scan with released pose T̂ (base → map), an independent registration is run against the same TLS map.
- **Registration:** point-to-plane Gauss–Newton with a Huber kernel. Residual rᵢ = nᵢᵀ(R pᵢ + t − mᵢ); left update
  T ← exp([δt, δω]) T; Jacobian Jᵢ = [nᵢᵀ, (qᵢ × nᵢ)ᵀ]; correspondence gates 0.5 → 0.06 m.
- **Points:** the scan is split into a fitting set (20 000 points) and a disjoint hold-out set (10 000 points).
- **Map:** the released 1 cm map, voxelised to 2 cm.

The audited pose T* is only useful if its own error is known. It is measured three ways:

| | estimator of the audit's precision | rationale |
|---|---|---|
| P1 | **split-scan (block jackknife)**: σ_split = ‖t*_even − t*_odd‖ / 2 | Register alternating 20° azimuth sectors separately: disjoint points *and* disjoint structures. Var(a − b) of two half-data estimates is 4× the full-data variance. Unlike the Hessian, this keeps the spatial correlation of residuals. |
| P2 | basin: restart from T̂ ⊕ (10 cm, 1°), 3 seeds | detects multiple minima |
| P3 | Fisher: σ² (Σ wᵢ JᵢᵀJᵢ)⁻¹ | the standard closed form, checked against P1 |

Two tests decide which pose the data favour, neither using points or structures the audited pose was fitted to:
- **Hold-out residual:** the median point-to-plane residual of the hold-out points at T̂ vs at T*.
- **Agreement of halves:** whether both independent half-scan solutions move away from T̂ in the same direction.

Decision rules were committed before any code existed (`PREREGISTRATION.md`, first commit).

## Results

| | christ-church-02 (decides) | christ-church-01 (replication) |
|---|---|---|
| scans audited | 583 / 583 | 362 / 420 (58 lack a GT pose within 0.5 ms) |
| audit precision, split-scan (median) | 2.0 mm, 0.032° | 3.3 mm, 0.020° |
| Fisher σ (median); ratio split / Fisher | 3.8 mm; 0.59 | 3.0 mm; 1.07 |
| \|T* − T̂\| translation (median) | **1.66 cm** (7.9× precision) | **1.36 cm** (4.2×) |
| \|T* − T̂\| rotation (median) | 0.092° (2.8×) | 0.091° (4.0×) |
| hold-out residual lower at T* | 99.3 % of scans (15.4 → 12.2 mm) | 98.9 % (15.8 → 14.2 mm) |
| both halves closer to T* than to T̂ | 100 % | 100 % |
| both halves displaced from T̂ in the same direction (cos > 0.5) | 99.0 % | 87.6 % |
| pre-registered verdict | **H0**: within the stated 1–2 cm | **H0** |

**Structure of the discrepancy.**
- A constant offset explains only 21 % (christ-church-02) and 5 % (christ-church-01) of its mean square, in either the
  map frame or the body frame. It is therefore neither a datum shift nor an extrinsic error.
- It is strongly autocorrelated between consecutive scans (0.92–0.97 and 0.87–0.95). The audit's per-scan solutions
  are independent of one another, so this smoothness belongs to the released trajectory.
- Exploratory, christ-church-02 only: the departure grows with walking speed (ρ = +0.37) and with weaker geometric
  constraint (ρ = −0.36 against the smallest Hessian eigenvalue).
  - This is consistent with a smoother whose motion prior dominates where the map term is weak. The Spires GT comes
    from offline VILENS, a factor graph with IMU and ICP factors.
  - It is not confirmed: christ-church-01 shows ρ = +0.19 and +0.13.

**Basins.** From a 10 cm / 1° perturbation, ICP lands more than 5 cm from the audited solution in **17–25 %** of scans.
Per-scan map registration needs a good prior, and a strong prior is exactly what can pull a smoother off the map
optimum. This trade-off is intrinsic to the method, not specific to one dataset.

**Impact on metrics** (released VILENS-SLAM and HBA trajectories at the audited nodes):

| christ-church-02 | ATE | RPE, 1 node | RPE, 10 nodes | RPE, 50 nodes |
|---|---|---|---|---|
| VILENS-SLAM vs released / audited GT | 17.31 / 17.67 cm | 2.09 / 2.08 | 4.73 / 4.73 | 17.85 / 18.53 |
| HBA vs released / audited GT | 12.18 / 12.16 cm | 2.13 / 2.13 | 4.35 / 4.34 | 12.65 / 13.42 |
| released vs audited GT | — | 0.42 | 1.85 | 5.31 |
| audit noise alone (from P1) | — | 0.29 | 0.84 | 3.01 |
| **released GT's own error (quadrature)** | — | **0.30** | **1.65** | **4.37** |

- The ordering of the two methods does not change.
- At one node, VILENS and HBA differ by 0.04 cm, an order of magnitude below the ground truth's own error at that
  scale. Their ordering on that metric is noise.
- christ-church-01 gives 0.44 / 3.0 / 6.4 cm. Its GT is a rigidly re-framed copy, which leaves relative errors
  unchanged ([cc01_recovery/](cc01_recovery/README.md)).

## What this does and does not show

- **Shows.** The released trajectory is not at the optimum of its own definition (registration to the TLS map).
  The departure is resolvable at millimetre precision from the data alone, and is structured. Any map-registered
  ground truth can be audited the same way at the cost of one registration per scan.
- **Does not show.** That the audited poses are closer to the *physical* truth. Errors common to both pipelines
  (LiDAR range bias, undistortion, base–LiDAR extrinsics, map registration error of 3–7 mm) are invisible to this audit.
  The arbiter is the map, because that is what the ground truth is defined against.
- **Related work.**
  - Brachmann et al. (ICCV 2021) showed that pseudo ground truth can reorder visual re-localisation methods.
  - Zhang & Scaramuzza (2019) model ground truth as random. This audit measures its error on real data instead of
    assuming it.
  - ICP covariance work (Brossard et al. 2020; Landry et al. 2019) uses the Hessian, Monte-Carlo or learned models.
    The block-jackknife estimate here needs no noise model and keeps spatial correlation.

## Reproduce

```bash
# data: Oxford Spires christ-church-02 (and -01) processed/vilens-slam/undist-clouds.zip, processed/trajectory/*.txt,
#       ground_truth_map/christ-church/merged-cloud-1cm.pcd  -> data/ (checksums in inputs_sha256.txt)
python audit.py --seq cc02 --traj data/cc02_gt-tum.txt                  # ~65 min on 32 cores, ~20 GB RAM; builds cache/ first
python audit.py --seq cc01 --traj cc01_recovery/results/cc01_gt-tum_recovered.txt --every 2  # ~40 min
python analyse.py cc02 data/cc02_gt-tum.txt cc01 cc01_recovery/results/cc01_gt-tum_recovered.txt   # seconds
```

Per-scan results (`results/audit_*.jsonl`) and summaries (`results/summary_*.json`) are included; `analyse.py` needs
only the trajectory text files (~5 MB). Input checksums: `inputs_sha256.txt`. Python 3.10, NumPy 1.26, SciPy, Open3D 0.19 (map cache only).

## Limits

- One site, two sequences of one day.
- The audit inherits every error shared with the released pipeline (see above).
- P1 measures sampling variability of the registration, not bias.
- The 2 cm map voxel and 1–40 m range crop are fixed choices; they apply equally to both pose sets.
- The motion/degeneracy explanation is exploratory and did not replicate cleanly.
