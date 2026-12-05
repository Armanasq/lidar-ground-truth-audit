# Auditing map-registered LiDAR ground truth without a better reference

Several large LiDAR and visual SLAM benchmarks obtain their "ground-truth" trajectory by registering each
motion-undistorted LiDAR scan to a terrestrial-laser-scanner (TLS) map: Oxford Spires, Newer College, and the ICCV-style
Hilti ground truth. The stated accuracy is inferred rather than measured:
- [Newer College](https://arxiv.org/abs/2003.05691) derives it from scanner specifications;
- [Oxford Spires](https://github.com/ori-drs/oxford_spires_dataset/wiki/Ground-Truth) states "approximately 1–2 cm";
- [Hilti 2023](https://arxiv.org/abs/2404.09765) puts this style of ground truth at about ±10 cm and abandoned it.

This repository measures such ground truth **per pose, from the released data alone**. It then asks what the
measured error does to benchmark metrics.

**Results on Oxford Spires**: 2 sites, 3 sequences, 1 740 scans, pre-registered, with a confirmatory second site.

- **Off its own optimum.** The released poses depart from the map-registration optimum they are defined by, by a median
  of **1.4–1.7 cm** and **0.08–0.09°**. That is 4–8× the audit's own precision of 2–3 mm. The stated 1–2 cm holds as a
  magnitude (verdict H0 on all three sequences).
- **Smooth, with a vertical part.** The departure is smooth in time (lag-1 autocorrelation 0.85–0.98). It contains a
  **vertical offset of the same sign on every sequence** (released poses 0.4–1.2 cm too low). An independent probe
  attributes this to the pose, not to LiDAR range: horizontal surfaces both below and above the sensor appear too low.
- **Resolution floor.** The ground truth's own relative error is about **0.1–0.4 cm per node, 0.7–3 cm over 10 nodes and
  2–6 cm over 50 nodes**. RPE differences below these values are not resolvable on this benchmark.
- **Two hypotheses refuted on the second site.**
  - The departure growing with walking speed or with weak geometric constraint was suggested by christ-church-02 and
    pre-registered for keble. It is refuted.
  - So is "less than half of it is a constant offset".

![audit of christ-church-02](figs/audit_cc02.png)

## Contents

- `audit.py`: per-scan audit. `analyse.py`: decision rules, structure, impact. `vertical_probe.py`: exploratory vertical test.
- [`cc01_recovery/`](cc01_recovery/README.md): christ-church-01's ground truth was withdrawn by the maintainers because it
  was in an old map frame. It is recovered here as one rigid correction (59.01° yaw + 32 m), with a control sequence and
  three refutation tests. It serves as the replication sequence below.
- `PREREGISTRATION.md`: decision rules (first commit, before code) and the keble addendum (committed before keble ran).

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

## Results

| | christ-church-02 (decides) | christ-church-01 (replication) | keble-college-02 (confirmatory) |
|---|---|---|---|
| scans audited | 583 / 583 | 362 / 420 ¹ | 795 / 805 ¹ |
| audit precision, split-scan (median) | 2.0 mm, 0.032° | 3.3 mm, 0.020° | 2.3 mm, 0.021° |
| Fisher σ (median); ratio split / Fisher | 3.8 mm; 0.59 | 3.0 mm; 1.07 | 2.6 mm; 0.91 |
| \|T* − T̂\| translation (median) | **1.66 cm** (7.9×) | **1.36 cm** (4.2×) | **1.67 cm** (6.9×) |
| \|T* − T̂\| rotation (median) | 0.092° | 0.091° | 0.078° |
| hold-out residual lower at T* | 99.3 % (15.4 → 12.2 mm) | 98.9 % (15.8 → 14.2 mm) | 99.9 % (15.9 → 12.0 mm) |
| both halves closer to T* than to T̂ | 100 % | 100 % | 100 % |
| halves displaced from T̂ in the same direction | 99.0 % | 87.6 % | 99.2 % |
| lag-1 autocorrelation (x, y, z) | 0.97, 0.96, 0.92 | 0.88, 0.87, 0.95 | 0.94, 0.85, 0.98 |
| mean vertical offset T* − T̂ | +0.77 cm | +0.39 cm | +1.20 cm |
| share of mean square explained by a constant offset | 0.21 | 0.05–0.14 | 0.51–0.60 |
| ICP lands > 5 cm away from a 10 cm / 1° start | 17 % | 25 % | 14 % |
| pre-registered verdict | **H0** | **H0** | **H0** |

¹ Scans without a GT pose within 0.5 ms are skipped.

**Confirmatory test on keble-college-02** (predictions committed before the run):

| prediction from christ-church | keble result | |
|---|---|---|
| K1 decision rule gives H0 | median 1.67 cm | confirmed |
| K2 resolvable: ratio > 3 and hold-out better in ≥ 80 % | 6.9×, 99.9 % | confirmed |
| K3 smooth (lag-1 ≥ 0.8) and < 50 % constant offset | lag-1 0.85–0.98; offset share 0.51–0.60 | **refuted** (offset part) |
| K4 departure grows with speed (ρ > 0.2) and with weak constraint (ρ < −0.2) | ρ = −0.01 and +0.33 | **refuted** |

**Where the vertical offset comes from** (exploratory, `vertical_probe.py`, every 5th scan). At a given pose, take the
signed vertical residual of scan points matched to near-horizontal map surfaces, split by height relative to the
sensor:
- A pose that is too low displaces surfaces below the sensor *and* above it downward (same sign).
- A LiDAR that over-reads range pushes ground down but ceilings up (opposite signs).

| median vertical residual at T̂ (paired scans) | below sensor | above sensor (arches, ceilings) |
|---|---|---|
| christ-church-02 (117 scans) | −8.2 mm | −11.0 mm |
| christ-church-01 (70) | −3.0 mm | −5.6 mm |
| keble-college-02 (160) | −13.7 mm | −14.1 mm |

Same sign everywhere, and the same ordering as the audit's vertical offset. The released trajectory sits a few
millimetres to over a centimetre below the map in height. At T* the ground fits to within 1 mm. Overhead surfaces stay
3–8 mm low, which is at the level of the TLS registration error (3–7 mm) and is not explained here.

**Impact on metrics** (released VILENS-SLAM and HBA trajectories at the audited nodes; cm):

| | ATE | RPE 1 node | RPE 10 | RPE 50 |
|---|---|---|---|---|
| christ-church-02: VILENS vs released / audited GT | 17.31 / 17.67 | 2.09 / 2.08 | 4.73 / 4.73 | 17.85 / 18.53 |
| christ-church-02: HBA vs released / audited GT | 12.18 / 12.16 | 2.13 / 2.13 | 4.35 / 4.34 | 12.65 / 13.42 |
| keble-college-02: VILENS vs released / audited GT | 6.29 / 6.36 | 1.64 / 1.72 | 3.26 / 3.23 | 9.02 / 9.22 |
| keble-college-02: HBA vs released / audited GT | 11.36 / 11.06 | 1.72 / 1.79 | 3.28 / 3.32 | 8.41 / 8.60 |
| **released GT's own error** ² cc02 / cc01 / kb02 | — | 0.30 / 0.44 / 0.12 | 1.65 / 3.02 / 0.66 | 4.37 / 6.41 / 2.11 |

² RPE between released and audited GT, minus the audit's own noise from P1, in quadrature.

- No ordering of the two methods changes.
- Several of their RPE differences are smaller than the ground truth's own error at that scale, and are therefore not
  evidence of a difference: 0.04 cm at one node on christ-church-02; 0.02–0.08 cm at 1–10 nodes on keble.

## What this does and does not show

- **Shows.**
  - The released trajectory is not at the optimum of its own definition (registration to the TLS map).
  - The departure is resolvable at millimetre precision from the data alone, on two sites.
  - It has a consistent vertical component that comes from the pose.
  - Any map-registered ground truth can be audited the same way at the cost of one registration per scan.
- **Does not show.** That the audited poses are closer to the *physical* truth. Errors common to both pipelines are
  invisible to this audit: LiDAR range bias, undistortion, base–LiDAR extrinsics, and the 3–7 mm registration error of
  the map itself. The arbiter is the map, because that is what the ground truth is defined against.
- **Why the released poses differ.** Not identified. The motion-prior explanation suggested by one sequence was
  refuted on the second site.
- **Related work.**
  - Brachmann et al. (ICCV 2021) showed that pseudo ground truth can reorder visual re-localisation methods.
  - Zhang & Scaramuzza (2019) model ground truth as random. This audit measures its error on real data instead of
    assuming it.
  - ICP covariance work (Brossard et al. 2020; Landry et al. 2019) uses the Hessian, Monte-Carlo or learned models.
    The block-jackknife estimate here needs no noise model and keeps spatial correlation. It agreed with the Fisher
    estimate to a factor of 0.6–1.1 in this setting.

## Reproduce

Use a fresh checkout or isolated worktree for each changed experiment configuration. The original implementation caches the map by site, not by a hash of the map, crop or processing parameters. Per-scan JSONL output is append-only and resume skips scan names already present; the sampling seed also depends on the scan's enumeration index. Do not reuse the cache or append to an existing audit when changing the map, crop, stride, point counts or trajectory. Preserve the original output before rerunning.

The tracked [input manifest](inputs_sha256.txt) records SHA-256 digests of the source artifacts. Verify each downloaded file against its manifest entry, accounting for the recovery artifact's separate location. Record the repository revision, Python and numerical library versions, input hashes, command line, and the number of skipped scans. The tracked summaries ([cc02](results/summary_cc02.json), [cc01](results/summary_cc01.json), [kb02](results/summary_kb02.json)) are sufficient to inspect the published aggregate statistics (583 + 362 + 795 = 1,740 audited scans); they are not a substitute for the untracked per-scan registrations when repeating the experiment.

The point-to-plane audit measures departure from a map-registration optimum, not absolute physical pose error. Retain the original hypotheses and distinguish any rerun with changed assumptions as a new experiment.


```bash
# data -> data/ (checksums in inputs_sha256.txt): Oxford Spires
#   christ-church-02/-01 and keble-college-02: processed/vilens-slam/undist-clouds.zip, processed/trajectory/*.txt
#   ground_truth_map/{christ-church,keble-college}/merged-cloud-1cm.pcd
python audit.py --seq cc02 --traj data/cc02_gt-tum.txt                       # ~65 min on 32 cores; builds cache/ first
python audit.py --seq cc01 --traj cc01_recovery/results/cc01_gt-tum_recovered.txt --every 2
python audit.py --seq kb02 --site kb --map kb_merged-cloud-1cm.pcd --crop_trajs data/kb02_gt-tum.txt --traj data/kb02_gt-tum.txt
python analyse.py cc02 data/cc02_gt-tum.txt cc01 cc01_recovery/results/cc01_gt-tum_recovered.txt kb02 data/kb02_gt-tum.txt
python vertical_probe.py cc02 data/cc02_gt-tum.txt cache/map_2cm.npz        # likewise cc01 / kb02 (cache/map_2cm_kb.npz)
```

Per-scan results (`results/audit_*.jsonl`), summaries and probe outputs are included; `analyse.py` needs only the
trajectory text files. Python 3.10, NumPy 1.26, SciPy, Open3D 0.19 (map cache only).

## Limits

- Two sites, three sequences, recorded within one week.
- The audit inherits every error shared with the released pipeline (see above).
- P1 measures sampling variability of the registration, not bias.
- The 2 cm map voxel and the 1–40 m range crop are fixed choices; they apply equally to both pose sets.
- The vertical probe is exploratory and relies on near-horizontal surfaces, which are sparse overhead on
  christ-church-01 (18 k points).

## Author and maintainer

**Arman Asgharpoor Golroudbari**

[ORCID](https://orcid.org/0000-0001-6271-4533) · [Google Scholar](https://scholar.google.com/citations?user=IlAgF9UAAAAJ) · [Academic website](https://armanasq.github.io/) · [GitHub](https://github.com/Armanasq) · [Academic email](mailto:A.Asgharpoor@ut.ac.ir)

## Citation

Cite the independent audit and its released analysis, identifying the exact revision used. Cite the underlying benchmark datasets and registration methods separately. The audit is not an official dataset release. Machine-readable citation metadata: [CITATION.cff](CITATION.cff).

```bibtex
@misc{asgharpoor2026lidaraudit,
  author = {Asgharpoor Golroudbari, Arman},
  title = {{Auditing Map-Registered LiDAR Ground Truth Without a Better Reference}},
  year = {2026},
  url = {https://github.com/Armanasq/lidar-ground-truth-audit},
  note = {Research repository; specify the revision used}
}
```
