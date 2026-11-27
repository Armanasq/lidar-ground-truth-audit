# Pre-registration: how accurate is map-registered LiDAR ground truth?

Written and committed before any audit code exists.

## Question

Large LiDAR/visual benchmarks (Oxford Spires, Newer College, Hilti 2022) build their ground-truth trajectory by
registering each motion-undistorted LiDAR scan to a terrestrial-laser-scanner (TLS) map. Oxford Spires states
"approximately 1–2 cm". Can this accuracy be checked from the released data alone, with no better reference, and
does any error it has change benchmark conclusions?

## Prior observation (the reason for this test)

In an earlier study (`../02_spires_cc01_gt`), Open3D point-to-plane ICP from the released christ-church-02 poses
against a 5 cm voxelised map moved scans by a median of 6.3 cm and 0.077 deg. That run had no robust kernel and used
a coarse map, so it may be an artefact of my registration. This study separates the two explanations.

## Data (already on disk)

- Oxford Spires 2024-03-18-christ-church-02: 583 undistorted VILENS clouds (base frame) and the released `gt-tum.txt`.
  Every cloud timestamp coincides exactly with a GT timestamp.
- christ-church-01 (839 clouds) with the recovered GT, as a second sequence, reported separately.
- Map: christ-church `merged-cloud-1cm.pcd`, used at 2 cm.

## Method

Per scan, own point-to-plane Gauss-Newton ICP with a Huber kernel, starting from the released pose. The scan is
split into a fitting subset and a disjoint hold-out subset of points. Three independent estimates of my own
precision:

- **P1 split-scan.** Register the even and odd 20-degree azimuth sectors separately. Disjoint points and disjoint
  structures. sigma_split = |pose_even - pose_odd| / 2 estimates the full-scan error (variance of a difference of two
  half-data estimates is 4x the full-data variance).
- **P2 basin.** Restart from the released pose perturbed by 10 cm / 1 deg (3 seeds). The spread measures convergence.
- **P3 Fisher.** Laplace covariance sigma^2 H^-1 at convergence. Expected overconfident because neighbouring residuals
  are correlated; P1 tests that.

**Discrepancy.** d = my pose minus the released pose (translation in m, rotation in deg).

**Arbiter.** Robust mean point-to-plane residual of the HOLD-OUT points, evaluated at the released pose and at my pose.
Neither pose was fitted to these points.

## Hypotheses and decision rules (christ-church-02 decides; christ-church-01 is replication)

- **H0, claim holds.** Median |d_t| <= 2 cm, or median |d_t| / sigma_split <= 3.
- **H1, released GT has errors beyond the claim.** All four must hold:
  - (a) median |d_t| > 2 cm;
  - (b) median |d_t| / sigma_split > 3;
  - (c) the hold-out residual is lower at my pose than at the released pose in >= 80 % of scans;
  - (d) the even/odd half-scan poses are closer to my pose than to the released pose in >= 80 % of scans.
- Anything else is inconclusive and is reported as such.

## Reported regardless of outcome

- Lag-1 autocorrelation of each component of d between consecutive scans. Systematic, smooth error vs independent
  noise; reported, not a decision rule.
- Relation of |d| to registration degeneracy (smallest eigenvalue of the normalised H) and to environment.
- Calibration of the Fisher covariance against P1: ratio of the empirical spread to the predicted sigma.
- **Impact.** RPE (translation, over node pairs 1, 10 and 50 nodes apart) and SE(3)-aligned ATE of the released
  VILENS-SLAM and HBA trajectories, evaluated against the released GT and against my re-registered poses. The change
  in each metric, and whether the VILENS-vs-HBA ordering flips.

## Ways this could be wrong that I will check

- Timestamp mismatch: christ-church-02 has exact matches.
- Wrong cloud frame: base frame was established at 2.9 cm vs 1.43 m.
- Scene change between the TLS survey and the recording: robust kernel, hold-out arbiter, and P1 (a moved object
  biases one sector set, not both).
- Undistortion error: shared by both pose sets, because the GT was computed from these same clouds.

## Addendum (2026-11-28, before any keble-college data has been registered): second site as a confirmatory test

Site: Oxford Spires 2024-03-12-keble-college-02 (795 of 805 clouds have a GT pose within 0.5 ms), keble-college TLS map.
Same code, same parameters, every scan. Predictions from christ-church, each tested once:
- K1: the pre-registered decision rule gives H0 (median |d_t| <= 2 cm or ratio <= 3).
- K2: the discrepancy is resolvable: median |d_t| / sigma_split > 3, and the hold-out residual is lower at the audited
  pose in >= 80 % of scans.
- K3: it is smooth: lag-1 autocorrelation >= 0.8 in all three axes, and a constant offset explains < 50 % of its mean square.
- K4 (the exploratory mechanism, now confirmatory): Spearman rho(|d - mean|, walking speed) > +0.2 AND
  rho(|d - mean|, smallest Hessian eigenvalue) < -0.2. Refuted if either fails.
