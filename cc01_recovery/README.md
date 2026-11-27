# Recovering the christ-church-01 ground truth of the Oxford Spires dataset

**Problem.** On 2026-05-09 the maintainers removed `2024-03-18-christ-church-01/processed/trajectory/gt-tum.txt`
(HF commit `5db07d0`; GitHub issue [ori-drs/oxford_spires_dataset#55](https://github.com/ori-drs/oxford_spires_dataset/issues/55)).
It "was generated with an old version of the ground truth map which is a different coordinate frame than the public one"
and "will be updated later after I implement a new ground truth pipeline". As of 2026-11-27 it has not been replaced.

**Hypothesis.** The removed trajectory is correct up to one rigid transform T_fix, from the old map frame to the
public TLS frame. Three refutation tests were fixed before running (see the `recover_gt.py` docstring). Each compares
against christ-church-02, a sequence with an accepted GT, processed by the same code against the same map.

## Result: all three tests pass

| test | christ-church-01, recovered | christ-church-02, control | rule |
|---|---|---|---|
| R1: per-scan median distance of LiDAR scans to the TLS map (median over scans) | **3.16 cm** (removed GT: 4.89 m) | 2.99 cm | ≤ 1.5× control |
| fraction of points within 10 cm (median over scans) | 0.97 (removed GT: 0.005) | 0.96 | — |
| R2: T_fix fitted on the first vs the second half of the scans | **0.80 cm, 0.012°** apart | — | ≤ 2 cm, 0.05° |
| R3: per-scan ICP correction from the GT pose (median) | 5.6 cm, 0.068° | 6.3 cm, 0.077° | ≤ 1.5× control |

- **T_fix:** a 59.013° rotation about the vertical axis plus a translation of (−24.537, 19.897, 4.888) m.
  Roll and pitch are < 0.04°, as expected for two levelled TLS registrations. The full matrix is in
  `results/recover_gt.json`.
- **Trajectory shape.** Before any map is involved, the removed GT agrees with the released VILENS-SLAM trajectory to
  ATE RMSE 5.9 cm after SE(3) alignment. Christ-church-02's accepted GT agrees with its own SLAM trajectory to
  17.3 cm (`traj_check.py`).
- **Independent sanity check.** The recovered start pose (−63.2, 10.0, 1.31) is ~1.3 m from christ-church-02's start
  (−63.7, 8.8, 1.33); both recordings began at the same spot.

![per-scan residual CDF](figs/residual_cdf.png)

## Output

`results/cc01_gt-tum_recovered.txt`: all 15 789 poses, same timestamps as the removed file, as T_fix · T_old in TUM
format. This is **unofficial**: it inherits whatever error the old GT had in the old frame. It is a drop-in until the
maintainers' new pipeline lands, and an independent check for it when it does.

**Check of the published file.** `verify_recovered.py` places scans with the text file alone (nearest pose within
5 ms, no interpolation, no T_fix) against the full 1 cm map:

| | scans checked | median distance | within 10 cm |
|---|---|---|---|
| christ-church-01, recovered file | 26 of 30 sampled | 2.47 cm | 90.7 % |
| christ-church-02, released file (control) | 30 of 30 | 2.10 cm | 91.5 % |

The other 4 christ-church-01 scans have no pose within 5 ms. 101 of the 839 VILENS nodes do not coincide with a
timestamp of the removed file, whereas christ-church-02's nodes all do.

## Method (`recover_gt.py`)

- **Map.** The public `ground_truth_map/christ-church/merged-cloud-1cm.pcd` (114 M points), voxelised to 5 cm for
  evaluation and 30 cm for global registration.
- **Scans.** Every 5th undistorted VILENS cloud (168 for cc01, 117 for cc02), 1–30 m range.
- **Cloud frame, decided on the control.** Base frame gives 2.9 cm; LiDAR frame (with `T_base_lidar`) gives 1.43 m.
  So the clouds are in the base frame.
- **T_fix.** The scans are aggregated in the old frame, then registered with FPFH + RANSAC (fitness 0.94), then
  point-to-plane ICP at 30 → 30 → 10 → 5 cm (final fitness 0.92, RMSE 4.1 cm).
- **Run.** `python traj_check.py && python recover_gt.py --every 5` (Open3D 0.19, NumPy 1.26, SciPy). About 50 min on
  32 cores; the per-scan ICP rebuilds the map KD-tree on every call.

## Inputs (`data/`, not committed; SHA256 in `data/SHA256SUMS_large.txt`)

| file | source (huggingface.co/datasets/ori-drs/oxford_spires_dataset) |
|---|---|
| `cc01_gt-tum_OLD_cf9d44f.txt` | `sequences/2024-03-18-christ-church-01/processed/trajectory/gt-tum.txt` @ revision `cf9d44f` (sha256 `06169924…`) |
| `cc0{1,2}_undist-clouds.zip` | `…/processed/vilens-slam/undist-clouds.zip` @ main |
| `cc02_gt-tum.txt`, `cc0{1,2}_{vilens-slam,hba}-tum.txt` | `…/processed/trajectory/` @ main |
| `cc_merged-cloud-1cm.pcd` | `ground_truth_map/christ-church/merged-cloud-1cm.pcd` @ main |

## Reproduce

```bash
# fetch inputs into data/ (sources below; big files via ./fetch_ranged.sh <url> <out>), then: sha256sum -c data/SHA256SUMS_*.txt
python traj_check.py          # seconds
python recover_gt.py --every 5   # ~50 min, 32 cores, ~20 GB RAM
python verify_recovered.py    # ~2 min
```

Dataset: Y. Tao et al., "The Oxford Spires Dataset: Benchmarking Large-Scale LiDAR-Visual Localisation,
Reconstruction and Radiance Field Methods", IJRR (arXiv:2411.10546).

## Limits

- One sequence, one site.
- R1 is limited by the 5 cm evaluation voxel and the 1–30 m range crop. The control has the same limits, which is why
  the tests are relative.
- Only one rigid transform is tested. A slow non-rigid difference between the old and new maps below ~1 cm would not
  be detected.
- The 4 scans without a GT pose (gaps over 60 ms in the old file) are skipped, not repaired.
