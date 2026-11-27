"""Check the published file, not the pipeline: place christ-church-01 scans with results/cc01_gt-tum_recovered.txt
alone (nearest pose within 5 ms) and measure their distance to the TLS map. Same for christ-church-02 with its
released gt-tum.txt as the reference. usage: python verify_recovered.py [--n 30]   (~2 min, reads data/)"""
import argparse, re, zipfile
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

ap = argparse.ArgumentParser(); ap.add_argument("--n", type=int, default=30); a = ap.parse_args()
H = Path(__file__).parent; D = H / "data"

def tum(p):
    x = np.loadtxt(p, comments="#"); return x[:, 0], x[:, 1:4], Rotation.from_quat(x[:, 4:8])

def pcd_xyz(buf):  # binary PCD with float x y z among its fields
    i = buf.index(b"DATA binary\n") + 12; h = buf[:i].decode()
    f = re.search(r"FIELDS (.*)", h)[1].split(); s = list(map(int, re.search(r"SIZE (.*)", h)[1].split()))
    t = re.search(r"TYPE (.*)", h)[1].split(); c = list(map(int, re.search(r"COUNT (.*)", h)[1].split())); n = int(re.search(r"POINTS (\d+)", h)[1])
    dt = np.dtype([(nm if nm != "_" else f"_p{k}", {"F": "f", "U": "u", "I": "i"}[ty] + str(sz), (cn,) if cn > 1 else ()) for k, (nm, sz, ty, cn) in enumerate(zip(f, s, t, c))])
    r = np.frombuffer(buf, dt, n, i); x = np.stack([r["x"], r["y"], r["z"]], 1).astype(float); return x[np.isfinite(x).all(1)]

mm = np.memmap(D / "cc_merged-cloud-1cm.pcd", mode="r", offset=open(D / "cc_merged-cloud-1cm.pcd", "rb").read(2048).index(b"DATA binary\n") + 12,
               dtype=[("i", "f4"), ("rgb", "f4"), ("x", "f4"), ("y", "f4"), ("z", "f4"), ("p", "u1", (4,))])
xyz = np.stack([mm["x"], mm["y"], mm["z"]], 1)
for seq, traj in (("cc01", H / "results/cc01_gt-tum_recovered.txt"), ("cc02", D / "cc02_gt-tum.txt")):
    ts, p, R = tum(traj); z = zipfile.ZipFile(D / f"{seq}_undist-clouds.zip")
    names = sorted(n for n in z.namelist() if n.endswith(".pcd")); names = names[:: max(1, len(names) // a.n)][: a.n]
    pts = []
    for nm in names:
        m = re.search(r"cloud_(\d+)_(\d+)", nm); t = int(m[1]) + int(m[2]) * 1e-9; j = int(np.argmin(np.abs(ts - t)))
        if abs(ts[j] - t) > 0.005: continue
        x = pcd_xyz(z.read(nm)); x = x[(np.linalg.norm(x, axis=1) > 1) & (np.linalg.norm(x, axis=1) < 30)][::20]
        pts.append(R[j].apply(x) + p[j])
    P = np.concatenate(pts); lo, hi = P.min(0) - 0.5, P.max(0) + 0.5
    sel = np.all((xyz >= lo) & (xyz <= hi), axis=1); d = cKDTree(xyz[sel]).query(P, workers=-1)[0]
    print(f"{seq} ({traj.name}): {len(pts)} scans, {len(P)} pts -> median distance to 1 cm TLS map {100 * np.median(d):.2f} cm, "
          f"within 10 cm {100 * np.mean(d < 0.10):.1f} %")
