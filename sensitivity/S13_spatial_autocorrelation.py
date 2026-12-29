#!/usr/bin/env python3
"""S13_spatial_autocorrelation.py  [new Dec 2026]

Do nearby sensors age alike? A robust check of spatial autocorrelation in sensor
degradation, complementing 07_spatial_analysis.R.

Step 07 tested Moran's I on the raw per-sensor slopes of a random 8,000 sensors. Those
slopes have extreme values from short records, which can hide or fake clustering. Here:
  - sensors with at least one year of record only;
  - slopes converted to normal scores (rank-based), so a few extreme sensors cannot drive
    the result;
  - all sensors, not a sample; neighbours from great-circle distance;
  - Moran's I with the 8 nearest neighbours, by region, with a permutation p-value;
  - a correlogram: Moran's I for neighbours at 0-1, 1-5, 5-20, 20-50, 50-200 and 200-1000 km;
  - clustering of the stringent permanently degraded sensors (step 08): are they closer
    to each other than the same number of sensors drawn at random from the same regions?
  - median slope per 1-degree cell (cells with 10 or more sensors) for the website map.

Reads (sensor-level; stays on this machine):
  spatial_degradation_dependence_memory_efficient/sensor_degradation_slopes_global.csv
  permanent_degradation_hourly_stringent/table_stringent_permanently_degraded_sensors.csv
Writes aggregated results only, to spatial_autocorrelation_robust/.

Usage: python3 sensitivity/S13_spatial_autocorrelation.py [ROOT]
"""
import csv, math, os, sys, time
import numpy as np
from scipy import sparse
from scipy.spatial import cKDTree
from scipy.stats import norm, rankdata

ROOT = sys.argv[1] if len(sys.argv) > 1 else os.environ.get("PA_ROOT", os.path.expanduser("~/Downloads/PurpleAir_EPA"))
OUT = os.path.join(ROOT, "spatial_autocorrelation_robust"); os.makedirs(OUT, exist_ok=True)
MIN_YEARS, K, NPERM, SEED, MIN_CELL = 1.0, 8, 499, 20261202, 10
BANDS = [(0, 1), (1, 5), (5, 20), (20, 50), (50, 200), (200, 1000)]
R_EARTH = 6371.0088
VARS = {"slope_abs_ab_per_year": "|A−B| slope", "slope_rel_ab_per_year": "Relative divergence slope",
        "slope_flagged_per_year": "Flagged-hours slope", "slope_pa_geos_abs_per_year": "|PurpleAir − GEOS-CF| slope"}
REGIONS = ["All regions", "CONUS", "India", "Africa", "SouthAmerica"]
rng = np.random.default_rng(SEED)
say = lambda *a: print(time.strftime("[%H:%M:%S]"), *a, flush=True)

def xyz(lat, lon):
    la, lo = np.radians(lat), np.radians(lon)
    return np.c_[np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)]
def chord(km): return 2 * np.sin(km / (2 * R_EARTH))
def nscore(x): return norm.ppf((rankdata(x) - 0.5) / len(x))

def fnum(s):
    try: return float(s)
    except (TypeError, ValueError): return np.nan

# ---------------- data ----------------
src = os.path.join(ROOT, "spatial_degradation_dependence_memory_efficient", "sensor_degradation_slopes_global.csv")
rows = list(csv.DictReader(open(src, newline="")))
st = np.array([r["station"] for r in rows]); reg = np.array([r["region"] for r in rows])
lat = np.array([fnum(r["lat"]) for r in rows]); lon = np.array([fnum(r["lon"]) for r in rows])
yrs = np.array([fnum(r["max_op_years"]) for r in rows])
keep = np.isfinite(lat) & np.isfinite(lon) & (yrs >= MIN_YEARS)
say(f"Sensors with slopes: {len(rows):,}; with >= {MIN_YEARS:g} year and a location: {keep.sum():,}")
V = {v: np.array([fnum(r[v]) for r in rows]) for v in VARS}

def moran_knn(P, z):
    n = len(z); tree = cKDTree(P)
    d, j = tree.query(P, k=K + 1); j = j[:, 1:]
    W = sparse.csr_matrix((np.full(n * K, 1.0 / K), (np.repeat(np.arange(n), K), j.ravel())), shape=(n, n))
    zc = z - z.mean(); den = zc @ zc
    I = (zc @ (W @ zc)) / den
    perm = np.empty(NPERM)
    for b in range(NPERM):
        zp = zc[rng.permutation(n)]; perm[b] = (zp @ (W @ zp)) / den
    med_km = float(np.median(2 * R_EARTH * np.arcsin(np.clip(d[:, 1:] / 2, 0, 1))))
    return I, float((1 + (perm >= I).sum()) / (NPERM + 1)), float(perm.mean()), float(perm.std()), med_km

def band_moran(P, z, lo_km, hi_km, max_focal=4000, max_pairs=2_000_000):
    """Moran's I with binary weights for pairs lo <= distance < hi (sampled focal sensors)."""
    n = len(z); zc = (z - z.mean()) / z.std()
    tree = cKDTree(P)
    focal = rng.choice(n, size=min(n, max_focal), replace=False)
    num, npair = 0.0, 0
    for i in focal:
        idx = tree.query_ball_point(P[i], chord(hi_km))
        idx = np.asarray(idx, dtype=int); idx = idx[idx != i]
        if not len(idx): continue
        dk = 2 * R_EARTH * np.arcsin(np.clip(np.linalg.norm(P[idx] - P[i], axis=1) / 2, 0, 1))
        idx = idx[dk >= lo_km]
        if not len(idx): continue
        num += zc[i] * zc[idx].sum(); npair += len(idx)
        if npair > max_pairs: break
    if npair < 200: return np.nan, npair
    return num / npair, npair

# ---------------- Moran's I (kNN) and correlogram ----------------
mor, cor = [], []
for v, vlab in VARS.items():
    for R in REGIONS:
        m = keep & np.isfinite(V[v]) & ((reg == R) if R != "All regions" else True)
        if m.sum() < 50: continue
        P = xyz(lat[m], lon[m]); z = nscore(V[v][m])
        I, p, pm, ps, dkm = moran_knn(P, z)
        mor.append({"measure": vlab, "region": R.replace("SouthAmerica", "South America"), "sensors": int(m.sum()),
                    "morans_I": round(I, 4), "expected_if_random": round(pm, 4), "p_value": round(p, 4),
                    "median_neighbour_distance_km": round(dkm, 2)})
        say(f"{vlab:28s} {R:13s} n={m.sum():6,d}  I={I:.4f}  p={p:.3f}  median 8-NN distance {dkm:.1f} km")
        for lo_km, hi_km in BANDS:
            Ib, npair = band_moran(P, z, lo_km, hi_km)
            cor.append({"measure": vlab, "region": R.replace("SouthAmerica", "South America"), "distance_band_km": f"{lo_km}-{hi_km}",
                        "morans_I": "" if np.isnan(Ib) else round(float(Ib), 4), "pairs_used": int(npair)})

def wcsv(name, rows):
    with open(os.path.join(OUT, name), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    say("wrote", name, len(rows), "rows")
wcsv("morans_I_knn8_normal_scores.csv", mor)
wcsv("correlogram_by_distance.csv", cor)

# ---------------- clustering of permanently degraded sensors ----------------
pd_path = os.path.join(ROOT, "permanent_degradation_hourly_stringent", "table_stringent_permanently_degraded_sensors.csv")
out = []
if os.path.exists(pd_path):
    perm_ids = {r["station"] for r in csv.DictReader(open(pd_path, newline=""))}
    base = np.isfinite(lat) & np.isfinite(lon)
    isdeg = base & np.isin(st, list(perm_ids))
    say(f"Permanently degraded sensors with a location in the slope table: {isdeg.sum()} of {len(perm_ids)}")
    for R in REGIONS:
        rm = base & ((reg == R) if R != "All regions" else True)
        d_idx = np.where(isdeg & rm)[0]; pool = np.where(rm)[0]
        if len(d_idx) < 10: continue
        def stats(idx):
            P = xyz(lat[idx], lon[idx]); t = cKDTree(P); d, _ = t.query(P, k=2)
            km = 2 * R_EARTH * np.arcsin(np.clip(d[:, 1] / 2, 0, 1))
            return float(np.median(km)), float(np.mean(km <= 5))
        obs_med, obs_5 = stats(d_idx)
        sims = np.array([stats(rng.choice(pool, size=len(d_idx), replace=False)) for _ in range(NPERM)])
        out.append({"region": R.replace("SouthAmerica", "South America"), "permanently_degraded_sensors": len(d_idx), "all_sensors": len(pool),
                    "median_distance_to_nearest_degraded_km": round(obs_med, 1),
                    "same_for_random_sensors_km": round(float(np.median(sims[:, 0])), 1),
                    "share_with_another_within_5km_pct": round(100 * obs_5, 1),
                    "same_for_random_sensors_pct": round(100 * float(np.median(sims[:, 1])), 1),
                    "p_value_closer_than_random": round(float((1 + (sims[:, 0] <= obs_med).sum()) / (NPERM + 1)), 4)})
        say("permanently degraded clustering", out[-1])
    if out: wcsv("permanently_degraded_clustering.csv", out)

# ---------------- median slope per 1-degree cell ----------------
cells = {}
for i in np.where(keep & np.isfinite(V["slope_abs_ab_per_year"]))[0]:
    key = (reg[i], math.floor(lon[i]), math.floor(lat[i]))
    cells.setdefault(key, []).append(i)
cr = []
for (R, lo_c, la_c), idx in cells.items():
    if len(idx) < MIN_CELL: continue
    idx = np.array(idx)
    cr.append({"region": R.replace("SouthAmerica", "South America"), "lon_cell": lo_c, "lat_cell": la_c, "sensors": len(idx),
               "median_abs_slope_per_year": round(float(np.median(V["slope_abs_ab_per_year"][idx])), 4),
               "median_flagged_slope_per_year": round(float(np.nanmedian(V["slope_flagged_per_year"][idx])), 6)})
wcsv("cells_1deg_median_slope.csv", cr)
say("Done:", OUT)
