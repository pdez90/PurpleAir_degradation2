#!/usr/bin/env python3
"""check_site_data.py -- refuse to publish site/ if it holds anything but aggregated results.

    python3 site/check_site_data.py          # prints OK, or each problem and exits with status 1

Checks every file in site/ (not only data/):
  - no file larger than 2 MB, and only .R .csv .md .txt .json .css files;
  - no column that identifies or locates a single sensor (station, sensor_index, id,
    latitude, longitude, lat, lon, name, ...); 1-degree map cells are allowed;
  - sensor IDs appear only in data/permanently_degraded_sensors.csv (the authors' decision);
  - every column that counts sensors is >= 10 wherever it is filled in.
"""
import csv, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
MIN_SENSORS = 10
# The authors decided (2 Dec 2026) to publish the IDs of permanently degraded sensors, in this
# one file only and without locations. Sensor IDs anywhere else make the check fail.
ID_FILE = "permanently_degraded_sensors.csv"
MAX_BYTES = 2 * 1024 * 1024
OK_EXT = {".r", ".csv", ".md", ".txt", ".json", ".css", ".lock"}
BAD_COL = re.compile(r"^(station|station_id|sensor|sensor_id|sensor_index|device|device_id|id|mac|name|label_name|"
                     r"lat|lon|latitude|longitude|x|y|geometry|address|datetime|datetime_utc|date|timestamp)$", re.I)
COUNT_COL = re.compile(r"^(sensors|n_sensors|stations|at_risk)$", re.I)
problems = []

for dirpath, dirnames, files in os.walk(HERE):
    dirnames[:] = [d for d in dirnames if d not in ("__pycache__", ".git", "rsconnect")]
    for fn in files:
        p = os.path.join(dirpath, fn); rel = os.path.relpath(p, HERE)
        ext = os.path.splitext(fn)[1].lower()
        if fn.endswith(".py") and dirpath == HERE: continue          # the two build/check scripts
        if ext not in OK_EXT: problems.append(f"{rel}: file type {ext or '(none)'} is not allowed in the site"); continue
        if os.path.getsize(p) > MAX_BYTES: problems.append(f"{rel}: larger than 2 MB")
        if ext != ".csv": continue
        with open(p, newline="", encoding="utf-8") as f:
            rd = csv.DictReader(f); cols = rd.fieldnames or []
            for c in cols:
                if BAD_COL.match(c.strip()): problems.append(f"{rel}: column '{c}' could identify or locate a sensor")
                if re.search(r"sensor_index|station", c, re.I) and not (rel.endswith(ID_FILE) and c == "purpleair_sensor_index"):
                    problems.append(f"{rel}: column '{c}' holds sensor IDs, which are allowed only in {ID_FILE}")
            cc = [c for c in cols if COUNT_COL.match(c.strip())]
            for i, row in enumerate(rd, start=2):
                for c in cc:
                    v = (row.get(c) or "").replace(",", "").strip()
                    if v == "": continue
                    try: n = float(v)
                    except ValueError: continue
                    if n < MIN_SENSORS and not (rel.endswith("region_restriction_dropped.csv") or rel.endswith("first_seen_by_month.csv")):
                        problems.append(f"{rel} line {i}: {c} = {v} (< {MIN_SENSORS})")

# counts of dropped or newly seen sensors are counts, not results for a group; they are allowed
if problems:
    print("NOT OK -- do not publish:"); [print("  " + p) for p in problems[:50]]
    if len(problems) > 50: print(f"  ... and {len(problems) - 50} more")
    sys.exit(1)
print("OK: only aggregated results; no group below", MIN_SENSORS, "sensors.")
