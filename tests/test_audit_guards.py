"""Regression checks for verification exit codes and pipeline selection (no raw data)."""
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
import shutil

ROOT = Path(__file__).resolve().parents[1]

class Guards(unittest.TestCase):
    def test_bad_dataset_does_not_overwrite_output(self):
        with tempfile.TemporaryDirectory() as d:
            env = dict(os.environ, PA_ROOT=d)
            setup = '''library(data.table)
            x <- data.table(station="X", region="CONUS", datetime_utc=as.POSIXct("2020-01-01",tz="UTC"))
            x[["pm25_cf_1_a_hourly(ug/m3)_pm25_cf_1_a"]] <- 10
            x[["pm25_cf_1_b_hourly(ug/m3)_pm25_cf_1_b"]] <- 10
            x[["temperature_hourly(C)_temperature"]] <- 20
            x[["humidity_hourly(%)_humidity"]] <- 50
            saveRDS(x,file.path(Sys.getenv("PA_ROOT"),"outdoor_all_joined.rds"))'''
            subprocess.run(["Rscript", "-e", setup], env=env, check=True, capture_output=True)
            output = Path(d) / "outdoor_final_all_sensors.RData"
            output.write_bytes(b"preserve existing output")
            p = subprocess.run(["Rscript", "00_build_analysis_dataset.R"], cwd=ROOT,
                               env=env, capture_output=True, text=True)
            self.assertNotEqual(p.returncode, 0)
            self.assertIn("MISMATCH", p.stderr)
            self.assertEqual(output.read_bytes(), b"preserve existing output")

    def test_runner_propagates_final_verifier_failure(self):
        with tempfile.TemporaryDirectory() as d:
            tmp = Path(d)
            shutil.copy2(ROOT / "run_pipeline.sh", tmp)
            binpath = tmp / "bin"
            binpath.mkdir()
            for name, body in {
                "Rscript": 'case "$1" in verify_paper_numbers.R) exit 7;; *) exit 0;; esac',
                "python3": 'exit 0',
                "caffeinate": 'shift; exec "$@"',
            }.items():
                f = binpath / name
                f.write_text("#!/bin/sh\n" + body + "\n")
                f.chmod(0o755)
            env = dict(os.environ, PATH=str(binpath) + os.pathsep + os.environ["PATH"], PA_ROOT=str(tmp / "data"))
            p = subprocess.run(["bash", "run_pipeline.sh"], cwd=tmp, env=env,
                               capture_output=True, text=True)
            self.assertEqual(p.returncode, 7, p.stdout + p.stderr)

    def verify(self, data, **settings):
        env = dict(os.environ, PA_ROOT=str(data), PA_ALLOW_MISSING_CHECKS="0", VERIFY_AGAINST="current")
        env.update(settings)
        return subprocess.run(["Rscript", "verify_paper_numbers.R"], cwd=ROOT, env=env,
                              capture_output=True, text=True)

    def test_missing_outputs_fail(self):
        with tempfile.TemporaryDirectory() as d:
            p = self.verify(d)
            self.assertNotEqual(p.returncode, 0, p.stdout + p.stderr)
            self.assertIn("MISSING FILE", p.stdout)

    def test_partial_checks_require_opt_in(self):
        with tempfile.TemporaryDirectory() as d:
            self.assertEqual(self.verify(d, PA_ALLOW_MISSING_CHECKS="1").returncode, 0)

    def test_wrong_value_fails_even_in_partial_mode(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "ab_asymmetry"
            p.mkdir()
            (p / "test2_noise_ratio_age_trend.csv").write_text("Estimate\n999\n")
            result = self.verify(d, PA_ALLOW_MISSING_CHECKS="1")
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("[FAIL]", result.stdout)

    def test_runner_includes_all_sensitivity_steps(self):
        p = subprocess.run(["bash", "run_pipeline.sh", "--dry-run"], cwd=ROOT,
                           capture_output=True, text=True)
        self.assertEqual(p.returncode, 0, p.stderr)
        for i in range(1, 17):
            self.assertIn(f"sensitivity/S{i:02d}_", p.stdout)
        self.assertIn("python3 sensitivity/S13_spatial_autocorrelation.py", p.stdout)

    def test_unknown_step_is_error(self):
        p = subprocess.run(["bash", "run_pipeline.sh", "--dry-run", "TYPO"], cwd=ROOT,
                           capture_output=True, text=True)
        self.assertEqual(p.returncode, 2)

    def test_external_root_is_forwarded(self):
        p = subprocess.run(["bash", "run_pipeline.sh", "--dry-run", "S13"], cwd=ROOT,
                           env=dict(os.environ, PA_ROOT="/tmp/alternate data"), capture_output=True, text=True)
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertIn("/tmp/alternate data", p.stdout)

if __name__ == "__main__":
    unittest.main()
