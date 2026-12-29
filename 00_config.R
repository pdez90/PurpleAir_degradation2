# Configuration reference. Analysis scripts read these environment variables
# directly; sourcing this file is optional and does not rewrite source code.
# Run from repo_clean (the shell runners set their working directory).
#
# export PA_ROOT=/path/to/PurpleAir_EPA
# export PA_REFERENCE_ROOT=/path/to/PA_EPA
DATA_DIR <- Sys.getenv("PA_ROOT", "/Users/priyanka/Downloads/PurpleAir_EPA")
REFERENCE_DIR <- Sys.getenv("PA_REFERENCE_ROOT", "/Users/priyanka/Downloads/PA_EPA")
# Outputs are written to analysis-specific subfolders of DATA_DIR.

# Cloud extraction only: replace the explicit YOUR-GEE-PROJECT-ID and
# YOUR-GCS-BUCKET placeholders in data_prep/02 and data_prep/03.
# Cloud collection versions and export provenance must be retained separately.

# These constants describe defaults, not global overrides of individual scripts.
FLAG_ABS_THRESHOLD <- 5
FLAG_REL_THRESHOLD <- 0.7  # default EPA hourly rule: absolute AND relative cutoffs
FLAG_REL_Q <- 0.85         # alternative PA_FLAG_RULE=sensor85
PERSISTENT_FLAG_REL_Q <- 0.90  # step 08 has its own rule
PM_MAX <- 1500
LANDMARK_HOURS <- 10000
ROLLING_WINDOW_HOURS <- 180 * 24  # step 08 currently rolls over observation rows
# PA_FAULT_HOURS=include is the default; exclude selects the older treatment.
# The saved paper baselines predate the latest failed-channel, dropout and two-measure persistence fixes.
