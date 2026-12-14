"""
CASCADES26_load_v2.py -- load every Chipiron / Phonefleet test of the CASCADES26 expedition into Experiment objects,
link each test to its ice solid fraction (phi), its grain size / sampling height, its temperature file and its geometry, and SAVE the result for CASCADES26_plots_v1.py (all the plots and the rheology conversion are there).

====================================================================================================================================
WHAT ONE EXPERIMENT HOLDS  (one <date>/<HH-MM-SS> folder = one Experiment object)
====================================================================================================================================
    identity            date, time, station, medium
    day metadata        metadataDDMMYYYY.txt of the day (medium, blades, temperatures, heights...) -> e.meta + flat fields
    geometry            blade radius / height, blade emergence, bottom water height, total water + frazil height, and what is derived
                        from them: blade length immersed, length in frazil / in water, height of the blade tip (see RHEOLOGY below)
    the test itself     read from the input_*.csv log of the folder (commands sent to the Arduino):
                        test_type, direction, freq_hz, amp_rpm, mean_rpm, duration_s, levels...
    raw data (LAZY)     usb (raw / decoded / physical units), accelerometer, gyroscope, magnetic_field, gps
    temperature         the Exelog file matched in time, re-synchronised on the laptop clock (see TEMPERATURE MATCHING below)
    ice solid fraction  every characterization of the station within PHI_MAX_GAP_H (see PHI below)
    day logs (xlsx)     LOG_days_media_Chipiron.xlsx (day -> medium) and LOG_UMA_Chipiron.xlsx (station -> days processed) are
                        CROSS-CHECKED with the metadata txt: every difference raises a "CROSS-CHECK" warning (summary + exp.issues).
                        A day may hold SEVERAL media and/or stations: the Notes column of the media log gives the time ranges
                        ("frazil 101: from 10am to 11:30am. Empty; from 1:30pm to 2:50pm. ...") and every test gets the medium and
                        station of the range containing its start time.
    ice characterisation grain size (flocs and crystals passes) and frazil sampling height of the sample USED for the test, from the
                        ice_characterization_summary_<station>.csv of ice_characterization_v15.py (see ICE CHARACTERISATION below)
    images              grain-size and sampling-height pictures of the day and, if processed, vertical_and_grain_size_day*_station*.csv

EXPECTED TREE (anything missing / empty is skipped with a warning, never a crash)
    ROOT/YYYY-MM-DD/metadata*.txt            (else ROOT/metadata<DDMMYYYY>.txt)
    ROOT/YYYY-MM-DD/HH-MM-SS/                usb / sensor csv, input_*.csv, edc_used.txt, sampling_period_ms.txt
    ROOT/YYYY-MM-DD/EXELOG*/DA-HH-MM.csv     temperature files of the day (+ EXTRA_TEMP_FOLDERS, duplicates removed)
    ROOT/YYYY-MM-DD/grain_size/, sampling_height/   images

====================================================================================================================================
REFERENCE DAYS (REFERENCE_DAYS)
====================================================================================================================================
    13/11 = empty motor (empty_ref), 14/11 = labgrown slush (ninja_ref), 16/11 = salt water (saltwater_ref).
    Every test of those days is a reference (is_reference, ref_type) with a test_key built from its input log
    ("sine mean_rpm=0, amp_rpm=50, freq_hz=1"). Every other test gets ref_available = {ref_type: [reference tests with the same input]}
    (same type + same parameters within a tolerance; cycles / duration ignored for sine and hold). Usable usb first.

====================================================================================================================================
PHI (ice solid fraction, results csv of solid_fraction_frazil_MausDeLaRosa_v3.py)
====================================================================================================================================
    A test is linked to EVERY characterization of its station within PHI_MAX_GAP_H (labgrown / ninja tests: PHI_SLUSH_STATION);
    exp.phi = the headline one (PHI_HEADLINE), exp.phi['iterations'] = {1: ..., 2: ..., 3: ...} (all salinity x air x method values);
    iteration = rank of the sample among all the samples of the station. Air-empty / salt-water tests get no phi.
    exp.phi_value(iteration=3, air_mode='default', salinity_mode='direct', method=1) -> (phi_s, unc); exp.phi_table() -> DataFrame.

====================================================================================================================================
ICE CHARACTERISATION (grain size, sampling height; summary csv of ice_characterization_v15.py)
====================================================================================================================================
    A frazil test of station S gets the rows of the samples of S flagged Used_in_Chipiron in ICE_CHAR_ACCEPT (default 'yes' = team
    matched to the log by the characterisation script). Labgrown / ninja tests: only the days of ICE_CHAR_LABGROWN (set by hand).
    exp.ice_char = dict(status, source, station, samples, other_samples, rows (every parameter), headline); flat fields
    grain_flocs_mm, grain_crystals_mm, crystal_intercept_mm, sampling_height_mm (+ _unc_mm), parameters chosen in ICE_CHAR_PARAMS;
    exp.grain_size / exp.sampling_height = ICE_CHAR_HEADLINE_GRAIN / sampling height. ice_value(e, "grain_crystals") -> (v, unc, sample).
    check_ice_char_consistency(E) re-reads the csv and compares every attached value.

====================================================================================================================================
TEMPERATURE MATCHING (Exelog <-> rheology test)
====================================================================================================================================
    Three clocks: laptop = time stamps of input_*.csv (/start, commands, /stop)  -> REFERENCE clock
                  phone  = folder name HH-MM-SS (usb times are relative, in us)
                  Exelog = time stamps written inside DA-*.csv by the logger
    Everything is put on the LAPTOP clock. Time is only SHIFTED (one constant offset per test), never stretched: the logger drift is a
    few s per day (+75 s on 11/11 -> +88.5 s on 16/11), negligible within a test.
        laptop_time = exelog_time + temp_offset_s      (exp.temp_df['time'] = laptop clock, exp.temp_df['time_logger'] = Exelog clock)
    1. every Exelog csv is read once (day EXELOG*/ folders + EXTRA_TEMP_FOLDERS, exact copies dropped).
    2. test window = /start -> /stop of the input log. No log: phone window shifted by the day median of (log start - folder time).
    3. COARSE offset, from file start/end/duration only: for a trial offset, a file is the "own" file of a test if, once shifted, it
       covers the test (+/- TEMP_EDGE_TOL_S) and starts at most TEMP_MAX_LEAD_S before / ends at most TEMP_MAX_LAG_S after it. The offset
       making the most files consistent wins (all days, then per day within +/- TEMP_DAY_DRIFT_S). Durations must fit, so short spurious
       files and failed tests cannot pull it. This step decides WHICH file goes with WHICH test.
    4. FINE offset: the commanded speed is rebuilt from the input log and cross-correlated with the Exelog trace over lags
       coarse +/- TEMP_XCORR_SPAN_S. Sync channel = TEMP_SYNC_CHANNELS (Channel 5, Pt100: not a valid temperature, but it picks up the
       motor with no delay; never plotted / averaged); if it has no data, the TEMP_COLUMNS. A lag is trusted if r >= TEMP_XCORR_MIN_R.
       Day offset = median of the trusted lags. A test keeps its OWN lag only within TEMP_XCORR_OWN_TOL_S of the day offset (further away
       = false correlation peak), else it uses the day offset.
    5. status (exp.temp_status): matched (own file) | split (file spanning several tests, e.g. 16/11: each test keeps its window
       +/- TEMP_SPLIT_PAD_S, cut halfway to the neighbouring test) | partial (< TEMP_MIN_COVER of the test covered) | none.
       Files linked to no test are listed as 'temp_file_unmatched' in log_rheo_metadata_matching_*.csv (spurious / aborted runs).
    6. plots: t = 0 = first motor command (laptop clock) for BOTH the usb speed (usb assumed to start at /start; usb and log durations
       agree within 0.2 s) and the shifted temperature.
    Checks in log_rheo_metadata_matching_*.csv: temp_offset_s / temp_offset_source / temp_xcorr_r (sync quality), temp_lead_s / temp_lag_s (logger
    started / stopped this long before / after the test), temp_coverage.

====================================================================================================================================
USE
====================================================================================================================================
    run the cells (# %%) at the bottom, in order:
        LOAD          load_expedition(): every test, its day metadata, references, phi, temperature  ->  E (ExperimentSet)
        PHI + PRINT   metadata matching csv (phi, ice characterisation, temperature), consistency checks, one print per test
        SAVE          save_expedition(E): CACHE_FOLDER/expedition_<date-time>.pkl + expedition_latest.pkl
    then plot with CASCADES26_plots_v1.py (it reads expedition_latest.pkl: no reloading, no matching; point it to this file).
    Re-run LOAD + SAVE only when the data, the logs, the phi results or a matching setting changed.
    In a session: exps.table(), exps.filter(medium="frazil", test_type="sine", freq_hz=between(0.1, 1)), e.usb(physical=True),
    e.temperature(), exps.find_reference(e, "ninja_ref"), exps.pairs("empty_ref"), exps.filter(temp_status="matched").

SPYDER / VS CODE USE: run the cells one by one (Run Cell / Shift+Enter). Everything above the line "RUN CELLS" only defines
              things: CASCADES26_plots_v1.py reads that part to rebuild the Experiment objects from the saved file.

DEPENDENCIES  numpy, pandas, matplotlib, chipiron_helpers_v4.py + escon_edc_v3.py (rpm / A from the .edc), chipiron_decode_v4.py
              or _v3.py (only when the usb is read), Pillow (optional, image time stamps).
"""
import argparse
import contextlib
import csv
import inspect
import io
import re
import sys
import unicodedata
import warnings
from collections import Counter
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

try:
    _HERE = Path(__file__).resolve().parent
except NameError:                                    # Spyder / VS Code interactive cell: no __file__
    _HERE = Path.cwd()

# ##################################################################################################################################
#                                                      USER CONFIGURATION
# ##################################################################################################################################

# ======================= 1. PATHS (every file / folder read or written) ==========================================================
CACHE_FOLDER = Path(r"C:\Users\Gulliver\Desktop\matilde\CASCADES26\git_clone_turbotice_icewave\icewave\icewave\chipiron\Phonefleet_data")                                  # the loaded expedition is SAVED there (None = <chipiron folder>/expedition_cache):
                                                     # expedition_<date-time>.pkl + expedition_latest.pkl (read by CASCADES26_plots_v1.py)
ROOT_FOLDER = Path(r"C:\Users\Gulliver\Desktop\matilde\CASCADES26\git_clone_turbotice_icewave\icewave\icewave\chipiron\Phonefleet_data")
DAYS_MEDIA_LOG = Path(r"C:\Users\Gulliver\Desktop\matilde\CASCADES26\git_clone_turbotice_icewave\icewave\icewave\chipiron\LOGS\LOG_days_media_Chipiron.xlsx")   # None = ROOT/LOG_days_media_Chipiron.xlsx (Day | Medium | Notes)
UMA_LOG = Path(r"C:\Users\Gulliver\Desktop\matilde\CASCADES26\git_clone_turbotice_icewave\icewave\icewave\chipiron\LOGS\LOG_UMA_Chipiron.xlsx")                # None = ROOT/../Sorties_UMA/LOG_UMA_Chipiron.xlsx (Station | Sampled by | Day processed)
EXCEPTIONS_FILE = _HERE / "Exceptions.xlsx"          # exception workbook (first place looked at; script folder, cwd, ROOT and its parent are searched too)
EDC_SEARCH_FOLDERS = []                              # extra folders where the .edc named in edc_used.txt may be found
EXTRA_TEMP_FOLDERS = [ROOT_FOLDER / "Exelog_T_backup13112026"]   # more folders with Exelog csv (missing = ignored; copies removed)
PHI_RESULTS_FOLDER = ROOT_FOLDER.parent / "frazil_carac"          # results csv of solid_fraction_frazil_MausDeLaRosa_v3.py
PHI_RESULTS_FILE = None                              # None = newest grease_ice_results_*.csv of PHI_RESULTS_FOLDER, or a full path
PHI_MATCH_CSV_FOLDER = PHI_RESULTS_FOLDER            # log_rheo_metadata_matching_<date-time>.csv (phi + ice + temperature) written here
ICE_CHAR_ROOT = ROOT_FOLDER.parent / "Ice_characterization_TAKUVIK" / "ice_characterization_all"   # <station>/ice_characterization_summary_<station>.csv
SUMMARY_FOLDER = None                                # the load summary .txt is saved there (None = not saved)
CONSOLE_LOG_FOLDER = ROOT_FOLDER                     # console_log_<date-time>.txt
TABLE_CSV = None                                     # e.g. "tests.csv": also write the one-row-per-test table
DECODE_REPORT_CSV = None                             # e.g. "usb_not_decodable.csv": also save the list of undecodable usb

# ======================= 2. RUN SWITCHES (booleans and what is loaded) ============================================================
LOAD_DAYS = None                  # None = every day, or e.g. ["2026-11-15"] (the reference days are always loaded for the pool)
SAVE_KEEP_DECODED_USB = False     # SAVE cell: also store the usb already decoded in memory (bigger file, faster first plots)
SAVE_CONSOLE_LOG = True           # everything printed is also saved as console_log_<date-time>.txt
REPORT_PER_TEST = True            # reference report: 2 lines per test (True) or only counts + tests without reference (False)
REPORT_MEDIA = None               # reference report: None = all media, or e.g. ["frazil", "labgrown_frazil"]
CHECK_DECODE = True               # try to decode the usb of EVERY test and list the ones that cannot be decoded
RELOAD_PHI = False                # PHI cell: re-read the phi results csv (after a new run of the solid-fraction script)
RELOAD_ICE_CHAR = False           # PHI cell: re-read the ice characterisation summaries (after a new run of ice_characterization_v15.py)
SAVE_PHI_MATCH_CSV = True         # PHI cell: save log_rheo_metadata_matching_<date-time>.csv (phi + ice + temperature of every test)
PRINT_ALL_TESTS = True            # PHI cell: one console block per test

# ======================= 3. HARDWARE: ADC, wiring, motor, gearhead =================================================================
ADC_VREF = 5.06                   # default ADC full scale [V] (non-debug calls of e.usb())
DBG_ADC_VREFS = (5.06, 4.85)      # the two ADC scalings tried so far (usb_usable / reports)
WIRING = {"A1": "AO1", "A2": "AO2"}   # Arduino pin <- ESCON analog output (AO1 = actual speed averaged, AO2 = actual current averaged)

# ======================= 4. GEOMETRY (rheology conversion settings: CASCADES26_plots_v1.py) =======================================
GEOMETRY_OVERRIDES = {}           # {("2026-11-15", "13-04-16"): {"water_height_cm": 8}} or {"2026-11-15": {...}}: wins over the metadata
                                  # keys: blade_radius_cm, blade_height_cm, blade_emergence_cm, water_height_cm, tank_height_cm

# ======================= 5. METADATA / DAY LOGS CROSS-CHECK =======================================================================
CROSSCHECK_PRIORITY = "txt"       # medium: which source wins when metadata txt and media xlsx disagree ("txt" or "xlsx")
                                  # (the Notes time ranges, when present, always decide the medium of each test; stations come
                                  #  from the UMA log, else from the txt)
NOTES_TOL_MIN = 2                 # a test starting up to this many minutes outside a Notes range is still assigned to it
STATION_MEDIA = ("frazil", "saltwater")   # media for which a station number makes sense (not air-empty / labgrown)
STATION_OVERRIDES = {}            # {("2026-11-04", "10-30-00"): "101"} or {"2026-11-04": "101"}; wins over logs
MEDIUM_OVERRIDES = {}             # {("2026-11-15", "13-04-16"): "air-empty"} or {"2026-11-15": "frazil"}; wins over metadata
IMAGE_EXTS = {".jpg", ".jpeg", ".png", ".tif", ".tiff", ".bmp", ".heic", ".webp"}
GRAIN_COL_RE = r"grain|diam|size"                 # column of the processed image csv taken as grain size (first match)
HEIGHT_COL_RE = r"height|vertical|hauteur|thick"  # column taken as sampling height (first match)
REST_TOL_DUTY = 0.25              # |duty - rest duty| below this = motor at rest [%]
USB_LOG_DURATION_TOL_S = 20       # |usb duration - input-log duration| above this -> issue (failed / spurious usb?) [s]

# ======================= 6. REFERENCE TESTS =======================================================================================
REFERENCE_DAYS = {"2026-11-13": "empty_ref",       # empty motor (blade in air)
                  "2026-11-14": "ninja_ref",       # labgrown slush (ninja)
                  "2026-11-16": "saltwater_ref"}   # salt water
REFERENCE_EXCLUDE = set()         # {("2026-11-14", "12-26-04")}: a test of a reference day that must NOT be used as reference
REF_EXPECTED_MEDIUM = {"empty_ref": "air-empty", "ninja_ref": "labgrown_frazil", "saltwater_ref": "saltwater"}
REF_MODES = ("no_ref", "empty_ref", "ninja_ref", "saltwater_ref")   # the normalisation modes
REF_RTOL = 0.002                  # two tests have "the same input" if every parameter agrees within this relative tolerance...
REF_ATOL = {"freq_hz": 1e-3, "duration_s": 1.0, "cycles": 0.5, "plateau_s": 1.0, "n_levels": 0.0}   # ...or this absolute one
REF_ATOL_DEFAULT = 0.5            # [rpm] floor for speeds / amplitudes
REF_SLOPE_FALLBACK = 66.0         # [rpm per % duty] used when a test has no .edc (bipolar 2640 rpm file)
REF_DUTY_STEP_C = 0.1             # [% duty] one step of "c<duty>" (hold / ramp / steps): tolerance = 1 step
REF_DUTY_STEP_O = 0.01            # [% duty] one step of "o<mean>,<amp>,<freq>" (sine / sweep amplitudes)
REF_NEAR_IGNORE = ("plateau_s", "duration_s", "cycles")   # fields not reported as a "near match" difference
PREFER_USABLE_REFS = True         # among references with the same input, one whose usb decodes comes first

# ======================= 7. PHI (ice solid fraction) MATCHING ======================================================================
PHI_SLUSH_STATION = "slush-ninja" # Station label of the labgrown / ninja slush in the results csv
PHI_HEADLINE = "nearest"          # exp.phi: "nearest" characterization in time to the test start, or an int (1, 2, 3)
PHI_MAX_GAP_H = 36.0              # a characterization of the station is linked if within this of the test start [h]
PHI_AIR_MODE = "default"          # headline phi: Air_Mode (default | from_method3 | not_corrected)
PHI_SALINITY_MODES = ("direct", "conductivity")   # headline phi: Salinity_Mode, first available wins
PHI_METHODS = (1, 4, 2, 3)        # headline phi: Maus & De la Rosa method, first available wins (M2/M3 are noisy)

# ======================= 7b. ICE CHARACTERISATION (grain size, sampling height) MATCHING ============================================
ICE_CHAR_ACCEPT = ("yes",)        # Used_in_Chipiron flags accepted for a frazil test of the same station ("unknown" = team not in the log)
ICE_CHAR_LABGROWN = {"2026-11-14": ("400", "labgrown-mizof")}   # labgrown / ninja tests of that day -> (station folder, sample). BY HAND:
                                  # the log does not say the 14/11 slush-ninja is this sample. Remove the line if not sure.
ICE_CHAR_PARAMS = {"grain_flocs": "grain_d_eq_median",           # summary 'Parameter' used for each flat field (photo-averaged row;
                   "grain_crystals": "grain_d_eq_median",        #  'pooled_' + name for the pooled objects)
                   "crystal_intercept": "crystal_mean_intercept",
                   "sampling_height": "frazil_height"}
ICE_CHAR_HEADLINE_GRAIN = "grain_crystals"   # which of them fills exp.grain_size (grain_flocs | grain_crystals | crystal_intercept)

# ======================= 8. TEMPERATURE (Exelog) MATCHING =========================================================================
TEMP_COLUMNS = ["Channel 1", "Channel 2", "Channel 3", "Channel 4"]   # channels used (plots, means); CH5 (Pt100) never valid
TEMP_CHANNEL_LABELS = {           # where each channel measures (README_chipiron 2.3), legends and csv; heights from the tank bottom
    "Channel 1": "Channel 1 (air, 40 cm)",
    "Channel 2": "Channel 2 (frazil near surface, frazil/air limit, 30 cm)",
    "Channel 3": "Channel 3 (frazil deep, frazil/water, 10 cm)",
    "Channel 4": "Channel 4 (water, bottom of tank, 0 cm)",
}
TEMP_SYNC_CHANNELS = ["Channel 5"]   # used ONLY to synchronise the clocks (picks up the motor with no delay); fallback TEMP_COLUMNS
TEMP_CLOCK_OFFSET_S = 0.0         # PRIOR of the offset laptop - Exelog clock [s] (ties only)
TEMP_OFFSET_OVERRIDES = {}        # {"2026-11-11": 72.0}: offset laptop - Exelog [s] forced for that day
TEMP_OFFSET_SEARCH_S = 1800       # coarse offset searched within TEMP_CLOCK_OFFSET_S +/- this [s]
TEMP_DAY_DRIFT_S = 180            # per day, offset searched within +/- this around the offset of all the days [s]
TEMP_EDGE_TOL_S = 20              # a test may start / end this much outside the file and still count as covered [s]
TEMP_MAX_LEAD_S = 300             # "own file": logger started at most this before /start ... [s]
TEMP_MAX_LAG_S = 300              # ... and stopped at most this after /stop [s]
TEMP_MIN_COVER = 0.9              # fraction of the test window covered to call it matched
TEMP_PARTIAL_COVER = 0.3          # below this fraction the file is not attached ('partial' in between)
TEMP_SYNC_XCORR = True            # refine the offset by cross-correlation with the commanded speed
TEMP_XCORR_SPAN_S = 120           # lags searched around the coarse offset [s]
TEMP_XCORR_MIN_R = 0.7            # correlation needed to trust a lag
TEMP_XCORR_OWN_TOL_S = 10         # a test uses its OWN lag only within +/- this of the day median (else false peak) [s]
TEMP_SPLIT_LONG_FILES = True      # a file spanning several tests is SPLIT: each test keeps only its part
TEMP_SPLIT_PAD_S = 30             # part = test window +/- this, never past the middle of the gap to the neighbouring test [s]
TEMP_FALLBACK_DT_S = 1.0          # only if a csv has no time column: sample spacing assumed [s]
TEMP_WINDOW_SOURCE = "log"        # e.window (Notes, print): "log" (laptop clock) or "usb" (phone clock)

# ======================= 9. PLOT EXCLUSIONS (the other plotting settings are in CASCADES26_plots_v1.py) ============================
PLOT_EXCLUDE_TESTS = {("2026-11-12", "10-59-39")}   # (date, HH-MM-SS) never plotted, whatever the workbook says
# ##################################################################################################################################

MEDIA = ("air-empty", "saltwater", "frazil", "labgrown_frazil")
TIME_RE = re.compile(r"^\d{2}-\d{2}-\d{2}$")
DATE_RE = re.compile(r"^\d{4}-\d{2}-\d{2}$")
N = r"(-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)"
SETUP_NOTES = ("arduino mode", "0 rpm before start", "rest after experiment")
SENSOR_PATTERNS = {"accelerometer": "accelero", "gyroscope": "gyro", "magnetic_field": "magneti", "gps": "gps"}
SENSOR_COLS = {"accelerometer": ["t_us", "ax", "ay", "az"], "gyroscope": ["t_us", "gx", "gy", "gz"],
               "magnetic_field": ["t_us", "mx", "my", "mz"], "gps": ["t_us", "gps_1", "gps_2", "gps_3"]}
SINE_RE = re.compile(rf"sine mean {N} rpm, amp {N} rpm, {N} Hz, {N} cycles")
SWEEP_RE = re.compile(rf"continuous amp sweep {N}->{N} rpm \((lin|log)\), mean {N}, {N} Hz, {N} s")
STEPPED_RE = re.compile(rf"amp sweep (\d+)/(\d+): mean {N}, amp {N} rpm, {N} Hz, {N} cycles")
BLADE_RE = re.compile(rf"'([^']+)'\s*radius\s*{N}\s*cm\s*,?\s*height\s*{N}\s*cm", re.I)
IMG_CSV_RE = re.compile(r"vertical_and_grain_size_day(?P<day>\d+)_station(?P<st>[A-Za-z0-9]+)\.csv$", re.I)


# ============================================================================ small helpers
def _norm(s):
    """lower case, no accents."""
    return "".join(c for c in unicodedata.normalize("NFD", str(s)) if unicodedata.category(c) != "Mn").lower()


def _nums(s):
    return [float(x.replace(",", ".")) for x in re.findall(r"-?\d+(?:[.,]\d+)?", str(s))]


def _num_or_range(s):
    """'28.5cm' -> 28.5 ; '14-20cm' -> 17.0 (mean of the range) ; None if no number."""
    m = re.match(r"^\s*(\d+(?:[.,]\d+)?)\s*-\s*(\d+(?:[.,]\d+)?)", str(s))
    if m:
        return 0.5 * (float(m[1].replace(",", ".")) + float(m[2].replace(",", ".")))
    v = _nums(s)
    return v[0] if v else None


def _f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def load_edc_quiet(path):
    """escon_edc_v3.load_edc without its 'offset adjust ... stored but NOT enabled / ENABLED' warning (not wanted here).
    Any other line printed by the loader is kept."""
    from escon_edc_v3 import load_edc
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        edc = load_edc(path)
    for ln in buf.getvalue().splitlines():
        if "offset adjust" not in ln.lower():
            print(ln)
    return edc


def usb_part_key(p):
    """Order the parts of a recording split by the phone: ...Usb-1-..., ...Usb-2-... (same rule as Chipiron_plotting_v5)."""
    m = re.search(r"usb-(\d+)", p.name, re.I)
    return (int(m.group(1)) if m else 10 ** 9, p.name)


class Report:
    """Collects warnings (printed as they come) and per-day information for the summary."""

    def __init__(self, verbose=True):
        self.verbose = verbose
        self.warnings = []
        self.crosschecks = []
        self.days = {}
        self.temp = {}                                   # temperature matching: offsets per day, unmatched files

    def warn(self, where, msg):
        self.warnings.append(f"{where}: {msg}")
        if self.verbose:
            print(f"  ! {where}: {msg}")


# ============================================================================ xlsx logs (days/media, station/days)
DATE_FORMATS = ("%d-%m-%Y", "%d/%m/%Y", "%d-%m-%y", "%d/%m/%y", "%Y-%m-%d", "%d.%m.%Y")


def _read_table(path):
    p = Path(path)
    if p.suffix.lower() in (".xlsx", ".xlsm", ".xls"):
        return pd.read_excel(p, header=None, dtype=object)
    return pd.read_csv(p, header=None, sep=None, engine="python", dtype=str, encoding="utf-8-sig")


def _station_str(v):
    if v is None or (isinstance(v, float) and np.isnan(v)) or str(v).strip().lower() in ("", "nan"):
        return None
    try:
        f = float(v)
        return str(int(f)) if f == int(f) else str(v).strip()
    except (TypeError, ValueError):
        return str(v).strip()


def _stations_in(value):
    """Parse one or several station numbers from metadata."""
    if value is None:
        return []
    return list(dict.fromkeys(
        s for s in (
            _station_str(x)
            for x in re.split(r"[,;/+&]", str(value))
        )
        if s is not None
    ))


def _dates_in(cell, rep, where):
    """Cell with one or several dates (datetime, or text 'dd-mm-yyyy, dd-mm-yyyy') -> list of 'YYYY-MM-DD'."""
    if cell is None or (isinstance(cell, float) and np.isnan(cell)):
        return []
    if isinstance(cell, (datetime, pd.Timestamp)):
        return [pd.Timestamp(cell).strftime("%Y-%m-%d")]
    out = []
    for tok in re.split(r"[,;]", str(cell)):
        tok = tok.strip()
        if not tok:
            continue
        for fmt in DATE_FORMATS:
            try:
                out.append(datetime.strptime(tok.split(" ")[0], fmt).strftime("%Y-%m-%d"))
                break
            except ValueError:
                continue
        else:
            rep.warn(where, f"CROSS-CHECK: unreadable day '{tok}' (typo?)")
    return out


def _split_media(s):
    """'empty, labgrown frazil' -> ['air-empty', 'labgrown_frazil'] (unknown words are kept as typed, to be flagged)."""
    parts = re.split(r"[,;/+&]|\bet\b|\band\b", str(s), flags=re.I)
    return [norm_medium(x) for x in parts if x.strip()]


TIME_TOKEN = r"\d{1,2}(?:[:h]\d{2})?\s*(?:[ap]\.?m\.?)?"
SEG_RE = re.compile(rf"([A-Za-z][A-Za-z_\- ]*?)\s*(?:(\d{{2,4}})\s*)?[:;]\s*from\s+({TIME_TOKEN})\s+(?:to|until)\s+({TIME_TOKEN})", re.I)


def _minutes(tok):
    """'10am' / '2:40pm' / '14:30' / '14h30' -> minutes since midnight (None if unreadable)."""
    m = re.match(r"(\d{1,2})(?:[:h](\d{2}))?\s*([ap])?", str(tok).strip().lower().replace(".", ""))
    if not m:
        return None
    h, mi, ap = int(m[1]), int(m[2] or 0), m[3]
    if ap == "p" and h < 12:
        h += 12
    if ap == "a" and h == 12:
        h = 0
    return h * 60 + mi


def _hhmm(m):
    return f"{int(m) // 60:02d}:{int(m) % 60:02d}"


def parse_notes(text, flag):
    """'frazil 101: from 10am to 11:30am. Empty; from 1:30pm to 2:50pm.' -> [dict(medium, station, t0, t1, text)]"""
    segs = []
    for m in SEG_RE.finditer(str(text)):
        label, st, a, b = m[1].strip(), m[2], _minutes(m[3]), _minutes(m[4])
        toks = _split_media(label)
        if len(toks) != 1:
            flag(f"notes: cannot read the medium in '{m[0].strip()}' (typo?)")
            continue
        if toks[0] not in MEDIA:
            flag(f"notes: unrecognised medium '{toks[0]}' in '{m[0].strip()}' (typo?)")
        if a is None or b is None or b <= a:
            flag(f"notes: time range not valid in '{m[0].strip()}' (typo?)")
            continue
        segs.append(dict(medium=toks[0], station=st, t0=a, t1=b, text=m[0].strip()))
    return sorted(segs, key=lambda x: x["t0"])


def read_day_logs(root, rep, media_path=None, uma_path=None):
    """-> dict(media={date: [raw texts]}, uma={date: {stations}}, media_file, uma_file). Missing file = warning, empty dict."""
    root = Path(root)
    logs = dict(media={}, notes={}, uma={}, media_file=None, uma_file=None)
    mp = Path(media_path or DAYS_MEDIA_LOG or root / "LOG_days_media_Chipiron.xlsx")
    up = Path(uma_path or UMA_LOG or root.parent / "Sorties_UMA" / "LOG_UMA_Chipiron.xlsx")
    for key, path in (("media", mp), ("uma", up)):
        if not path.is_file():
            rep.warn("logs", f"{path.name} not found at {path} (cross-check with it skipped)")
            continue
        try:
            df = _read_table(path)
        except Exception as exc:
            rep.warn("logs", f"{path.name} unreadable ({exc}): cross-check with it skipped")
            continue
        logs[f"{key}_file"] = path
        for i, r in df.iterrows():
            c = list(r.values) + [None, None, None]
            if i == 0 and str(c[0]).strip().lower() in ("day", "station", "date", "jour"):
                continue
            where = f"{path.name} row {i + 1}"
            if key == "media":
                days = _dates_in(c[0], rep, where)
                txt = "" if c[1] is None or (isinstance(c[1], float) and np.isnan(c[1])) else str(c[1]).strip()
                for d in days:
                    if d in logs["media"] and txt != logs["media"][d][0]:
                        rep.warn(where, f"CROSS-CHECK: day {d} appears twice with different media "
                                        f"('{logs['media'][d][0]}' / '{txt}')")
                    logs["media"].setdefault(d, []).append(txt)
                    note = "" if c[2] is None or (isinstance(c[2], float) and np.isnan(c[2])) else str(c[2]).strip()
                    if note:
                        logs["notes"].setdefault(d, []).append(note)
                if not txt:
                    rep.warn(where, "CROSS-CHECK: empty medium")
            else:
                st = _station_str(c[0])
                days = _dates_in(c[2], rep, where)
                if st is None:
                    rep.warn(where, "CROSS-CHECK: row without station")
                if not days:
                    rep.warn(where, f"CROSS-CHECK: station {st} has no (readable) day")
                for d in days:
                    logs["uma"].setdefault(d, set()).add(st)
    return logs


# ============================================================================ day metadata
META_FIELDS = [
    ("station", r"^station", "str"),
    ("medium_raw", r"^(milieu|medium)", "str"),
    ("blade", r"^pales?", "str"),
    ("lab_temp_c", r"temperature.*labo", "num"),
    ("frazil_temps_c", r"temperature.*frazil", "ch"),
    ("tank_height_cm", r"hauteur totale", "num"),
    ("blade_emergence_cm", r"emergence", "num"),
    ("water_height_start_cm", r"hauteur d'eau.*debut", "num"),
    ("water_height_end_cm", r"hauteur d'eau.*fin", "num"),
    ("frazil_thickness_end_cm", r"epaisseur frazil", "num"),
]


def norm_medium(s):
    t = _norm(s or "")
    if not t.strip():
        return "unknown"
    if re.search(r"\bair\b|vide|empty", t):
        return "air-empty"
    if "frazil" in t and re.search(r"lab|grown|cultiv|artific|made|fait", t):
        return "labgrown_frazil"
    if "frazil" in t:
        return "frazil"
    if re.search(r"sal|sea|eau|water|mer\b", t):
        return "saltwater"
    return t.strip()


def parse_metadata(path):
    """-> (meta dict with canonical fields + 'raw' {original key: text}, blade dimensions {name: {...}})."""
    text = Path(path).read_text(encoding="utf-8-sig", errors="replace")
    raw, blades = {}, {}
    for ln in text.splitlines():
        ln = ln.strip()
        m = BLADE_RE.search(ln)
        if m:
            blades[_norm(m[1]).strip()] = dict(radius_cm=float(m[2]), height_cm=float(m[3]))
            continue
        if not ln or ln.startswith("#") or ":" not in ln:
            continue
        k, v = ln.split(":", 1)
        if v.strip():                                          # empty fields are skipped
            raw[k.strip()] = v.strip()
    meta = {"raw": raw}
    for fld, rx, kind in META_FIELDS:
        for k, v in raw.items():
            if re.search(rx, _norm(k)):
                if kind == "str":
                    meta[fld] = v
                elif kind == "num":
                    meta[fld] = _num_or_range(v)
                else:
                    meta[fld] = {f"CH{c}": float(t) for c, t in re.findall(r"CH(\d)\s*(-?\d+(?:\.\d+)?)", v, re.I)}
                break
    b = blades.get(_norm(meta.get("blade", "")).strip())
    if b:
        meta["blade_radius_cm"], meta["blade_height_cm"] = b["radius_cm"], b["height_cm"]
    return meta, blades


def crosscheck(date, meta, logs, n_tests, rep):
    """Compare metadata txt / media xlsx (+ Notes) / UMA xlsx for one day.
    Returns dict(stations, media, segs, medium_raw, flags). Several media / stations in a day are NORMAL (the Notes
    give the time ranges); they only raise a flag when the Notes are missing or inconsistent."""
    flags = []

    def flag(msg):
        flags.append(msg)
        rep.crosschecks.append(f"{date}: {msg}")
        rep.warn(date, f"CROSS-CHECK: {msg}")

    txt_stations = _stations_in(meta.get("station")) if meta else []
    txt_med = meta.get("medium_raw") if meta else None
    xl_st = sorted(logs["uma"].get(date, []))
    xl_med = logs["media"].get(date)
    notes = " ".join(logs["notes"].get(date, []))
    # ---- station: metadata txt vs UMA log
    if logs["uma_file"] is not None:
        if txt_stations and xl_st:
            missing = sorted(set(txt_stations) - set(xl_st))
            if missing:
                flag(f"STATION MISMATCH: metadata txt says {', '.join(txt_stations)}, "
                     f"{logs['uma_file'].name} says {', '.join(xl_st)}")
        if txt_stations and not xl_st and n_tests:
            flag(f"metadata txt gives station(s) {', '.join(txt_stations)} but the UMA log has none for this day")
    # ---- medium: metadata txt vs media column
    txt_set = _split_media(txt_med) if txt_med else []
    xl_set = _split_media(xl_med[0]) if xl_med else []
    for src, toks in (("metadata txt", txt_set), ("media xlsx", xl_set)):
        for t in toks:
            if t not in MEDIA:
                flag(f"unrecognised medium '{t}' in {src} (typo?)")
    if logs["media_file"] is not None and xl_med is None and n_tests:
        flag(f"day not in {logs['media_file'].name}")
    if txt_set and xl_set and set(txt_set) != set(xl_set):
        part = " (the txt lists only part of the media of the day)" if set(txt_set) < set(xl_set) else ""
        flag(f"MEDIUM MISMATCH: metadata txt says '{txt_med}' ({', '.join(txt_set)}), "
             f"{logs['media_file'].name} says '{xl_med[0]}' ({', '.join(xl_set)}){part}")
    if meta is None and n_tests and not xl_med:
        flag("no medium information at all (no metadata txt, not in the media log)")
    # ---- Notes: time ranges
    segs = parse_notes(notes, flag) if notes else []
    if notes and not segs:
        flag(f"Notes could not be read (expected 'medium [station]: from 10am to 2:40pm'): '{notes[:80]}'")
    seg_media = {x["medium"] for x in segs}
    if segs and xl_set and seg_media != set(xl_set):
        flag(f"NOTES vs MEDIUM column: notes give {sorted(seg_media)}, the Medium column gives {sorted(set(xl_set))}")
    seg_st = {x["station"] for x in segs if x["station"]}
    if seg_st and xl_st:
        for st in sorted(seg_st - set(xl_st)):
            flag(f"STATION {st} is in the notes but not in {logs['uma_file'].name} for this day")
        for st in sorted(set(xl_st) - seg_st):
            flag(f"STATION {st} is in {logs['uma_file'].name} but not in the notes of this day")
    for a, b in zip(segs, segs[1:]):
        if b["t0"] < a["t1"]:
            flag(f"notes: time ranges overlap ('{a['text']}' / '{b['text']}')")
    # ---- what the day contains
    first, second = ((txt_set, xl_set) if CROSSCHECK_PRIORITY == "txt" else (xl_set, txt_set))
    ok = lambda toks: bool(toks) and all(t in MEDIA for t in toks)
    media = list(dict.fromkeys(x["medium"] for x in segs)) or (first if ok(first) else second if ok(second) else (first or second))
    stations = xl_st or txt_stations or sorted(seg_st)
    if logs["uma_file"] is not None and not xl_st and n_tests and any(m in STATION_MEDIA for m in media):
        flag(f"day not in {logs['uma_file'].name} although it has {'/'.join(m for m in media if m in STATION_MEDIA)} tests (no station)")
    if (len(media) > 1 or len(stations) > 1) and not segs and n_tests:
        flag(f"several media {media} / stations {stations} that day but no readable time ranges in the Notes: "
             "tests cannot be assigned (use MEDIUM_OVERRIDES / STATION_OVERRIDES)")
    return dict(stations=stations, media=media, segs=segs, medium_raw=txt_med or (xl_med[0] if xl_med else None), flags=flags)


def _minutes_of(ts):
    return ts.hour * 60 + ts.minute + ts.second / 60


def resolve_test(cc, e, rep):
    """Medium and station of one test from the day's time ranges (Notes), else from the day's single medium/station."""
    where = f"{e.date} {e.time}"
    t0 = pd.Timestamp(e.log_start) if e.log_start is not None and pd.notna(e.log_start) else e.start
    m0, m1 = _minutes_of(t0), _minutes_of(e.window[1])
    seg = next((x for x in cc["segs"] if x["t0"] <= m0 < x["t1"]), None)
    if seg is None:
        seg = next((x for x in cc["segs"] if x["t0"] - NOTES_TOL_MIN <= m0 <= x["t1"] + NOTES_TOL_MIN), None)
    medium = station = None
    if seg:
        medium, station = seg["medium"], seg["station"]
        if m1 > seg["t1"] + NOTES_TOL_MIN:
            e.issues.append(f"test ends at {_hhmm(m1)}, after the end of its notes range ({seg['text']}): check")
            rep.warn(where, f"test runs past the end of its notes range ({seg['text']})")
    else:
        if cc["segs"]:
            rngs = "; ".join(f"{x['medium']} {x['station'] or ''} {_hhmm(x['t0'])}-{_hhmm(x['t1'])}" for x in cc["segs"])
            e.issues.append(f"start {_hhmm(m0)} is outside every time range of the notes ({rngs})")
            rep.warn(where, f"start {_hhmm(m0)} is not covered by the notes ({rngs})")
        elif len(cc["media"]) == 1:
            medium = cc["media"][0]
    ov = MEDIUM_OVERRIDES.get((e.date, e.time)) or MEDIUM_OVERRIDES.get(e.date)
    if ov:
        medium = norm_medium(ov)
    if medium is None and len(cc["media"]) == 1 and not cc["segs"]:
        medium = cc["media"][0]
    if station is None and medium in STATION_MEDIA:
        if len(cc["stations"]) == 1:
            station = cc["stations"][0]
        elif len(cc["stations"]) > 1:
            e.issues.append(f"several stations that day {cc['stations']} and none in the notes for this time")
    ovs = STATION_OVERRIDES.get((e.date, e.time)) or STATION_OVERRIDES.get(e.date)
    if ovs:
        station = str(ovs)
    e.medium, e.station, e.medium_raw = medium or "unknown", station, cc["medium_raw"]
    if medium is None:
        e.issues.append("medium unknown")


def find_meta(day_dir, root, date):
    ddmmyyyy = datetime.strptime(date, "%Y-%m-%d").strftime("%d%m%Y")
    c = sorted(day_dir.glob("metadata*.txt")) + sorted(root.glob(f"metadata{ddmmyyyy}*.txt"))
    return next((p for p in c if ddmmyyyy in p.name), c[0] if c else None)


# ============================================================================ input log -> test description
DESC_DEFAULT = dict(test_type="unknown", direction=None, rotation=None, freq_hz=None, mean_rpm=None, amp_rpm=None,
                    amp_start_rpm=None, amp_end_rpm=None, sweep_shape=None, hold_rpm=None, speed_min_rpm=None,
                    speed_max_rpm=None, n_levels=None, plateau_s=None, ramp_shape=None, cycles=None, duration_s=None,
                    log_start=None, log_stop=None, n_commands=0, levels=None)


def read_input_log(path):
    df = pd.read_csv(path, dtype=str, keep_default_na=False)
    for c in ("t_unix_s", "datetime", "command", "ok", "source", "note"):
        if c not in df.columns:
            df[c] = ""
    df["t"] = pd.to_numeric(df["t_unix_s"], errors="coerce")
    df["dt"] = pd.to_datetime(df["datetime"], errors="coerce")
    df["ok"] = df["ok"].astype(str).str.strip().isin(["1", "True", "true"])
    return df


def _args(cmd):
    try:
        return [float(x) for x in cmd[1:].split(",") if x.strip()]
    except ValueError:
        return []


def _infer_slope(ex):
    """rpm per % duty from a note that gives both (sine / sweeps), when the .edc is not available."""
    for x in ex:
        a = _args(x["c"])
        m = SINE_RE.search(x["n"])
        if m and x["c"][0] == "o" and len(a) >= 2 and a[1] > 0:
            return abs(float(m[2])) / a[1]
        m = SWEEP_RE.search(x["n"])
        if m and x["c"][0] == "r" and len(a) >= 3:
            for rpm, duty in ((float(m[1]), a[1]), (float(m[2]), a[2])):
                if duty > 0 and rpm:
                    return abs(rpm) / duty
        m = STEPPED_RE.search(x["n"])
        if m and x["c"][0] == "o" and len(a) >= 2 and a[1] > 0:
            return abs(float(m[4])) / a[1]
    return None


def _spacing(vals):
    """'linear' / 'log' / 'irregular' for a sorted list of positive plateau values."""
    v = np.asarray(sorted(set(np.round(vals, 3))), float)
    if len(v) < 3:
        return None
    if np.allclose(np.diff(v), np.diff(v)[0], rtol=0.05, atol=1e-6):
        return "linear"
    if v[0] > 0 and np.allclose(v[1:] / v[:-1], (v[1] / v[0]), rtol=0.05):
        return "log"
    return "irregular"


def _direction(seq):
    s = np.diff(np.asarray(seq, float))
    if not len(s) or np.allclose(s, 0):
        return "flat"
    return "up" if np.all(s >= -1e-9) else "down" if np.all(s <= 1e-9) else "updown"


def describe_test(log, cfg):
    """Input log DataFrame (or None) -> (dict of test fields, list of issue strings)."""
    d, issues = dict(DESC_DEFAULT), []
    if log is None or log.empty:
        return d, ["no input log: test type unknown"]
    cmds, start, stop, mode, failed = [], None, None, None, 0
    for r in log.itertuples(index=False):
        c, n, src = str(r.command).strip(), str(r.note).strip(), str(r.source).strip()
        if c.startswith("["):
            if "start" in c:
                start = r.dt
            elif "stop" in c:
                stop = r.dt
            continue
        if src == "session" and n in SETUP_NOTES:
            if n == "arduino mode":
                mode = c
            continue
        if not r.ok:
            failed += 1
            continue
        cmds.append(dict(dt=r.dt, c=c, n=n))
    d["log_start"], d["log_stop"] = start, stop
    if failed:
        issues.append(f"{failed} command(s) not delivered (ok = 0)")
    rest_duty = cfg.rest_duty if cfg is not None else (10.0 if mode == "mc" else 50.0)
    is_rest_cmd = lambda x: x["c"] == "x" or x["n"].startswith("rest")
    ex = [x for x in cmds if not is_rest_cmd(x) and x["c"][:1] in ("c", "o", "r")]
    d["n_commands"] = len(ex)
    if not ex:
        d["test_type"] = "rest"
        return d, ["no motor command: motor at rest during the acquisition"]
    t_first = ex[0]["dt"]
    ends = [x["dt"] for x in cmds if is_rest_cmd(x) and pd.notna(x["dt"]) and pd.notna(t_first) and x["dt"] > t_first]
    t_end = min(ends) if ends else stop
    if pd.notna(t_first) and t_end is not None and pd.notna(t_end):
        d["duration_s"] = (t_end - t_first).total_seconds()
    slope = cfg.slope if cfg is not None else _infer_slope(ex)
    if cfg is None and slope is None:
        issues.append("no .edc and no rpm in the notes: speeds not available (duty only)")

    def rpm(duty):
        if cfg is not None:
            return cfg.value_at(duty)
        return (duty - rest_duty) * slope if slope else None

    fam = {x["c"][0] for x in ex}
    if len(fam) > 1:
        issues.append(f"mixed command types {sorted(fam)}: classified as '{'sweep' if 'r' in fam else 'sine' if 'o' in fam else 'program'}'")

    if "r" in fam:                                                         # ---- continuous amplitude sweep
        x = next(x for x in ex if x["c"][0] == "r")
        m, a = SWEEP_RE.search(x["n"]), _args(x["c"])
        if m:
            lo, hi, shape, mean, f, T = float(m[1]), float(m[2]), m[3], float(m[4]), float(m[5]), float(m[6])
        elif len(a) >= 5:
            lo = a[1] * slope if slope else None
            hi = a[2] * slope if slope else None
            mean = rpm(a[0])
            f, T, shape = a[3], a[4], "log" if len(a) > 5 and a[5] == 1 else "lin"
        else:
            issues.append("sweep command not understood")
            d["test_type"] = "sweep"
            return d, issues
        d.update(test_type="sweep", amp_start_rpm=lo, amp_end_rpm=hi, sweep_shape={"lin": "linear", "log": "log"}[shape],
                 mean_rpm=mean, freq_hz=f, duration_s=T, cycles=T * f,
                 direction=None if lo is None else "up" if hi > lo else "down" if hi < lo else "flat")
        return d, issues

    if "o" in fam and any(STEPPED_RE.search(x["n"]) for x in ex):          # ---- stepped amplitude sweep
        ms = [STEPPED_RE.search(x["n"]) for x in ex if STEPPED_RE.search(x["n"])]
        amps = [float(m[4]) for m in ms]
        d.update(test_type="sweep_stepped", amp_start_rpm=amps[0], amp_end_rpm=amps[-1], mean_rpm=float(ms[0][3]),
                 freq_hz=float(ms[0][5]), cycles=float(ms[0][6]), direction=_direction(amps) if len(amps) > 1 else "flat",
                 sweep_shape=_spacing(amps), n_levels=len(amps))
        d["duration_s"] = d["cycles"] / d["freq_hz"] * len(amps) if d["freq_hz"] else d["duration_s"]
        return d, issues

    if "o" in fam:                                                         # ---- sine (firmware)
        x = next(x for x in ex if x["c"][0] == "o")
        m, a = SINE_RE.search(x["n"]), _args(x["c"])
        d["test_type"] = "sine"
        if m:
            d.update(mean_rpm=float(m[1]), amp_rpm=abs(float(m[2])), freq_hz=float(m[3]), cycles=float(m[4]))
            d["duration_s"] = d["cycles"] / d["freq_hz"] if d["freq_hz"] else d["duration_s"]
        elif len(a) >= 3:
            d.update(mean_rpm=rpm(a[0]), amp_rpm=a[1] * slope if slope else None, freq_hz=a[2])
        else:
            issues.append("sine command not understood")
        return d, issues

    levels = []                                                            # ---- constant duties: hold / steps / ramp
    for i, x in enumerate(cmds):
        if x["c"][0] != "c":
            continue
        duty = (_args(x["c"]) or [None])[0]
        if duty is None:
            continue
        nxt = cmds[i + 1]["dt"] if i + 1 < len(cmds) else (t_end if t_end is not None else stop)
        dur = (nxt - x["dt"]).total_seconds() if pd.notna(nxt) and pd.notna(x["dt"]) else None
        levels.append(dict(duty=duty, dur=dur, note=x["n"], rest=abs(duty - rest_duty) < REST_TOL_DUTY or x["n"].startswith("rest")))
    work = [l for l in levels if not l["rest"]]
    if any(x["n"].startswith("stream sine") for x in ex):
        duties = [l["duty"] for l in work]
        d["test_type"] = "sine"
        if duties and slope:
            d["amp_rpm"] = 0.5 * (max(duties) - min(duties)) * abs(slope)
            d["mean_rpm"] = rpm(0.5 * (max(duties) + min(duties)))
        issues.append("stream-mode sine: frequency not written in the log")
        return d, issues
    if not work:
        d["test_type"] = "rest"
        return d, issues
    vals = [rpm(l["duty"]) if slope or cfg is not None else l["duty"] - rest_duty for l in work]
    for l, v in zip(work, vals):
        l["val"] = v
    uniq = sorted(set(round(v, 1) for v in vals))
    ramp_kind = any(l["note"].startswith("ramp") for l in work)
    d["test_type"] = "hold" if len(uniq) == 1 else "ramp" if (ramp_kind or len(uniq) >= 3) else "steps"
    mag = [abs(v) for v in vals]
    d.update(n_levels=len(uniq), speed_min_rpm=float(min(vals)), speed_max_rpm=float(max(vals)),
             rotation="positive" if min(vals) > 0 else "negative" if max(vals) < 0 else "both")
    durs = [l["dur"] for l in work if l["dur"] is not None]
    if durs:
        d["plateau_s"] = float(np.median(durs))
        d["duration_s"] = float(np.sum(durs))
    if d["test_type"] == "hold":
        d["hold_rpm"] = float(vals[0])
    else:
        d["direction"] = _direction(mag)
        d["ramp_shape"] = "continuous" if ramp_kind else _spacing(mag)
    d["levels"] = [(l["val"], l["dur"]) for l in work]
    return d, issues


# ============================================================================ motor configuration (.edc)
def parse_edc_used(text):
    """Text of edc_used.txt -> (name, full_path or None). Tolerates what a hand edit can add: byte-order mark, quotes, spaces,
    the name given as a full path (Windows or not), the '.edc' extension missing, '# full path:' comment line."""
    lines = [l.strip().strip('"').strip("'").strip() for l in text.replace("﻿", "").splitlines()]
    lines = [l for l in lines if l]
    name = next((l for l in lines if not l.startswith("#")), None)
    full = next((l.split(":", 1)[1].strip().strip('"').strip("'") for l in lines if l.lower().startswith("# full path:")), None)
    if name and ("\\" in name or "/" in name):                # the name itself is a path
        full = full or name
        name = re.split(r"[\\/]", name)[-1]
    if name and not name.lower().endswith(".edc"):
        name += ".edc"
    return name, full


def _edc_index(root, cache):
    """{lower-case file name: [paths]} of every .edc under the chipiron folder (root.parent), root and EDC_SEARCH_FOLDERS,
    any depth. Built once per load (cache['__edc_index__'])."""
    if "__edc_index__" not in cache:
        idx = {}
        bases = [root.parent, root] + [Path(p) for p in EDC_SEARCH_FOLDERS]
        seen = set()
        for base in bases:
            if not Path(base).is_dir():
                continue
            for f in Path(base).rglob("*"):
                if f.suffix.lower() == ".edc" and f.is_file() and f.resolve() not in seen:
                    seen.add(f.resolve())
                    idx.setdefault(f.name.lower(), []).append(f)
        cache["__edc_index__"] = idx
        print(f"[edc] {sum(len(v) for v in idx.values())} .edc file(s) found under {[str(b) for b in bases if Path(b).is_dir()]}")
    return cache["__edc_index__"]


def _edc_key(n):
    """Loose key of an .edc name: lower case, only letters and digits ('bipolar700rpm' == 'bipolar_700rpm')."""
    return re.sub(r"[^a-z0-9]", "", str(n).lower())


def find_edc(name, full, root, cache):
    """The .edc a test used -> (path or None, how, candidates). Tried in this order:
      1. the '# full path:' of edc_used.txt, if that file exists on THIS computer;
      2. the name (line 1) anywhere under the chipiron folder / ROOT_FOLDER / EDC_SEARCH_FOLDERS (case ignored);
      3. the file name at the end of the '# full path:' (when line 1 has a typo but the path is right);
      4. a loose match ignoring '_', '-', spaces and case (e.g. 'bipolar700rpm' for 'bipolar_700rpm'), only if ONE file matches.
    how = 'full path' | 'name' | 'name of the full path' | 'loose match (...)' | 'not found' | 'ambiguous loose match (...)'."""
    if full and Path(full).is_file():
        return Path(full), "full path", [Path(full)]
    idx = _edc_index(root, cache)
    full_name = re.split(r"[\\/]", full)[-1] if full else None
    for nm, how in ((name, "name"), (full_name, "name of the full path")):
        hits = idx.get(nm.lower(), []) if nm else []
        if hits:
            return sorted(hits, key=lambda f: len(f.parts))[0], how, hits
    loose = {}
    for files in idx.values():
        for f in files:
            loose.setdefault(_edc_key(f.name), []).append(f)
    for nm in (name, full_name):
        hits = loose.get(_edc_key(nm), []) if nm else []
        if len({f.name for f in hits}) == 1:
            return sorted(hits, key=lambda f: len(f.parts))[0], f"loose match (edc_used.txt: '{nm}')", hits
        if hits:
            return None, f"ambiguous loose match ({sorted({f.name for f in hits})})", hits
    return None, "not found", []


def load_cfg(edc_txt, root, cache, rep, where):
    """edc_used.txt -> (MotorConfig or None, edc name, edc path or None). How the file is found: find_edc. Cached by name.
    What happened is kept in cache[('diag', name)] (see edc_check)."""
    try:
        text = Path(edc_txt).read_text(encoding="utf-8-sig", errors="replace")
    except OSError as exc:
        rep.warn(where, f"edc_used.txt unreadable ({exc})")
        return None, None, None
    name, full = parse_edc_used(text)
    if not name:
        rep.warn(where, f"edc_used.txt has no file name in it: {text[:80]!r}")
        return None, None, None
    if name in cache:
        return cache[name][0], name, cache[name][1]
    path, how, hits = find_edc(name, full, root, cache)
    diag = dict(name=name, full=full, found=None if path is None else str(path), how=how, n_candidates=len(hits), error=None)
    cfg = None
    if path is None:
        diag["error"] = how
        rep.warn(where, f".edc '{name}' {how} under the chipiron folder / ROOT_FOLDER / EDC_SEARCH_FOLDERS"
                        + (f" (full path in edc_used.txt does not exist here: {full})" if full else ""))
    else:
        if how not in ("full path", "name"):
            rep.warn(where, f".edc: edc_used.txt says '{name}', using {path.name} [{how}]: correct edc_used.txt if this is wrong")
        try:
            import chipiron_helpers_v4 as cm
            cfg = cm.MotorConfig.from_edc_object(load_edc_quiet(path), path)
        except Exception as exc:
            diag["error"] = f"found but could not be read: {type(exc).__name__}: {exc}"
            rep.warn(where, f".edc '{path.name}' could not be read ({exc})")
    cache[name] = (cfg, path)
    cache[("diag", name)] = diag
    return cfg, name, path


# ============================================================================ geometry of a test
def set_geometry(e):
    """Measured geometry (metadata txt of the day, GEOMETRY_OVERRIDES[date] then GEOMETRY_OVERRIDES[(date, time)] win) and what is
    derived from it (see RHEOLOGY CONVERSION in the docstring). Missing values -> None + an issue."""
    m = e.meta or {}
    wh = m.get("water_height_start_cm")
    g = dict(blade_radius_cm=m.get("blade_radius_cm"), blade_height_cm=m.get("blade_height_cm"), blade_emergence_cm=m.get("blade_emergence_cm"),
             water_height_cm=wh if wh is not None else m.get("water_height_end_cm"), tank_height_cm=m.get("tank_height_cm"))
    g.update(GEOMETRY_OVERRIDES.get(e.date) or {})
    g.update(GEOMETRY_OVERRIDES.get((e.date, e.time)) or {})
    for k, v in g.items():
        setattr(e, k, v)
    e.water_height_end_cm = m.get("water_height_end_cm")
    H, em, hw, ht = e.blade_height_cm, e.blade_emergence_cm, e.water_height_cm, e.tank_height_cm
    if H is not None and em is not None:
        e.blade_immersed_cm = H - em
        if ht is not None:
            e.blade_tip_z_cm = ht - e.blade_immersed_cm
            if hw is not None:
                e.blade_in_frazil_cm = max(0.0, ht - max(hw, e.blade_tip_z_cm))
                e.blade_in_water_cm = max(0.0, hw - e.blade_tip_z_cm)
                e.blade_tip_in = "frazil" if e.blade_tip_z_cm >= hw else "water"
            if e.blade_tip_z_cm < 0:
                e.issues.append(f"geometry: blade tip below the tank floor ({e.blade_tip_z_cm:g} cm): check heights / emergence")
    missing = [k for k in GEOM_FIELDS if getattr(e, k) is None]
    if missing:
        e.issues.append(f"geometry incomplete (no stress conversion): missing {', '.join(missing)}")


# ============================================================================ the Experiment object
FLAT_FIELDS = ["date", "time", "station", "medium", "test_type", "direction", "rotation", "freq_hz", "mean_rpm", "amp_rpm",
               "amp_start_rpm", "amp_end_rpm", "sweep_shape", "hold_rpm", "speed_min_rpm", "speed_max_rpm", "n_levels",
               "plateau_s", "ramp_shape", "cycles", "duration_s", "blade", "blade_radius_cm", "blade_height_cm",
               "grain_size", "sampling_height", "grain_flocs_mm", "grain_flocs_unc_mm", "grain_crystals_mm", "grain_crystals_unc_mm",
               "crystal_intercept_mm", "crystal_intercept_unc_mm", "sampling_height_mm", "sampling_height_unc_mm",
               "is_reference", "ref_type", "test_key", "folder",
               "tank_height_cm", "blade_emergence_cm", "water_height_cm", "blade_immersed_cm", "blade_tip_z_cm", "blade_in_frazil_cm",
               "blade_in_water_cm", "blade_tip_in"]
GEOM_FIELDS = ("blade_radius_cm", "blade_height_cm", "blade_emergence_cm", "water_height_cm", "tank_height_cm")      # measured
GEOM_DERIVED = ("blade_immersed_cm", "blade_tip_z_cm", "blade_in_frazil_cm", "blade_in_water_cm", "blade_tip_in")     # computed


@dataclass
class Experiment:
    date: str
    time: str
    folder: Path
    start: pd.Timestamp                                  # from the folder name (phone clock)
    station: Any = None
    medium: str = "unknown"
    medium_raw: Any = None
    meta: dict = field(default_factory=dict, repr=False)
    blade: Any = None
    blade_radius_cm: Any = None
    blade_height_cm: Any = None
    # geometry of the test (metadata txt of the day, GEOMETRY_OVERRIDES wins; heights from the tank floor), see set_geometry
    tank_height_cm: Any = None                           # total water + frazil height in the tank [cm]
    blade_emergence_cm: Any = None                       # length of blade above the sample surface (in the air) [cm]
    water_height_cm: Any = None                          # bottom water layer (start of the day; end of the day if no start) [cm]
    water_height_end_cm: Any = None                      # bottom water layer at the end of the day [cm]
    blade_immersed_cm: Any = None                        # blade height - emergence [cm]
    blade_tip_z_cm: Any = None                           # height of the blade tip above the tank floor = tank height - immersed [cm]
    blade_in_frazil_cm: Any = None                       # blade length in frazil = tank height - max(water height, tip height) [cm]
    blade_in_water_cm: Any = None                        # blade length in the bottom water = max(0, water height - tip height) [cm]
    blade_tip_in: Any = None                             # "frazil" | "water": where the blade tip (bottom term of the torque) is
    # files
    usb_file: Any = None                                 # first usb part (kept for compatibility)
    usb_files: list = field(default_factory=list, repr=False)   # ALL usb parts, in order (Usb-1, Usb-2, ...)
    sensor_files: dict = field(default_factory=dict, repr=False)
    input_log_file: Any = None
    inputs: Any = field(default=None, repr=False)        # DataFrame of the commands sent
    edc_name: Any = None
    edc_path: Any = None
    cfg: Any = field(default=None, repr=False)
    sampling_period_ms: Any = None
    usb_duration_s: Any = None
    # test description
    test_type: str = "unknown"
    direction: Any = None
    rotation: Any = None
    freq_hz: Any = None
    mean_rpm: Any = None
    amp_rpm: Any = None
    amp_start_rpm: Any = None
    amp_end_rpm: Any = None
    sweep_shape: Any = None
    hold_rpm: Any = None
    speed_min_rpm: Any = None
    speed_max_rpm: Any = None
    n_levels: Any = None
    plateau_s: Any = None
    ramp_shape: Any = None
    cycles: Any = None
    duration_s: Any = None
    levels: Any = field(default=None, repr=False)
    n_commands: int = 0
    log_start: Any = None
    log_stop: Any = None
    log_duration_s: Any = None                           # /start -> /stop of the input log (laptop clock) [s]
    clock_offset_s: Any = None                           # log /start minus phone folder time [s]
    # temperature (everything on the LAPTOP clock, see match_temperature)
    temp_file: Any = None
    temp_status: str = "none"                            # matched | long_file | shared | partial | none
    temp_match: Any = None                               # = temp_status when a file is attached, else None (kept for compatibility)
    temp_window: Any = None                              # (t0, t1) test window used for the matching, laptop clock
    temp_window_source: Any = None                       # "log" | "usb+day_offset" | "usb (phone clock)"
    temp_offset_s: Any = None                            # laptop - Exelog clock used for this test [s]
    temp_offset_source: Any = None                       # xcorr (own) | xcorr (day median) | files (day) | files (all days) | override
    temp_coarse_offset_s: Any = None                     # offset from the file times / durations alone [s]
    temp_xcorr_r: Any = None                             # best correlation temperature <-> commanded speed (None = not computed)
    temp_xcorr_channel: Any = None
    temp_xcorr_offset_s: Any = None                      # offset given by the xcorr of this test (accepted or not) [s]
    temp_coverage: Any = None                            # fraction of the test window covered by the file
    temp_lead_s: Any = None                              # logger started this long before the test window (laptop clock) [s]
    temp_lag_s: Any = None                               # logger stopped this long after the test window [s]
    temp_duration_s: Any = None                          # duration of the temperature data attached (the part, for a split file) [s]
    temp_file_duration_s: Any = None                     # duration of the whole temperature file [s]
    temp_shared_with: list = field(default_factory=list)   # other tests linked to the same file
    temp_delta_start_s: Any = None                       # file start - test window start (laptop clock) [s] = -temp_lead_s
    temp_columns: list = field(default_factory=list)
    temp_mean_c: dict = field(default_factory=dict)
    temp_df: Any = field(default=None, repr=False)       # columns time (LAPTOP clock), time_logger (Exelog clock), channels
    # images
    grain_images: list = field(default_factory=list, repr=False)
    height_images: list = field(default_factory=list, repr=False)
    image_results_file: Any = None
    image_results: Any = field(default=None, repr=False)
    grain_size: Any = None
    sampling_height: Any = None
    # ice characterisation of the sample used (ice_characterization_summary_<station>.csv), see attach_ice_char
    ice_char: Any = field(default=None, repr=False)      # dict(status, source, station, samples, other_samples, rows, headline)
    grain_flocs_mm: Any = None                           # ICE_CHAR_PARAMS["grain_flocs"] of the flocs pass [mm]
    grain_flocs_unc_mm: Any = None
    grain_crystals_mm: Any = None                        # ICE_CHAR_PARAMS["grain_crystals"] of the crystals pass [mm]
    grain_crystals_unc_mm: Any = None
    crystal_intercept_mm: Any = None                     # mean intercept length of the crystals pass [mm]
    crystal_intercept_unc_mm: Any = None
    sampling_height_mm: Any = None                       # frazil height at the sampling location [mm]
    sampling_height_unc_mm: Any = None
    # reference logic
    is_reference: bool = False                           # test of a REFERENCE_DAYS day
    ref_type: Any = None                                 # empty_ref / ninja_ref / saltwater_ref for reference tests
    test_key: Any = None                                 # text signature of the INPUT (same key = same protocol)
    ref_available: dict = field(default_factory=dict, repr=False)   # {ref_type: [matching reference Experiments]}
    phi: Any = None                                      # ice solid fraction of the sample (dict, see attach_phi) or None
    issues: list = field(default_factory=list)
    _cache: dict = field(default_factory=dict, repr=False)

    # ---- windows / flat info
    @property
    def usb_window(self):
        return self.start, self.start + pd.Timedelta(seconds=self.usb_duration_s or 0)

    @property
    def log_window(self):
        if self.log_start is not None and self.log_stop is not None and pd.notna(self.log_start) and pd.notna(self.log_stop):
            return pd.Timestamp(self.log_start), pd.Timestamp(self.log_stop)
        return None

    @property
    def window(self):
        return (self.log_window or self.usb_window) if TEMP_WINDOW_SOURCE == "log" else (self.usb_window or self.log_window)

    def info(self):
        d = {k: getattr(self, k) for k in FLAT_FIELDS}
        d.update(has_usb=self.usb_file is not None, n_usb_parts=len(self.usb_files), has_input_log=self.inputs is not None,
                 has_temperature=self.temp_df is not None, temp_match=self.temp_match, temp_status=self.temp_status,
                 temp_file=self.temp_file.name if self.temp_file is not None else None, temp_offset_s=self.temp_offset_s,
                 temp_offset_source=self.temp_offset_source, temp_xcorr_r=self.temp_xcorr_r,
                 n_grain_images=len(self.grain_images), n_height_images=len(self.height_images),
                 has_image_results=self.image_results is not None, n_issues=len(self.issues),
                 refs_available=",".join(k for k, v in self.ref_available.items() if v))
        p = self.phi or {}
        d.update(phi_s=p.get("phi_s"), phi_s_unc=p.get("phi_s_unc"), phi_method=p.get("method"), phi_air_mode=p.get("air_mode"),
                 phi_sample=(f"{p['station']} {p['sample_date']} {p['sample_time']}" if p else None), phi_gap_h=p.get("gap_h"),
                 phi_iteration=p.get("matched_iteration"), phi_n_iterations=len(p.get("iterations", {})) if p else 0)
        return d

    def params_str(self):
        f = lambda v, u="": "?" if v is None else f"{v:g}{u}"
        t = self.test_type
        if t == "sine":
            return f"mean {f(self.mean_rpm)} amp {f(self.amp_rpm)} rpm, {f(self.freq_hz)} Hz, {f(self.duration_s)} s"
        if t == "sweep":
            return f"amp {f(self.amp_start_rpm)}->{f(self.amp_end_rpm)} rpm ({self.sweep_shape}, {self.direction}), {f(self.freq_hz)} Hz, {f(self.duration_s)} s"
        if t == "sweep_stepped":
            return f"{self.n_levels} amps {f(self.amp_start_rpm)}->{f(self.amp_end_rpm)} rpm ({self.direction}), {f(self.freq_hz)} Hz"
        if t == "hold":
            return f"{f(self.hold_rpm)} rpm for {f(self.duration_s)} s"
        if t in ("ramp", "steps"):
            return (f"{f(self.speed_min_rpm)}..{f(self.speed_max_rpm)} rpm, {self.n_levels} levels, {self.direction}, "
                    f"{self.ramp_shape}, {f(self.plateau_s)} s/level")
        return ""

    # ---- ice solid fraction (see attach_phi)
    def phi_value(self, iteration=None, air_mode=None, salinity_mode=None, method=None):
        """(phi_s, uncertainty) of the characterization `iteration` (1, 2, 3...; None = the headline one, exp.phi) for this test, or None.
        air_mode / salinity_mode / method default to PHI_AIR_MODE / the first of PHI_SALINITY_MODES / the first of PHI_METHODS available."""
        p = self.phi
        if not p:
            return None
        ent = p if iteration is None else p.get("iterations", {}).get(int(iteration))
        if ent is None:
            return None
        sals = [salinity_mode] if salinity_mode else list(PHI_SALINITY_MODES)
        ms = [int(method)] if method else list(PHI_METHODS)
        for sal in sals:
            for m in ms:
                for r in ent["values"]:
                    if r["air_mode"] == (air_mode or PHI_AIR_MODE) and r["salinity_mode"] == sal and r["method"] == m and r["value"] is not None:
                        return r["value"], r["unc"]
        return None

    def phi_table(self):
        """DataFrame of ALL the phi_s values linked to this test (characterization x salinity mode x air mode x method)."""
        return pd.DataFrame(_phi_rows(self))

    # ---- lazy raw data
    def usb_raw(self):
        """Raw usb rows of ALL the parts of the recording (the phone splits long recordings: Usb-1, Usb-2, ...),
        concatenated in order with ONE continuous t_s (as Chipiron_plotting_v5.read_usb_rows_all)."""
        files = self.usb_files or ([self.usb_file] if self.usb_file is not None else [])
        if not files:
            raise FileNotFoundError(f"{self.date} {self.time}: no usb file")
        dec = _decoder()
        dfs = []
        for f in files:
            try:
                d = dec.read_usb_rows(f, verbose=False)
            except TypeError:
                d = dec.read_usb_rows(f)
            if len(d):
                dfs.append(d)
        if not dfs:
            return dec.read_usb_rows(files[0], verbose=False)       # empty frame, same as before
        if len(dfs) == 1:
            return dfs[0]
        df = pd.concat(dfs, ignore_index=True)
        df["t_s"] = (df["t_us"] - df["t_us"].iloc[0]) / 1e6
        return df

    def usb(self, physical=False, vref=None):
        """Decoded USB frame; vref can be overridden to compare ADC calibrations."""
        vref = ADC_VREF if vref is None else float(vref)
        key = ("usb", physical, vref)
        if key in self._cache:
            return self._cache[key]
        dec = _decoder()
        kw = {"vref": vref}
        params = inspect.signature(dec.decode_usb).parameters
        pname = next((p for p in params if "period" in p), None)
        if pname and self.sampling_period_ms:
            kw[pname] = self.sampling_period_ms
        if "verbose" in params:
            kw["verbose"] = False
        df = dec.decode_usb(self.usb_raw(), **kw)
        if physical:
            if self.edc_path is None:
                raise FileNotFoundError("no .edc available for this test: cannot convert to physical units")
            load_edc_quiet(self.edc_path).apply_to_frame(df, wiring=WIRING)
        self._cache[key] = df
        return df

    def sensor(self, kind):
        """accelerometer / gyroscope / magnetic_field / gps -> DataFrame with t_s (placeholders removed)."""
        if kind not in self.sensor_files:
            raise FileNotFoundError(f"{self.date} {self.time}: no {kind} file")
        if ("s", kind) not in self._cache:
            df = pd.read_csv(self.sensor_files[kind], header=None, skipinitialspace=True)
            if df.shape[1] > 1 and df.iloc[:, -1].isna().all():
                df = df.iloc[:, :-1]
            names = SENSOR_COLS[kind]
            df.columns = names if df.shape[1] == len(names) else [f"col{i}" for i in range(df.shape[1])]
            df = df[df.iloc[:, 0] > 0].reset_index(drop=True)
            if len(df):
                df["t_s"] = (df.iloc[:, 0] - df.iloc[0, 0]) / 1e6
            self._cache[("s", kind)] = df
        return self._cache[("s", kind)]

    def temperature(self, crop=True, pad_s=0.0):
        """Matched Exelog data, time on the LAPTOP clock; crop=True keeps the test window (+/- pad_s).
        Adds t_s = s since the window start (= /start of the input log)."""
        if self.temp_df is None:
            raise FileNotFoundError(f"{self.date} {self.time}: no temperature file matched")
        w0, w1 = self.temp_window or self.window
        df = self.temp_df
        if crop:
            df = df[(df["time"] >= w0 - pd.Timedelta(seconds=pad_s)) & (df["time"] <= w1 + pd.Timedelta(seconds=pad_s))]
        df = df.copy()
        df["t_s"] = (df["time"] - w0).dt.total_seconds()
        return df

    def nearest_image(self, kind="grain"):
        """(path, seconds from the test start) of the image of that kind closest in time (needs EXIF time + Pillow)."""
        best = None
        for p in (self.grain_images if kind == "grain" else self.height_images):
            t = _image_time(p)
            if t is not None:
                dt = abs((t - self.start).total_seconds())
                if best is None or dt < best[1]:
                    best = (p, dt)
        return best

    def __repr__(self):
        return (f"Experiment({self.date} {self.time}, st {self.station}, {self.medium}, {self.test_type}"
                f"{': ' + self.params_str() if self.params_str() else ''})")


def _decoder():
    for name in ("chipiron_decode_v4", "chipiron_decode_v3"):
        try:
            return __import__(name)
        except ImportError:
            continue
    raise ImportError("chipiron_decode_v4.py / chipiron_decode_v3.py not found next to this script")


def _image_time(p):
    try:
        from PIL import Image
        ex = Image.open(p).getexif()
        s = ex.get_ifd(0x8769).get(36867) or ex.get(306)
        return pd.Timestamp(datetime.strptime(s, "%Y:%m:%d %H:%M:%S")) if s else None
    except Exception:
        return None


# ============================================================================ the set of experiments
def between(lo, hi):
    """Use in filter(): freq_hz=between(0.1, 1)  (inclusive)."""
    return lambda v: v is not None and not pd.isna(v) and lo <= v <= hi


def _match(v, w):
    """filter() comparison: callable | numbers (isclose, '301' == 301) | text."""
    if callable(w):
        return bool(w(v))
    try:
        return bool(np.isclose(float(v), float(w), rtol=1e-6, atol=1e-9))
    except (TypeError, ValueError):
        return str(v) == str(w)


# ============================================================================ reference tests
# fields of the INPUT that define "the same test", per test type (duration / cycles ignored for sine and hold)
REF_FIELDS = {
    "sine": ("mean_rpm", "amp_rpm", "freq_hz"),
    "sweep": ("mean_rpm", "amp_start_rpm", "amp_end_rpm", "sweep_shape", "freq_hz", "duration_s"),
    "sweep_stepped": ("mean_rpm", "amp_start_rpm", "amp_end_rpm", "sweep_shape", "n_levels", "freq_hz", "cycles"),
    "hold": ("hold_rpm",),
    "ramp": ("speed_min_rpm", "speed_max_rpm", "n_levels", "ramp_shape", "direction", "plateau_s"),
    "steps": ("speed_min_rpm", "speed_max_rpm", "n_levels", "direction"),   # plateau time ignored (a reference run can be stopped early)
}


def make_test_key(e):
    """Text signature of the input of a test, built from the input log: 'sine mean_rpm=0, amp_rpm=50, freq_hz=1'.
    None if the type is unknown; 'rest' for a recording without motor command."""
    if e.test_type == "rest":
        return "rest"
    fields = REF_FIELDS.get(e.test_type)
    if fields is None:
        return None
    bits = []
    for k in fields:
        v = getattr(e, k)
        bits.append(f"{k}={v:g}" if isinstance(v, (int, float, np.number)) and not isinstance(v, bool) else f"{k}={v}")
    return f"{e.test_type} " + ", ".join(bits)


AMP_FIELDS = ("mean_rpm", "amp_rpm", "amp_start_rpm", "amp_end_rpm")      # set by "o" / "r" commands (duty, 2 decimals)


def ref_tol(k, a, b):
    """Absolute tolerance of field k between tests a and b: 1 duty step of the command that sets it (never looser)."""
    slopes = [abs(x.cfg.slope) for x in (a, b) if x.cfg is not None and x.cfg.slope]
    slope = max(slopes) if slopes else REF_SLOPE_FALLBACK
    if k in AMP_FIELDS:
        base = max(REF_ATOL_DEFAULT, 1.05 * REF_DUTY_STEP_O * slope)
    elif k in ("hold_rpm", "speed_min_rpm", "speed_max_rpm"):
        base = max(REF_ATOL_DEFAULT, 1.05 * REF_DUTY_STEP_C * slope)
    else:
        base = REF_ATOL.get(k, REF_ATOL_DEFAULT)
    return base


def _field_diff(k, a, b):
    """None if the field k agrees, else |difference| / tolerance (> 1) ; 'str' for a different text / None."""
    va, vb = getattr(a, k), getattr(b, k)
    if va is None or vb is None:
        return None if va is vb else "str"
    if isinstance(va, str) or isinstance(vb, str):
        return None if va == vb else "str"
    tol = ref_tol(k, a, b) + REF_RTOL * abs(vb)
    d = abs(va - vb)
    return None if d <= tol else d / tol


def mismatch_fields(a, b):
    """Fields of the input that differ between tests a and b (empty list = same test)."""
    if a.test_type != b.test_type or a.test_type not in REF_FIELDS:
        return ["test_type"]
    return [k for k in REF_FIELDS[a.test_type] if _field_diff(k, a, b) is not None]


def ref_distance(a, b):
    """How far b is from a (0 = identical input): sum of |difference| / tolerance over the fields. Used to pick the best reference."""
    if a.test_type != b.test_type or a.test_type not in REF_FIELDS:
        return float("inf")
    s = 0.0
    for k in REF_FIELDS[a.test_type]:
        va, vb = getattr(a, k), getattr(b, k)
        if isinstance(va, (int, float, np.number)) and isinstance(vb, (int, float, np.number)):
            s += abs(va - vb) / (ref_tol(k, a, b) + REF_RTOL * abs(vb))
    return s


def near_fields(a, b):
    """Fields that differ a little (inside the tolerance but not identical): the reference is a NEAR match, not an exact one."""
    out = []
    for k in REF_FIELDS.get(a.test_type, ()):
        va, vb = getattr(a, k), getattr(b, k)
        if k in REF_NEAR_IGNORE or not isinstance(va, (int, float, np.number)) or not isinstance(vb, (int, float, np.number)):
            continue
        if abs(va - vb) > max(0.05, 1e-3 * abs(vb)):
            out.append(f"{k} {va:g} vs {vb:g}")
    return out


def usb_usable(e):
    """(ok, reason): does the usb csv of this test decode into at least one full telemetry cycle? Cached on the test.
    ImportError of the decoder is NOT counted as a failure (returns True, 'not checked')."""
    key = ("usb_usable",)
    if key in e._cache:
        return e._cache[key]
    if e.usb_file is None:
        res = (False, "no usb file")
    else:
        try:
            n_raw = len(e.usb_raw())
            if n_raw < 4:
                res = (False, f"only {n_raw} valid row(s) in the usb csv (placeholder rows removed)")
            else:
                d = e.usb(physical=False)
                n_full = int((d["kind"] == "full").sum()) if "kind" in d.columns else len(d)
                if len(d) == 0 or n_full == 0:
                    res = (False, f"{n_raw} rows but no full telemetry cycle decoded ({len(d)} cycle(s))")
                else:
                    res = (True, f"{n_raw} rows, {n_full} full cycle(s)")
        except ImportError as exc:
            res = (True, f"not checked ({exc})")
        except Exception as exc:
            res = (False, f"{type(exc).__name__}: {exc}")
    e._cache[key] = res
    return res


def ref_sort_key(e, r):
    """Order of the candidate references r for test e: usable usb first (PREFER_USABLE_REFS), then closest input, then chronological."""
    bad = PREFER_USABLE_REFS and not usb_usable(r)[0]
    return (bad, ref_distance(e, r), r.date, r.time)


def decodability_report(exps, only_refs=False, csv_path=None):
    """Try to decode the usb of every loaded test (incl. the reference days) and list the ones that cannot be decoded,
    split into reference / other tests, with the reason, and what it means for the matching."""
    pool = exps.ref_pool if getattr(exps, "ref_pool", None) is not None else exps
    items = [e for e in pool if e.is_reference or not only_refs]
    print("\n" + "=" * 100)
    print(f"USB DECODABILITY CHECK: {len(items)} test(s)")
    print("=" * 100)
    bad = []
    for i, e in enumerate(items, 1):
        ok, why = usb_usable(e)
        if not ok:
            bad.append((e, why))
            msg = f"usb not decodable: {why}"
            if msg not in e.issues:
                e.issues.append(msg)
        if i % 50 == 0:
            print(f"  ... {i}/{len(items)} checked")
    n_ref = sum(1 for e, _ in bad if e.is_reference)
    print(f"{len(items) - len(bad)} decodable, {len(bad)} NOT decodable ({n_ref} reference test(s), {len(bad) - n_ref} other test(s))")
    for title, is_ref in (("REFERENCE tests that cannot be decoded", True), ("OTHER tests that cannot be decoded", False)):
        sub = [(e, w) for e, w in bad if e.is_reference == is_ref]
        if not sub:
            continue
        print(f"\n--- {title} ({len(sub)}) ---")
        for e, why in sub:
            print(f"  {e.date} {e.time} {e.medium:<15} st:{e.station or '-':<4} {e.test_key or e.test_type}")
            print(f"        -> {why}")
            if is_ref:
                affected = [t for t in exps if not t.is_reference
                            and any(r is e for r in t.ref_available.get(e.ref_type, []))]
                rescued = sum(1 for t in affected if any(usb_usable(r)[0] for r in t.ref_available[e.ref_type]))
                print(f"        {len(affected)} test(s) list it as {e.ref_type}: {rescued} have another USABLE reference with the same input, "
                      f"{len(affected) - rescued} have none (their {e.ref_type} comparison is impossible)")
    if csv_path and bad:
        pd.DataFrame([dict(date=e.date, time=e.time, medium=e.medium, station=e.station, is_reference=e.is_reference,
                           ref_type=e.ref_type, test_key=e.test_key, usb_file=str(e.usb_file), reason=w) for e, w in bad]
                     ).to_csv(csv_path, index=False)
        print(f"\nList written: {Path(csv_path).resolve()}")
    print("=" * 100)
    return [e for e, _ in bad]


def same_test(a, b):
    """True if a and b received the same input (same test type, same parameters within the tolerances above)."""
    return not mismatch_fields(a, b)


def mark_references(exps, rep):
    """Set is_reference / ref_type / test_key on the tests of one day (medium already resolved)."""
    for e in exps:
        e.test_key = make_test_key(e)
        rt = REFERENCE_DAYS.get(e.date)
        if rt is None or (e.date, e.time) in REFERENCE_EXCLUDE:
            continue
        e.is_reference, e.ref_type = True, rt
        want = REF_EXPECTED_MEDIUM.get(rt)
        if want and e.medium not in (want, "unknown"):
            e.issues.append(f"reference day {rt}: medium is '{e.medium}', expected '{want}' (typo in the logs?)")
            rep.warn(f"{e.date} {e.time}", f"CROSS-CHECK: {rt} day but medium '{e.medium}' (expected '{want}')")
        if e.test_key is None:
            e.issues.append("reference test whose input could not be identified (cannot be matched)")


def assign_references(exps, pool):
    """For every non-reference test: ref_available = {ref_type: [reference tests of the pool with the same input]}."""
    refs = [r for r in pool if r.is_reference]
    for e in exps:
        e.ref_available = {}
        if e.is_reference:
            continue
        for rt in REF_MODES[1:]:
            e.ref_available[rt] = sorted((r for r in refs if r.ref_type == rt and same_test(e, r)),
                                         key=lambda r: ref_sort_key(e, r))   # usable usb first, then closest input


def ref_tag(e):
    """Short tag for the summary line."""
    if e.is_reference:
        return f"[REF {e.ref_type}]"
    ok = [k.replace("_ref", "") for k, v in e.ref_available.items() if v]
    return "refs:" + (",".join(ok) if ok else "-")


def ref_summary(exps):
    """Summary block: what the reference days contain and how many other tests have a matching reference."""
    pool = exps.ref_pool if getattr(exps, "ref_pool", None) is not None else exps
    L = ["", "REFERENCE TESTS (REFERENCE_DAYS at the top of the script):"]
    for day, rt in REFERENCE_DAYS.items():
        r = [e for e in pool if e.date == day and e.is_reference]
        if not r:
            L.append(f"  {rt:<14} {day}: NO TEST LOADED (day folder missing, or not in --days)")
            continue
        keys = list(dict.fromkeys(e.test_key for e in r))
        L.append(f"  {rt:<14} {day}: {len(r)} test(s), {len(keys)} distinct input(s)")
        L += [f"      {k}   x{sum(1 for e in r if e.test_key == k)}" for k in keys]
    tests = [e for e in exps if not e.is_reference and e.test_type not in ("unknown", "rest")]
    L.append(f"  Non-reference tests with a matching reference (out of {len(tests)}):")
    for rt in REF_MODES[1:]:
        L.append(f"      {rt:<14} {sum(1 for e in tests if e.ref_available.get(rt))}")
    none = [e for e in tests if not any(e.ref_available.values())]
    L.append(f"  Tests with NO reference at all: {', '.join(f'{e.date} {e.time}' for e in none[:25]) or 'none'}"
             + (" ..." if len(none) > 25 else ""))
    return L


class ExperimentSet(list):
    """List of Experiment with .table(), .filter(), .references(), .find_reference(), .pairs() and the summary text."""
    summary_text = ""
    days = None
    ref_pool = None          # every test loaded (incl. the reference days, even when --days excludes them)
    temp_files = None        # every Exelog file read, with the test(s) it was linked to

    def references(self, ref=None):
        """Reference tests (all, or of one ref_type: empty_ref / ninja_ref / saltwater_ref)."""
        if ref is not None and ref not in REF_MODES[1:]:
            raise ValueError(f"ref must be one of {REF_MODES[1:]}")
        pool = self.ref_pool if self.ref_pool is not None else self
        out = ExperimentSet(r for r in pool if r.is_reference and (ref is None or r.ref_type == ref))
        out.summary_text, out.days, out.ref_pool, out.temp_files = self.summary_text, self.days, self.ref_pool, self.temp_files
        return out

    def find_references(self, e, ref):
        """All reference tests of that ref_type with the same input as e: usable usb first (PREFER_USABLE_REFS), then closest input, then chronological."""
        return sorted((r for r in self.references(ref) if same_test(e, r)), key=lambda r: ref_sort_key(e, r))

    def find_reference(self, e, ref):
        """The first matching reference test (closest input, then chronological), or None. ref='no_ref' -> None."""
        if ref == "no_ref":
            return None
        m = self.find_references(e, ref)
        if len(m) > 1:
            print(f"  note: {len(m)} {ref} tests match {e.date} {e.time} ({e.test_key}): using {m[0].date} {m[0].time}; "
                  "use find_references() to get them all")
        return m[0] if m else None

    def pairs(self, ref="no_ref", **crit):
        """[(test, reference or None)] for the NON-reference tests of the set (after filter(**crit) if given).
        ref = no_ref | empty_ref | ninja_ref | saltwater_ref."""
        if ref not in REF_MODES:
            raise ValueError(f"ref must be one of {REF_MODES}")
        sel = self.filter(**crit) if crit else self
        out = [(e, self.find_reference(e, ref)) for e in sel if not e.is_reference]
        if ref != "no_ref":
            print(f"[pairs] {ref}: {sum(r is not None for _, r in out)} / {len(out)} test(s) have a reference")
        return out

    def table(self):
        return pd.DataFrame([e.info() for e in self])

    def filter(self, predicate=None, **crit):
        """crit: field=value | field=[values] | field=between(lo, hi) | field=callable. predicate(exp) -> bool optional."""
        out = ExperimentSet()
        for e in self:
            ok = predicate(e) if predicate else True
            info = e.info()
            for k, want in crit.items():
                v = info.get(k, getattr(e, k, None))
                if isinstance(want, (list, tuple, set)):
                    ok = ok and any(_match(v, w) for w in want)
                else:
                    ok = ok and _match(v, want)
            if ok:
                out.append(e)
        out.summary_text, out.days, out.ref_pool, out.temp_files = self.summary_text, self.days, self.ref_pool, self.temp_files
        return out


# ============================================================================ temperature (Exelog) files and matching
TOD_RE = r"\d{1,2}:\d{2}(?::\d{2}(?:[.,]\d+)?)?"
EXELOG_NAME_RE = re.compile(r"(\d{2})-(\d{2})(?:-(\d{2}))?$")


def _sec(ts):
    """Naive timestamp -> float seconds (same origin for every clock: they are all local wall-clock times)."""
    return pd.Timestamp(ts).value / 1e9


def _csv_rows(path):
    """Cells of a csv: delimiter guessed, rows whose number of fields is not the most common one (title, 'Date:', end mark) dropped."""
    text = None
    for enc in ("utf-8-sig", "latin-1"):
        try:
            text = Path(path).read_text(encoding=enc)
            break
        except UnicodeDecodeError:
            continue
    lines = [l for l in (text or "").splitlines() if l.strip()]
    if not lines:
        return []
    head, delim = lines[:50], ","
    for d in (";", "\t", ","):
        if sum(d in l for l in head) >= 0.7 * len(head):
            delim = d
            break
    rows = [[c.strip() for c in r] for r in csv.reader(lines, delimiter=delim)]
    n = Counter(len(r) for r in rows).most_common(1)[0][0]
    return [r for r in rows if len(r) == n]


def _pick_temp_columns(df, cols):
    """Temperature columns: TEMP_COLUMNS if given, else the Excelog 'Channel k' columns (an open input reads 'High', is not numeric
    and is dropped), else any column with 'temp' in its name, else the first column that is not a record counter."""
    if TEMP_COLUMNS:
        sel = [c for c in TEMP_COLUMNS if c in cols]
        if sel:
            return sel
    sel = [c for c in cols if re.match(r"(?i)^(channel|ch\s*\d|temp)", c)]
    if sel:
        return sel
    for c in cols:
        v = df[c].dropna()
        if not (len(v) > 2 and (v.diff().dropna() == 1).all()):
            return [c]
    return cols[:1]


def read_exelog(path, date_hint=None, name_start=None):
    """Exelog csv -> DataFrame with 'time' (LOGGER clock, datetime64) + one float column per numeric column.
    attrs: columns (temperature columns), time_source ('file' or 'index'). Handles the Calex Excelog layout (title and 'Date:' lines,
    header + units row, 'High' = open input, '...ooOoo' end mark), ';' or ',' delimiters, decimal commas, date+time or time-of-day.
    date_hint / name_start (datetime) are only used when the csv holds a time of day without date, or no time at all."""
    rows = _csv_rows(path)
    if len(rows) < 2:
        raise ValueError("no table found")
    nonempty = [c for c in rows[0] if c]
    header = sum(any(ch.isalpha() for ch in c) for c in nonempty) > len(nonempty) / 2
    names, body = (rows[0], rows[1:]) if header else ([f"col{i}" for i in range(len(rows[0]))], rows)
    seen, uniq = Counter(), []
    for i, n in enumerate(names):
        n = n or f"col{i}"
        seen[n] += 1
        uniq.append(n if seen[n] == 1 else f"{n}_{seen[n]}")
    df = pd.DataFrame(body, columns=uniq)
    df = df.loc[:, (df != "").any()]
    numeric = {}
    for c in df.columns:
        v = pd.to_numeric(df[c].str.replace(",", ".", regex=False), errors="coerce")
        if v.notna().mean() > 0.5:
            numeric[c] = v
    time, tod, dcol = None, None, None
    for c in df.columns:
        if c in numeric:
            continue
        s = df[c]
        if s.str.fullmatch(TOD_RE).mean() > 0.9:
            tod = tod or c
            continue
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            p = pd.to_datetime(s, errors="coerce", dayfirst=not s.str.match(r"^\d{4}-").mean() > 0.5)
        if p.notna().mean() > 0.7:
            if (p.dt.hour.eq(0) & p.dt.minute.eq(0) & p.dt.second.eq(0)).all():
                dcol = dcol if dcol is not None else p
            elif time is None:
                time = p
    if time is None and tod is not None:
        t = pd.to_timedelta(df[tod].str.replace(",", ".", regex=False).map(lambda x: x if x.count(":") == 2 else x + ":00"))
        if dcol is not None:
            time = dcol.dt.normalize() + t
        else:
            base = pd.Timestamp((date_hint or name_start or datetime.now()).date())
            day = (t.diff() < pd.Timedelta(0)).cumsum()          # midnight roll-over
            time = base + t + pd.to_timedelta(day, unit="D")
    source = "file"
    if time is None:
        base = pd.Timestamp(name_start or date_hint or datetime.now())
        time = base + pd.to_timedelta(np.arange(len(df)) * TEMP_FALLBACK_DT_S, unit="s")
        source = "index"
    out = pd.DataFrame({"time": pd.to_datetime(time).reset_index(drop=True)})
    for c, v in numeric.items():
        out[c] = v.reset_index(drop=True)
    out = out.dropna(subset=["time"]).sort_values("time").reset_index(drop=True)   # junk rows (units, end mark) have no time
    cols = [c for c in numeric if out[c].notna().any()]
    if not cols or out.empty:
        raise ValueError("no numeric column / no valid time found")
    out.attrs.update(columns=_pick_temp_columns(out, cols), time_source=source)
    return out


def exelog_name_start(path, day=None):
    """Logger start from <...yy-mm-dd or yyyy-mm-dd folder (or the day of the tree)>/<DA-HH-MM[-SS]>.csv, or None."""
    d = None
    m4 = re.search(r"(\d{4})-(\d{2})-(\d{2})", path.parent.name)
    m2 = re.search(r"(\d{2})-(\d{2})-(\d{2})$", path.parent.name)
    try:
        if m4:
            d = datetime(int(m4[1]), int(m4[2]), int(m4[3]))
        elif m2:
            d = datetime(2000 + int(m2[1]), int(m2[2]), int(m2[3]))
        elif day:
            d = datetime.strptime(day, "%Y-%m-%d")
        m = EXELOG_NAME_RE.search(path.stem)
        return d.replace(hour=int(m[1]), minute=int(m[2]), second=int(m[3] or 0)) if (d is not None and m) else None
    except ValueError:
        return None


def scan_temperature_files(day_dirs, rep, verbose=True):
    """Read every Exelog csv once: <day>/EXELOG*/ (any depth) + EXTRA_TEMP_FOLDERS. Exact copies (same start, end, rows) are kept once
    (the day-folder copy wins). -> list of dict(path, df, columns, start, end, duration_s, n, day, time_source, tests)."""
    folders = []
    for dd in day_dirs:
        folders += [(p, dd.name) for p in sorted(dd.iterdir()) if p.is_dir() and p.name.lower().startswith("exelog")]
    for f in EXTRA_TEMP_FOLDERS:
        if f and Path(f).is_dir():
            folders.append((Path(f), None))
    recs, seen, n_dup = [], {}, 0
    if verbose and folders:
        print(f"\n[temp] reading the Exelog files of {len(folders)} folder(s)")
    for fo, day in folders:
        for p in sorted(fo.rglob("*.csv")):
            ns = exelog_name_start(p, day)
            hint = ns or (datetime.strptime(day, "%Y-%m-%d") if day else None)
            try:
                df = read_exelog(p, date_hint=hint, name_start=ns)
            except Exception as exc:
                rep.warn("temperature", f"{p.parent.name}/{p.name} unreadable ({exc})")
                continue
            t0, t1 = df["time"].min(), df["time"].max()
            key = (t0, t1, len(df))
            if key in seen:
                n_dup += 1
                continue
            fday = t0.strftime("%Y-%m-%d")
            rec = dict(path=p, df=df, columns=df.attrs["columns"], start=t0, end=t1, duration_s=(t1 - t0).total_seconds(),
                       n=len(df), day=day or fday, time_source=df.attrs["time_source"], tests=[])
            seen[key] = rec
            recs.append(rec)
            if day and fday != day:
                rep.warn("temperature", f"{p.parent.name}/{p.name} is in the folder of {day} but its time stamps start on {fday} "
                                        "(logger date wrong?): matched with the tests of the folder day only if the clock offset allows it")
            if ns is not None and abs((t0 - pd.Timestamp(ns)).total_seconds()) > 120:
                rep.warn("temperature", f"{p.parent.name}/{p.name}: first time stamp {t0:%H:%M:%S} differs from the file name "
                                        f"({ns:%H:%M}) by {(t0 - pd.Timestamp(ns)).total_seconds():+.0f} s")
            if verbose:
                print(f"  [temp] {p.parent.name}/{p.name}: {len(df)} rows, {t0:%Y-%m-%d %H:%M:%S} -> {t1:%H:%M:%S} "
                      f"({rec['duration_s']:.0f} s), channels {rec['columns']}"
                      + ("" if rec["time_source"] == "file" else "  !! NO TIME COLUMN: times from the file name + row index"))
    if verbose and n_dup:
        print(f"  [temp] {n_dup} duplicate file(s) (same content in two folders) ignored")
    return recs


def _test_windows(tests):
    """Window of every test on the LAPTOP clock: input log /start../stop, else phone window shifted by the day median of
    (log start - folder time)."""
    by_day = {}
    for e in tests:
        if e.clock_offset_s is not None and np.isfinite(e.clock_offset_s):
            by_day.setdefault(e.date, []).append(e.clock_offset_s)
    for e in tests:
        if e.log_window is not None:
            e.temp_window, e.temp_window_source = e.log_window, "log"
            continue
        u0, u1 = e.usb_window
        if e.date in by_day:
            off = pd.Timedelta(seconds=float(np.median(by_day[e.date])))
            e.temp_window, e.temp_window_source = (u0 + off, u1 + off), "usb+day_offset"
        else:
            e.temp_window, e.temp_window_source = (u0, u1), "usb (phone clock)"


def _offset_intervals(T, F):
    """For each file (s, e) of F: list of offsets [lo, hi] (laptop - logger, s) for which it is the OWN file of a test (S, P) of T."""
    out = []
    for s, en in F:
        iv = []
        for S, P in T:
            lo = max(P - en - TEMP_EDGE_TOL_S, S - s - TEMP_MAX_LEAD_S)
            hi = min(S - s + TEMP_EDGE_TOL_S, P - en + TEMP_MAX_LAG_S)
            if hi >= lo:
                iv.append((lo, hi))
        out.append(iv)
    return out


def _score(intervals, grid):
    sc = np.zeros(len(grid), int)
    for iv in intervals:
        ok = np.zeros(len(grid), bool)
        for lo, hi in iv:
            ok |= (grid >= lo) & (grid <= hi)
        sc += ok
    return sc


def _plateau_centre(grid, sc, prior):
    """Centre of the run of maximal score (the run containing / closest to `prior` if several). (None, 0) if the score is 0."""
    if not len(sc) or sc.max() == 0:
        return None, 0
    idx = np.flatnonzero(sc == sc.max())
    runs = np.split(idx, np.flatnonzero(np.diff(idx) > 1) + 1)
    dist = lambda r: 0.0 if grid[r[0]] <= prior <= grid[r[-1]] else min(abs(grid[r[0]] - prior), abs(grid[r[-1]] - prior))
    best = min(runs, key=dist)
    return 0.5 * (grid[best[0]] + grid[best[-1]]), int(sc.max())


def estimate_temp_offsets(tests, recs):
    """COARSE offset laptop - logger [s] per day, from the file times and durations only (see TEMPERATURE MATCHING in the docstring, step 3).
    -> ({day: dict(coarse, source, n_consistent, n_files)}, offset of all days, number of files consistent at that offset)."""
    grid = np.arange(TEMP_CLOCK_OFFSET_S - TEMP_OFFSET_SEARCH_S, TEMP_CLOCK_OFFSET_S + TEMP_OFFSET_SEARCH_S + 0.5, 1.0)
    days = sorted({r["day"] for r in recs})
    ivs, total = {}, np.zeros(len(grid), int)
    for d in days:
        T = [(_sec(e.temp_window[0]), _sec(e.temp_window[1])) for e in tests
             if e.date == d and e.temp_window_source != "usb (phone clock)"]
        F = [(_sec(r["start"]), _sec(r["end"])) for r in recs if r["day"] == d]
        ivs[d] = _offset_intervals(T, F)
        if d not in TEMP_OFFSET_OVERRIDES:
            total += _score(ivs[d], grid)
    glob, n_glob = _plateau_centre(grid, total, TEMP_CLOCK_OFFSET_S)
    glob = TEMP_CLOCK_OFFSET_S if glob is None else glob
    out = {}
    for d in days:
        if d in TEMP_OFFSET_OVERRIDES:
            out[d] = dict(coarse=float(TEMP_OFFSET_OVERRIDES[d]), source="override", n_consistent=None, n_files=len(ivs[d]))
            continue
        g = grid[(grid >= glob - TEMP_DAY_DRIFT_S) & (grid <= glob + TEMP_DAY_DRIFT_S)]
        c, n = _plateau_centre(g, _score(ivs[d], g), glob)
        out[d] = dict(coarse=glob if c is None else c, source="files (all days)" if c is None else "files (day)",
                      n_consistent=n, n_files=len(ivs[d]))
    return out, glob, n_glob


def _pair_stats(e, rec, off):
    """(coverage, lead, lag) of file rec for test e with offset off (laptop - logger) [s]."""
    S, P = _sec(e.temp_window[0]), _sec(e.temp_window[1])
    s, en = _sec(rec["start"]) + off, _sec(rec["end"]) + off
    if P - S < 1.0:
        cov = 1.0 if s - TEMP_EDGE_TOL_S <= S <= en + TEMP_EDGE_TOL_S else 0.0
    else:
        cov = max(0.0, min(P, en + TEMP_EDGE_TOL_S) - max(S, s - TEMP_EDGE_TOL_S)) / (P - S)
    return min(cov, 1.0), S - s, en - P


def _drive_profile(e):
    """Commanded |speed| on the LAPTOP clock, for the xcorr: (t [s], value) on a 0.2 s grid covering /start../stop, smoothed over 1 s.
    rpm from load_input_profile (needs the .edc or rpm in the notes), else |duty - rest| [%] of the c / x commands. None if no log."""
    if e.inputs is None or e.log_window is None:
        return None
    w0, w1 = (_sec(x) for x in e.log_window)
    td = yd = None
    try:
        prof = load_input_profile(e, t_min=-1e7)
    except Exception:
        prof = None
    if prof is not None and len(prof[0]) > 1:
        on = test_onset_s(e) or 0.0
        td, yd = prof[0] + w0 + on, np.abs(prof[1])
    else:
        log = e.inputs
        mode = next((str(r.command).strip() for r in log.itertuples(index=False) if str(r.note).strip() == "arduino mode"), None)
        rest = e.cfg.rest_duty if e.cfg is not None else (10.0 if mode == "mc" else 50.0)
        pts = []
        for r in log.itertuples(index=False):
            c = str(r.command).strip()
            if not r.ok or pd.isna(r.dt) or c[:1] not in ("c", "x"):
                continue
            a = _args(c)
            pts.append((_sec(r.dt), 0.0 if c[0] == "x" or not a else abs(a[0] - rest)))
        if len(pts) < 2:
            return None
        pts.sort()
        tt = np.array([p[0] for p in pts])
        vv = np.array([p[1] for p in pts])
        g = np.arange(min(w0, tt[0]), max(w1, tt[-1]) + 0.2, 0.2)
        i = np.clip(np.searchsorted(tt, g, side="right") - 1, 0, len(vv) - 1)
        td, yd = g, np.where(g < tt[0], 0.0, vv[i])
    o = np.argsort(td, kind="stable")
    td, yd = td[o], yd[o]
    g = np.arange(w0, w1 + 0.2, 0.2)
    y = np.interp(g, td, yd, left=0.0, right=float(yd[-1]))
    y = np.convolve(y, np.ones(5) / 5, mode="same")
    return (g, y) if np.std(y) > 0 else None


def xcorr_temperature(e, rec, coarse):
    """Offset laptop - logger [s] that best aligns the temperature channels with the commanded speed of e (Pearson r over the test
    window), lags coarse +/- TEMP_XCORR_SPAN_S. -> dict(offset, r, channel, per_channel, at_edge) or None (no drive / no overlap)."""
    drv = _drive_profile(e)
    if drv is None:
        return None
    g, y = drv
    df = rec["df"]
    tl = (df["time"] - pd.Timestamp(0)).dt.total_seconds().to_numpy()
    lags = np.arange(coarse - TEMP_XCORR_SPAN_S, coarse + TEMP_XCORR_SPAN_S + 0.5, 1.0)
    best, per = None, {}
    sync = [c for c in (TEMP_SYNC_CHANNELS or []) if c in df.columns and df[c].notna().sum() >= 30 and df[c].std() > 0]
    for c in (sync or rec["columns"]):
        if c not in df.columns:
            continue
        v = df[c].to_numpy(float)
        rs = np.full(len(lags), np.nan)
        for i, L in enumerate(lags):
            tt = tl + L
            m = (tt >= g[0]) & (tt <= g[-1]) & np.isfinite(v)
            if m.sum() < 30:
                continue
            a, b = np.interp(tt[m], g, y), v[m]
            if a.std() == 0 or b.std() == 0:
                continue
            rs[i] = np.corrcoef(a, b)[0, 1]
        if np.all(np.isnan(rs)):
            continue
        i = int(np.nanargmax(rs))
        per[c] = (float(rs[i]), float(lags[i]))
        if best is None or rs[i] > best[0]:
            best = (float(rs[i]), float(lags[i]), c, i in (0, len(lags) - 1))
    if best is None:
        return None
    return dict(r=best[0], offset=best[1], channel=best[2], at_edge=best[3], per_channel=per)


def match_temperature(tests, recs, rep, verbose=True):
    """Link the Exelog files to the tests and put them on the laptop clock (see TEMPERATURE MATCHING in the docstring). Fills the temp_* fields of every test,
    rec['tests'] of every file, rep.temp (offsets per day, unmatched files, summary lines)."""
    tests = sorted({id(e): e for e in tests}.values(), key=lambda e: (e.date, e.time))
    _test_windows(tests)
    L = ["", "TEMPERATURE MATCHING (offset = laptop clock - Exelog clock; Exelog times are shifted by it):"]
    rep.temp = dict(offsets={}, unmatched=[], lines=L)
    if not recs:
        L.append("  no Exelog file found")
        return
    offsets, glob, n_glob = estimate_temp_offsets(tests, recs)
    L.append(f"  all days: coarse offset {glob:+.0f} s ({n_glob} file(s) consistent with a test at that offset; "
             f"prior {TEMP_CLOCK_OFFSET_S:+.0f} s, searched +/- {TEMP_OFFSET_SEARCH_S:.0f} s)")
    links = []                                                            # (test, rec, status)
    for d, od in offsets.items():
        td = [e for e in tests if e.date == d]
        rd = [r for r in recs if r["day"] == d]
        cand = []
        for e in td:
            best = None
            for r in rd:
                cov, lead, lag = _pair_stats(e, r, od["coarse"])
                key = (round(cov, 3), -(max(lead, 0) + max(lag, 0)))
                if best is None or key > best[0]:
                    best = (key, r, cov, lead, lag)
            if best is None or best[2] < TEMP_PARTIAL_COVER:
                continue
            _, r, cov, lead, lag = best
            st = ("matched" if lead <= TEMP_MAX_LEAD_S + TEMP_EDGE_TOL_S and lag <= TEMP_MAX_LAG_S + TEMP_EDGE_TOL_S else "long_file") \
                if cov >= TEMP_MIN_COVER else "partial"
            cand.append([e, r, st, cov, lead, lag])
        for r in rd:                                                      # one OWNER per file, the others are 'shared'
            own = sorted((c for c in cand if c[1] is r and c[2] == "matched"), key=lambda c: (-c[3], max(c[4], 0) + max(c[5], 0)))
            for c in own[1:]:
                c[2] = "shared"
        # ---- split the long acquisitions: each test keeps the part of the file around its own window
        seg = {}
        if TEMP_SPLIT_LONG_FILES:
            pad = pd.Timedelta(seconds=TEMP_SPLIT_PAD_S)
            for r in rd:
                cs = sorted((c for c in cand if c[1] is r), key=lambda c: c[0].temp_window[0])
                if len(cs) < 2 and not any(c[2] == "long_file" for c in cs):
                    continue
                for k, c in enumerate(cs):
                    w0, w1 = c[0].temp_window
                    a, b = w0 - pad, w1 + pad
                    if k > 0:
                        p1 = cs[k - 1][0].temp_window[1]
                        a = max(a, p1 + (w0 - p1) / 2)
                    if k + 1 < len(cs):
                        n0 = cs[k + 1][0].temp_window[0]
                        b = min(b, w1 + (n0 - w1) / 2)
                    seg[id(c[0])] = (a, b)
                    if c[2] in ("long_file", "shared"):
                        c[2] = "split"
        # ---- fine offset: xcorr with the commanded speed
        xc = {}
        if TEMP_SYNC_XCORR:
            for c in cand:
                res = xcorr_temperature(c[0], c[1], od["coarse"])
                if res is not None:
                    xc[id(c[0])] = res
        good = [x["offset"] for x in xc.values() if x["r"] >= TEMP_XCORR_MIN_R and not x["at_edge"]]
        if good:                                                          # drop the false peaks before the day median
            med = float(np.median(good))
            good = [g for g in good if abs(g - med) <= 3 * TEMP_XCORR_OWN_TOL_S] or good
        day_off = od["coarse"] if (not good or od["source"] == "override") else float(np.median(good))
        day_src = od["source"] if (not good or od["source"] == "override") else "xcorr (day median)"
        od.update(final=day_off, final_source=day_src, n_xcorr=len(good), xcorr=sorted(good))
        rep.temp["offsets"][d] = od
        L.append(f"  {d}: {od['n_files']} file(s) | coarse {od['coarse']:+.0f} s [{od['source']}"
                 + (f", {od['n_consistent']} file(s) consistent" if od["n_consistent"] is not None else "") + "]"
                 + f" | final {day_off:+.1f} s [{day_src}]" + (f", xcorr lags kept {[round(x) for x in good]}" if good else ""))
        for c in cand:
            e, r, st = c[0], c[1], c[2]
            x = xc.get(id(e))
            ok = x is not None and x["r"] >= TEMP_XCORR_MIN_R and not x["at_edge"] and od["source"] != "override"
            near = ok and abs(x["offset"] - day_off) <= TEMP_XCORR_OWN_TOL_S
            off, src = (x["offset"], "xcorr (own)") if near else (day_off, day_src)
            if ok and not near:
                e.issues.append(f"temperature: own xcorr lag {x['offset']:+.0f} s (r = {x['r']:.2f}) rejected, more than "
                                f"{TEMP_XCORR_OWN_TOL_S:g} s from the day offset {day_off:+.0f} s (false peak): day offset used")
            df = r["df"].rename(columns={"time": "time_logger"})
            df.insert(0, "time", df["time_logger"] + pd.Timedelta(seconds=off))
            w0, w1 = e.temp_window
            if id(e) in seg:
                a, b = seg[id(e)]
                df = df[(df["time"] >= a) & (df["time"] <= b)].reset_index(drop=True)
            if df.empty:
                e.issues.append(f"temperature file {r['path'].name}: no sample left around the test window")
                continue
            if id(e) in seg:
                S, P, s0, s1 = _sec(w0), _sec(w1), _sec(df["time"].iloc[0]), _sec(df["time"].iloc[-1])
                lead, lag = S - s0, s1 - P
                cov = 1.0 if P - S < 1 else min(1.0, max(0.0, min(P, s1 + TEMP_EDGE_TOL_S) - max(S, s0 - TEMP_EDGE_TOL_S)) / (P - S))
            else:
                cov, lead, lag = _pair_stats(e, r, off)
            sub = df[(df["time"] >= w0) & (df["time"] <= w1)]
            e.temp_file, e.temp_status, e.temp_match, e.temp_df, e.temp_columns = r["path"], st, st, df, list(r["columns"])
            e.temp_offset_s, e.temp_offset_source, e.temp_coarse_offset_s = off, src, od["coarse"]
            e.temp_xcorr_r = None if x is None else round(x["r"], 3)
            e.temp_xcorr_channel = None if x is None else x["channel"]
            e.temp_xcorr_offset_s = None if x is None else x["offset"]
            e.temp_coverage, e.temp_lead_s, e.temp_lag_s = round(cov, 3), round(lead, 1), round(lag, 1)
            e.temp_delta_start_s = round(-lead, 1)
            e.temp_duration_s = (df["time"].iloc[-1] - df["time"].iloc[0]).total_seconds()
            e.temp_file_duration_s = r["duration_s"]
            e.temp_mean_c = {k: float(sub[k].mean()) for k in r["columns"] if sub[k].notna().any()}
            if st == "partial":
                e.issues.append(f"temperature file {r['path'].name} covers only {100 * cov:.0f} % of the test")
            elif cov < TEMP_MIN_COVER:
                e.issues.append(f"temperature file {r['path'].name}: coverage {100 * cov:.0f} % with the final offset {off:+.0f} s")
            if not e.temp_mean_c:
                e.issues.append("temperature file matched but has no sample inside the test window")
            if x is not None and not ok and od["source"] != "override":
                e.issues.append(f"temperature: xcorr with the commanded speed not trusted (r = {x['r']:.2f} on {x['channel']}"
                                + (", lag at the edge of the search" if x["at_edge"] else "") + f"): day offset {day_off:+.0f} s used")
            r["tests"].append(f"{e.date} {e.time}")
            links.append((e, r))
    for e, r in links:
        e.temp_shared_with = [t for t in r["tests"] if t != f"{e.date} {e.time}"]
    for r in recs:
        if not r["tests"]:
            rep.temp["unmatched"].append(r)
    # ---- per day info for the summary
    for d, di in rep.days.items():
        rd = [r for r in recs if r["day"] == d]
        di["n_temp_files"] = len(rd)
        di["temp_unmatched"] = [f"{r['path'].name} ({r['start']:%H:%M}, {r['duration_s']:.0f} s)" for r in rd if not r["tests"]]
    n = Counter(e.temp_status for e in tests)
    L.append(f"  tests: " + ", ".join(f"{k} {v}" for k, v in n.most_common()))
    L.append(f"  temperature files linked to NO test ({len(rep.temp['unmatched'])}): "
             + (", ".join(f"{r['day']} {r['path'].name} ({r['duration_s']:.0f} s)" for r in rep.temp["unmatched"]) or "none"))
    if verbose:
        print("\n".join(L))


# ============================================================================ loading one day
def collect_images(day_dir):
    out = {"grain": [], "height": []}

    def kind_of(name):
        n = _norm(name)
        return "grain" if "grain" in n else "height" if re.search(r"height|vertical|sampling|hauteur", n) else None

    for p in sorted(day_dir.iterdir()):
        if p.is_dir() and not TIME_RE.match(p.name) and not p.name.lower().startswith("exelog"):
            for f in sorted(p.rglob("*")):
                if f.is_file() and f.suffix.lower() in IMAGE_EXTS:
                    k = kind_of(p.name) or kind_of(f.name)
                    if k:
                        out[k].append(f)
        elif p.is_file() and p.suffix.lower() in IMAGE_EXTS and kind_of(p.name):
            out[kind_of(p.name)].append(p)
    return out


def read_image_results(day_dir, date, stations, rep):
    """vertical_and_grain_size_day<xxxxxx>_station<xxx>.csv files of the day -> {station: result dict}."""
    files = [f for f in sorted(day_dir.rglob("vertical_and_grain_size_*.csv")) if IMG_CSV_RE.search(f.name)]
    out = {}
    d = datetime.strptime(date, "%Y-%m-%d")
    tokens = {d.strftime(f) for f in ("%d%m%y", "%y%m%d", "%d%m%Y", "%Y%m%d")}
    for f in files:
        mm = IMG_CSV_RE.search(f.name)
        st = mm["st"]
        if mm["day"] not in tokens:
            rep.warn(date, f"CROSS-CHECK: {f.name}: day token '{mm['day']}' does not match {date} (typo?)")
        if stations and st not in stations:
            rep.warn(date, f"CROSS-CHECK: {f.name}: station {st} is not among the stations of this day {stations} (typo?)")
        if st in out:
            rep.warn(date, f"two processed image csv for station {st}: keeping {out[st]['path'].name}, ignoring {f.name}")
            continue
        try:
            df = pd.read_csv(f, sep=None, engine="python")
        except Exception as exc:
            rep.warn(date, f"{f.name} unreadable ({exc})")
            continue
        res = dict(path=f, df=df, station=st, grain_col=None, height_col=None, grain_size=None, sampling_height=None)
        for key, rx in (("grain", GRAIN_COL_RE), ("height", HEIGHT_COL_RE)):
            for c in df.columns:
                v = pd.to_numeric(df[c], errors="coerce")
                if re.search(rx, _norm(c)) and v.notna().any():
                    res[f"{key}_col"] = c
                    res["grain_size" if key == "grain" else "sampling_height"] = float(v.mean())
                    break
        if res["grain_col"] is None or res["height_col"] is None:
            rep.warn(date, f"{f.name}: column(s) not recognised for "
                           f"{[k for k in ('grain', 'height') if res[k + '_col'] is None]} (columns: {list(df.columns)}); "
                           "the DataFrame is still attached as exp.image_results")
        out[st] = res
    return out


def load_test(tdir, date, root, meta, blades_ok, edc_cache, rep):
    t = tdir.name
    where = f"{date} {t}"
    files = [f for f in tdir.iterdir() if f.is_file()]
    csvs = [f for f in files if f.suffix.lower() == ".csv"]
    usb_parts = sorted((f for f in csvs if "usb" in f.name.lower() and not f.name.lower().startswith("input_")), key=usb_part_key)
    usb = usb_parts[0] if usb_parts else None
    sensors = {k: next((f for f in csvs if pat in f.name.lower()), None) for k, pat in SENSOR_PATTERNS.items()}
    sensors = {k: v for k, v in sensors.items() if v is not None}
    start = pd.Timestamp(f"{date} {t.replace('-', ':')}")
    e = Experiment(date=date, time=t, folder=tdir, start=start, usb_file=usb, usb_files=usb_parts, sensor_files=sensors)
    if usb is None:
        e.issues.append("no usb file")
        rep.warn(where, "no usb file")
    else:
        try:
            lo = hi = None
            for f in usb_parts:                          # duration over ALL the parts
                s_ = pd.to_numeric(pd.read_csv(f, header=None, usecols=[0]).iloc[:, 0], errors="coerce")
                s_ = s_[s_ > 0]
                if len(s_):
                    lo = s_.min() if lo is None else min(lo, s_.min())
                    hi = s_.max() if hi is None else max(hi, s_.max())
            e.usb_duration_s = float((hi - lo) / 1e6) if lo is not None else None
            if len(usb_parts) > 1:
                print(f"  {where}: usb split in {len(usb_parts)} parts, concatenated ({e.usb_duration_s:.0f} s)")
        except Exception as exc:
            e.issues.append(f"usb unreadable: {exc}")
            rep.warn(where, f"usb file unreadable ({exc})")
    p = tdir / "sampling_period_ms.txt"
    if p.is_file():
        e.sampling_period_ms = _f(p.read_text().strip())
    # edc
    edc_txt = tdir / "edc_used.txt"
    if edc_txt.is_file():
        e.cfg, e.edc_name, e.edc_path = load_cfg(edc_txt, root, edc_cache, rep, where)
    else:
        e.issues.append("no edc_used.txt")
    # input log -> test description
    logf = next(iter(sorted(tdir.glob("input_*.csv"))), None)
    log = None
    if logf is None:
        e.issues.append("no input log")
        rep.warn(where, "no input log: test type unknown")
    else:
        e.input_log_file = logf
        try:
            log = read_input_log(logf)
            e.inputs = log
        except Exception as exc:
            e.issues.append(f"input log unreadable: {exc}")
            rep.warn(where, f"input log unreadable ({exc})")
    desc, issues = describe_test(log, e.cfg)
    for k, v in desc.items():
        setattr(e, k, v)
    e.issues += issues
    if e.log_start is not None and pd.notna(e.log_start):
        e.clock_offset_s = (pd.Timestamp(e.log_start) - start).total_seconds()
    if e.log_window is not None:                         # duration consistency usb (phone) vs input log (laptop)
        e.log_duration_s = (e.log_window[1] - e.log_window[0]).total_seconds()
        if e.usb_duration_s is not None and abs(e.usb_duration_s - e.log_duration_s) > USB_LOG_DURATION_TOL_S:
            e.issues.append(f"usb lasts {e.usb_duration_s:.0f} s but the input log /start../stop {e.log_duration_s:.0f} s "
                            "(failed / truncated / spurious usb?)")
    # day metadata
    if meta:
        for k in ("station", "blade", "blade_radius_cm", "blade_height_cm", "medium_raw"):
            setattr(e, k, meta.get(k))
        e.meta = meta
    set_geometry(e)
    return e                                             # station / medium are resolved in load_day (cross-checked)


def load_day(day_dir, root, rep, edc_cache, logs):
    date = day_dir.name
    dinfo = dict(date=date, meta_file=None, station=None, medium=None, blade=None, n_tests=0, n_temp_files=0, checks=[],
                 temp_unmatched=[], n_grain=0, n_height=0, image_csv=None, missing=[])
    mp = find_meta(day_dir, root, date)
    meta = None
    if mp is None:
        rep.warn(date, "no metadata txt for this day")
        dinfo["missing"].append("metadata")
    else:
        try:
            meta, _ = parse_metadata(mp)
            dinfo.update(meta_file=mp.name, blade=meta.get("blade"))
        except Exception as exc:
            rep.warn(date, f"metadata unreadable ({exc})")
            dinfo["missing"].append("metadata (unreadable)")
    exps = []
    for tdir in sorted(p for p in day_dir.iterdir() if p.is_dir() and TIME_RE.match(p.name)):
        if not any(tdir.iterdir()):
            rep.warn(f"{date} {tdir.name}", "empty folder, ignored")
            continue
        try:
            exps.append(load_test(tdir, date, root, meta, True, edc_cache, rep))
        except Exception as exc:
            rep.warn(f"{date} {tdir.name}", f"could not be loaded ({type(exc).__name__}: {exc})")
    dinfo["n_tests"] = len(exps)
    if not exps:
        rep.warn(date, "no test folder found")
        dinfo["missing"].append("tests")
    # cross-check txt / xlsx logs, then medium and station of every test (from the Notes time ranges)
    cc = crosscheck(date, meta, logs, len(exps), rep)
    dinfo["checks"] = cc["flags"]
    dinfo["station"] = "/".join(cc["stations"]) or None
    dinfo["medium"] = (" | ".join(f"{x['medium']}{' ' + x['station'] if x['station'] else ''} "
                                  f"{_hhmm(x['t0'])}-{_hhmm(x['t1'])}" for x in cc["segs"])
                       or " + ".join(cc["media"]) or None)
    for e in exps:
        resolve_test(cc, e, rep)
        e.issues += [f"cross-check: {f}" for f in cc["flags"]]
    mark_references(exps, rep)
    # temperature: matched for all the days at once in load_expedition (match_temperature)
    # images
    imgs = collect_images(day_dir)
    dinfo["n_grain"], dinfo["n_height"] = len(imgs["grain"]), len(imgs["height"])
    irs = read_image_results(day_dir, date, cc["stations"], rep)
    dinfo["image_csv"] = ", ".join(r["path"].name for r in irs.values()) or None
    for k, name in (("grain", "grain-size images"), ("height", "sampling-height images")):
        if not imgs[k]:
            dinfo["missing"].append(name)
    if imgs["grain"] or imgs["height"]:
        if not irs:
            dinfo["missing"].append("processed image csv (images not yet processed)")
        elif [x for x in cc["stations"] if x not in irs]:
            dinfo["missing"].append(f"processed image csv for station(s) {[x for x in cc['stations'] if x not in irs]}")
    for e in exps:
        e.grain_images, e.height_images = imgs["grain"], imgs["height"]
        ir = irs.get(e.station) if e.station else None
        if ir:
            e.image_results_file, e.image_results = ir["path"], ir["df"]
            e.grain_size, e.sampling_height = ir["grain_size"], ir["sampling_height"]
    return exps, dinfo


# ============================================================================ summary
def _temp_tag(e):
    if e.temp_df is None:
        return "-"
    src = "xc" if str(e.temp_offset_source).startswith("xcorr (own)") else "xd" if "xcorr" in str(e.temp_offset_source) else "f"
    return f"{e.temp_status}({e.temp_offset_s:+.0f}s {src})"


def build_summary(root, exps, rep):
    L = ["=" * 100, f"CHIPIRON EXPEDITION LOAD SUMMARY  ({datetime.now():%Y-%m-%d %H:%M:%S})", f"root: {root}", "=" * 100]
    for date, di in rep.days.items():
        de = [e for e in exps if e.date == date]
        L += ["", f"--- {date}: {di['n_tests']} test(s) | station {di['station'] or '?'} | medium {di['medium'] or '?'} "
                  f"| blade {di['blade'] or '?'} | metadata {di['meta_file'] or 'MISSING'}",
              f"    images: grain {di['n_grain']}, sampling height {di['n_height']}, processed csv {di['image_csv'] or '-'}"
              f" | Exelog files {di['n_temp_files']}"
              + (f" (not matched: {', '.join(di['temp_unmatched'][:8])}{' ...' if len(di['temp_unmatched']) > 8 else ''})"
                 if di["temp_unmatched"] else "")]
        od = rep.temp.get("offsets", {}).get(date)
        if od:
            L.append(f"    temperature clock offset (laptop - Exelog): {od['final']:+.1f} s [{od['final_source']}]")
        if di["missing"]:
            L.append(f"    missing: {', '.join(di['missing'])}")
        for f in di.get("checks", []):
            L.append(f"    CROSS-CHECK: {f}")
        for e in de:
            L.append(f"    {e.time}  {e.medium:<15} st:{e.station or '-':<4} {e.test_type:<13} {e.params_str():<62} usb:{'Y' if e.usb_file else '-'} "
                     f"log:{'Y' if e.inputs is not None else '-'} edc:{'Y' if e.cfg is not None else '-'} "
                     f"T:{_temp_tag(e):<24} {ref_tag(e):<24}"
                     + (f" Tmean:{', '.join(f'{k.replace('Channel ', 'ch')}={v:.1f}' for k, v in e.temp_mean_c.items())}"
                        if e.temp_mean_c else ""))
            for iss in e.issues:
                L.append(f"          . {iss}")
    n = len(exps)
    cnt = lambda f: sum(1 for e in exps if f(e))
    L += ["", "=" * 100, f"TOTAL: {n} test(s) in {len(rep.days)} day(s)",
          f"  with usb {cnt(lambda e: e.usb_file)} | input log {cnt(lambda e: e.inputs is not None)} | .edc {cnt(lambda e: e.cfg is not None)}"
          f" | temperature {cnt(lambda e: e.temp_df is not None)} | grain images {cnt(lambda e: e.grain_images)}"
          f" | height images {cnt(lambda e: e.height_images)} | processed image csv {cnt(lambda e: e.image_results is not None)}"]
    for title, key in (("test types", "test_type"), ("media", "medium")):
        c = pd.Series([getattr(e, key) for e in exps]).value_counts()
        L.append(f"  {title}: " + ", ".join(f"{k} {v}" for k, v in c.items()))
    L.append(f"  WITHOUT input log (type unknown): {', '.join(f'{e.date} {e.time}' for e in exps if e.inputs is None) or 'none'}")
    L.append(f"  medium unknown: {', '.join(f'{e.date} {e.time}' for e in exps if e.medium == 'unknown') or 'none'}")
    L += rep.temp.get("lines", [])
    L += ref_summary(exps)
    L += ["", f"CROSS-CHECKS metadata txt / media xlsx / UMA xlsx to verify ({len(rep.crosschecks)}):"]
    L += [f"  ?? {c}" for c in rep.crosschecks] or ["  all consistent"]
    if rep.warnings:
        L += ["", f"WARNINGS ({len(rep.warnings)}):"] + [f"  ! {w}" for w in rep.warnings]
    L.append("=" * 100)
    return "\n".join(L)


# ============================================================================ main entry point
def load_expedition(root=None, days=None, summary_folder=None, verbose=True, media_log=None, uma_log=None):
    """Scan root, return an ExperimentSet. Prints the summary (verbose) and saves it if summary_folder (or SUMMARY_FOLDER)."""
    root = Path(root or ROOT_FOLDER)
    if not root.is_dir():
        raise FileNotFoundError(f"root folder not found: {root}")
    rep, exps, edc_cache = Report(verbose), ExperimentSet(), {}
    logs = read_day_logs(root, rep, media_log, uma_log)
    pool_extra, day_dirs = [], []                          # reference days not in `days`: loaded for the pool only
    for day_dir in sorted(p for p in root.iterdir() if p.is_dir() and DATE_RE.match(p.name)):
        if days and day_dir.name not in days:
            if day_dir.name in REFERENCE_DAYS:
                if verbose:
                    print(f"[{day_dir.name}] reference day ({REFERENCE_DAYS[day_dir.name]}): loaded for the reference pool only")
                try:
                    pool_extra.extend(load_day(day_dir, root, rep, edc_cache, logs)[0])
                    day_dirs.append(day_dir)
                except Exception as exc:
                    rep.warn(day_dir.name, f"reference day skipped ({type(exc).__name__}: {exc})")
            continue
        if verbose:
            print(f"[{day_dir.name}]")
        try:
            de, di = load_day(day_dir, root, rep, edc_cache, logs)
        except Exception as exc:
            rep.warn(day_dir.name, f"day skipped ({type(exc).__name__}: {exc})")
            continue
        rep.days[day_dir.name] = di
        day_dirs.append(day_dir)
        exps.extend(de)
    if not days:                                           # days of the xlsx logs that have no folder
        folders = {p.name for p in root.iterdir() if p.is_dir() and DATE_RE.match(p.name)}
        for key, name in (("media", logs["media_file"]), ("uma", logs["uma_file"])):
            for d in sorted(set(logs[key]) - folders):
                msg = f"day {d} is in {name.name} but has no folder in {root.name}"
                rep.crosschecks.append(f"{d}: {msg}")
                rep.warn(d, f"CROSS-CHECK: {msg}")
    folders_now = {p.name for p in root.iterdir() if p.is_dir() and DATE_RE.match(p.name)}
    for d, rt in REFERENCE_DAYS.items():
        if d not in folders_now:
            rep.warn(d, f"{rt} day has no folder in {root.name}: no reference of that type")
    exps.ref_pool = ExperimentSet(list(exps) + pool_extra)
    assign_references(exps, exps.ref_pool)
    attach_phi(exps.ref_pool)                              # ice solid fraction from the results csv of the solid-fraction script
    attach_ice_char(exps.ref_pool, verbose=verbose)        # grain size / sampling height of the sample used
    try:                                                   # temperature: all the Exelog files, all the days at once
        exps.temp_files = scan_temperature_files(day_dirs, rep, verbose)
        match_temperature(exps.ref_pool, exps.temp_files, rep, verbose)
    except Exception as exc:
        rep.warn("temperature", f"matching failed ({type(exc).__name__}: {exc})")
        import traceback
        traceback.print_exc()
    exps.ref_pool.temp_files = exps.temp_files
    exps.days = rep.days
    exps.temp_report = rep.temp
    exps.summary_text = build_summary(root, exps, rep)
    if verbose:
        print("\n" + exps.summary_text)
    folder = summary_folder or SUMMARY_FOLDER
    if folder:
        folder = Path(folder).expanduser()
        folder.mkdir(parents=True, exist_ok=True)
        out = folder / f"expedition_summary_{datetime.now():%Y%m%d-%H%M%S}.txt"
        out.write_text(exps.summary_text, encoding="utf-8")
        print(f"Summary saved: {out.resolve()}")
    return exps


# %% Helpers (run once): console log, reference report, plotting engine ==========
import matplotlib.pyplot as plt


# ---------------------------------------------------------------- console logging
class _ConsoleTee:
    """Write console output both to the original stream and to the log file."""
    def __init__(self, stream, log_file):
        self.stream = stream
        self.log_file = log_file

    def write(self, text):
        self.stream.write(text)
        self.log_file.write(text)
        return len(text)

    def flush(self):
        self.stream.flush()
        self.log_file.flush()

    def isatty(self):
        return self.stream.isatty() if hasattr(self.stream, "isatty") else False

    def fileno(self):
        return self.stream.fileno()

    @property
    def encoding(self):
        return getattr(self.stream, "encoding", None)


_CONSOLE_LOG_FILE = None
_CONSOLE_ORIGINAL_STDOUT = None
_CONSOLE_ORIGINAL_STDERR = None


def start_console_log(folder):
    """Mirror stdout/stderr to a timestamped console_log file in *folder*."""
    global _CONSOLE_LOG_FILE, _CONSOLE_ORIGINAL_STDOUT, _CONSOLE_ORIGINAL_STDERR

    # If the LOAD cell is run again in Spyder, close the previous log cleanly.
    if _CONSOLE_LOG_FILE is not None:
        stop_console_log()

    folder = Path(folder).expanduser()
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / f"console_log_{datetime.now():%Y%m%d-%H%M%S}.txt"
    _CONSOLE_LOG_FILE = path.open("w", encoding="utf-8", buffering=1)
    _CONSOLE_ORIGINAL_STDOUT = sys.stdout
    _CONSOLE_ORIGINAL_STDERR = sys.stderr
    sys.stdout = _ConsoleTee(_CONSOLE_ORIGINAL_STDOUT, _CONSOLE_LOG_FILE)
    sys.stderr = _ConsoleTee(_CONSOLE_ORIGINAL_STDERR, _CONSOLE_LOG_FILE)
    print(f"[console] logging to {path}")
    return path


def stop_console_log():
    """Restore the original console streams and close the active log file."""
    global _CONSOLE_LOG_FILE, _CONSOLE_ORIGINAL_STDOUT, _CONSOLE_ORIGINAL_STDERR

    if _CONSOLE_LOG_FILE is None:
        return
    log_file = _CONSOLE_LOG_FILE
    if _CONSOLE_ORIGINAL_STDOUT is not None:
        sys.stdout = _CONSOLE_ORIGINAL_STDOUT
    if _CONSOLE_ORIGINAL_STDERR is not None:
        sys.stderr = _CONSOLE_ORIGINAL_STDERR
    _CONSOLE_LOG_FILE = None
    _CONSOLE_ORIGINAL_STDOUT = None
    _CONSOLE_ORIGINAL_STDERR = None
    log_file.close()


# ---------------------------------------------------------------- plot exclusions from the expedition Exceptions workbook
def _exception_date(value):
    if isinstance(value, (datetime, pd.Timestamp)):
        return pd.Timestamp(value).strftime("%Y-%m-%d")
    try:
        return pd.to_datetime(str(value), dayfirst=True).strftime("%Y-%m-%d")
    except Exception:
        return None


def find_exceptions_file():
    """Exceptions workbook: EXCEPTIONS_FILE, else Exceptions*.xlsx in the script folder, the current folder, Phonefleet_data and its parent."""
    cands = [Path(EXCEPTIONS_FILE)]
    for base in (_HERE, Path.cwd(), ROOT_FOLDER, ROOT_FOLDER.parent):
        cands += [base / "Exceptions.xlsx"] + sorted(base.glob("Exceptions*.xlsx")) if base.is_dir() else []
    return next((c for c in cands if c.is_file()), None)


def load_plot_exclusions(path=None):
    """Read day-wide and test-specific plot exclusions from the Exceptions workbook."""
    path = find_exceptions_file() if path is None else Path(path)
    if path is None:
        print(f"!!! [exceptions] NO Exceptions.xlsx found (looked beside the script {_HERE}, in {Path.cwd()}, {ROOT_FOLDER}, "
              f"{ROOT_FOLDER.parent}): only PLOT_EXCLUDE_TESTS is applied")
        return {"skip_days": set(), "tests": {}}
    rules = {"skip_days": set(), "tests": {}}
    if not path.is_file():
        print(f"[exceptions] workbook not found: {path} (no plot exclusions applied)")
        return rules
    try:
        raw = pd.read_excel(path, header=None, dtype=object)
    except Exception as exc:
        print(f"[exceptions] could not read {path.name}: {exc} (no plot exclusions applied)")
        return rules

    for col in range(raw.shape[1]):
        day = _exception_date(raw.iat[0, col]) if raw.shape[0] else None
        if not day:
            continue
        for row in range(1, raw.shape[0]):
            value = raw.iat[row, col]
            if pd.isna(value) or not str(value).strip():
                continue
            note = str(value).strip()
            if "skip this day" in note.lower():
                rules["skip_days"].add(day)
                continue
            tm = re.search(r"(?<!\d)(\d{1,2}:\d{2}:\d{2})(?!\d)", note)
            if not tm:
                continue
            hh, mm_, ss_ = tm.group(1).split(":")                       # "9:05:00" -> "09:05:00" (folder names are zero-padded)
            rules["tests"].setdefault((day, f"{int(hh):02d}:{mm_}:{ss_}"), []).append(note)
    print(f"[exceptions] loaded {len(rules['skip_days'])} skipped day(s) and "
          f"{len(rules['tests'])} test-specific note(s) from {path}")
    return rules


def _plot_exception_notes(rules, date, time):
    """Exact date/time match, then the legacy swapped-date alias used by the audit."""
    t = str(time or "").replace("-", ":")
    hits = rules["tests"].get((str(date), t), [])
    if hits:
        return hits
    try:
        d = pd.Timestamp(date)
        swapped = f"{d.year:04d}-{d.day:02d}-{d.month:02d}"
        return rules["tests"].get((swapped, t), [])
    except Exception:
        return []


def _plot_exception_skips(notes):
    """Only explicit 'skip it' / 'don't plot it' instructions exclude a test."""
    for note in notes:
        low = note.lower()
        if "skip it" in low and "don't skip it" not in low and "do not skip it" not in low and "skip warnings" not in low:
            return True
        if "don't plot it" in low or "dont plot it" in low or "do not plot it" in low:
            return True
    return False


PLOT_EXCEPTIONS = load_plot_exclusions()


def excluded_from_plots(e):
    """Whether an experiment is explicitly excluded by the Exceptions workbook."""
    if (e.date, str(e.time).replace(":", "-")) in PLOT_EXCLUDE_TESTS:
        return True
    if e.date in PLOT_EXCEPTIONS["skip_days"]:
        return True
    try:
        d = pd.Timestamp(e.date)
        swapped = f"{d.year:04d}-{d.day:02d}-{d.month:02d}"
        if swapped in PLOT_EXCEPTIONS["skip_days"]:
            return True
    except Exception:
        pass
    return _plot_exception_skips(_plot_exception_notes(PLOT_EXCEPTIONS, e.date, e.time))


# ---------------------------------------------------------------- reference report (debug)
def _fmt_diff(e, r, fields):
    return ", ".join(f"{k}: {getattr(e, k)} vs {getattr(r, k)}" for k in fields)


def closest_reference(e, pool, rt):
    """Explain why e has no reference of type rt: closest reference test of the same test_type and what differs."""
    if e.test_type in ("unknown", "rest"):
        return f"test type '{e.test_type}': cannot be matched"
    cands = [r for r in pool if r.is_reference and r.ref_type == rt and r.test_type == e.test_type]
    if not cands:
        return f"the {rt} day has no '{e.test_type}' test at all"
    best = min(cands, key=lambda r: ref_distance(e, r))
    return f"closest {best.date} {best.time} differs in [{_fmt_diff(e, best, mismatch_fields(e, best))}]"


def reference_report(exps, per_test=True, media=None):
    """Console report: for each medium, which tests found their reference (empty / ninja / saltwater) and which did not."""
    pool = exps.ref_pool if exps.ref_pool is not None else exps
    rtypes = REF_MODES[1:]
    print("\n" + "=" * 100)
    print("REFERENCE REPORT  (which test found which reference test)")
    print("=" * 100)
    for day, rt in REFERENCE_DAYS.items():
        n = sum(1 for r in pool if r.date == day and r.is_reference)
        print(f"  {rt:<14} = day {day}: {n} reference test(s) loaded")
    for medium in sorted({e.medium for e in exps}):
        if media and medium not in media:
            continue
        sub = [e for e in exps if e.medium == medium]
        tests = [e for e in sub if not e.is_reference]
        nref = len(sub) - len(tests)
        print(f"\n--- medium '{medium}': {len(sub)} test(s)"
              + (f", {nref} of them ARE reference tests (not matched against anything)" if nref else ""))
        if not tests:
            continue
        found = {rt: sum(1 for e in tests if e.ref_available.get(rt)) for rt in rtypes}
        print(f"    {len(tests)} test(s) to match -> found: " + ", ".join(f"{rt} {n}/{len(tests)}" for rt, n in found.items()))
        if per_test:
            for e in tests:
                cells = []
                for rt in rtypes:
                    m = e.ref_available.get(rt) or []
                    if m:
                        nf = near_fields(e, m[0])
                        cells.append(f"{rt[:-4]}: {m[0].date[5:]} {m[0].time}" + (f" (+{len(m) - 1})" if len(m) > 1 else "")
                                     + (f" ~NEAR[{'; '.join(nf)}]" if nf else ""))
                    else:
                        cells.append(f"{rt[:-4]}: -")
                print(f"    {e.date} {e.time} st:{e.station or '-':<4} {e.test_key or e.test_type}")
                print("          " + " | ".join(cells))
        none = [e for e in tests if not any(e.ref_available.values())]
        if none:
            print(f"    {len(none)} test(s) with NO reference of any type:")
            for e in none:
                print(f"      {e.date} {e.time} {e.test_key or e.test_type}")
                for rt in rtypes:
                    print(f"          {rt}: {closest_reference(e, pool, rt)}")
    print("=" * 100)


# ---------------------------------------------------------------- plotting engine
def test_onset_s(e):
    """Seconds between /start and the first motor command of the test (laptop clock), from the input log. None if unknown."""
    log = e.inputs
    if log is None or log.empty:
        return None
    t0, rest = None, (e.cfg.rest_duty if e.cfg is not None else None)
    for r in log.itertuples(index=False):
        c, n = str(r.command).strip(), str(r.note).strip()
        if c.startswith("["):
            if "start" in c:
                t0 = r.t
            continue
        if t0 is None or not r.ok or c[:1] not in ("c", "o", "r") or n.startswith("rest") or "rest" in n.split(" ")[:2]:
            continue
        if c[0] == "c" and rest is not None:
            a = _args(c)
            if a and abs(a[0] - rest) < REST_TOL_DUTY:
                continue
        return float(r.t - t0)
    return None


def load_run(e, vref=ADC_VREF):
    """Decoded run at a chosen ADC Vref -> dict(t, speed, current, ylab, ilab)."""
    why = None
    try:
        d = e.usb(physical=True, vref=vref)
        sc = next((c for c in d.columns if c.startswith("A1_") and c.endswith("_rpm")), None)
        cc = next((c for c in d.columns if c.startswith("A2_") and c.endswith("_A")), None)
        if sc is None or cc is None:
            why = (f".edc {e.edc_name} applied (WIRING {WIRING}) but no A1_*_rpm / A2_*_A column: "
                   f"{[c for c in d.columns if c.startswith(('A1_', 'A2_'))]} (AO functions in the .edc vs WIRING?)")
        lab = (r"$\omega$ (rpm)", r"$I$ (A)")
    except FileNotFoundError as exc:
        why = (f"no .edc file ({exc}); edc_used.txt names '{e.edc_name}'" if e.edc_name else f"no edc_used.txt ({exc})")
    except Exception as exc:
        why = f".edc {e.edc_name} could not be applied: {type(exc).__name__}: {exc}"
    if why is not None:
        try:
            d = e.usb(physical=False, vref=vref)
        except Exception as exc:
            print(f"  ! {e.date} {e.time}: cannot decode usb ({exc})")
            return None
        sc, cc, lab = "A1_V", "A2_V", ("$V_{A1}$ (V)", "$V_{A2}$ (V)")
        print(f"  ! {e.date} {e.time}: volts only (no rpm / A): {why}")
    d = d[d["kind"] == "full"].dropna(subset=[sc, cc]) if "kind" in d.columns else d.dropna(subset=[sc, cc])
    on = test_onset_s(e)
    if on is None:
        print(f"  ! {e.date} {e.time}: motor command time unknown, t = 0 at the start of the acquisition")
        on = 0.0
    return dict(t=d["t_s"].to_numpy(float) - on, speed=d[sc].to_numpy(float), current=d[cc].to_numpy(float),
                ylab=lab[0], ilab=lab[1])


def load_input_profile(e, t_min=-3.0, t_max=None):
    """Commanded speed [rpm] rebuilt from the input log (input_*.csv), on the SAME time axis as load_run():
    t = 0 is the first non-rest motor command (test_onset_s), t measured on the laptop clock from /start.
    Returns (t, rpm) arrays, or None if the commands cannot be converted to rpm (no .edc and no rpm in the notes).

      c<duty>   piecewise-constant setpoint until the next command (holds, ramp staircases, steps)
      x         rest = 0 rpm
      o...      firmware sine, starts at the mean going up, until the next command (or the number of cycles)
      r...      continuous amplitude sweep (linear / geometric envelope over T, then constant at the last amplitude)

    The part before t_min (default -3 s, e.g. the 0 rpm sent before /start) and after t_max is cut, so the
    curve never stretches the axes of the plots."""
    log = e.inputs
    if log is None or log.empty:
        return None
    ok_num = lambda v: v is not None and np.isfinite(v)
    start_t, rows = None, []
    for r in log.itertuples(index=False):
        c = str(r.command).strip()
        ts = _f(r.t)
        if c.startswith("["):
            if "start" in c.lower() and start_t is None and ok_num(ts):
                start_t = ts
            continue
        if not r.ok or c[:1] not in ("c", "o", "r", "x") or not ok_num(ts):
            continue
        rows.append((float(ts), c, str(r.note).strip()))
    if not rows:
        return None
    rows.sort(key=lambda x: x[0])
    if start_t is None:
        start_t = rows[0][0]
    on = test_onset_s(e)
    t_zero = start_t + (on if on is not None else 0.0)       # same t = 0 as load_run()
    rest = e.cfg.rest_duty if e.cfg is not None else (50.0 if any(c[0] in "or" for _, c, _ in rows) else 10.0)
    ex = [dict(c=c, n=n) for _, c, n in rows]
    slope = e.cfg.slope if e.cfg is not None else _infer_slope(ex)

    def duty_to_rpm(duty):
        if e.cfg is not None:
            return float(e.cfg.value_at(float(duty)))
        return (float(duty) - rest) * slope if slope else None

    hi_cut = np.inf if t_max is None else t_max
    T, Y = [], []

    def add_const(lo, hi, rpm):
        lo, hi = max(lo, t_min), min(hi, hi_cut)
        if hi > lo:
            T.extend([lo, hi])
            Y.extend([rpm, rpm])

    def add_wave(t0, dur, freq, fn):
        """Sample fn(local time) on [t0, t0 + dur] clipped to [t_min, t_max]."""
        lo, hi = max(t0, t_min), min(t0 + dur, hi_cut)
        if hi <= lo:
            return
        n = int(min(200_000, max(50, (hi - lo) * freq * 40 + 1)))
        tl = np.linspace(lo, hi, n)
        T.extend(tl.tolist())
        Y.extend(fn(tl - t0).tolist())

    for i, (ts, cmd, note) in enumerate(rows):
        t0 = ts - t_zero
        nxt = rows[i + 1][0] - t_zero if i + 1 < len(rows) else None
        k, args = cmd[0], _args(cmd)
        if k in ("c", "x"):
            rpm = 0.0 if k == "x" else (duty_to_rpm(args[0]) if args else None)
            if rpm is None:
                continue
            add_const(t0, nxt if nxt is not None else t0 + 1.0, rpm)
        elif k == "o" and len(args) >= 3:
            m, ms = SINE_RE.search(note), STEPPED_RE.search(note)
            if m:
                mean, amp, f, cyc = float(m[1]), abs(float(m[2])), float(m[3]), float(m[4])
            elif ms:
                mean, amp, f, cyc = float(ms[3]), abs(float(ms[4])), float(ms[5]), float(ms[6])
            else:
                lo_r, hi_r = duty_to_rpm(args[0] - abs(args[1])), duty_to_rpm(args[0] + abs(args[1]))
                if lo_r is None or hi_r is None:
                    continue
                mean, amp, f, cyc = 0.5 * (lo_r + hi_r), 0.5 * abs(hi_r - lo_r), args[2], None
            if f <= 0:
                continue
            cands = [x for x in ((cyc / f) if cyc else None, (nxt - t0) if nxt is not None else None) if x is not None]
            dur = min(cands) if cands else 10.0 / f
            add_wave(t0, dur, f, lambda tl, mean=mean, amp=amp, f=f: mean + amp * np.sin(2 * np.pi * f * tl))
        elif k == "r" and len(args) >= 5:
            m = SWEEP_RE.search(note)
            if m:
                A0, A1, geo, mean, f, Td = float(m[1]), float(m[2]), m[3] == "log", float(m[4]), float(m[5]), float(m[6])
            else:
                mean = duty_to_rpm(args[0])
                if mean is None or not slope:
                    continue
                A0, A1, f, Td = abs(args[1] * slope), abs(args[2] * slope), args[3], args[4]
                geo = len(args) > 5 and args[5] == 1
            if f <= 0 or Td <= 0:
                continue
            dur = (nxt - t0) if nxt is not None else Td        # the firmware keeps the sine running after T

            def wave(tl, mean=mean, A0=A0, A1=A1, geo=geo, f=f, Td=Td):
                u = np.clip(tl / Td, 0.0, 1.0)
                amp = A0 * (A1 / A0) ** u if (geo and A0 > 0 and A1 > 0) else A0 + (A1 - A0) * u
                return mean + amp * np.sin(2 * np.pi * f * tl)
            add_wave(t0, dur, f, wave)
    if not T:
        return None
    T, Y = np.asarray(T, float), np.asarray(Y, float)
    o = np.argsort(T, kind="stable")
    return T[o], Y[o]


# ---------------------------------------------------------------- ice solid fraction (phi) from the solid-fraction results csv
def find_phi_results_file(path=None):
    """The results csv to load: `path` / PHI_RESULTS_FILE if given, else the newest grease_ice_results_*.csv of PHI_RESULTS_FOLDER."""
    p = path or PHI_RESULTS_FILE
    if p:
        p = Path(p)
        return p if p.is_file() else None
    folder = Path(PHI_RESULTS_FOLDER)
    cands = sorted(folder.glob("grease_ice_results_*.csv"), key=lambda f: f.stat().st_mtime) if folder.is_dir() else []
    return cands[-1] if cands else None


def _phi_station(s):
    s = "" if s is None or (isinstance(s, float) and np.isnan(s)) else str(s).strip()
    return s[:-2] if s.endswith(".0") else s


def _phi_dt(date, time):
    """Timestamp of a sample from the Date and Time columns (ISO dates, or d/m/Y read day-first). NaT if unreadable."""
    d, t = str(date).strip(), str(time).strip()
    dayfirst = bool(re.match(r"^\d{1,2}[/.-]\d{1,2}[/.-]\d{4}", d))
    for kw in (dict(dayfirst=dayfirst), dict(dayfirst=not dayfirst)):
        try:
            return pd.Timestamp(pd.to_datetime(f"{d} {t}", **kw))
        except Exception:
            continue
    return pd.NaT


PHI_SUMMARY_COLS = ("S_w", "S_g", "S_b", "S_prime_g", "rho_g", "phi_a_used", "phi_a_unc", "beta", "notes")


def load_phi_results(path=None, verbose=True):
    """Read the results csv (long format, one row per parameter) -> list of samples, sorted by time.
    Sample = (Date, Time, Station). Its phi_s values are the rows Label == 'derived' & Notation == 'phi_s':
        sample = dict(station, date, time, dt, comment, rows=[dict(salinity_mode, air_mode, method, value, unc, air_included,
                      air_fraction, air_source)], extras={S_w, S_g, S_b, rho_g, phi_a_used, ...}, file)
    Returns [] (with a loud warning) when no file / no phi row is found."""
    f = find_phi_results_file(path)
    if f is None:
        print(f"!!! ice solid fraction: no results csv found (PHI_RESULTS_FILE={PHI_RESULTS_FILE}, folder {PHI_RESULTS_FOLDER}): "
              "tests get no phi")
        return []
    df = pd.read_csv(f, encoding="utf-8-sig", dtype=str, keep_default_na=False)
    if "Notation" not in df.columns:
        df = pd.read_csv(f, encoding="utf-8-sig", dtype=str, keep_default_na=False, sep=";")
    df.columns = [str(c).strip() for c in df.columns]
    need = {"Date", "Time", "Station", "Notation", "Label", "Value"}
    if not need <= set(df.columns):
        print(f"!!! ice solid fraction: {f.name} lacks the columns {sorted(need - set(df.columns))}: tests get no phi")
        return []
    g = lambda r, k: str(r.get(k, "")).strip()
    num = lambda s: _f(s.replace(",", ".")) if s else None
    samples = {}
    for r in df.to_dict("records"):
        key = (g(r, "Date"), g(r, "Time"), _phi_station(r.get("Station")))
        s = samples.setdefault(key, dict(station=key[2], date=key[0], time=key[1], dt=_phi_dt(key[0], key[1]),
                                         comment=g(r, "Comment"), rows=[], extras={}, file=f.name))
        for c in PHI_SUMMARY_COLS:
            if c in r and g(r, c) and c not in s["extras"]:
                s["extras"][c] = g(r, c)
        if g(r, "Label").lower() == "derived" and g(r, "Notation") == "phi_s":
            m = num(g(r, "Method"))
            s["rows"].append(dict(salinity_mode=g(r, "Salinity_Mode"), air_mode=g(r, "Air_Mode"),
                                  method=None if m is None else int(m), value=num(g(r, "Value")), unc=num(g(r, "Uncertainty")),
                                  air_included=g(r, "Air_Included"), air_fraction=num(g(r, "Air_Fraction_Used")),
                                  air_source=g(r, "Air_Source")))
    out = sorted((s for s in samples.values() if s["rows"]), key=lambda s: (pd.isna(s["dt"]), s["dt"]))
    bad = [s for s in out if pd.isna(s["dt"])]
    if bad:
        print(f"!!! ice solid fraction: {len(bad)} sample(s) with an unreadable Date/Time are ignored: "
              + ", ".join(f"{s['date']} {s['time']}" for s in bad))
        out = [s for s in out if not pd.isna(s["dt"])]
    per_station = {}
    for s in out:                                            # n_same_day = samples of the same station and day
        k = (s["station"], s["dt"].date())
        per_station[k] = per_station.get(k, 0) + 1
        s["n_same_day"] = per_station[k]
    by_station = {}
    for s in out:                                            # iteration = rank among ALL the samples of the station (1, 2, 3...), by time
        by_station[s["station"]] = by_station.get(s["station"], 0) + 1
        s["iteration"] = by_station[s["station"]]
    for s in out:
        s["n_iterations"] = by_station[s["station"]]
        s["n_same_day"] = per_station[(s["station"], s["dt"].date())]
    if verbose:
        print(f"[phi] {f.name}: {len(out)} sample(s) with phi_s: "
              + ", ".join(f"{s['station']} {s['dt']:%m-%d %H:%M}" for s in out))
    return out


def _phi_primary(rows):
    """The row used as the headline phi: PHI_AIR_MODE, then PHI_SALINITY_MODES, then PHI_METHODS (first available wins)."""
    for air in (PHI_AIR_MODE,):
        for sal in PHI_SALINITY_MODES:
            for m in PHI_METHODS:
                for r in rows:
                    if r["air_mode"] == air and r["salinity_mode"] == sal and r["method"] == m and r["value"] is not None:
                        return r
    return next((r for r in rows if r["value"] is not None), None)


def _phi_entry(s, gap_h, n_linked):
    """One characterization (= one sample of the station) as stored in exp.phi / exp.phi['iterations'][k]."""
    pr = _phi_primary(s["rows"])
    return dict(phi_s=pr["value"] if pr else None, phi_s_unc=pr["unc"] if pr else None,
                method=pr["method"] if pr else None, air_mode=pr["air_mode"] if pr else None,
                salinity_mode=pr["salinity_mode"] if pr else None, station=s["station"], sample_date=s["date"],
                sample_time=s["time"], gap_h=round(gap_h, 2), iteration=s["iteration"], n_iterations=s["n_iterations"],
                n_same_day=s["n_same_day"], values=s["rows"], extras=s["extras"], comment=s["comment"], file=s["file"])


def attach_phi(tests, samples=None, verbose=True):
    """Set e.phi for every test (None for air-empty / saltwater tests and when no sample is linked).

    LINKING RULE: a test is linked to EVERY characterization (sample) of its station that lies within PHI_MAX_GAP_H hours of the test start
    (same day or not). Station = e.station; labgrown / ninja tests also use PHI_SLUSH_STATION. So all the tests done on the same frazil get
    the same 1, 2 or 3 characterizations. `iteration` = rank (1, 2, 3...) of the characterization among ALL the samples of that station, by time.

    e.phi = the HEADLINE characterization (PHI_HEADLINE: "nearest" in time to the test start, same day preferred, or a fixed iteration number)
            with the keys phi_s, phi_s_unc, method, air_mode, salinity_mode, station, sample_date, sample_time, gap_h (sample - test start in
            hours), iteration, n_iterations (of the station), n_same_day, values (ALL phi_s rows of that sample: salinity x air mode x method),
            extras, comment, file, plus
            same_day, n_candidates (= number linked), matched_iteration (= headline iteration) and
            iterations = {1: entry, 2: entry, ...}  every linked characterization, each with the same keys as above.
    Access: e.phi_value(iteration=3, air_mode="default", salinity_mode="direct", method=1) -> (phi_s, unc) | None ; e.phi_table() -> DataFrame."""
    samples = load_phi_results(verbose=verbose) if samples is None else samples
    n_ok, missing, done = 0, [], set()
    for e in tests:
        if id(e) in done:
            continue
        done.add(id(e))
        e.phi = None
        if e.medium not in ("frazil", "labgrown_frazil"):
            continue
        sts = {_phi_station(e.station)} if e.station else set()
        if e.medium == "labgrown_frazil" or e.ref_type == "ninja_ref":
            sts.add(PHI_SLUSH_STATION)
        cand = [s for s in samples if s["station"] in sts]
        if not cand:
            missing.append(f"{e.date} {e.time} st {e.station or '-'}: no sample of station {sorted(sts) or '?'} in the results csv")
            continue
        gaps = {id(s): (s["dt"] - e.start).total_seconds() / 3600.0 for s in cand}
        same = [s for s in cand if s["dt"].date() == pd.Timestamp(e.start).date()]
        linked = [s for s in cand if s in same or abs(gaps[id(s)]) <= PHI_MAX_GAP_H]
        if not linked:
            s = min(cand, key=lambda s: abs(gaps[id(s)]))
            missing.append(f"{e.date} {e.time} st {e.station or '-'}: nearest sample {s['station']} {s['date']} {s['time']} is "
                           f"{gaps[id(s)]:+.1f} h away (> PHI_MAX_GAP_H)")
            continue
        pool = [s for s in linked if s in same] or linked
        head = min(pool, key=lambda s: abs(gaps[id(s)]))
        if isinstance(PHI_HEADLINE, int):
            head = next((s for s in linked if s["iteration"] == PHI_HEADLINE), head)
        iters = {s["iteration"]: _phi_entry(s, gaps[id(s)], len(linked)) for s in sorted(linked, key=lambda s: s["iteration"])}
        e.phi = dict(iters[head["iteration"]], same_day=head in same, n_candidates=len(linked),
                     matched_iteration=head["iteration"], iterations=iters)
        n_ok += 1
    if verbose:
        print(f"[phi] attached to {n_ok} / {len(done)} test(s) (air-empty and saltwater tests have none)")
        for m in missing:
            print(f"   ! phi not attached: {m}")
    return samples


def _phi_rows(e):
    """Long table of ALL the phi_s values linked to a test: one row per (characterization, salinity mode, air mode, method)."""
    p = e.phi
    out = []
    if not p:
        return out
    for k, ent in p["iterations"].items():
        for r in ent["values"]:
            out.append(dict(date=e.date, time=e.time, station=e.station, medium=e.medium, test_type=e.test_type,
                            is_reference=e.is_reference, ref_type=e.ref_type, excluded=excluded_from_plots(e),
                            iteration=k, n_iterations=ent["n_iterations"], is_headline=(k == p["matched_iteration"]),
                            sample_station=ent["station"], sample_date=ent["sample_date"], sample_time=ent["sample_time"],
                            gap_h=ent["gap_h"], salinity_mode=r["salinity_mode"], air_mode=r["air_mode"], method=r["method"],
                            phi_s=r["value"], phi_s_unc=r["unc"], air_included=r["air_included"],
                            air_fraction=r["air_fraction"], air_source=r["air_source"]))
    return out


# ---------------------------------------------------------------- ice characterisation (grain size, sampling height) from the summary csv
ICE_CHAR_COLS = (("grain", "flocs", "grain_flocs"), ("grain", "crystals", "grain_crystals"),
                 ("grain", "crystals", "crystal_intercept"), ("vertical", "height", "sampling_height"))


def load_ice_char_summaries(root=None, verbose=True):
    """Every <ICE_CHAR_ROOT>/<station>/ice_characterization_summary_<station>.csv (written by ice_characterization_v15.py) -> one
    DataFrame (Station as text, Used_in_Chipiron lower case, Analysis filled for old files). Empty DataFrame (loud warning) if none."""
    root = Path(root or ICE_CHAR_ROOT)
    files = sorted(root.glob("*/ice_characterization_summary_*.csv")) if root.is_dir() else []
    if not files:
        print(f"!!! ice characterisation: no ice_characterization_summary_*.csv under {root}: tests get no grain size / sampling height")
        return pd.DataFrame()
    frames = []
    for f in files:
        try:
            d = pd.read_csv(f, dtype={"Station": str})
        except Exception as exc:
            print(f"!!! ice characterisation: {f.name} unreadable ({exc})")
            continue
        d["file"] = f.name
        frames.append(d)
    d = pd.concat(frames, ignore_index=True)
    d["Station"] = d["Station"].map(_phi_station)
    d["Sample"] = d["Sample"].astype(str).str.strip()
    d["Used_in_Chipiron"] = d["Used_in_Chipiron"].fillna("unknown").astype(str).str.strip().str.lower()
    if "Analysis" not in d:
        d["Analysis"] = np.where(d["Kind"] == "vertical", "height", "flocs")
    if verbose:
        smp = d.drop_duplicates(["Station", "Sample"])
        print(f"[ice] {len(files)} summary csv: " + ", ".join(f"{r.Station} {r.Sample} ({r.Used_in_Chipiron})" for r in smp.itertuples()))
    return d


def _ice_rows(sub):
    """Rows of the summary of the selected sample(s) -> list of dict (one per sample x kind x analysis x parameter)."""
    out = []
    for r in sub.itertuples(index=False):
        out.append(dict(station=r.Station, sample=r.Sample, used=r.Used_in_Chipiron, kind=r.Kind, analysis=r.Analysis,
                        parameter=r.Parameter, notation=r.Notation, value=_f(r.Value), unc=_f(r.Uncertainty),
                        std_between_photos=_f(getattr(r, "Std_between_photos", None)),
                        units=r.Units, n_photos=_f(r.N_photos), images=r.Images, file=r.file))
    return out


def attach_ice_char(tests, summary=None, verbose=True):
    """Set e.ice_char (and the flat fields grain_*_mm, crystal_intercept_mm, sampling_height_mm, grain_size, sampling_height)
    for every test, from the ice characterisation summaries (load_ice_char_summaries).

    LINKING RULE
      frazil test of station S  -> the samples of station S whose Used_in_Chipiron is in ICE_CHAR_ACCEPT (default 'yes' only:
                                   the team matched to the log, or a USED_OVERRIDES of the characterisation script), except the
                                   labgrown samples named in ICE_CHAR_LABGROWN (e.g. 400 labgrown-mizof is 'yes' by override but is
                                   not the 400 field frazil).
      labgrown / ninja test of a day listed in ICE_CHAR_LABGROWN -> that (station, sample), whatever its flag (set by hand here,
                                   NOT checked against the log: source = 'ICE_CHAR_LABGROWN').
      anything else (air-empty, saltwater, labgrown day not listed) -> no ice characterisation.
    Several accepted samples at one station (e.g. 202: grain = uma-pfis, height = uma-optics) are all kept; for a quantity given
    by more than one of them, the first sample in alphabetical order is the headline and an issue is added.
    e.ice_char = dict(status, source, station, samples, other_samples, rows=[all rows of the accepted samples], headline={col: row})
    status = 'matched' | 'no used sample' (station characterised, but not the frazil used) | 'no characterisation' (station absent)
             | 'not applicable'."""
    d = load_ice_char_summaries(verbose=verbose) if summary is None else summary
    n_ok, notes, done = 0, [], set()
    for e in tests:
        if id(e) in done:
            continue
        done.add(id(e))
        e.ice_char = None
        for col in ("grain_flocs", "grain_crystals", "crystal_intercept", "sampling_height"):
            setattr(e, f"{col}_mm", None)
            setattr(e, f"{col}_unc_mm", None)
        st, only_sample, source = None, None, None
        if e.medium == "frazil" and e.station:
            st, source = _phi_station(e.station), f"log (Used_in_Chipiron in {ICE_CHAR_ACCEPT})"
        elif (e.medium == "labgrown_frazil" or e.ref_type == "ninja_ref") and e.date in ICE_CHAR_LABGROWN:
            st, only_sample = ICE_CHAR_LABGROWN[e.date]
            st, source = _phi_station(st), f"ICE_CHAR_LABGROWN[{e.date}] (set by hand, not from the log)"
        if st is None:
            e.ice_char = dict(status="not applicable", source=None, station=None, samples=[], other_samples=[], rows=[], headline={})
            continue
        at_st = d[d["Station"] == st] if len(d) else d
        if only_sample is not None:
            acc = at_st[at_st["Sample"] == only_sample]
        else:                                              # the labgrown samples of ICE_CHAR_LABGROWN never go to frazil tests
            lab = {s for (x, s) in ICE_CHAR_LABGROWN.values() if _phi_station(x) == st}
            acc = at_st[at_st["Used_in_Chipiron"].isin(ICE_CHAR_ACCEPT) & ~at_st["Sample"].isin(lab)]
        others = sorted({(r.Sample, r.Used_in_Chipiron) for r in at_st.itertuples() if r.Sample not in set(acc["Sample"])})
        rows = _ice_rows(acc)
        status = "matched" if rows else ("no used sample" if len(at_st) else "no characterisation")
        head = {}
        for kind, ana, col in ICE_CHAR_COLS:
            param = ICE_CHAR_PARAMS[col]
            cand = sorted((r for r in rows if r["kind"] == kind and r["analysis"] == ana and r["parameter"] == param
                           and r["value"] is not None), key=lambda r: r["sample"])
            if not cand:
                continue
            head[col] = cand[0]
            setattr(e, f"{col}_mm", cand[0]["value"])
            setattr(e, f"{col}_unc_mm", cand[0]["unc"])
            if len({r["sample"] for r in cand}) > 1:
                e.issues.append(f"ice characterisation: {col} given by several used samples {sorted({r['sample'] for r in cand})} "
                                f"at station {st}: {cand[0]['sample']} kept")
        e.ice_char = dict(status=status, source=source, station=st, samples=sorted(set(acc["Sample"])), other_samples=others,
                          rows=rows, headline=head)
        g = head.get(ICE_CHAR_HEADLINE_GRAIN)
        if g is not None:
            e.grain_size = g["value"]
        if "sampling_height" in head:
            e.sampling_height = head["sampling_height"]["value"]
        if status == "matched":
            n_ok += 1
            miss = [c for _, _, c in ICE_CHAR_COLS if c not in head]
            if miss:
                e.issues.append(f"ice characterisation of {', '.join(e.ice_char['samples'])}: no {', '.join(miss)}")
        else:
            why = (f"station {st} characterised but not the frazil used (samples there: "
                   f"{', '.join(f'{s} [{u}]' for s, u in others)})" if status == "no used sample"
                   else f"no ice characterisation summary for station {st}")
            e.issues.append(f"ice characterisation: {why}")
            notes.append(f"{e.date} {e.time} st {st}: {why}")
    if verbose:
        print(f"[ice] grain size / sampling height attached to {n_ok} / {len(done)} test(s)")
        for m in dict.fromkeys(notes):
            print(f"   ! {m}")
    return d


def ice_value(e, col):
    """(value, unc, sample) of one headline quantity of a test: col = grain_flocs | grain_crystals | crystal_intercept |
    sampling_height (parameters: ICE_CHAR_PARAMS). None if not available."""
    r = ((e.ice_char or {}).get("headline") or {}).get(col)
    return None if r is None else (r["value"], r["unc"], r["sample"])


def _ice_cols(e):
    """Ice characterisation columns of one test for the metadata matching csv."""
    ic = e.ice_char or {}
    out = dict(ice_status=ic.get("status"), ice_source=ic.get("source"), ice_station=ic.get("station"),
               ice_samples="; ".join(ic.get("samples", [])) or None,
               ice_other_samples="; ".join(f"{s} [{u}]" for s, u in ic.get("other_samples", [])) or None)
    for _, _, col in ICE_CHAR_COLS:
        r = (ic.get("headline") or {}).get(col)
        out[f"{col}_mm"] = None if r is None else r["value"]
        out[f"{col}_unc_mm"] = None if r is None else r["unc"]
        out[f"{col}_param"] = ICE_CHAR_PARAMS[col]
        out[f"{col}_sample"] = None if r is None else r["sample"]
        out[f"{col}_n_photos"] = None if r is None else r["n_photos"]
    return out


def check_ice_char_consistency(exps, root=None):
    """Console CHECK of the grain size / sampling height attached to the tests, against an INDEPENDENT re-read of the summary csv:
      1. every attached row equals the csv row (station, sample, kind, analysis, parameter): value and uncertainty;
      2. the sample belongs to the test's station and is flagged as used (or is the ICE_CHAR_LABGROWN sample of that day);
      3. all the tests of a station carry the same values;
      4. used samples of the csv linked to no test, frazil tests without a used sample.
    Returns the number of problems."""
    root = Path(root or ICE_CHAR_ROOT)
    truth = {}
    for f in sorted(root.glob("*/ice_characterization_summary_*.csv")) if root.is_dir() else []:
        with open(f, newline="", encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh):
                key = (_phi_station(r["Station"]), r["Sample"].strip(), r["Kind"], r.get("Analysis") or "", r["Parameter"])
                truth[key] = (float(r["Value"]), float(r["Uncertainty"] or "nan"), r["Used_in_Chipiron"].strip().lower())
    pool = exps.ref_pool if getattr(exps, "ref_pool", None) is not None else exps
    tests = sorted({id(x): x for x in pool}.values(), key=lambda x: (x.date, x.time))
    bad, n_rows, sig, used_keys = 0, 0, {}, set()
    for e in tests:
        ic = e.ice_char or {}
        if ic.get("status") != "matched":
            continue
        labgrown = ic["source"].startswith("ICE_CHAR_LABGROWN")
        if not labgrown and ic["station"] != _phi_station(e.station):
            print(f"  X {e.date} {e.time}: station {e.station} but ice characterisation of station {ic['station']}"); bad += 1
        for r in ic["rows"]:
            n_rows += 1
            key = (r["station"], r["sample"], r["kind"], r["analysis"], r["parameter"])
            used_keys.add((r["station"], r["sample"]))
            t = truth.get(key)
            if t is None:
                print(f"  X {e.date} {e.time}: {key} not in the csv"); bad += 1; continue
            if abs(t[0] - r["value"]) > 1e-9 * max(1, abs(t[0])) or not (abs(t[1] - r["unc"]) <= 1e-9 * max(1, abs(t[1]))
                                                                        or (np.isnan(t[1]) and r["unc"] is None)):
                print(f"  X {e.date} {e.time} {key}: attached {r['value']} +/- {r['unc']} vs csv {t[0]} +/- {t[1]}"); bad += 1
            if not labgrown and (r["station"], r["sample"]) in {(_phi_station(x), s) for x, s in ICE_CHAR_LABGROWN.values()}:
                print(f"  X {e.date} {e.time}: frazil test carries the labgrown sample {r['sample']}"); bad += 1
            if not labgrown and t[2] not in ICE_CHAR_ACCEPT:
                print(f"  X {e.date} {e.time}: sample {r['sample']} is '{t[2]}' in the csv, not in {ICE_CHAR_ACCEPT}"); bad += 1
        s = tuple(sorted((r["sample"], r["kind"], r["analysis"], r["parameter"], r["value"]) for r in ic["rows"]))
        k = (ic["station"], ic["source"])
        if sig.setdefault(k, s) != s:
            print(f"  X station {ic['station']}: different values attached to different tests"); bad += 1
    print("\n" + "=" * 100)
    print(f"ICE CHARACTERISATION CHECK vs the summary csv: {n_rows} attached rows compared, {bad} problem(s)"
          + ("   -> OK" if not bad else "   -> PROBLEM"))
    print("=" * 100)
    per = {}
    for e in tests:
        ic = e.ice_char or {}
        if ic.get("station"):
            per.setdefault((ic["station"], ic["status"], tuple(ic["samples"])), []).append(e)
    for (st, status, smp), es in sorted(per.items()):
        e0 = es[0]
        vals = "  ".join(f"{c}={getattr(e0, c + '_mm'):.3g}+/-{getattr(e0, c + '_unc_mm'):.2g}"
                         for _, _, c in ICE_CHAR_COLS if getattr(e0, c + "_mm") is not None)
        print(f"  station {st:<5} {len(es):>3} test(s) [{', '.join(sorted({x.date for x in es}))}] {status:<20} "
              f"{', '.join(smp) or '-':<35} {vals}")
    for st, smp in sorted({(k[0], k[1]) for k, t in truth.items() if t[2] in ICE_CHAR_ACCEPT} - used_keys):
        print(f"  ! csv: station {st} sample {smp} is flagged used but linked to NO loaded test")
    for e in tests:
        ic = e.ice_char or {}
        if e.medium in ("frazil", "labgrown_frazil") and ic.get("status") != "matched":
            print(f"  ! no grain size / height for {e.date} {e.time} st {e.station or '-'} ({e.medium}): {ic.get('status')}")
    return bad


def _ts_str(t):
    return None if t is None or pd.isna(t) else pd.Timestamp(t).strftime("%Y-%m-%d %H:%M:%S")


def _temp_cols(e):
    """Temperature-matching columns of one test for the matching csv."""
    w = e.temp_window or (None, None)
    off = e.temp_offset_s
    return dict(
        test_window_start=_ts_str(w[0]), test_window_end=_ts_str(w[1]), test_window_source=e.temp_window_source,
        log_duration_s=e.log_duration_s, usb_duration_s=None if e.usb_duration_s is None else round(e.usb_duration_s, 1),
        temp_status=e.temp_status, temp_file=None if e.temp_file is None else Path(e.temp_file).name,
        temp_path=None if e.temp_file is None else str(e.temp_file), temp_channels="|".join(TEMP_CHANNEL_LABELS.get(c, c) for c in e.temp_columns) or None,
        temp_offset_s=None if off is None else round(off, 1), temp_offset_source=e.temp_offset_source,
        temp_coarse_offset_s=None if e.temp_coarse_offset_s is None else round(e.temp_coarse_offset_s, 1),
        temp_xcorr_offset_s=e.temp_xcorr_offset_s, temp_xcorr_r=e.temp_xcorr_r, temp_xcorr_channel=e.temp_xcorr_channel,
        temp_start_logger=None if e.temp_df is None else _ts_str(e.temp_df["time_logger"].min()),
        temp_start_laptop=None if e.temp_df is None else _ts_str(e.temp_df["time"].min()),
        temp_end_laptop=None if e.temp_df is None else _ts_str(e.temp_df["time"].max()),
        temp_duration_s=e.temp_duration_s, temp_file_duration_s=e.temp_file_duration_s, temp_lead_s=e.temp_lead_s, temp_lag_s=e.temp_lag_s, temp_coverage=e.temp_coverage,
        temp_duration_ratio=(None if not e.temp_file_duration_s or not e.log_duration_s else round(e.temp_file_duration_s / e.log_duration_s, 3)),
        temp_shared_with="; ".join(e.temp_shared_with) or None,
        temp_mean_c="; ".join(f"{k}={v:.2f}" for k, v in e.temp_mean_c.items()) or None)


def save_metadata_matching(exps, folder=None, include_reference_pool=True):
    """Save which phi, which ice characterisation (grain size, sampling height) AND which temperature file was matched to which
    test, as TWO csv files (never overwritten), in `folder` (default PHI_MATCH_CSV_FOLDER):
      log_rheo_metadata_matching_<date-time>.csv one row per test (all tests incl. reference days): identity, headline phi (+ sample, gap,
                                               iteration), n_iterations linked, the headline-method phi_s of EVERY linked characterization
                                               (phi_it1_s, phi_it1_unc, phi_it1_sample, phi_it1_gap_h, phi_it2_..., phi_it3_...), the
                                               ice characterisation (ice_* and grain_* / crystal_* / sampling_height_* columns, see
                                               _ice_cols: value, uncertainty, parameter, sample, number of photos), and the
                                               temperature matching (temp_* columns, see _temp_cols; temp_channels with the
                                               location of each probe). row_type = 'test'.
                                               + one row per temperature file linked to NO test (row_type = 'temp_file_unmatched').
      log_rheo_metadata_matching_all_phi_values_<date-time>.csv  long format: one row per (test, phi characterization, salinity
                                               mode, air mode, method).
    Returns (path_summary, path_long) or None."""
    pool = exps.ref_pool if (include_reference_pool and getattr(exps, "ref_pool", None) is not None) else exps
    tests = sorted({id(x): x for x in pool}.values(), key=lambda x: (x.date, x.time))
    max_it = max([max(e.phi["iterations"]) for e in tests if e.phi] + [1])
    rows, long_rows = [], []
    for e in tests:
        p = e.phi or {}
        r = dict(row_type="test", date=e.date, time=e.time, station=e.station, medium=e.medium, test_type=e.test_type,
                 test_key=e.test_key, is_reference=e.is_reference, ref_type=e.ref_type, excluded=excluded_from_plots(e),
                 phi_matched=bool(p),
                 phi_s=p.get("phi_s"), phi_s_unc=p.get("phi_s_unc"), phi_method=p.get("method"), phi_air_mode=p.get("air_mode"),
                 phi_salinity_mode=p.get("salinity_mode"), sample_station=p.get("station"), sample_date=p.get("sample_date"),
                 sample_time=p.get("sample_time"), gap_h=p.get("gap_h"), same_day=p.get("same_day"),
                 headline_iteration=p.get("matched_iteration"), n_iterations_station=p.get("n_iterations"),
                 n_iterations_linked=len(p.get("iterations", {})), results_file=p.get("file"))
        for k in range(1, max_it + 1):
            ent = p.get("iterations", {}).get(k)
            r[f"phi_it{k}_s"] = ent["phi_s"] if ent else None
            r[f"phi_it{k}_unc"] = ent["phi_s_unc"] if ent else None
            r[f"phi_it{k}_sample"] = f"{ent['station']} {ent['sample_date']} {ent['sample_time']}" if ent else None
            r[f"phi_it{k}_gap_h"] = ent["gap_h"] if ent else None
        r.update(_ice_cols(e))
        r.update(_temp_cols(e))
        rows.append(r)
        long_rows += _phi_rows(e)
    offs = (getattr(exps, "temp_report", None) or {}).get("offsets", {})
    for rec in (getattr(exps, "temp_files", None) or []):
        if rec["tests"]:
            continue
        od = offs.get(rec["day"], {})
        off = od.get("final")
        rows.append(dict(row_type="temp_file_unmatched", date=rec["day"], phi_matched=False, temp_status="no test",
                         temp_file=rec["path"].name, temp_path=str(rec["path"]), temp_channels="|".join(TEMP_CHANNEL_LABELS.get(c, c) for c in rec["columns"]),
                         temp_offset_s=None if off is None else round(off, 1), temp_offset_source=od.get("final_source"),
                         temp_start_logger=_ts_str(rec["start"]),
                         temp_start_laptop=None if off is None else _ts_str(rec["start"] + pd.Timedelta(seconds=off)),
                         temp_end_laptop=None if off is None else _ts_str(rec["end"] + pd.Timedelta(seconds=off)),
                         temp_duration_s=rec["duration_s"], temp_file_duration_s=rec["duration_s"]))
    out = Path(folder or PHI_MATCH_CSV_FOLDER)
    try:
        out.mkdir(parents=True, exist_ok=True)
        stamp = f"{datetime.now():%Y%m%d-%H%M%S}"
        p1 = out / f"log_rheo_metadata_matching_{stamp}.csv"
        p2 = out / f"log_rheo_metadata_matching_all_phi_values_{stamp}.csv"
        pd.DataFrame(rows).to_csv(p1, index=False, encoding="utf-8-sig")
        pd.DataFrame(long_rows).to_csv(p2, index=False, encoding="utf-8-sig")
    except OSError as exc:
        print(f"!!! could not save the metadata matching csv ({exc})")
        return None
    n_t = sum(1 for r in rows if r["row_type"] == "test")
    print(f"[metadata] matching saved: {p1}  ({n_t} test(s), {sum(bool(r['phi_matched']) for r in rows)} with phi, "
          f"{sum(1 for r in rows if r.get('ice_status') == 'matched')} with grain size / sampling height, "
          f"{sum(1 for r in rows if r['row_type'] == 'test' and r.get('temp_file'))} with temperature, "
          f"{len(rows) - n_t} unmatched temperature file(s))")
    print(f"[metadata] all linked phi values saved: {p2}  ({len(long_rows)} rows)")
    return p1, p2


save_phi_matching = save_metadata_matching           # old name


def _phi_truth(path=None):
    """INDEPENDENT re-read of the results csv: {(station, date, time): {(salinity_mode, air_mode, method): (value, unc)}} (strings as in the csv)."""
    f = find_phi_results_file(path)
    if f is None:
        return {}
    df = pd.read_csv(f, encoding="utf-8-sig", dtype=str, keep_default_na=False)
    df = df[(df["Label"].str.lower() == "derived") & (df["Notation"] == "phi_s")]
    out = {}
    for r in df.itertuples(index=False):
        d = out.setdefault((_phi_station(r.Station), r.Date.strip(), r.Time.strip()), {})
        d[(r.Salinity_Mode.strip(), r.Air_Mode.strip(), int(float(r.Method)))] = (float(r.Value), float(r.Uncertainty or "nan"))
    return out


def check_phi_consistency(exps, path=None):
    """Console CHECK that the phi attached to the tests is exactly what the results csv says (the csv is re-read independently):
      1. every (test, characterization) value (all salinity modes x air modes x methods) equals the csv value for that sample;
      2. the characterization numbers are the rank by time among the samples of the station in the csv;
      3. all the tests of a station that link to the same characterization carry identical values;
      4. which csv samples have no linked test at all; which tests of the frazil media have no phi.
    Returns the number of problems found."""
    truth = _phi_truth(path)
    pool = exps.ref_pool if getattr(exps, "ref_pool", None) is not None else exps
    tests = sorted({id(x): x for x in pool}.values(), key=lambda x: (x.date, x.time))
    rank = {}
    for st in {k[0] for k in truth}:
        keys = sorted((k for k in truth if k[0] == st), key=lambda k: _phi_dt(k[1], k[2]))
        for i, k in enumerate(keys, 1):
            rank[k] = i
    bad, n_link, n_val, seen, used = 0, 0, 0, {}, set()
    for e in tests:
        for k, ent in (e.phi or {}).get("iterations", {}).items():
            key = (ent["station"], ent["sample_date"], ent["sample_time"])
            n_link += 1
            used.add(key)
            if key not in truth:
                print(f"  X {e.date} {e.time}: sample {key} is not in the results csv"); bad += 1; continue
            if rank[key] != k:
                print(f"  X {e.date} {e.time}: iteration {k} but the sample {key} is number {rank[key]} of its station"); bad += 1
            tv = truth[key]
            if len(ent["values"]) != len(tv):
                print(f"  X {e.date} {e.time} it{k}: {len(ent['values'])} values attached, {len(tv)} in the csv"); bad += 1
            for r in ent["values"]:
                n_val += 1
                t = tv.get((r["salinity_mode"], r["air_mode"], r["method"]))
                if t is None or abs(t[0] - r["value"]) > 1e-12:
                    print(f"  X {e.date} {e.time} it{k} {r['salinity_mode']}/{r['air_mode']}/M{r['method']}: attached {r['value']} vs csv {t}")
                    bad += 1
            sig = tuple(sorted((r["salinity_mode"], r["air_mode"], r["method"], r["value"]) for r in ent["values"]))
            if seen.setdefault((key,), sig) != sig:
                print(f"  X sample {key}: different values attached to different tests"); bad += 1
    print("\n" + "=" * 100)
    print(f"PHI CONSISTENCY CHECK vs the results csv: {n_link} (test, characterization) links, {n_val} values compared, {bad} problem(s)"
          + ("   -> OK" if not bad else "   -> PROBLEM"))
    print("=" * 100)
    per_station = {}
    for e in tests:
        if e.phi:
            per_station.setdefault(e.phi["station"], []).append(e)
    for st, es in per_station.items():
        its = sorted({k for e in es for k in e.phi["iterations"]})
        sets = {tuple(sorted(e.phi["iterations"])) for e in es}
        print(f"  station {st:<12} {len(es):>3} test(s) | characterizations linked: {its} | "
              f"{'same set for all its tests' if len(sets) == 1 else 'DIFFERENT sets: ' + str(sorted(sets))}")
    for key in sorted(set(truth) - used, key=lambda k: _phi_dt(k[1], k[2])):
        print(f"  ! csv sample {key[0]} {key[1]} {key[2]} (iteration {rank[key]}) is linked to NO test")
    for e in tests:
        if e.medium in ("frazil", "labgrown_frazil") and not e.phi:
            print(f"  ! no phi for {e.date} {e.time} st {e.station or '-'} ({e.medium})")
    return bad


def plot_phi_debug(exps, air_mode=None, path=None):
    """DEBUG plot (shown, not saved): phi_s vs station, all methods, rebuilt ONLY from the phi attached to the test objects, in the layout
    of the solid-fraction script (top = conductivity-based, bottom = direct salinity; marker = method; colour = characterization number).
    Compare it with phi_methods_per_mode_station.png: any difference = a linking problem. Stations of the csv with no linked test are kept
    on the axis (label '(no test)') and listed in the console. The largest difference with the csv values is printed."""
    air = air_mode or PHI_AIR_MODE
    truth = _phi_truth(path)
    pool = exps.ref_pool if getattr(exps, "ref_pool", None) is not None else exps
    ents = {}
    for e in pool:
        for k, ent in (e.phi or {}).get("iterations", {}).items():
            ents[(ent["station"], ent["sample_date"], ent["sample_time"])] = ent
    stations = []
    for k in sorted(set(truth) | set(ents), key=lambda k: _phi_dt(k[1], k[2])):
        if k[0] not in stations:
            stations.append(k[0])
    n_tests = {st: len({id(e) for e in pool if e.phi and e.phi["station"] == st}) for st in stations}
    colors = {1: "#4a5fd0", 2: "#a6ff33", 3: "#c62800"}
    markers = {1: ("o", "Method 1 (S_g, S_b)"), 2: ("s", "Method 2 (rho_g, S_b)"), 3: ("^", "Method 3 (S_g, rho_g)"), 4: ("D", "Method 4 (drainage)")}
    mlabel = {1: r"Method 1 ($S_g$, $S_b$)", 2: r"Method 2 ($\rho_g$, $S_b$)", 3: r"Method 3 ($S_g$, $\rho_g$)", 4: "Method 4 (drainage)"}
    titles = {"conductivity": "conductivity-based (PSS-78)", "direct": "salinity-based (direct, psu)"}
    fig, axes = plt.subplots(2, 1, figsize=(8, 11), layout="constrained")
    maxdiff = 0.0
    for ax, sal in zip(axes, ("conductivity", "direct")):
        for key, ent in ents.items():
            x = stations.index(key[0])
            for r in ent["values"]:
                if r["salinity_mode"] != sal or r["air_mode"] != air or r["value"] is None:
                    continue
                c = colors.get(ent["iteration"], "0.4")
                if r["unc"] is not None and np.isfinite(r["unc"]):
                    ax.errorbar(x, r["value"], yerr=r["unc"], color=c, alpha=0.6, capsize=2, lw=1, zorder=1)
                ax.scatter(x, r["value"], marker=markers[r["method"]][0], s=75, color=c, edgecolor="k", zorder=3)
                t = truth.get(key, {}).get((sal, air, r["method"]))
                maxdiff = max(maxdiff, np.inf if t is None else abs(t[0] - r["value"]))
        ax.set_xticks(range(len(stations)))
        ax.set_xticklabels([st if n_tests[st] else f"{st}\n(no test)" for st in stations], rotation=45, ha="right")
        ax.set_ylim(-0.05, 1.05)
        ax.set_xlabel("Station")
        ax.set_ylabel(r"Solid fraction $\phi$")
        ax.set_title(f"{titles[sal]}\nAir: {air}", fontsize=10)
        ax.grid(alpha=0.3)
    handles = [plt.Line2D([], [], marker=m, ls="", mfc="0.7", mec="k", label=mlabel[i]) for i, (m, _) in markers.items()]
    handles += [plt.Line2D([], [], marker="s", ls="", mfc=c, mec="k", label=f"characterization {k}") for k, c in colors.items()]
    axes[0].legend(handles=handles, fontsize=7, ncol=2, loc="upper left")
    fig.suptitle(r"$\phi$: all methods, per salinity type (rebuilt from the phi attached to the tests)", fontsize=11)
    print(f"[phi debug] plot rebuilt from the tests: stations {stations}; max |phi plotted - phi in csv| = {maxdiff:g}")
    for st in stations:
        if not n_tests[st]:
            print(f"   ! station {st}: no test linked, nothing to plot from the tests")
    plt.show()
    return fig


# ---------------------------------------------------------------- console print of every test (check of the Experiment objects)
def _short(v, n=160):
    s = str(v)
    return s if len(s) <= n else s[: n - 3] + "..."


def _fmt_value(v):
    """One-line (or short) text for any Experiment field."""
    if v is None:
        return "None"
    if isinstance(v, pd.DataFrame):
        return f"DataFrame {v.shape[0]} rows x {v.shape[1]} cols: {_short(list(v.columns), 120)}"
    if isinstance(v, Path):
        return str(v)
    if isinstance(v, dict):
        return "{" + ", ".join(f"{k}: {_fmt_value(x)}" for k, x in v.items()) + "}"
    if isinstance(v, (list, tuple)):
        if not v:
            return "[]"
        if all(isinstance(x, Experiment) for x in v):
            return "[" + ", ".join(f"{x.date} {x.time}" for x in v) + "]"
        items = [x.name if isinstance(x, Path) else _short(x, 60) for x in v[:8]]
        return f"[{len(v)}] " + ", ".join(items) + (" ..." if len(v) > 8 else "")
    if isinstance(v, float):
        return f"{v:g}"
    return _short(v)


def format_test(e):
    """All the information of one Experiment as text lines."""
    import dataclasses
    L = ["=" * 110, f"{e.date} {e.time}   {e!r}", "=" * 110]
    skip = {"meta", "ref_available", "phi", "issues"}
    for f in dataclasses.fields(e):
        if f.name.startswith("_") or f.name in skip:
            continue
        L.append(f"  {f.name:<22} {_fmt_value(getattr(e, f.name))}")
    L.append(f"  {'window (temp match)':<22} {(e.temp_window or e.window)[0]} -> {(e.temp_window or e.window)[1]}")
    L.append("  -- day metadata (meta) --")
    if e.meta:
        L += [f"    {k:<20} {_fmt_value(v)}" for k, v in e.meta.items()]
    else:
        L.append("    none")
    L.append("  -- references available --")
    if e.is_reference:
        L.append(f"    this test IS a reference ({e.ref_type})")
    else:
        L += [f"    {rt:<14} {_fmt_value(ms)}" for rt, ms in e.ref_available.items()] or ["    none"]
    L.append("  -- ice solid fraction (phi) --")
    p = e.phi
    if p is None:
        L.append("    none" + ("" if e.medium in ("frazil", "labgrown_frazil") else f" (medium {e.medium}: no ice)"))
    else:
        unc = lambda u: "?" if u is None else f"{u:.3f}"
        L.append(f"    HEADLINE: characterization {p['matched_iteration']}/{p['n_iterations']}: phi_s = {p['phi_s']:.3f} +/- {unc(p['phi_s_unc'])}   "
                 f"[M{p['method']}, air {p['air_mode']}, salinity {p['salinity_mode']}]   ({len(p['iterations'])} linked: {sorted(p['iterations'])})")
        for k, ent in p["iterations"].items():
            L.append(f"    characterization {k}/{ent['n_iterations']}: sample {ent['station']} {ent['sample_date']} {ent['sample_time']}, "
                     f"{ent['gap_h']:+.1f} h from the test start, comment: {ent['comment'] or '-'}")
            for r in ent["values"]:
                L.append(f"       {r['salinity_mode']:<12} {r['air_mode']:<14} M{r['method']}: {r['value']:.3f} +/- {unc(r['unc'])}"
                         f"   air_included={r['air_included'] or '-'} air_fraction={r['air_fraction']} ({r['air_source'] or '-'})")
            L.append(f"       sample summary: {_fmt_value(ent['extras'])}")
    L.append("  -- ice characterisation (grain size, sampling height) --")
    ic = e.ice_char or {}
    L.append(f"    status {ic.get('status')} | source {ic.get('source')} | station {ic.get('station')} | used sample(s) "
             f"{', '.join(ic.get('samples', [])) or '-'} | others: {', '.join(f'{s} [{u}]' for s, u in ic.get('other_samples', [])) or '-'}")
    for col, r in (ic.get("headline") or {}).items():
        L.append(f"    {col:<18} {ICE_CHAR_PARAMS[col]:<24} {r['value']:.3f} +/- {r['unc']:.3f} {r['units']}  "
                 f"[{r['sample']}, {r['kind']}/{r['analysis']}, {r['n_photos']:g} photo(s)]")
    L.append(f"  -- issues ({len(e.issues)}) --")
    L += [f"    . {x}" for x in e.issues] or ["    none"]
    return L


def print_all_tests(exps, include_reference_pool=True):
    """Console test: ONE block per test (all tests of the expedition, reference days included), every field of its Experiment."""
    pool = exps.ref_pool if (include_reference_pool and getattr(exps, "ref_pool", None) is not None) else exps
    tests = sorted({id(e): e for e in pool}.values(), key=lambda e: (e.date, e.time))
    print("\n" + "#" * 110)
    print(f"PRINT OF ALL TESTS: {len(tests)} test(s), {sum(e.phi is not None for e in tests)} with phi, "
          f"{sum((e.ice_char or {}).get('status') == 'matched' for e in tests)} with grain size / sampling height, "
          f"{sum(e.temp_df is not None for e in tests)} with temperature")
    print("#" * 110)
    for e in tests:
        print("\n".join(format_test(e)))
    print("\n" + "#" * 110)
    t = pd.DataFrame([e.info() for e in tests])
    cols = ["date", "time", "station", "medium", "test_type", "phi_s", "phi_s_unc", "phi_method", "phi_sample", "phi_gap_h", "phi_iteration",
            "phi_n_iterations", "grain_flocs_mm", "grain_crystals_mm", "crystal_intercept_mm", "sampling_height_mm", "temp_status", "temp_file", "temp_offset_s", "temp_offset_source", "temp_xcorr_r"]
    with pd.option_context("display.max_rows", None, "display.width", 260, "display.max_columns", None):
        print("RECAP (phi and temperature per test):\n" + t[cols].to_string(index=False))
    print("#" * 110)



# ---------------------------------------------------------------- DEBUG: which .edc each test uses, and why it fails
def edc_check(exps, only_problems=False, decode=True, vref=None, csv_path=None):
    """For every test (reference days included): what edc_used.txt contains (raw, with invisible characters shown), the name
    read from it, the .edc file found (and how), whether it was read, and (decode=True) whether the usb converts to rpm / A.
    Prints one block per test (only the problems if only_problems) and returns a DataFrame (saved if csv_path)."""
    pool = exps.ref_pool if getattr(exps, "ref_pool", None) is not None else exps
    tests = sorted({id(x): x for x in pool}.values(), key=lambda x: (x.date, x.time))
    index_cache, rows = {}, []
    for e in tests:
        f = Path(e.folder) / "edc_used.txt" if e.folder is not None else None
        raw = None
        if f is not None and f.is_file():
            try:
                raw = f.read_bytes()[:300]
            except OSError as exc:
                raw = f"unreadable: {exc}".encode()
        name, full = parse_edc_used(raw.decode("utf-8", "replace")) if raw else (None, None)
        found, how, hits = find_edc(name, full, ROOT_FOLDER, index_cache) if name else (None, None, [])
        status = "OK"
        if raw is None:
            status = "NO edc_used.txt"
        elif not name:
            status = "edc_used.txt EMPTY / no name"
        elif e.edc_path is None:
            status = f"NOT FOUND [{how}]" if found is None else f"FOUND NOW [{how}] (re-run LOAD + SAVE)"
        elif e.cfg is None:
            status = "FOUND, NOT READABLE"
        cols, phys = None, None
        if decode and status == "OK":
            try:
                d = e.usb(physical=True, vref=vref if vref is not None else ADC_VREF)
                cols = [c for c in d.columns if c.startswith(("A1_", "A2_"))]
                phys = any(c.endswith("_rpm") for c in cols) and any(c.endswith("_A") and c.startswith("A2_") for c in cols)
                if not phys:
                    status = "NO rpm / A COLUMN (AO mapping vs WIRING)"
            except Exception as exc:
                status = f"DECODE ERROR: {type(exc).__name__}: {exc}"
            finally:
                for k in [k for k in e._cache if isinstance(k, tuple) and k and k[0] == "usb"]:
                    del e._cache[k]
        rows.append(dict(date=e.date, time=e.time, medium=e.medium, status=status, edc_used_raw=repr(raw)[:160] if raw else None,
                         name_read=name, full_path_in_file=full, full_path_exists=bool(full and Path(full).is_file()),
                         edc_path_loaded=str(e.edc_path) if e.edc_path else None, cfg_loaded=e.cfg is not None,
                         found_how=how, n_files_with_this_name=len(hits), files_with_this_name="; ".join(str(h) for h in hits[:3]),
                         usb_columns=cols, physical_units=phys))
    df = pd.DataFrame(rows)
    bad = df[df["status"] != "OK"]
    print("\n" + "=" * 110)
    print(f".EDC CHECK: {len(df)} test(s), {len(bad)} problem(s): " + ", ".join(f"{k} {v}" for k, v in df["status"].value_counts().items()))
    print("=" * 110)
    for _, r in (bad if only_problems else df).iterrows():
        print(f"  {r['date']} {r['time']} [{r['status']}]")
        if True:
            print(f"      edc_used.txt (raw bytes): {r['edc_used_raw']}")
            print(f"      name read: {r['name_read']!r} | full path in file: {r['full_path_in_file']} (exists here: {r['full_path_exists']})")
            print(f"      loaded: {r['edc_path_loaded']} | found how: {r['found_how']} | candidates: {r['n_files_with_this_name']} "
                  f"{r['files_with_this_name']}")
            if r["usb_columns"] is not None:
                print(f"      usb columns after the .edc: {r['usb_columns']}")
    if csv_path:
        df.to_csv(csv_path, index=False)
        print(f"  written: {Path(csv_path).resolve()}")
    return df

# ---------------------------------------------------------------- SAVE the loaded expedition (read by CASCADES26_plots_v1.py)
LOADER_MODULE_NAME = "cascades26_loader"     # name under which the classes are pickled (CASCADES26_plots_v1.py uses the same)
RUN_CELLS_MARKER = "# %% ===== RUN CELLS"    # CASCADES26_plots_v1.py reads this file only down to this marker


def cache_folder():
    return Path(CACHE_FOLDER) if CACHE_FOLDER else ROOT_FOLDER.parent / "expedition_cache"


def save_expedition(exps, folder=None, keep_decoded_usb=None):
    """Save the whole ExperimentSet (reference pool, phi, temperature, matching, issues...) with pickle:
    <folder>/expedition_<date-time>.pkl and a copy expedition_latest.pkl. The usb decoded in memory (e._cache) is dropped unless
    keep_decoded_usb (it is re-read lazily when a plot needs it); the usb_usable results are kept.
    The classes are stored under the module name LOADER_MODULE_NAME so that CASCADES26_plots_v1.py can rebuild them.
    Returns (dated path, latest path) or None."""
    import pickle
    import shutil
    import types
    keep = SAVE_KEEP_DECODED_USB if keep_decoded_usb is None else keep_decoded_usb
    folder = Path(folder) if folder else cache_folder()
    pool = exps.ref_pool if getattr(exps, "ref_pool", None) is not None else exps
    tests = list({id(e): e for e in list(exps) + list(pool)}.values())
    old_cache = {}
    if not keep:
        for e in tests:
            old_cache[id(e)] = e._cache
            e._cache = {k: v for k, v in e._cache.items() if not isinstance(v, (pd.DataFrame, pd.Series))}
    alias = types.ModuleType(LOADER_MODULE_NAME)
    g = globals()
    for k, v in list(g.items()):
        if isinstance(v, type) and v.__module__ in (__name__, LOADER_MODULE_NAME):
            v.__module__ = LOADER_MODULE_NAME
            setattr(alias, k, v)
    prev = sys.modules.get(LOADER_MODULE_NAME)
    sys.modules[LOADER_MODULE_NAME] = alias
    payload = dict(E=exps, saved_at=datetime.now(), loader_file=str(Path(globals().get("__file__", "CASCADES26_load_v2.py"))),
                   root=str(ROOT_FOLDER), n_tests=len(exps), n_pool=len(pool), keep_decoded_usb=keep, format=1)
    try:
        folder.mkdir(parents=True, exist_ok=True)
        p1 = folder / f"expedition_{datetime.now():%Y%m%d-%H%M%S}.pkl"
        with open(p1, "wb") as f:
            pickle.dump(payload, f, protocol=pickle.HIGHEST_PROTOCOL)
        p2 = folder / "expedition_latest.pkl"
        shutil.copyfile(p1, p2)
    except OSError as exc:
        print(f"!!! could not save the expedition ({exc})")
        return None
    finally:
        if prev is None:
            sys.modules.pop(LOADER_MODULE_NAME, None)
        else:
            sys.modules[LOADER_MODULE_NAME] = prev
        for e in tests:
            if id(e) in old_cache:
                e._cache = old_cache[id(e)]
    print(f"[save] {len(exps)} test(s) (+ {len(pool) - len(exps)} reference-pool only) saved: {p1}  ({p1.stat().st_size / 1e6:.1f} MB)")
    print(f"[save] copy for the plotting script: {p2}")
    return p1, p2


# %% ===== RUN CELLS (below: run the cells one by one; CASCADES26_plots_v1.py reads this file only down to here) =====
# (this cell is empty on purpose)


# %% LOAD the expedition (+ console log + reference report) ======================
# Run this cell first. It defines E (the ExperimentSet) used by all the sections below. Settings: blocks 1 and 2 at the top.
if SAVE_CONSOLE_LOG:
    start_console_log(CONSOLE_LOG_FOLDER)
E = load_expedition(ROOT_FOLDER, LOAD_DAYS, SUMMARY_FOLDER)
if TABLE_CSV:
    E.table().to_csv(TABLE_CSV, index=False)
    print(f"Table written: {Path(TABLE_CSV).resolve()}")
reference_report(E, per_test=REPORT_PER_TEST, media=REPORT_MEDIA)
if CHECK_DECODE:
    NOT_DECODABLE = decodability_report(E, csv_path=DECODE_REPORT_CSV)



# %% DEBUG: .edc of every test (which file, found or not, converts to rpm / A) ====================================
# Run after LOAD. Problems only: edc_check(E, only_problems=True). All the tests: edc_check(E). Without reading the usb: decode=False.
EDC_CHECK = edc_check(E, only_problems=True)

# %% PHI + PRINT: ice solid fraction, grain size / sampling height, temperature attached to every test, then one print per test ==========
# all attached by load_expedition(). RELOAD_PHI / RELOAD_ICE_CHAR re-read the phi results / ice summaries without reloading everything.
if RELOAD_PHI:
    attach_phi(E.ref_pool if E.ref_pool is not None else E)
if RELOAD_ICE_CHAR:
    attach_ice_char(E.ref_pool if E.ref_pool is not None else E)
if SAVE_PHI_MATCH_CSV:
    save_metadata_matching(E)     # log_rheo_metadata_matching_<date-time>.csv
check_phi_consistency(E)          # re-reads the results csv and compares every attached phi value
check_ice_char_consistency(E)     # re-reads the ice characterisation summaries and compares every attached value
if PRINT_ALL_TESTS:
    print_all_tests(E)            # one block per test (reference days included), all the info of its Experiment


# %% SAVE the loaded expedition for CASCADES26_plots_v1.py ========================================================
# Saves E (+ reference pool, phi, temperature, matching, issues) as CACHE_FOLDER/expedition_<date-time>.pkl and expedition_latest.pkl.
CACHE_PATHS = save_expedition(E)


# %% DEBUG: phi vs station rebuilt from the tests (not saved) ======================================================
# Same layout as phi_methods_per_mode_station.png of the solid-fraction script: any difference = a linking problem.
# plot_phi_debug(E)


# %% Stop the console log (optional) =============================================
# stop_console_log()