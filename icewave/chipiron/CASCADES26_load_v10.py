"""
CASCADES26_load_v10.py -- load every Chipiron / Phonefleet test of the CASCADES26 expedition into Experiment objects,
link each test to its ice solid fraction (phi), its grain size / sampling height, its temperature file, its videos and its geometry, and SAVE the result for CASCADES26_plots_v5.py (all the plots and the rheology conversion are there).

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
    videos              the rows of LOG_videos.xlsx (VIDEO_LOG, matched and checked by hand) with the day and time of the test:
                        camera, fixed cam, drift, calibration, file / folder...  -> e.videos ; the ruler videos of the same day
                        (time 'REF DISTANCE' or calibration yes) -> e.video_calibration (see attach_videos)
    PIV / shear band    outputs of chipiron_piv_shearband_v*.py (<day>/*video*/<video>_piv) linked to their test (v8, see PIV below)
    OVERVIEW CSV        test_metadata_overview_<date-time>.csv + .xlsx (open the xlsx in Excel: in the csv Excel turns some
                        times into dates): one row per test, one column per kind of data / metadata, a tick
                        when it is attached ('n/a' when it does not apply, e.g. phi of an air-empty test), the score and what is
                        missing -> which tests are well characterised, which lack metadata (see save_metadata_overview)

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
PIV / SHEAR BAND (v8; attach_piv, outputs of chipiron_piv_shearband_v*.py)
====================================================================================================================================
    ROOT/YYYY-MM-DD/*video*/<video>_piv/ : matched to the test by the day + test time saved with the PIV.
        e.piv                 run used: result (shear_band_result.csv), params (piv_params.json), profile, timeseries, warnings, folder
        e.piv_runs            every run of the test (several cameras); choose with PIV_RUN_SELECT
        e.shear_band          {"gauss": dict(mm, unc_mm, lower_bound), ...} for every option of SHEAR_BAND_OPTIONS
        e.shear_band_day      median of the day per option (used by the plots for the tests without their own shear band)
        e.piv_params, e.piv_result, e.piv_profile, e.piv_timeseries    shortcuts
        e.piv_u, e.piv_v, e.piv_vtheta, e.piv_vr (pairs x vectors, mm/s), e.piv_t, e.piv_x, e.piv_y, e.piv_d, e.piv_corr
    The fields are read from piv_fields.npz only when asked for (the saved expedition holds the link, not the arrays). Example:
        k = 100;  X, Y, U, V = (e.piv_field(n, grid=True) for n in ("x_mm", "y_mm", "u", "v"))
        plt.quiver(X, Y, U[k], V[k]);  plt.title(f"t = {e.piv_t[k]:.2f} s")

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
        ADC CHECK     adc_check(E): effective ADC reference and true speed zero of every test (see the ADC CHECK block)
        PHI + PRINT   metadata matching csv (phi, ice characterisation, temperature), consistency checks, one print per test
        SAVE          save_expedition(E): CACHE_FOLDER/expedition_<date-time>.pkl + expedition_latest.pkl
    then plot with CASCADES26_plots_v5.py (it reads expedition_latest.pkl: no reloading, no matching; point it to this file).
    Re-run LOAD + SAVE only when the data, the logs, the phi results or a matching setting changed.
    In a session: exps.table(), exps.filter(medium="frazil", test_type="sine", freq_hz=between(0.1, 1)), e.usb(physical=True),
    e.temperature(), exps.find_reference(e, "ninja_ref"), exps.pairs("empty_ref"), exps.filter(temp_status="matched").

SPYDER / VS CODE USE: run the cells one by one (Run Cell / Shift+Enter). Everything above the line "RUN CELLS" only defines
              things: CASCADES26_plots_v5.py reads that part to rebuild the Experiment objects from the saved file.

DEPENDENCIES  numpy, pandas, matplotlib, chipiron_helpers_v4.py + escon_edc_v3.py (rpm / A from the .edc), chipiron_decode_v4.py
              or _v3.py (only when the usb is read), Pillow (optional, image time stamps).
"""
import argparse
import contextlib
import csv
import inspect
import io
import json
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
                                                     # expedition_<date-time>.pkl + expedition_latest.pkl (read by CASCADES26_plots_v5.py)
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
VIDEO_LOG = Path(r"C:\Users\Gulliver\Desktop\matilde\CASCADES26\git_clone_turbotice_icewave\icewave\icewave\chipiron\LOGS\LOG_videos_v2.xlsx")   # videos matched to the tests (read only)
OVERVIEW_CSV_FOLDER = None                           # test_metadata_overview_<date-time>.csv (None = PHI_MATCH_CSV_FOLDER)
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
CHECK_DECODE = False               # try to decode the usb of EVERY test and list the ones that cannot be decoded
RELOAD_PHI = False               # PHI cell: re-read the phi results csv (after a new run of the solid-fraction script)
RELOAD_ICE_CHAR = False          # PHI cell: re-read the ice characterisation summaries (after a new run of ice_characterization_v15.py)
SAVE_PHI_MATCH_CSV = True         # PHI cell: save log_rheo_metadata_matching_<date-time>.csv (phi + ice + temperature of every test)
PRINT_ALL_TESTS = True            # PHI cell: one console block per test
RELOAD_PIV = False                # PHI cell: re-read the PIV / shear-band outputs (after a new PIV run) without reloading everything
RELOAD_VIDEOS = False           # PHI cell: re-read LOG_videos.xlsx (after editing it) without reloading everything
SAVE_OVERVIEW_CSV = True          # PHI cell: save test_metadata_overview_<date-time>.csv (what each test has / lacks)

# ======================= 3. HARDWARE: ADC, wiring, motor, gearhead =================================================================
ADC_VREF = 4.85 #5.06                   # default ADC full scale [V] (non-debug calls of e.usb())
DBG_ADC_VREFS = (5.06, 4.85)      # the two ADC scalings tried so far (usb_usable / reports)
WIRING = {"A1": "AO1", "A2": "AO2"}   # Arduino pin <- ESCON analog output (AO1 = actual speed averaged, AO2 = actual current averaged)
ADC_BITS = 10                     # Arduino Mega ADC resolution
# ---- ADC CHECK (effective ADC reference of every test, estimated from its own data; see the ADC CHECK block and adc_check)
RUN_ADC_CHECK = True              # ADC CHECK cell: estimate the effective reference + true speed zero of every test
ADC_VREF_RANGE = (4.5, 5.5)       # [V] accepted range of an estimate (an Arduino rail below 4.5 V / above 5.5 V = something else is wrong)
ADC_EFFECTIVE_PER = "test"        # "test": own value when good (else the fallback below) | "day": the day value for every test
ADC_GOOD_UNC_V = 0.03             # [V] a test estimate with a larger uncertainty is not used on its own (the fallback is)
ADC_FALLBACK = "nearest"          # test without a good own value: "nearest" = from the good tests close in time (see _adc_nearest)
                                  # (the USB rail JUMPS within a day: 11/11 5.06 V at 13:55, 4.68 V at 14:19) | "day" = the day mean (old)
ADC_NEAREST_MAX_H = 1.0           # [h] 1. the good tests within this of the test are used (weighted mean)
ADC_DRIFT_V_PER_H = 0.03          # [V per h] uncertainty added to such a neighbour per hour of distance (ASSUMED, not measured)
                                  # 2. none: the last good test BEFORE and the first AFTER it the same day bracket it (mean, unc >= half
                                  #    their difference); 3. only one side (test before the first / after the last estimate of the day:
                                  #    no extrapolation, a jump may have happened): ADC_VREF +/- ADC_FALLBACK_UNC_V
ADC_FALLBACK_UNC_V = 0.15         # [V] uncertainty given to ADC_VREF when it is used (spread of the estimates: 4.57-5.08 V)
ADC_REST_MARGIN_S = 0.5           # rest = t < -this before the first motor command
ADC_MIN_REST_SAMPLES = 50         # fewer rest samples -> no rest estimate
ADC_MAX_REST_SD_RPM = 10.0        # speed scatter at rest above this -> the rest is not trusted as 0 rpm
ADC_REST_ZERO_UNC_RPM = 3.0       # [rpm motor] how far the rest can be from the true 0 rpm (15/11: within +-3 rpm of the reversal zero)
ADC_REVERSAL_MAX_FREQ_HZ = 0.5    # reversal zero only for sines up to this frequency ...
ADC_REVERSAL_MAX_STEP_RPM = 25.0  # ... and if the speed moves less than this in one sample at the crossing (resolved)
ADC_REVERSAL_SYS_RPM = 1.0        # [rpm motor] systematic floor of the reversal zero (the current jump is not exactly at 0 rpm)
ADC_MIN_PWM_STEPS = 10            # sines below this amplitude in 8-bit PWM steps are staircases: no gain estimate
ADC_GAIN_MAX_FREQ_HZ = 0.25       # gain from sines only up to this frequency (the motor follows the command)
ADC_GAIN_MIN_RPM = 300.0          # gain from plateaus at least this far from rest [rpm motor]
ADC_GAIN_MIN_PLATEAU_S = 4.0      # plateau length needed (its second half is used)
ADC_GAIN_REL_UNC = 0.003          # relative systematic of a gain estimate (motor speed vs set value; 15/11 ramps: up vs down 0.07 %)
ADC_AGREE_SIGMA = 3.0             # two estimates of one test further apart than this many sigma -> flagged
ADC_RAMP_STEP_MIN_S = 0.8         # ramps / steps: every command lasting at least this long gives a point (its last 0.4 s) to the gain fit
ADC_CLIP_COUNTS = 5               # counts <= this or >= FS - this are clipped (speed output at 0 V or at the rail): not used
ADC_V0_ZERO_V = 0.1               # |AO1 offset| below this [V] = speed output 0 V at 0 rpm: rest and reversals carry no reference
                                  # information (and negative speeds are clipped), only the gain is used
# ---- does the motor FOLLOW the command? The gain estimate assumes it does (measured speed = commanded speed). Under a heavy load the
#      ESCON can hit its current limit: the speed amplitude / top level is then too small and the gain gives a Vref too HIGH.
#      Checks (each can be switched off with None): see _adc_follow_sine / _adc_follow_levels and the ADC CHECK block.
ADC_FOLLOW_CHECK = True           # run the checks below (False: every test assumed to follow, as in v6)
ADC_FOLLOW_MAX_LAG_DEG = 30.0     # sines: phase lag of the measured speed behind the command above this [deg] -> not following
                                  # (ESCON speed loop + AO1 averaging: a few deg at <= 0.25 Hz; also catches a time misalignment
                                  # of usb vs input log, so look at adc_speed_lag_deg before trusting / lowering it)
ADC_FOLLOW_MAX_A3_A1 = 0.05       # sines: 3rd harmonic / fundamental of the speed counts above this -> flattened / triangular speed
ADC_FOLLOW_I_LIMIT_A = None       # [A] current limit set in the ESCON (.edc / Studio); None = not checked. 99th percentile of |I|
ADC_FOLLOW_I_LIMIT_FRAC = 0.95    #     (decoded with ADC_VREF) >= this x the limit -> at the current limit
ADC_FOLLOW_MAX_CLIP_FRAC = 0.01   # fraction of A2 (current) counts clipped at 0 / FS above this -> current output saturated
ADC_FOLLOW_MAX_TOP_DEV = 0.02     # holds / ramps / steps (>= 3 levels): highest level below the line of the other levels by more than
                                  # this fraction of the speed span -> the top level is not reached
ADC_DROP_GAIN_IF_NOT_FOLLOWING = True   # True: the gain estimate of such a test is not used (kept in e.adc["gain_rejected"]). Only the GAIN
                                  # compares the speed with the command: the zero estimates (rest, reversal) stay valid, so the test
                                  # keeps its own value if it has a good zero (v10). Fallback (closest reliable test) only without one.

# ======================= 4. GEOMETRY (rheology conversion settings: CASCADES26_plots_v5.py) =======================================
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

# ======================= PIV / SHEAR BAND (chipiron_piv_shearband_v*.py) ==========================================================
PIV_VIDEO_TOKEN = "video"         # sub-folders of the day whose name contains this are searched (videos_fairphone, videos_redmi...)
PIV_FOLDER_SUFFIX = "_piv"        # <video stem>_piv = output folder of one video
PIV_RUN_SELECT = {}               # {("2026-11-15", "12-47-15"): "VID_20261115_124522"}: run used when a test has several PIV runs
PIV_GEAR_RATIO = 1183 / 18        # motor turns per blade turn (only for the check "displacement too large for the PIV settings")
PIV_EDGE_PX_TOL = 1.1             # warning if the vane edge moves more than this x the PIV velocity limit at peak speed
SHEAR_BAND_OPTIONS = ("threshold", "exp", "gauss", "plateau", "plateau_d0", "plateau_lambda", "best")   # definitions of the band width:
#   threshold       first d where Vn < DELTA_THRESHOLD of the PIV script (0.1)      = distance where 10 % of the edge speed is left
#   exp             lambda of A exp(-d / lambda)                                     |
#   gauss           w of exp(-(d / w)^2)                                             | distance over which the fit falls to 1/e:
#   plateau         d0 + lambda_p (plateau, then exponential)                        | these three (and "best") are comparable
#   best            exp, gauss or plateau, whichever fits best near the edge (best_fit of the PIV script)
#   plateau_d0, plateau_lambda     the two lengths of the plateau fit on their own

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

# ======================= 9. PLOT EXCLUSIONS (the other plotting settings are in CASCADES26_plots_v5.py) ============================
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
    lines = [l.strip().strip('"').strip("'").strip() for l in text.replace("", "").splitlines()]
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
    # videos (rows of LOG_videos.xlsx, see attach_videos)
    videos: list = field(default_factory=list, repr=False)             # [dict(camera, fixed, drift, calibration, path, ...)]
    video_calibration: list = field(default_factory=list, repr=False)  # ruler (REF DISTANCE) videos of the same day
    # PIV / shear band (see attach_piv); the vector fields are read by piv_field / piv_u, piv_v...
    piv: Any = field(default=None, repr=False)                         # run used: dict(folder, video, result, params, profile, timeseries...)
    piv_runs: list = field(default_factory=list, repr=False)           # every PIV run of the test
    shear_band: dict = field(default_factory=dict, repr=False)         # {option: dict(mm, unc_mm, lower_bound)}
    shear_band_day: dict = field(default_factory=dict, repr=False)     # {option: dict(mm, unc_mm, scatter_mm, n, tests)}, day median
    # reference logic
    is_reference: bool = False                           # test of a REFERENCE_DAYS day
    ref_type: Any = None                                 # empty_ref / ninja_ref / saltwater_ref for reference tests
    test_key: Any = None                                 # text signature of the INPUT (same key = same protocol)
    ref_available: dict = field(default_factory=dict, repr=False)   # {ref_type: [matching reference Experiments]}
    phi: Any = None                                      # ice solid fraction of the sample (dict, see attach_phi) or None
    # ADC check (see adc_check): effective ADC reference of this test and ADC count of its true 0 rpm
    adc: dict = field(default_factory=dict, repr=False)  # every estimate (zero_rest, zero_reversal, gain), flags, V0 / k of the .edc
    adc_vref_eff: Any = None                             # effective ADC reference [V] to decode this test
    adc_vref_eff_unc: Any = None                         # its uncertainty [V]
    adc_vref_source: Any = None                          # "test (zero_rest+gain...)" | "nearest (n tests, closest x min)" | "day (n tests)" | "default (...)"
    omega_zero_count: Any = None                         # A1 ADC count of the true 0 rpm (reversal of a sine, else the rest)
    omega_zero_source: Any = None                        # "reversal" | "rest"
    omega_zero_unc_rpm: Any = None                       # uncertainty of that zero [rpm motor]
    adc_motor_follows: Any = None                        # True | False (motor did NOT follow the command, see ADC_FOLLOW_*) | None (not checked)
    adc_vref_fallback: Any = None                        # only if adc_motor_follows is False: Vref of the CLOSEST RELIABLE test of the
    adc_vref_fallback_unc: Any = None                    #   same day (good own value, motor following), unc grown by ADC_DRIFT_V_PER_H
    adc_vref_fallback_source: Any = None                 #   "closest reliable HH-MM-SS (x min)"; None if no reliable test that day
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
        if TEMP_WINDOW_SOURCE == "log":
            return self.log_window or self.usb_window
        return self.usb_window if self.usb_duration_s else (self.log_window or self.usb_window)   # usb_window is never empty

    def info(self):
        d = {k: getattr(self, k) for k in FLAT_FIELDS}
        d.update(has_usb=self.usb_file is not None, n_usb_parts=len(self.usb_files), has_input_log=self.inputs is not None,
                 has_temperature=self.temp_df is not None, temp_match=self.temp_match, temp_status=self.temp_status,
                 temp_file=self.temp_file.name if self.temp_file is not None else None, temp_offset_s=self.temp_offset_s,
                 temp_offset_source=self.temp_offset_source, temp_xcorr_r=self.temp_xcorr_r,
                 n_grain_images=len(self.grain_images), n_height_images=len(self.height_images),
                 has_image_results=self.image_results is not None, n_issues=len(self.issues),
                 n_videos=len(self.videos), video_cameras=",".join(str(v["camera"] or "?") for v in self.videos) or None,
                 video_fixed=any(v["fixed"] == "yes" for v in self.videos),
                 video_files="; ".join(v["path"] for v in self.videos) or None,
                 refs_available=",".join(k for k, v in self.ref_available.items() if v))
        p = self.phi or {}
        d.update(phi_s=p.get("phi_s"), phi_s_unc=p.get("phi_s_unc"), phi_method=p.get("method"), phi_air_mode=p.get("air_mode"),
                 phi_sample=(f"{p['station']} {p['sample_date']} {p['sample_time']}" if p else None), phi_gap_h=p.get("gap_h"),
                 phi_iteration=p.get("matched_iteration"), phi_n_iterations=len(p.get("iterations", {})) if p else 0)
        d.update(adc_vref_eff=getattr(self, "adc_vref_eff", None), adc_vref_eff_unc=getattr(self, "adc_vref_eff_unc", None),
                 adc_vref_source=getattr(self, "adc_vref_source", None), omega_zero_source=getattr(self, "omega_zero_source", None),
                 adc_motor_follows=getattr(self, "adc_motor_follows", None), adc_vref_fallback=getattr(self, "adc_vref_fallback", None))
        r = getattr(self, "piv", None)
        d.update(has_piv=bool(r), piv_video=r["video"] if r else None, piv_status=r["result"].get("status") if r else None)
        for k, x in (getattr(self, "shear_band", None) or {}).items():
            d[f"shear_band_{k}_mm"], d[f"shear_band_{k}_unc_mm"] = x["mm"], x["unc_mm"]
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

    # ---- PIV fields (lazy, see attach_piv)
    def piv_field(self, name, run=0, grid=False):
        """Array `name` of piv_fields.npz of the test: u, v, vtheta, vr [mm/s], peak_ratio, corr, outlier (n_pairs x n_vectors);
        x_mm, y_mm, x_px, y_px, d_mm, masked (n_vectors); t_test_s, t_video_s, frame (n_pairs); grid_shape. None if the test has no PIV.
        grid=True: per-vector dimension reshaped to the (rows, cols) of the vector grid. run: 0 = e.piv, 1, 2... = the other e.piv_runs.
        Only this array is read; it stays in memory (e.piv_clear() frees it) and is never written in the saved expedition."""
        runs = getattr(self, "piv_runs", None) or []
        if run >= len(runs):
            return None
        r = runs[run]
        for nm in {name, "grid_shape"} if grid else {name}:
            if ("piv", run, nm) in self._cache:
                continue
            folder = Path(r["folder"])
            tried = [folder / "piv_fields.npz", ROOT_FOLDER / self.date / r["video_folder"] / re.split(r"[\\/]", str(folder))[-1] / "piv_fields.npz"]
            p = next((q for q in tried if q.is_file()), None)
            if p is None:
                raise FileNotFoundError(f"{self.date} {self.time}: piv_fields.npz not found ({' or '.join(map(str, tried))})")
            with np.load(p) as z:
                if nm not in z.files:
                    raise KeyError(f"{p.name} has no '{nm}' (available: {', '.join(z.files)})")
                self._cache[("piv", run, nm)] = z[nm]
        a = self._cache[("piv", run, name)]
        if grid:
            shp = tuple(int(n) for n in self._cache[("piv", run, "grid_shape")])
            a = a.reshape(a.shape[:-1] + shp)
        return a

    def piv_clear(self):
        """Free the PIV arrays read by this test."""
        self._cache = {k: v for k, v in self._cache.items() if not (isinstance(k, tuple) and k and k[0] == "piv")}

    piv_u = property(lambda self: self.piv_field("u"), doc="u(t, vector) [mm/s], x to the right of the image")
    piv_v = property(lambda self: self.piv_field("v"), doc="v(t, vector) [mm/s], y UP")
    piv_vtheta = property(lambda self: self.piv_field("vtheta"), doc="tangential velocity [mm/s], > 0 counter-clockwise on screen")
    piv_vr = property(lambda self: self.piv_field("vr"), doc="radial velocity [mm/s], > 0 away from the vane centre")
    piv_t = property(lambda self: self.piv_field("t_test_s"), doc="time of each pair [s], 0 = start of the test")
    piv_x = property(lambda self: self.piv_field("x_mm"), doc="x of each vector [mm]")
    piv_y = property(lambda self: self.piv_field("y_mm"), doc="y of each vector [mm], y UP")
    piv_d = property(lambda self: self.piv_field("d_mm"), doc="distance of each vector from the vane edge [mm]")
    piv_corr = property(lambda self: self.piv_field("corr"), doc="correlation peak (t, vector)")
    piv_params = property(lambda self: (getattr(self, "piv", None) or {}).get("params"), doc="whole piv_params.json, or None")
    piv_result = property(lambda self: (getattr(self, "piv", None) or {}).get("result"), doc="whole shear_band_result.csv row, or None")
    piv_profile = property(lambda self: (getattr(self, "piv", None) or {}).get("profile"), doc="shear_band_profile.csv (DataFrame), or None")
    piv_timeseries = property(lambda self: (getattr(self, "piv", None) or {}).get("timeseries"), doc="uv_timeseries.csv (DataFrame), or None")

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
    attach_videos(exps.ref_pool, verbose=verbose)          # videos of LOG_videos.xlsx (VIDEO_LOG)
    try:
        attach_piv(exps.ref_pool, verbose=verbose)         # PIV / shear band of <day>/*video*/*_piv
    except Exception as exc:
        rep.warn("piv", f"PIV results not attached ({type(exc).__name__}: {exc})")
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
        if t0 is None or not r.ok or c[:1] not in ("c", "o", "r") or n.startswith("rest") or "rest" in n.split(" ")[:2] \
                or n in SETUP_NOTES:                     # '0 rpm before start' is not the test (matters without .edc)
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
    mode = next((str(r.command).strip() for r in log.itertuples(index=False) if str(r.note).strip() == "arduino mode"), None)
    rest = e.cfg.rest_duty if e.cfg is not None else (                  # same rule as describe_test / _drive_profile
        (10.0 if mode == "mc" else 50.0) if mode is not None else (50.0 if any(c[0] in "or" for _, c, _ in rows) else 10.0))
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
                           and r["value"] is not None and np.isfinite(r["value"])), key=lambda r: r["sample"])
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
                truth[key] = (float(r["Value"] or "nan"), float(r["Uncertainty"] or "nan"),   # pandas writes NaN as ""
                              r["Used_in_Chipiron"].strip().lower())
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
            def _same(a, b):                             # NaN == NaN / None counts as the same
                if a is None or b is None or not np.isfinite(a) or not np.isfinite(b):
                    return (a is None or not np.isfinite(a)) and (b is None or not np.isfinite(b))
                return abs(a - b) <= 1e-9 * max(1, abs(a))
            if not _same(t[0], r["value"]) or not _same(t[1], r["unc"]):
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


# ---------------------------------------------------------------- videos (LOG_videos.xlsx, matched and checked by hand)
def _vlog_day(v):
    """'day' cell -> 'YYYY-MM-DD' (a datetime cell whose day / month Excel swapped, e.g. 2026-03-11 for 03/11, is put back)."""
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return None
    if isinstance(v, (datetime, pd.Timestamp)):
        v = pd.Timestamp(v)
        return f"{v.year:04d}-{v.day:02d}-{v.month:02d}" if (v.month != 11 and v.day == 11) else v.strftime("%Y-%m-%d")
    try:
        return pd.to_datetime(str(v).strip(), dayfirst=True).strftime("%Y-%m-%d")
    except Exception:
        return None


def _vlog_time(v):
    """'time' cell -> 'HH-MM-SS' (test folder name), or the text itself ('REF DISTANCE'), or None."""
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return None
    if hasattr(v, "strftime"):
        return v.strftime("%H-%M-%S")
    m = re.match(r"^\s*(\d{1,2})[:h-](\d{2})[:-](\d{2})\s*$", str(v))
    return f"{int(m[1]):02d}-{m[2]}-{m[3]}" if m else str(v).strip()


def attach_videos(tests, path=None, verbose=True):
    """Set e.videos and e.video_calibration for every test from LOG_videos.xlsx (VIDEO_LOG, read only, first sheet):
      e.videos            = the rows whose day and time are the test's (date, HH-MM-SS folder): one dict per video,
                            dict(camera, fixed, drift, calibration, path, kind, duration_s, fps, day, time)
      e.video_calibration = the ruler videos of the same day (time 'REF DISTANCE', or calibration 'yes' without a test time)
    Rows whose day and time match no loaded test are listed. Returns the log as a DataFrame (or None)."""
    path = Path(path or VIDEO_LOG)
    done = {id(e): e for e in tests}
    for e in done.values():
        e.videos, e.video_calibration = [], []
    if not path.is_file():
        print(f"!!! videos: {path} not found (VIDEO_LOG): tests get no video")
        return None
    df = pd.read_excel(path, sheet_name=0, dtype=object)
    df.columns = [str(c).strip().lower() for c in df.columns]
    g = lambda r, k: None if r.get(k) is None or (isinstance(r.get(k), float) and np.isnan(r.get(k))) else r.get(k)
    yes = lambda v: str(v or "").strip().lower() in ("yes", "y", "oui", "true", "1")
    by_test, calib, n, bad = {}, {}, 0, []
    for i, r in enumerate(df.to_dict("records"), 2):
        day, t = _vlog_day(g(r, "day")), _vlog_time(g(r, "time"))
        if day is None and g(r, "cam file or folder") is None:
            continue                                      # empty row
        if day is None or g(r, "cam file or folder") is None:
            bad.append(f"row {i}: day '{g(r, 'day')}', file '{g(r, 'cam file or folder')}' (day or file missing: ignored)")
            continue
        fixed = str(g(r, "fixed cam") or "").strip().lower() or None
        v = dict(day=day, time=t, camera=g(r, "camera"), fixed=fixed, drift=yes(g(r, "use for drift estimation")),
                 calibration=yes(g(r, "calibration")) or (t is not None and not TIME_RE.match(t)),
                 path=str(g(r, "cam file or folder")).strip(), kind=g(r, "video kind"), duration_s=_f(g(r, "duration s")),
                 fps=_f(g(r, "fps")), row=i)
        n += 1
        if t is not None and TIME_RE.match(t):
            by_test.setdefault((day, t), []).append(v)
        else:
            calib.setdefault(day, []).append(v)
    n_ok = 0
    for e in done.values():
        e.videos = by_test.pop((e.date, e.time), [])
        e.video_calibration = list(calib.get(e.date, []))
        n_ok += bool(e.videos)
    if verbose:
        print(f"[videos] {path.name}: {n} video row(s); videos attached to {n_ok} / {len(done)} test(s), "
              f"{sum(len(x) for x in calib.values())} calibration (ruler) video(s) on {len(calib)} day(s)")
        for (d, t), vs in sorted(by_test.items()):
            print(f"   ! video row(s) {', '.join(str(v['row']) for v in vs)} ({d} {t}): no loaded test with that day and time")
        for b in bad:
            print(f"   ! {b}")
    return df


def _video_cols(e):
    """Video columns of one test for the metadata matching csv (file paths included)."""
    vs = getattr(e, "videos", None) or []
    cal = getattr(e, "video_calibration", None) or []
    return dict(video_matched=bool(vs), video_n=len(vs), video_cameras="; ".join(str(v["camera"]) for v in vs) or None,
                video_fixed="; ".join(str(v["fixed"]) for v in vs) or None,
                video_drift="; ".join("yes" if v["drift"] else "no" for v in vs) or None,
                video_duration_s="; ".join("?" if v["duration_s"] is None else f"{v['duration_s']:.1f}" for v in vs) or None,
                video_paths="; ".join(v["path"] for v in vs) or None,
                video_calibration_paths="; ".join(v["path"] for v in cal) or None)


# ---------------------------------------------------------------- PIV / shear band (chipiron_piv_shearband_v*.py)
def _finite(x):
    """float(x) if it is a finite number, else None (csv cells: nan, '', None)."""
    x = _f(x)
    return x if x is not None and np.isfinite(x) else None


def _truthy(v):
    """True / 'True' / 1 of a csv cell (nan and '' -> False)."""
    return str(v).strip().lower() in ("true", "1", "1.0")


def _shear_band_widths(res):
    """{option: dict(mm, unc_mm, lower_bound)} for every option of SHEAR_BAND_OPTIONS available in one shear_band_result.csv row.
    The uncertainties are those of the PIV script (fit (+) scale (+) vane edge). For 'plateau' = d0 + lambda_p the scale error is
    common to the two lengths (added linearly) and the rest in quadrature (the fit correlation between them is not saved)."""
    if str(res.get("status")) != "ok":
        return {}
    v = lambda k: _finite(res.get(k))
    out = {}
    for opt, col in (("threshold", "delta"), ("exp", "lambda"), ("gauss", "gauss_w"), ("plateau_d0", "plat_d0"),
                     ("plateau_lambda", "plat_lambda")):
        x = v(f"{col}_mm")
        if x is not None and x > 0:
            out[opt] = dict(mm=x, unc_mm=v(f"{col}_unc_mm"), lower_bound=opt == "threshold" and _truthy(res.get("delta_is_lower_bound")))
    d0, lp = v("plat_d0_mm"), v("plat_lambda_mm")
    if d0 is not None and lp is not None and d0 + lp > 0:
        rel = v("scale_rel_unc") or 0.0
        own = [max((v(k) or 0.0) ** 2 - (x * rel) ** 2, 0.0) for k, x in (("plat_d0_unc_mm", d0), ("plat_lambda_unc_mm", lp))]
        out["plateau"] = dict(mm=d0 + lp, unc_mm=float(np.sqrt(sum(own) + ((d0 + lp) * rel) ** 2)), lower_bound=False)
    best = {"exp": "exp", "gauss": "gauss", "plat": "plateau"}.get(str(res.get("best_fit")))
    if best in out:
        out["best"] = dict(out[best], model=best)
    return out


def _piv_warnings(e, res, prm):
    """Things to check on one PIV run (text list): displacement too large for the PIV settings, lower bound, status."""
    w = []
    p, ve = prm.get("piv") or {}, prm.get("vane_edge") or {}
    amp, fps, R_px, dt = _finite(e.amp_rpm), _finite(prm.get("fps")), _finite(ve.get("R_px")), _finite(p.get("DT_FRAMES"))
    win = p.get("PASS_WINDOWS")
    if amp and fps and R_px and dt and win and p.get("DIC_METHOD") == "pivlab":
        px = amp / PIV_GEAR_RATIO * 2 * np.pi / 60 * R_px / fps * dt * (_finite(prm.get("downscale")) or 1.0)
        lim = (_finite(p.get("VEL_LIMIT_FRAC_W")) or np.inf) * win[-1]
        if px > PIV_EDGE_PX_TOL * lim:
            w.append(f"vane edge moves {px:.0f} px per pair at peak speed > velocity limit {lim:g} px (DT_FRAMES {dt:g}): edge speed "
                     "underestimated, delta biased -> redo the PIV")
    if str(res.get("status")) != "ok":
        w.append(f"no shear band: {res.get('status')}")
    elif _truthy(res.get("delta_is_lower_bound")):
        w.append("threshold delta is a LOWER BOUND (band not fully inside the ROI)")
    return w


def scan_piv(day_dir):
    """Every PIV output folder <day>/*video*/<video>_piv holding a shear_band_result.csv or a piv_params.json -> list of dicts."""
    runs = []
    if not Path(day_dir).is_dir():
        return runs
    for vd in sorted(p for p in Path(day_dir).iterdir() if p.is_dir() and PIV_VIDEO_TOKEN.lower() in p.name.lower()):
        for d in sorted(p for p in vd.iterdir() if p.is_dir() and p.name.endswith(PIV_FOLDER_SUFFIX)):
            fr, fp = d / "shear_band_result.csv", d / "piv_params.json"
            if not (fr.is_file() or fp.is_file()):
                continue
            run = dict(folder=d, day=Path(day_dir).name, video_folder=vd.name, video=None, result={}, params={}, profile=None,
                       timeseries=None, files={f.name: f for f in sorted(d.iterdir()) if f.is_file()}, errors=[])
            try:
                if fr.is_file():
                    run["result"] = pd.read_csv(fr).iloc[0].to_dict()
            except Exception as exc:
                run["errors"].append(f"shear_band_result.csv unreadable ({exc})")
            try:
                if fp.is_file():
                    run["params"] = json.loads(fp.read_text(encoding="utf-8"))
            except Exception as exc:
                run["errors"].append(f"piv_params.json unreadable ({exc})")
            for key, name in (("profile", "shear_band_profile.csv"), ("timeseries", "uv_timeseries.csv")):
                try:
                    if (d / name).is_file():
                        run[key] = pd.read_csv(d / name)
                except Exception as exc:
                    run["errors"].append(f"{name} unreadable ({exc})")
            t = run["params"].get("test") or {}
            name = run["result"].get("video") or t.get("video")
            run["video"] = name if isinstance(name, str) else d.name[: -len(PIV_FOLDER_SUFFIX)]
            tt = run["result"].get("test_time")
            run["test_time"] = _vlog_time(tt if isinstance(tt, str) and tt.strip() else t.get("test_time") or None)
            runs.append(run)
    return runs


def attach_piv(tests, verbose=True):
    """Link every PIV / shear-band output (chipiron_piv_shearband_v*.py) to its test. For each day of the tests, every
    <day>/*video*/<video>_piv folder is read and matched by the test time saved in it (day + test_time; if absent, by the video file
    name in e.videos). Sets for every test:
      e.piv_runs        every PIV run of the test (one per video), each a dict: folder, video, video_folder, result (ALL the columns of
                        shear_band_result.csv), params (ALL of piv_params.json), profile and timeseries (DataFrames), widths, warnings, files
      e.piv             the run used (PIV_RUN_SELECT, else status ok first, then the smallest delta uncertainty), or None
      e.shear_band      {option: dict(mm, unc_mm, lower_bound)} of that run, options in SHEAR_BAND_OPTIONS
      e.shear_band_day  {option: dict(mm, unc_mm, scatter_mm, n, tests)}: MEDIAN over the tests of the same day (see _shear_band_day)
    The vector fields stay in piv_fields.npz (hundreds of MB): read when asked for by e.piv_u, e.piv_v... Returns the list of runs."""
    pool = sorted({id(e): e for e in tests}.values(), key=lambda e: (e.date, e.time))
    for e in pool:
        e.piv, e.piv_runs, e.shear_band, e.shear_band_day = None, [], {}, {}
        e._cache = {k: v for k, v in e._cache.items() if not (isinstance(k, tuple) and k and k[0] == "piv")}
        e.issues = [x for x in e.issues if not x.startswith("PIV ")]
    runs, lost = [], []
    for day_dir in sorted({Path(e.folder).parent for e in pool}):
        of_day = [e for e in pool if Path(e.folder).parent == day_dir]
        for run in scan_piv(day_dir):
            runs.append(run)
            by_log = [e for e in of_day if any(re.split(r"[\\/]", v["path"])[-1].lower() == run["video"].lower() for v in e.videos or [])]
            hit = [e for e in of_day if e.time == run["test_time"]] if run["test_time"] else by_log
            if len(hit) != 1:
                lost.append(f"{day_dir.name}/{run['video_folder']}/{run['folder'].name}: "
                            + (f"test time {run['test_time']} is no loaded test" if run["test_time"] else "no test time saved, and video not in the log"
                               if not hit else "several tests for this video"))
                continue
            e = hit[0]
            run["widths"] = _shear_band_widths(run["result"])
            run["warnings"] = run["errors"] + _piv_warnings(e, run["result"], run["params"])
            if by_log and e not in by_log:
                run["warnings"].append(f"LOG_videos gives {run['video']} to {', '.join(x.time for x in by_log)}, the PIV was run for {e.time}")
            e.piv_runs.append(run)
    for e in pool:
        if not e.piv_runs:
            continue
        want = PIV_RUN_SELECT.get((e.date, e.time))
        rank = lambda r: (not (want and want in r["video"]), str(r["result"].get("status")) != "ok",
                          _finite(r["result"].get("delta_unc_mm")) or np.inf, r["video"])
        e.piv_runs.sort(key=rank)
        e.piv = e.piv_runs[0]
        e.shear_band = e.piv["widths"]
        e.issues += [f"PIV {e.piv['video']}: {x}" for x in e.piv["warnings"]]
    for d in sorted({e.date for e in pool}):
        same = [e for e in pool if e.date == d]
        med = _shear_band_day(same)
        for e in same:
            e.shear_band_day = med
    if verbose:
        n = sum(bool(e.piv) for e in pool)
        print(f"[piv] {len(runs)} PIV folder(s); attached to {n} test(s), {sum(bool(e.shear_band) for e in pool)} with a shear band")
        for e in pool:
            if e.piv:
                s = " | ".join(f"{k} {x['mm']:.1f} +/- {x['unc_mm'] or np.nan:.1f}{' (lower bound)' if x['lower_bound'] else ''}"
                               for k, x in e.shear_band.items() if k in ("threshold", "exp", "gauss", "plateau"))
                print(f"   {e.date} {e.time} {e.params_str():<44} {e.piv['video']}" + (f" (+{len(e.piv_runs) - 1} other run(s))" if len(e.piv_runs) > 1
                      else "") + f": {s + ' mm' if s else 'no shear band'}")
                for x in e.piv["warnings"]:
                    print(f"      ! {x}")
        for d, med in sorted({e.date: e.shear_band_day for e in pool if e.shear_band_day}.items()):
            print(f"   {d} DAY MEDIAN: " + " | ".join(f"{k} {x['mm']:.1f} +/- {x['unc_mm']:.1f} (n = {x['n']})" for k, x in med.items()) + " mm")
        for x in lost:
            print(f"   ! not linked: {x}")
    return runs


def _shear_band_day(tests):
    """{option: dict(mm, unc_mm, scatter_mm, n, tests)}: median width over the tests of one day (one value per test: its e.shear_band;
    lower bounds and the tests excluded in Exceptions.xlsx left out).
    unc_mm = what one UNMEASURED test of that day can deviate by: scatter between the tests (1.4826 x MAD, std if fewer than 4 tests)
    (+) median uncertainty of one value. NOT the standard error of the median: the day median replaces a value never measured."""
    out = {}
    for opt in SHEAR_BAND_OPTIONS:
        v = [(e, e.shear_band[opt]) for e in tests if opt in (e.shear_band or {}) and not e.shear_band[opt]["lower_bound"]
             and not excluded_from_plots(e)]
        if not v:
            continue
        x = np.array([w["mm"] for _, w in v])
        u = np.array([w["unc_mm"] if w["unc_mm"] is not None else np.nan for _, w in v], float)
        med = float(np.median(x))
        sc = 0.0 if len(x) < 2 else float(np.std(x, ddof=1)) if len(x) < 4 else float(1.4826 * np.median(np.abs(x - med)))
        um = float(np.nanmedian(u)) if np.isfinite(u).any() else 0.0
        out[opt] = dict(mm=med, unc_mm=float(np.hypot(sc, um)), scatter_mm=sc, n=len(x), tests=[e.time for e, _ in v])
    return out


def _piv_cols(e):
    """PIV columns of one test for the metadata matching csv: piv_<every column of shear_band_result.csv>, piv_param_<every PIV and
    shear-band parameter of piv_params.json>, shear_band_day_<option>_mm (+ _unc_mm, _n)."""
    r = getattr(e, "piv", None)
    out = dict(piv_matched=bool(r), piv_n_runs=len(getattr(e, "piv_runs", None) or []))
    if r:
        out.update(piv_folder=str(r["folder"]), piv_video=r["video"], piv_warnings=" | ".join(r["warnings"]) or None)
        skip = {"day", "video", "video_folder", "out_folder", "test_time", "test_type", "test_input"}
        out.update({f"piv_{k}": v for k, v in r["result"].items() if k not in skip})
        for blk in ("piv", "shear_band"):
            out.update({f"piv_param_{k}": str(v) if isinstance(v, (list, dict)) else v for k, v in (r["params"].get(blk) or {}).items()})
        w = e.shear_band.get("plateau")
        out.update(piv_plateau_width_mm=w["mm"] if w else None, piv_plateau_width_unc_mm=w["unc_mm"] if w else None)
    for opt, x in (getattr(e, "shear_band_day", None) or {}).items():
        out.update({f"shear_band_day_{opt}_mm": x["mm"], f"shear_band_day_{opt}_unc_mm": x["unc_mm"], f"shear_band_day_{opt}_n": x["n"]})
    return out


# ---------------------------------------------------------------- OVERVIEW: what each test has / lacks
TICK, NA = "✓", "n/a"
CHECK_ITEMS = ("usb", "usb_decodable", "input_log", "test_type_known", "edc", "day_metadata", "medium_known", "station_known", "geometry",
               "reference",
               "phi", "grain_size", "sampling_height", "temperature", "video", "video_fixed", "calibration_video",
               "shear_band")
ICE_MEDIA = ("frazil", "labgrown_frazil")             # media for which phi, grain size and sampling height make sense


def metadata_checklist(e, check_decode=True):
    """{item: True (attached) | False (missing) | None (does not apply to this test)} for one test. Items, in order:
    usb, usb_decodable, input_log, test_type_known, edc, day_metadata, medium_known, station_known, geometry, reference, phi, grain_size,
    sampling_height, temperature, video, video_fixed, calibration_video, shear_band (n/a without video or PIV)."""
    ice = e.medium in ICE_MEDIA
    ic = getattr(e, "ice_char", None) or {}
    vs = getattr(e, "videos", None) or []
    dec = None
    if e.usb_file is not None:
        dec = usb_usable(e)[0] if (check_decode or ("usb_usable",) in e._cache) else None
    return {
        "usb": e.usb_file is not None,
        "usb_decodable": dec if e.usb_file is not None else False,
        "input_log": e.inputs is not None,
        "test_type_known": e.test_type not in ("unknown",),
        "edc": e.cfg is not None,
        "day_metadata": bool(e.meta),
        "medium_known": e.medium != "unknown",
        "station_known": bool(e.station) if e.medium in STATION_MEDIA else None,
        "geometry": all(getattr(e, k) is not None for k in GEOM_FIELDS),
        "reference": None if (e.is_reference or e.test_type in ("unknown", "rest")) else any(e.ref_available.values()),
        "phi": bool(e.phi) if ice else None,
        "grain_size": (e.grain_crystals_mm is not None or e.grain_flocs_mm is not None) if ice else None,
        "sampling_height": (e.sampling_height_mm is not None) if ice else None,
        "temperature": e.temp_df is not None,
        "video": bool(vs),
        "video_fixed": any(v["fixed"] == "yes" for v in vs) if vs else None,
        "calibration_video": (bool(getattr(e, "video_calibration", None)) or any(v["calibration"] for v in vs)) if vs else None,
        "shear_band": bool(getattr(e, "shear_band", None)) if (vs or getattr(e, "piv", None)) else None,
    }


def metadata_overview(exps, include_reference_pool=True, check_decode=True):
    """DataFrame, one row per test: identity + one column per item of metadata_checklist (TICK = attached, '' = missing,
    'n/a' = does not apply) + n_ok, n_applicable, score (n_ok / n_applicable) and 'missing' (names of the missing items)."""
    pool = exps.ref_pool if (include_reference_pool and getattr(exps, "ref_pool", None) is not None) else exps
    rows = []
    for e in sorted({id(x): x for x in pool}.values(), key=lambda x: (x.date, x.time)):
        ck = metadata_checklist(e, check_decode)
        app = {k: v for k, v in ck.items() if v is not None}
        r = dict(date=e.date, time=e.time, station=e.station, medium=e.medium, test_type=e.test_type, test_input=e.params_str() or None,
                 is_reference=e.is_reference, ref_type=e.ref_type, excluded=TICK if excluded_from_plots(e) else "")
        r.update({k: (NA if v is None else TICK if v else "") for k, v in ck.items()})
        r.update(n_ok=sum(app.values()), n_applicable=len(app), score=round(sum(app.values()) / len(app), 2) if app else None,
                 missing=", ".join(k for k, v in app.items() if not v) or None)
        rows.append(r)
    return pd.DataFrame(rows)


def write_overview_xlsx(df, path):
    """The overview as an Excel file Excel cannot misread: date and time written as TEXT (a csv opened in Excel turns '09-17-26'
    into 17/09/2026), ticks green, missing red, n/a grey, header frozen, filters on every column, score coloured."""
    from openpyxl import Workbook
    from openpyxl.styles import Alignment, Font, PatternFill
    from openpyxl.utils import get_column_letter
    fill = {TICK: PatternFill("solid", fgColor="C6EFCE"), "": PatternFill("solid", fgColor="FFC7CE"),
            NA: PatternFill("solid", fgColor="EDEDED")}
    wb = Workbook()
    ws = wb.active
    ws.title = "overview"
    cols = list(df.columns)
    ws.append(cols)
    for c in ws[1]:
        c.font = Font(bold=True)
        c.alignment = Alignment(text_rotation=90 if c.value in CHECK_ITEMS or c.value == "excluded" else 0, horizontal="center")
    for row in df.itertuples(index=False):
        ws.append([None if (isinstance(v, float) and np.isnan(v)) else v for v in row])
    for j, name in enumerate(cols, 1):
        letter = get_column_letter(j)
        if name in ("date", "time", "station"):
            for (c,) in ws.iter_rows(min_row=2, min_col=j, max_col=j):
                c.value = None if c.value is None else str(c.value)
                c.number_format = "@"                          # text: never converted to a date
        if name in CHECK_ITEMS:
            for (c,) in ws.iter_rows(min_row=2, min_col=j, max_col=j):
                v = "" if c.value is None else c.value
                c.fill, c.alignment = fill.get(v, PatternFill()), Alignment(horizontal="center")
            ws.column_dimensions[letter].width = 4.5
        elif name == "score":
            for (c,) in ws.iter_rows(min_row=2, min_col=j, max_col=j):
                if isinstance(c.value, (int, float)):
                    c.fill = PatternFill("solid", fgColor="C6EFCE" if c.value >= 0.9 else "FFEB9C" if c.value >= 0.75 else "FFC7CE")
                    c.number_format = "0.00"
        else:
            ws.column_dimensions[letter].width = {"date": 11, "time": 9, "station": 8, "medium": 15, "test_type": 13,
                                                  "test_input": 44, "missing": 60}.get(name, 9)
    ws.freeze_panes = "C2"
    ws.auto_filter.ref = ws.dimensions
    ws.row_dimensions[1].height = 95
    wb.save(path)
    return path


def save_metadata_overview(exps, folder=None, check_decode=True, worst=20):
    """Save test_metadata_overview_<date-time>.csv (metadata_overview, never overwritten) in OVERVIEW_CSV_FOLDER (default
    PHI_MATCH_CSV_FOLDER) and print: how many tests have each item, then the `worst` least characterised tests. Returns (path, df)."""
    df = metadata_overview(exps, check_decode=check_decode)
    items = [c for c in CHECK_ITEMS if c in df.columns]
    if df.empty:
        print("[overview] no test")
        return None, df
    out = Path(folder or OVERVIEW_CSV_FOLDER or PHI_MATCH_CSV_FOLDER)
    path = None
    try:
        out.mkdir(parents=True, exist_ok=True)
        path = out / f"test_metadata_overview_{datetime.now():%Y%m%d-%H%M%S}.csv"
        df.to_csv(path, index=False, encoding="utf-8-sig")     # utf-8-sig: Excel shows the ticks
        write_overview_xlsx(df, path.with_suffix(".xlsx"))      # open THIS one in Excel (the csv times become dates there)
    except OSError as exc:
        print(f"!!! could not save the overview csv / xlsx ({exc})")
    print("\n" + "=" * 110)
    print(f"METADATA OVERVIEW: {len(df)} test(s)" + (f" -> {path}" if path else ""))
    print("=" * 110)
    for c in items:
        n_app = int((df[c] != NA).sum())
        print(f"  {c:<18} {int((df[c] == TICK).sum()):>4} / {n_app:<4} test(s)" + (f"   ({len(df) - n_app} n/a)" if n_app < len(df) else ""))
    print(f"\n  per day (mean score = fraction of the applicable items attached):")
    for d, g in df.groupby("date"):
        print(f"    {d}: {len(g):>3} test(s), mean score {g['score'].mean():.2f}, "
              f"video {int((g['video'] == TICK).sum())}, phi {int((g['phi'] == TICK).sum())}/{int((g['phi'] != NA).sum())}, "
              f"temperature {int((g['temperature'] == TICK).sum())}")
    low = df.sort_values(["score", "date", "time"]).head(worst)
    print(f"\n  the {len(low)} least characterised test(s):")
    for r in low.itertuples(index=False):
        print(f"    {r.date} {r.time} {r.medium:<15} {r.test_type:<13} score {r.score:.2f}  missing: {r.missing}")
    return path, df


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
                                               location of each probe), and the videos (video_* columns, see _video_cols:
                                               cameras, fixed cam, drift, duration, FILE PATHS, ruler videos of the day), the PIV /
                                               shear band (piv_* columns, see _piv_cols: results AND parameters), and the
                                               ADC check (adc_* and omega_zero_* columns, see _adc_cols: effective ADC reference
                                               used to decode the test, its uncertainty and source, every estimate).
                                               row_type = 'test'.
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
        r.update(_video_cols(e))
        r.update(_piv_cols(e))
        r.update(_adc_cols(e))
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
          f"{sum(1 for r in rows if r['row_type'] == 'test' and r.get('video_matched'))} with video, "
          f"{sum(1 for r in rows if r['row_type'] == 'test' and r.get('piv_matched'))} with PIV, "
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
        m = int(float(r.Method)) if str(r.Method).strip() else None      # empty cells: no crash
        d[(r.Salinity_Mode.strip(), r.Air_Mode.strip(), m)] = (float(r.Value or "nan"), float(r.Uncertainty or "nan"))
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
                if t is None or r["value"] is None or abs(t[0] - r["value"]) > 1e-12:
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
    skip = {"meta", "ref_available", "phi", "issues", "adc", "piv", "piv_runs", "shear_band", "shear_band_day"}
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
        L.append(f"    HEADLINE: characterization {p['matched_iteration']}/{p['n_iterations']}: phi_s = {unc(p['phi_s'])} +/- {unc(p['phi_s_unc'])}   "
                 f"[M{p['method']}, air {p['air_mode']}, salinity {p['salinity_mode']}]   ({len(p['iterations'])} linked: {sorted(p['iterations'])})")
        for k, ent in p["iterations"].items():
            L.append(f"    characterization {k}/{ent['n_iterations']}: sample {ent['station']} {ent['sample_date']} {ent['sample_time']}, "
                     f"{ent['gap_h']:+.1f} h from the test start, comment: {ent['comment'] or '-'}")
            for r in ent["values"]:
                L.append(f"       {r['salinity_mode']:<12} {r['air_mode']:<14} M{r['method']}: {unc(r['value'])} +/- {unc(r['unc'])}"
                         f"   air_included={r['air_included'] or '-'} air_fraction={r['air_fraction']} ({r['air_source'] or '-'})")
            L.append(f"       sample summary: {_fmt_value(ent['extras'])}")
    L.append("  -- ice characterisation (grain size, sampling height) --")
    ic = e.ice_char or {}
    L.append(f"    status {ic.get('status')} | source {ic.get('source')} | station {ic.get('station')} | used sample(s) "
             f"{', '.join(ic.get('samples', [])) or '-'} | others: {', '.join(f'{s} [{u}]' for s, u in ic.get('other_samples', [])) or '-'}")
    for col, r in (ic.get("headline") or {}).items():
        L.append(f"    {col:<18} {ICE_CHAR_PARAMS[col]:<24} {r['value']:.3f} +/- {r['unc']:.3f} {r['units']}  "
                 f"[{r['sample']}, {r['kind']}/{r['analysis']}, {r['n_photos']:g} photo(s)]")
    vs, cal = getattr(e, "videos", None) or [], getattr(e, "video_calibration", None) or []
    L.append(f"  -- videos ({len(vs)}; ruler videos that day: {len(cal)}) --")
    for v in vs:
        L.append(f"    {str(v['camera'] or '?'):<10} fixed {v['fixed'] or '?':<4} drift {'yes' if v['drift'] else 'no':<4} "
                 + ("" if v["duration_s"] is None else f"{v['duration_s']:6.1f} s  ") + v["path"])
    for v in cal:
        L.append(f"    ruler: {str(v['camera'] or '?')} {v['path']}")
    pr, mm = getattr(e, "piv_runs", None) or [], lambda x: f"{x['mm']:.2f} +/- {x['unc_mm'] if x['unc_mm'] is not None else np.nan:.2f} mm"
    L.append(f"  -- PIV / shear band ({len(pr)} run(s)) --")
    for k, r in enumerate(pr):
        L.append(f"    {'USED ' if k == 0 else 'other'} {r['folder']}   status: {r['result'].get('status')}")
        L += [f"       {o:<15} {mm(x)}" + (" (lower bound)" if x["lower_bound"] else "") + (f" [{x['model']}]" if "model" in x else "")
              for o, x in r["widths"].items()]
        L += [f"       ! {x}" for x in r["warnings"]]
        L.append(f"       result: {_fmt_value({a_: b_ for a_, b_ in r['result'].items() if a_ != 'out_folder'})}")
        for blk in ("piv", "shear_band", "scale", "vane_edge", "camera"):
            L.append(f"       {blk} parameters: {_fmt_value(r['params'].get(blk) or {})}")
    for o, x in (getattr(e, "shear_band_day", None) or {}).items():
        L.append(f"    day median {o:<15} {mm(x)} (n = {x['n']})")
    a = getattr(e, "adc", None) or {}
    L.append(f"  -- ADC check ({a.get('status', 'not run')}) --")
    for nm, (v, u) in (a.get("estimates") or {}).items():
        L.append(f"    {nm:<14} Vref = {v:.3f} +/- {u:.3f} V")
    if a:
        L.append(f"    .edc AO1: V0 = {a.get('V0_V')} V, k = {a.get('k_V_per_rpm')} V/rpm | rest: {a.get('n_rest')} samples, "
                 f"sd {a.get('rest_sd_rpm', float('nan')):.1f} rpm | PWM steps {a.get('pwm_steps', float('nan')):.1f}")
        mf = a.get("motor_follows")
        L.append(f"    motor follows the command: {'not checked' if mf is None else ('yes' if mf else 'NO')}"
                 + "".join(f" | {nm} {a[key]:{fm}}" for nm, key, fm in (("lag", "speed_lag_deg", "+.1f"), ("A3/A1", "speed_A3_A1", ".3f"),
                                                                         ("top shortfall rpm", "top_shortfall_rpm", ".0f"),
                                                                         ("|I| p99 A", "I_p99_A", ".2f")) if a.get(key) is not None)
                 + ("".join(f"\n      . {x}" for x in a.get("follow_flags", []))))
        if mf is False:
            fb = getattr(e, "adc_vref_fallback", None)
            L.append("    fallback Vref (closest reliable test of the day): "
                     + (f"{fb:.3f} +/- {e.adc_vref_fallback_unc:.3f} V [{e.adc_vref_fallback_source}]" if fb is not None
                        else str(getattr(e, "adc_vref_fallback_source", None))))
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
            "phi_n_iterations", "grain_flocs_mm", "grain_crystals_mm", "crystal_intercept_mm", "sampling_height_mm", "temp_status", "temp_file", "temp_offset_s", "temp_offset_source", "temp_xcorr_r", "n_videos", "video_cameras", "video_fixed", "has_piv", "piv_status"]
    with pd.option_context("display.max_rows", None, "display.width", 260, "display.max_columns", None):
        print("RECAP (phi, ice, temperature, videos and PIV per test):\n" + t[cols].to_string(index=False))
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

# ---------------------------------------------------------------- SAVE the loaded expedition (read by CASCADES26_plots_v5.py)
LOADER_MODULE_NAME = "cascades26_loader"     # name under which the classes are pickled (CASCADES26_plots_v5.py uses the same)
# ---------------------------------------------------------------- ADC CHECK: effective ADC reference and true speed zero of every test
# The Arduino reads the ESCON outputs against its own 5 V rail (analogRead default reference). Powered by the phone, that rail
# moves (battery, cable, cold), so the reference that converts ADC counts into volts is estimated FROM THE DATA of each test.
# Speed output AO1 of the .edc:  V = V0 + k * n_motor  (V0 = AO1 offset, e.g. 2.000 V at 0 rpm; k = AO1 scaling, V per rpm)
# ADC count:                     c = V * (2^bits - 1) / Vref      ->  Vref = V * FS / c,  FS = 2^bits - 1
# Three estimators (see adc_estimates):
#   zero_rest      count at REST before the first command = 0 rpm      -> Vref = V0 * FS / c_rest            (every test type)
#   zero_reversal  count where the CURRENT JUMPS at each reversal of a sine = the true 0 rpm (friction changes sign there),
#                  midpoint of the up and down crossings                -> Vref = V0 * FS / c_reversal       (smooth sines >= ADC_MIN_PWM_STEPS,
#                                                                                                             f <= ADC_REVERSAL_MAX_FREQ_HZ)
#   gain           counts moved by a KNOWN change of speed (independent of the zero and of the offset tuning):
#                  sines: fitted amplitude vs commanded amplitude       -> Vref = A * k * FS / a_counts     (>= ADC_MIN_PWM_STEPS, slow)
#                  holds / ramps / steps: slope s of the counts vs the set speed over all the levels (plateaus >= ADC_GAIN_MIN_PLATEAU_S,
#                  ramp steps >= ADC_RAMP_STEP_MIN_S, the rest if usable; span >= ADC_GAIN_MIN_RPM) -> Vref = k * FS / s
#                  (set values rounded like the firmware: 8-bit PWM, round(duty * 255 / 100); clipped counts dropped)
# A speed output at 0 V for 0 rpm (|AO1 offset| < ADC_V0_ZERO_V, e.g. 0-4 V for 0-2640 rpm) gives no zero estimator: the rest reads
# 0 counts whatever Vref (and negative speeds are clipped). Then only the gain is used, and the true zero is 0 V.
# Each estimate must fall inside ADC_VREF_RANGE. Test value = inverse-variance mean of the estimates kept; day value = weighted mean
# of the good test values (uncertainty = max(standard error, scatter between tests)). Effective reference of a test (e.adc_vref_eff):
# its own value if its uncertainty <= ADC_GOOD_UNC_V (ADC_EFFECTIVE_PER = "test"), else (ADC_FALLBACK = "nearest") the weighted mean of
# the good tests within ADC_NEAREST_MAX_H (each uncertainty grown by ADC_DRIFT_V_PER_H per hour of distance), else ADC_VREF (config)
# +/- ADC_FALLBACK_UNC_V. ADC_FALLBACK = "day": the day value instead of the neighbours (old behaviour).
# Why the rest can be taken as 0 rpm: A1 is the ACTUAL speed (ESCON AO1), not the command, so a motor that does not turn reads its true
# zero whatever the PWM rounding; checked against the reversal zero (independent: current jump at the reversal) within ~1-3 rpm
# (15/11, 11/11), hence ADC_REST_ZERO_UNC_RPM. A rest that moves is caught by ADC_MAX_REST_SD_RPM. The half-PWM-step drift (~-13 rpm)
# happens DURING the sines (centre 127.5 vs rest 128), not at rest.
# True speed zero (e.omega_zero_count, ADC count of 0 rpm): reversal estimate if any, else the rest count.
FS_ADC = 2 ** ADC_BITS - 1


def _hw_duty(d):
    """Duty really produced by the firmware: constrain to 10..90 %, analogWrite(round(duty * 255 / 100)) -> steps of 100/255 %."""
    d = min(max(float(d), 10.0), 90.0)
    return int(d * 255.0 / 100.0 + 0.5) * 100.0 / 255.0


def _adc_ao(e, cache):
    """(V0 [V], k [V per rpm]) of the speed output read on A1 (WIRING) in the .edc of the test, or None."""
    if e.edc_path is None:
        return None
    key = ("adc_ao", str(e.edc_path))
    if key not in cache:
        try:
            ao = load_edc_quiet(e.edc_path).ao[WIRING.get("A1", "AO1")]
            cache[key] = (float(ao.offset_V), float(ao.slope_V_per_unit)) if (ao.quantity == "speed" and ao.slope_V_per_unit) else None
        except Exception:
            cache[key] = None
    return cache[key]


def _wmean(vals):
    """Inverse-variance mean of [(value, unc)] -> (mean, unc) or (nan, nan)."""
    v = [(x, u) for x, u in vals if x is not None and u is not None and np.isfinite(x) and np.isfinite(u) and u > 0]
    if not v:
        return np.nan, np.nan
    w = np.array([1 / u ** 2 for _, u in v])
    x = np.array([x for x, _ in v])
    return float((w * x).sum() / w.sum()), float(np.sqrt(1 / w.sum()))


def _cmd_segments(e, onset):
    """Constant commands of the input log: [(t0, t1, duty)] on the usb time axis (t = 0 at the first motor command)."""
    log = e.inputs
    if log is None or log.empty or e.cfg is None:
        return []
    t_start, rows = None, []
    for r in log.itertuples(index=False):
        c = str(r.command).strip()
        if c.startswith("["):
            if "start" in c and t_start is None and pd.notna(r.t):
                t_start = float(r.t)
            continue
        if r.ok and c[:1] in ("c", "x", "o", "r") and pd.notna(r.t):
            rows.append((float(r.t), c))
    if t_start is None or not rows:
        return []
    segs = []
    for i, (t, c) in enumerate(rows):
        t0 = t - t_start - onset
        t1 = (rows[i + 1][0] - t_start - onset) if i + 1 < len(rows) else t0
        if c[0] == "c" and _args(c):
            segs.append((t0, t1, _args(c)[0]))
        elif c[0] == "x":
            segs.append((t0, t1, e.cfg.rest_duty))
    return segs


def _reversal_zero(t, c1, c2, f, dt):
    """Count of the true zero speed from the current jumps of a sine: for each crossing of the (smoothed) speed through its median,
    the time of the steepest current change within +-20 % of a period (rising current on an up crossing, falling on a down one),
    the speed count there; zero = midpoint of the median up and median down values. -> (count, unc_count, n, step_counts) or None."""
    from scipy.signal import savgol_filter
    if len(c1) < 50:
        return None
    w = max(5, int(0.04 / f / dt) | 1)
    w = min(w, len(c1) - (1 - len(c1) % 2))
    s1 = savgol_filter(c1, w, 2)
    d1 = savgol_filter(c1, w, 2, deriv=1, delta=dt)
    d2 = savgol_filter(c2, 5, 2, deriv=1, delta=dt)
    sg = np.sign(s1 - np.median(s1))
    xi = np.flatnonzero(np.diff(sg) != 0)
    half = max(2, int(0.2 / f / dt))
    up, dn, slopes = [], [], []
    for i in xi:
        u = sg[i + 1] > 0
        lo, hi = max(i - half, 0), min(i + half, len(c1) - 1)
        if hi - lo < 3:
            continue
        k = lo + int(np.argmax(d2[lo:hi] * (1 if u else -1)))
        (up if u else dn).append(s1[k])
        slopes.append(abs(d1[i]))
    if len(up) < 3 or len(dn) < 3:
        return None
    rob = lambda x: 1.4826 * np.median(np.abs(np.asarray(x) - np.median(x)))
    mid = 0.5 * (np.median(up) + np.median(dn))
    stat = 0.5 * np.sqrt(rob(up) ** 2 / len(up) + rob(dn) ** 2 / len(dn))
    step = float(np.median(slopes) * dt)                       # counts the speed moves in one sample at the crossing
    return float(mid), float(np.hypot(stat, step / np.sqrt(12) / np.sqrt(min(len(up), len(dn))))), min(len(up), len(dn)), step


def _adc_ao2(e, cache):
    """(V0 [V], k [V per A]) of the current output read on A2 (WIRING) in the .edc of the test, or None."""
    if e.edc_path is None:
        return None
    key = ("adc_ao2", str(e.edc_path))
    if key not in cache:
        try:
            ao = load_edc_quiet(e.edc_path).ao[WIRING.get("A2", "AO2")]
            q = str(getattr(ao, "quantity", "") or "").lower()
            cache[key] = (float(ao.offset_V), float(ao.slope_V_per_unit)) if (ao.slope_V_per_unit and q in ("", "current")) else None
        except Exception:
            cache[key] = None
    return cache[key]


def _lockin_complex(t, y, f, harmonics=(1, 3)):
    """Complex amplitudes of y(t) at h f (fit of sin + cos at each h f + offset + linear drift): {h: b - i a} (component = Re(y_h e^{i w t}))."""
    t, y = np.asarray(t, float), np.asarray(y, float)
    cols = [np.ones_like(t), t - t.mean()]
    for h in harmonics:
        cols += [np.sin(2 * np.pi * h * f * t), np.cos(2 * np.pi * h * f * t)]
    co, *_ = np.linalg.lstsq(np.column_stack(cols), y, rcond=None)
    return {h: complex(co[3 + 2 * i], -co[2 + 2 * i]) for i, h in enumerate(harmonics)}


def _adc_follow_current(e, cache, c2, m, out):
    """Current part of the follow check (any test type), on the samples m: A2 counts clipped, |I| at the ESCON current limit.
    Appends to out["follow_flags"], stores clip_frac_A2 and I_p99_A."""
    if not m.any():
        return
    cc = c2[m]
    clip = float(np.mean((cc <= ADC_CLIP_COUNTS) | (cc >= FS_ADC - ADC_CLIP_COUNTS)))
    out["clip_frac_A2"] = clip
    if ADC_FOLLOW_MAX_CLIP_FRAC is not None and clip > ADC_FOLLOW_MAX_CLIP_FRAC:
        out["follow_flags"].append(f"current output clipped on {100 * clip:.1f} % of the samples (> {100 * ADC_FOLLOW_MAX_CLIP_FRAC:g} %)")
    ao2 = _adc_ao2(e, cache)
    if ao2 is not None and ao2[1]:
        i99 = float(np.percentile(np.abs((cc * ADC_VREF / FS_ADC - ao2[0]) / ao2[1]), 99))
        out["I_p99_A"] = i99
        if ADC_FOLLOW_I_LIMIT_A and i99 >= ADC_FOLLOW_I_LIMIT_FRAC * ADC_FOLLOW_I_LIMIT_A:
            out["follow_flags"].append(f"|I| 99th percentile {i99:.2f} A >= {ADC_FOLLOW_I_LIMIT_FRAC:g} x current limit {ADC_FOLLOW_I_LIMIT_A:g} A")


def _adc_follow_sine(e, tt, c1w, f, out):
    """Sine part of the follow check: phase lag of the speed counts behind the commanded sine (input log, same time axis) and
    3rd harmonic / fundamental of the speed counts. Both are independent of the ADC reference. Stores speed_lag_deg, speed_A3_A1."""
    h = _lockin_complex(tt, c1w, f)
    if abs(h[1]) > 0:
        a31 = abs(h[3]) / abs(h[1])
        out["speed_A3_A1"] = float(a31)
        if ADC_FOLLOW_MAX_A3_A1 is not None and a31 > ADC_FOLLOW_MAX_A3_A1:
            out["follow_flags"].append(f"speed 3rd harmonic {a31:.3f} x fundamental (> {ADC_FOLLOW_MAX_A3_A1:g}): speed not sinusoidal")
    p = load_input_profile(e, t_min=float(tt.min()) - 1.0, t_max=float(tt.max()) + 1.0)
    if p is None or len(p[0]) < 2 or abs(h[1]) == 0:
        return
    o = np.argsort(p[0], kind="stable")
    cmd = np.interp(tt, p[0][o], p[1][o])
    hc = _lockin_complex(tt, cmd, f, harmonics=(1,))
    if abs(hc[1]) == 0:
        return
    lag = float(np.degrees(np.angle(hc[1] / h[1])))           # > 0: the speed is behind the command
    out["speed_lag_deg"] = lag
    if ADC_FOLLOW_MAX_LAG_DEG is not None and abs(lag) > ADC_FOLLOW_MAX_LAG_DEG:
        out["follow_flags"].append(f"speed {lag:+.0f} deg behind the command (|lag| > {ADC_FOLLOW_MAX_LAG_DEG:g} deg)")


def _adc_follow_levels(P, rest_rpm, out):
    """Holds / ramps / steps part of the follow check: P = rows (set rpm, mean counts, weight) of the gain fit. With >= 3 levels, the
    level farthest from rest is compared with the straight line through the others: a shortfall (measured below the line, towards
    rest) larger than ADC_FOLLOW_MAX_TOP_DEV x the speed span = the top speed was not reached. Stores top_shortfall_rpm / _frac."""
    if ADC_FOLLOW_MAX_TOP_DEV is None or len(P) < 3:
        return
    i = int(np.argmax(np.abs(P[:, 0] - rest_rpm)))
    Q = np.delete(P, i, axis=0)
    if np.ptp(Q[:, 0]) <= 0:
        return
    W = np.sqrt(Q[:, 2])
    co, *_ = np.linalg.lstsq(np.column_stack([np.ones(len(Q)), Q[:, 0]]) * W[:, None], Q[:, 1] * W, rcond=None)
    if co[1] <= 0:
        return
    sgn = 1.0 if P[i, 0] >= rest_rpm else -1.0
    short = float(sgn * ((co[0] + co[1] * P[i, 0]) - P[i, 1]) / co[1])     # [rpm] > 0: the top level fell short
    frac = short / float(np.ptp(P[:, 0]))
    out.update(top_shortfall_rpm=short, top_shortfall_frac=frac)
    if frac > ADC_FOLLOW_MAX_TOP_DEV:
        out["follow_flags"].append(f"top level {P[i, 0]:.0f} rpm short by {short:.0f} rpm ({100 * frac:.1f} % of the span > "
                                   f"{100 * ADC_FOLLOW_MAX_TOP_DEV:g} %)")


def adc_estimates(e, cache=None):
    """Effective-reference estimates of ONE test (see the ADC CHECK block). -> dict stored in e.adc."""
    cache = {} if cache is None else cache
    out = dict(status="not checked", flags=[], estimates={}, follow_flags=[], motor_follows=None)
    ao = _adc_ao(e, cache)
    if ao is None:
        out["status"] = "no .edc speed output (AO1 offset / scaling unknown)"
        return out
    V0, k = ao
    out.update(V0_V=V0, k_V_per_rpm=k, FS=FS_ADC)
    try:
        d = e.usb(physical=False)
    except Exception as exc:
        out["status"] = f"usb not decodable ({type(exc).__name__})"
        return out
    d = d[d["kind"] == "full"].dropna(subset=["A1_adc", "A2_adc"]) if "kind" in d.columns else d.dropna(subset=["A1_adc", "A2_adc"])
    if len(d) < 20:
        out["status"] = "too few frames"
        return out
    on = test_onset_s(e)
    on = 0.0 if on is None else on
    t = d["t_s"].to_numpy(float) - on
    c1, c2 = d["A1_adc"].to_numpy(float), d["A2_adc"].to_numpy(float)
    dt = float(np.diff(t).mean()) if len(t) > 1 else 0.01      # mean, not median: the phone stamps are quantised (8.3 / 12.4 ms for 10 ms)
    rpm_per_count = ADC_VREF / FS_ADC / k                      # nominal, only to express scatters in rpm
    est = out["estimates"]
    lo_v, hi_v = ADC_VREF_RANGE
    # ---- rest before the first command
    m = (t < -ADC_REST_MARGIN_S) & (t > t.min() + 0.2)
    out["n_rest"] = int(m.sum())
    c_rest = None
    zero_v0 = abs(V0) < ADC_V0_ZERO_V
    if zero_v0:
        out["flags"].append(f"AO1 offset {V0:g} V (0 V at 0 rpm): no zero estimate (rest / reversal), gain only")
    if m.sum() >= ADC_MIN_REST_SAMPLES and not zero_v0:
        c_rest = float(np.mean(c1[m]))
        sd_rpm = float(np.std(c1[m]) * rpm_per_count)
        out.update(rest_count=c_rest, rest_sd_rpm=sd_rpm)
        if c_rest <= ADC_CLIP_COUNTS or c_rest >= FS_ADC - ADC_CLIP_COUNTS:
            out["flags"].append(f"rest count {c_rest:.1f} clipped: rest not used")
            c_rest = None
        elif sd_rpm > ADC_MAX_REST_SD_RPM:
            out["flags"].append(f"rest speed scatter {sd_rpm:.1f} rpm > {ADC_MAX_REST_SD_RPM:g} rpm: rest not used (motor moving?)")
            c_rest = None
        else:
            dc = np.hypot(ADC_REST_ZERO_UNC_RPM / rpm_per_count, np.std(c1[m]) / np.sqrt(m.sum()))
            v = V0 * FS_ADC / c_rest
            est["zero_rest"] = (v, v * dc / c_rest)
    elif not zero_v0:
        out["flags"].append(f"only {int(m.sum())} rest samples before the first command (< {ADC_MIN_REST_SAMPLES})")
    # ---- sines: reversal zero and amplitude gain
    dur = e.duration_s or (t.max() if len(t) else 0.0)
    if e.test_type == "sine" and e.freq_hz:
        f = float(e.freq_hz)
        w = (t >= max(2.0 / f, 2.0)) & (t <= dur - 0.5)
        steps = abs(e.amp_rpm) / (abs(e.cfg.slope) * 100 / 255) if (e.amp_rpm and e.cfg is not None and e.cfg.slope) else np.nan
        out["pwm_steps"] = steps
        stair = np.isfinite(steps) and steps < ADC_MIN_PWM_STEPS
        if stair:
            out["flags"].append(f"staircase sine ({steps:.1f} PWM steps < {ADC_MIN_PWM_STEPS:g}): no reversal / gain estimate")
        if ADC_FOLLOW_CHECK and not stair and w.sum() > 50:
            _adc_follow_sine(e, t[w], c1[w], f, out)
            _adc_follow_current(e, cache, c2, w, out)
            out["motor_follows"] = not out["follow_flags"]
        if not stair and not zero_v0 and f <= ADC_REVERSAL_MAX_FREQ_HZ and w.sum() > 50:
            r = _reversal_zero(t[w], c1[w], c2[w], f, dt)
            if r is not None:
                cz, ucz, n, step = r
                out.update(reversal_count=cz, reversal_n=n, reversal_step_rpm=step * rpm_per_count)
                if step * rpm_per_count <= ADC_REVERSAL_MAX_STEP_RPM:
                    ucz = float(np.hypot(ucz, ADC_REVERSAL_SYS_RPM / rpm_per_count))
                    v = V0 * FS_ADC / cz
                    est["zero_reversal"] = (v, v * ucz / cz)
                else:
                    out["flags"].append(f"reversal not resolved ({step * rpm_per_count:.0f} rpm per sample > {ADC_REVERSAL_MAX_STEP_RPM:g})")
        if not stair and f <= ADC_GAIN_MAX_FREQ_HZ and w.sum() > 50 and e.amp_rpm:
            tt = t[w]
            X = np.column_stack([np.sin(2 * np.pi * f * tt), np.cos(2 * np.pi * f * tt), np.ones_like(tt), tt])
            co, *_ = np.linalg.lstsq(X, c1[w], rcond=None)
            a = float(np.hypot(co[0], co[1]))
            if a > 0:
                v = abs(e.amp_rpm) * k * FS_ADC / a
                half_step = abs(e.cfg.slope) * 100 / 255 / 2 if e.cfg is not None else 0.0
                est["gain"] = (v, v * float(np.hypot(ADC_GAIN_REL_UNC, half_step / abs(e.amp_rpm))))
    # ---- holds / ramps / steps: GAIN = slope of the counts vs the set speed over all the levels reached (independent of the zero)
    #      points: each command of >= ADC_GAIN_MIN_PLATEAU_S (its second half) and, for ramps / steps, each of >= ADC_RAMP_STEP_MIN_S
    #      (its last 0.4 s); + the rest if usable; clipped counts dropped. Needs >= 2 levels spanning >= ADC_GAIN_MIN_RPM.
    #      Vref = k * FS / slope. The intercept gives the measured speed at set 0 (speed_offset_rpm, information only).
    elif e.test_type in ("hold", "ramp", "steps") and e.cfg is not None:
        pts = []
        if c_rest is not None:
            pts.append((e.cfg.value_at(_hw_duty(e.cfg.rest_duty)), c_rest, 1.0))
        for t0, t1, duty in _cmd_segments(e, on):
            if t0 < 0:
                continue
            if t1 - t0 >= ADC_GAIN_MIN_PLATEAU_S:
                mm, wgt = (t >= 0.5 * (t0 + t1)) & (t <= t1 - 0.2), 1.0
            elif e.test_type in ("ramp", "steps") and t1 - t0 >= ADC_RAMP_STEP_MIN_S:
                mm, wgt = (t >= t1 - 0.45) & (t <= t1 - 0.05), 0.2
            else:
                continue
            if mm.sum() < 10:
                continue
            cm = float(np.mean(c1[mm]))
            if ADC_CLIP_COUNTS < cm < FS_ADC - ADC_CLIP_COUNTS:
                pts.append((e.cfg.value_at(_hw_duty(duty)), cm, wgt))
        P = np.array(pts) if pts else np.zeros((0, 3))
        if ADC_FOLLOW_CHECK and len(P) >= 2:
            _adc_follow_levels(P, e.cfg.value_at(_hw_duty(e.cfg.rest_duty)), out)
            mt = (t >= 0) & (t <= dur)
            _adc_follow_current(e, cache, c2, mt, out)
            out["motor_follows"] = not out["follow_flags"]
        if len(P) >= 2 and np.ptp(P[:, 0]) >= ADC_GAIN_MIN_RPM:
            W = np.sqrt(P[:, 2])
            A = np.column_stack([np.ones(len(P)), P[:, 0]]) * W[:, None]
            co, res, *_ = np.linalg.lstsq(A, P[:, 1] * W, rcond=None)
            a0, sl = co
            if sl > 0:
                v = k * FS_ADC / sl
                if len(P) > 2:
                    r = P[:, 1] - (a0 + sl * P[:, 0])
                    s2 = np.sum(P[:, 2] * r ** 2) / (len(P) - 2)
                    cov = s2 * np.linalg.inv(A.T @ A)
                    rel_fit = float(np.sqrt(cov[1, 1]) / sl)
                else:                                   # 2 levels: their speed error (ADC_REST_ZERO_UNC_RPM each) over the span
                    rel_fit = float(np.sqrt(2) * ADC_REST_ZERO_UNC_RPM / np.ptp(P[:, 0]))
                est["gain"] = (v, v * float(np.hypot(ADC_GAIN_REL_UNC, rel_fit)))
                out.update(gain_n_plateaus=int(len(P)), gain_span_rpm=float(np.ptp(P[:, 0])),
                           speed_offset_rpm=float((a0 - V0 * FS_ADC / v) / sl))
        else:
            out["flags"].append(f"gain: {len(P)} usable level(s), span {np.ptp(P[:, 0]) if len(P) else 0:.0f} rpm (< {ADC_GAIN_MIN_RPM:g}): no estimate")
    # ---- keep the estimates inside the search range, combine
    for name, (v, u) in list(est.items()):
        if not (lo_v <= v <= hi_v):
            out["flags"].append(f"{name} = {v:.3f} V outside {lo_v:g}-{hi_v:g} V: rejected")
            est.pop(name)
    if ADC_FOLLOW_CHECK and "gain" in est and ("zero_rest" in est or "zero_reversal" in est):
        zv, zu = _wmean([est[n] for n in ("zero_reversal", "zero_rest") if n in est])
        gv, gu = est["gain"]
        if gv - zv > ADC_AGREE_SIGMA * np.hypot(gu, zu):         # gain Vref too high = measured amplitude smaller than commanded
            out["follow_flags"].append(f"gain {gv:.3f} V above the zero estimate {zv:.3f} V by > {ADC_AGREE_SIGMA:g} sigma: "
                                       "speed amplitude smaller than commanded")
            out["motor_follows"] = False
    if out["follow_flags"]:
        out["motor_follows"] = False
        if ADC_DROP_GAIN_IF_NOT_FOLLOWING and "gain" in est:
            out["gain_rejected"] = est.pop("gain")
            out["flags"].append("MOTOR NOT FOLLOWING the command: gain estimate not used")
        else:
            out["flags"].append("MOTOR NOT FOLLOWING the command (gain estimate kept: ADC_DROP_GAIN_IF_NOT_FOLLOWING = False)")
        out["flags"] += [f"not following: {x}" for x in out["follow_flags"]]
    names = list(est)
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            (a, ua), (b, ub) = est[names[i]], est[names[j]]
            if abs(a - b) > ADC_AGREE_SIGMA * np.hypot(ua, ub):
                out["flags"].append(f"{names[i]} {a:.3f} and {names[j]} {b:.3f} V disagree (> {ADC_AGREE_SIGMA:g} sigma)")
    v, u = _wmean(list(est.values()))
    if len(est) > 1:
        u = max(u, 0.5 * (max(x for x, _ in est.values()) - min(x for x, _ in est.values())))
    out.update(vref_test=v, vref_test_unc=u, status="ok" if est else "no estimate")
    # ---- true speed zero (ADC count of 0 rpm)
    if "reversal_count" in out and "zero_reversal" in est:
        out.update(zero_count=out["reversal_count"], zero_source="reversal",
                   zero_unc_rpm=float(est["zero_reversal"][1] / est["zero_reversal"][0] * out["reversal_count"] * rpm_per_count))
    elif c_rest is not None:
        out.update(zero_count=c_rest, zero_source="rest", zero_unc_rpm=float(ADC_REST_ZERO_UNC_RPM))
    elif zero_v0:                                   # 0 V at 0 rpm whatever the reference
        out.update(zero_count=V0 * FS_ADC / (out["vref_test"] if np.isfinite(out["vref_test"]) else ADC_VREF), zero_source="edc (0 V)",
                   zero_unc_rpm=float(ADC_REST_ZERO_UNC_RPM))
    return out


def _adc_time(e):
    """Start of a test (laptop clock /start if known, else the phone folder time) for the nearest-in-time fallback."""
    return pd.Timestamp(e.log_start) if e.log_start is not None and pd.notna(e.log_start) else pd.Timestamp(e.start)


def _adc_nearest(e, good):
    """Effective reference of a test without a good own estimate, from the good tests close in time (the rail is stable for hours
    but can jump, e.g. when the phone or cable changes):
      1. good tests within ADC_NEAREST_MAX_H: inverse-variance mean, each uncertainty grown by ADC_DRIFT_V_PER_H * |distance in h|,
         unc = max(that, scatter of the neighbours)                                   -> source "nearest (n tests, closest x min)"
      2. else the last good test before and the first after, same day: their mean, unc = max(their uncertainties, half their
         difference)                                                                   -> source "bracket (HH:MM-HH:MM)"
      3. else None (the caller uses ADC_VREF +/- ADC_FALLBACK_UNC_V): no extrapolation outside the estimates of the day.
    -> (vref, unc, source) or None."""
    t = _adc_time(e)
    nb = [(abs((tg - t).total_seconds()) / 3600.0, v, u) for tg, v, u, g in good if g is not e]
    nb = [(h, v, u) for h, v, u in nb if h <= ADC_NEAREST_MAX_H]
    if not nb:
        day = [(tg, v, u) for tg, v, u, g in good if g is not e and tg.date() == t.date()]
        bef = max((x for x in day if x[0] <= t), key=lambda x: x[0], default=None)
        aft = min((x for x in day if x[0] > t), key=lambda x: x[0], default=None)
        if bef is None or aft is None:
            return None
        return (0.5 * (bef[1] + aft[1]), float(max(bef[2], aft[2], 0.5 * abs(bef[1] - aft[1]))),
                f"bracket ({bef[0]:%H:%M}-{aft[0]:%H:%M})")
    m, u = _wmean([(v, float(np.hypot(u, ADC_DRIFT_V_PER_H * h))) for h, v, u in nb])
    if len(nb) > 1:
        u = max(u, float(np.std([v for _, v, _ in nb], ddof=1)))
    return m, u, f"nearest ({len(nb)} test(s), closest {60 * min(h for h, _, _ in nb):.0f} min)"


def adc_check(exps, csv_folder=None, verbose=True):
    """Run adc_estimates on every test (reference days included), set the effective reference of each test and its true speed
    zero (fields adc, adc_vref_eff, adc_vref_eff_unc, adc_vref_source, omega_zero_count, omega_zero_source, omega_zero_unc_rpm),
    print one line per test + the day summary, save adc_check_<date-time>.csv in csv_folder (default PHI_MATCH_CSV_FOLDER).
    -> DataFrame (one row per test)."""
    pool = exps.ref_pool if getattr(exps, "ref_pool", None) is not None else exps
    tests = sorted({id(x): x for x in pool}.values(), key=lambda x: (x.date, x.time))
    cache, rows = {}, []
    print("\n" + "=" * 110)
    print(f"ADC CHECK: effective ADC reference of {len(tests)} test(s) (configured ADC_VREF = {ADC_VREF:g} V, search range "
          f"{ADC_VREF_RANGE[0]:g}-{ADC_VREF_RANGE[1]:g} V)")
    print("=" * 110)
    for i, e in enumerate(tests, 1):
        if not usb_usable(e)[0]:
            e.adc = dict(status="usb not decodable", flags=[], estimates={})
        else:
            try:
                e.adc = adc_estimates(e, cache)
            except Exception as exc:
                e.adc = dict(status=f"failed: {type(exc).__name__}: {exc}", flags=[], estimates={})
        if i % 50 == 0:
            print(f"  ... {i}/{len(tests)}")
    # ---- day values
    def reliable(x):
        """Good own value that does not rest on a motor that did not follow: either the motor followed (or could not be checked), or the
        gain was dropped and the value comes from the zero alone (rest / reversal), which does not need the motor to follow."""
        a_ = x.adc
        est_ = a_.get("estimates", {})
        zero_only = "gain" not in est_ and ("zero_rest" in est_ or "zero_reversal" in est_)
        return (np.isfinite(a_.get("vref_test", np.nan)) and a_.get("vref_test_unc", np.inf) <= ADC_GOOD_UNC_V
                and (a_.get("motor_follows") is not False or zero_only))
    days = {}
    for e in tests:
        a = e.adc
        if reliable(e):
            days.setdefault(e.date, []).append((a["vref_test"], a["vref_test_unc"]))
    day_val = {}
    for d, vals in days.items():
        m, se = _wmean(vals)
        sc = float(np.std([x for x, _ in vals], ddof=1)) if len(vals) > 1 else 0.0
        day_val[d] = (m, max(se, sc), len(vals))
    # ---- good own values with their time (neighbours for ADC_FALLBACK = "nearest")
    good = [(_adc_time(e), e.adc["vref_test"], e.adc["vref_test_unc"], e) for e in tests if reliable(e)]
    # ---- effective value and zero of each test
    for e in tests:
        a = e.adc
        own = a.get("vref_test", np.nan)
        own_ok = np.isfinite(own) and a.get("vref_test_unc", np.inf) <= ADC_GOOD_UNC_V
        nb = _adc_nearest(e, good) if ADC_FALLBACK == "nearest" else None
        if ADC_EFFECTIVE_PER == "test" and own_ok:
            e.adc_vref_eff, e.adc_vref_eff_unc, e.adc_vref_source = own, a["vref_test_unc"], "test (" + "+".join(a["estimates"]) + ")"
        elif ADC_EFFECTIVE_PER == "test" and ADC_FALLBACK == "nearest":
            if nb is not None:
                e.adc_vref_eff, e.adc_vref_eff_unc, e.adc_vref_source = nb
            else:
                e.adc_vref_eff, e.adc_vref_eff_unc = float(ADC_VREF), float(ADC_FALLBACK_UNC_V)
                e.adc_vref_source = f"default (no good test within {ADC_NEAREST_MAX_H:g} h)"
                msg = (f"ADC check: no own estimate and no good test within {ADC_NEAREST_MAX_H:g} h: ADC_VREF = {ADC_VREF:g} "
                       f"+/- {ADC_FALLBACK_UNC_V:g} V used")
                if msg not in e.issues:
                    e.issues.append(msg)
        elif e.date in day_val:
            e.adc_vref_eff, e.adc_vref_eff_unc, e.adc_vref_source = day_val[e.date][0], day_val[e.date][1], f"day ({day_val[e.date][2]} tests)"
        else:
            e.adc_vref_eff, e.adc_vref_eff_unc = float(ADC_VREF), float(ADC_FALLBACK_UNC_V)
            e.adc_vref_source = "default (no good test that day)"
        e.adc_motor_follows = a.get("motor_follows")
        e.adc_vref_fallback = e.adc_vref_fallback_unc = e.adc_vref_fallback_source = None
        if e.adc_motor_follows is False and not reliable(e):   # closest RELIABLE test of the same day (stored; used by the plots if asked)
            t_e = _adc_time(e)
            same = [(abs((tg - t_e).total_seconds()) / 3600.0, v, u, g) for tg, v, u, g in good if g is not e and g.date == e.date]
            if same:
                h, v, u, g = min(same, key=lambda x: x[0])
                e.adc_vref_fallback, e.adc_vref_fallback_unc = float(v), float(np.hypot(u, ADC_DRIFT_V_PER_H * h))
                # the reference can JUMP between two tests: if the closest test on the other side in time disagrees, say so in the uncertainty
                after = g is not None and _adc_time(g) > t_e
                other = min((x for x in same if (_adc_time(x[3]) > t_e) != after), key=lambda x: x[0], default=None)
                if other is not None:
                    e.adc_vref_fallback_unc = max(e.adc_vref_fallback_unc, abs(float(other[1]) - float(v)))
                e.adc_vref_fallback_source = f"closest reliable {g.time} ({60 * h:.0f} min)"
            else:
                e.adc_vref_fallback_source = "no reliable test that day"
        e.omega_zero_count = a.get("zero_count")
        e.omega_zero_source = a.get("zero_source")
        e.omega_zero_unc_rpm = a.get("zero_unc_rpm")
        for fl in a.get("flags", []):
            msg = f"ADC check: {fl}"
            if msg not in e.issues:
                e.issues.append(msg)
        est = a.get("estimates", {})
        rows.append(dict(date=e.date, time=e.time, test_type=e.test_type, edc=e.edc_name, status=a.get("status"),
                         **_adc_cols(e), flags=" | ".join(a.get("flags", [])) or None))
        if verbose:
            fmt = lambda nm: f"{est[nm][0]:.3f}±{est[nm][1]:.3f}" if nm in est else "-"
            print(f"  {e.date} {e.time} {e.test_type:<8} rest {fmt('zero_rest'):<13} reversal {fmt('zero_reversal'):<13} gain {fmt('gain'):<13} "
                  f"-> eff {('-' if e.adc_vref_eff is None else f'{e.adc_vref_eff:.3f}±{e.adc_vref_eff_unc:.3f}'):<13} [{e.adc_vref_source}]"
                  + (f"  zero: {e.omega_zero_source} ±{e.omega_zero_unc_rpm:.1f} rpm" if e.omega_zero_source else "")
                  + ("" if e.adc_motor_follows is not False else
                     "\n      MOTOR NOT FOLLOWING (" + "; ".join(a.get("follow_flags", [])) + ")"
                     + (f"  gain {a['gain_rejected'][0]:.3f} V not used" if "gain_rejected" in a else "")
                     + (f"\n      fallback {e.adc_vref_fallback:.3f}±{e.adc_vref_fallback_unc:.3f} V [{e.adc_vref_fallback_source}]"
                        if e.adc_vref_fallback is not None else
                        (f"\n      fallback: {e.adc_vref_fallback_source}" if e.adc_vref_fallback_source else
                         "\n      own zero estimate kept (it does not need the motor to follow)")))
                  + (f"  ! {len(a.get('flags', []))} flag(s)" if a.get("flags") else ""))
    nf = [e for e in tests if getattr(e, "adc_motor_follows", None) is False]
    print(f"\n  MOTOR NOT FOLLOWING the command: {len(nf)} test(s)" + (": " + ", ".join(f"{e.date} {e.time}" for e in nf) if nf else "")
          + "  (gain not used; own zero kept if good, else fallback in e.adc_vref_fallback)")
    print("\n  DAY VALUES (weighted mean of the RELIABLE tests: uncertainty <= " f"{ADC_GOOD_UNC_V:g} V, motor following; unc = max(standard error, scatter)):")
    for d in sorted({e.date for e in tests}):
        if d in day_val:
            m, u, n = day_val[d]
            print(f"    {d}: Vref = {m:.3f} ± {u:.3f} V from {n} test(s)  ({100 * (m / ADC_VREF - 1):+.1f} % vs ADC_VREF = {ADC_VREF:g} V)")
        else:
            print(f"    {d}: no good estimate -> ADC_VREF = {ADC_VREF:g} V kept")
    exps.adc_days = day_val
    df = pd.DataFrame(rows)
    out = Path(csv_folder or PHI_MATCH_CSV_FOLDER)
    try:
        out.mkdir(parents=True, exist_ok=True)
        p = out / f"adc_check_{datetime.now():%Y%m%d-%H%M%S}.csv"
        df.to_csv(p, index=False, encoding="utf-8-sig")
        print(f"\n  saved {p}")
    except OSError as exc:
        print(f"  could not save the adc check csv ({exc})")
    print("=" * 110)
    return df


def _adc_cols(e):
    """ADC-check columns of one test (matching csv, adc_check csv)."""
    a = getattr(e, "adc", None) or {}
    est = a.get("estimates", {})
    g = lambda nm, i: (round(est[nm][i], 4) if nm in est else None)
    r = lambda x, n=4: None if x is None or not np.isfinite(x) else round(float(x), n)
    return dict(adc_status=a.get("status"), adc_vref_eff=r(getattr(e, "adc_vref_eff", None)),
                adc_vref_eff_unc=r(getattr(e, "adc_vref_eff_unc", None)), adc_vref_source=getattr(e, "adc_vref_source", None),
                adc_vref_test=r(a.get("vref_test")), adc_vref_test_unc=r(a.get("vref_test_unc")),
                adc_vref_zero_rest=g("zero_rest", 0), adc_vref_zero_rest_unc=g("zero_rest", 1),
                adc_vref_zero_reversal=g("zero_reversal", 0), adc_vref_zero_reversal_unc=g("zero_reversal", 1),
                adc_vref_gain=g("gain", 0), adc_vref_gain_unc=g("gain", 1),
                adc_n_rest=a.get("n_rest"), adc_rest_sd_rpm=r(a.get("rest_sd_rpm"), 2), adc_pwm_steps=r(a.get("pwm_steps"), 2),
                adc_V0_V=a.get("V0_V"), adc_k_V_per_rpm=a.get("k_V_per_rpm"),
                omega_zero_count=r(getattr(e, "omega_zero_count", None), 3), omega_zero_source=getattr(e, "omega_zero_source", None),
                omega_zero_unc_rpm=r(getattr(e, "omega_zero_unc_rpm", None), 2),
                adc_motor_follows=a.get("motor_follows"), adc_follow_flags=" | ".join(a.get("follow_flags", [])) or None,
                adc_vref_gain_rejected=r(a["gain_rejected"][0]) if "gain_rejected" in a else None,
                adc_speed_lag_deg=r(a.get("speed_lag_deg"), 1), adc_speed_A3_A1=r(a.get("speed_A3_A1")),
                adc_top_shortfall_rpm=r(a.get("top_shortfall_rpm"), 1), adc_I_p99_A=r(a.get("I_p99_A"), 3),
                adc_clip_frac_A2=r(a.get("clip_frac_A2")),
                adc_vref_fallback=r(getattr(e, "adc_vref_fallback", None)), adc_vref_fallback_unc=r(getattr(e, "adc_vref_fallback_unc", None)),
                adc_vref_fallback_source=getattr(e, "adc_vref_fallback_source", None))



RUN_CELLS_MARKER = "# %% ===== RUN CELLS"    # CASCADES26_plots_v5.py reads this file only down to this marker


def cache_folder():
    return Path(CACHE_FOLDER) if CACHE_FOLDER else ROOT_FOLDER.parent / "expedition_cache"


def save_expedition(exps, folder=None, keep_decoded_usb=None):
    """Save the whole ExperimentSet (reference pool, phi, temperature, matching, issues...) with pickle:
    <folder>/expedition_<date-time>.pkl and a copy expedition_latest.pkl. The usb decoded in memory (e._cache) is dropped unless
    keep_decoded_usb (it is re-read lazily when a plot needs it); the usb_usable results are kept.
    The classes are stored under the module name LOADER_MODULE_NAME so that CASCADES26_plots_v5.py can rebuild them.
    Returns (dated path, latest path) or None."""
    import pickle
    import shutil
    import types
    keep = SAVE_KEEP_DECODED_USB if keep_decoded_usb is None else keep_decoded_usb
    folder = Path(folder) if folder else cache_folder()
    pool = exps.ref_pool if getattr(exps, "ref_pool", None) is not None else exps
    tests = list({id(e): e for e in list(exps) + list(pool)}.values())
    old_cache = {}
    if keep:                                             # the PIV fields are never saved (hundreds of MB): only the link to their file
        for e in tests:
            old_cache[id(e)] = e._cache
            e._cache = {k: v for k, v in e._cache.items() if not (isinstance(k, tuple) and k and k[0] == "piv")}
    else:
        for e in tests:
            old_cache[id(e)] = e._cache
            e._cache = {k: v for k, v in e._cache.items() if not isinstance(v, (pd.DataFrame, pd.Series))
                        and not (isinstance(k, tuple) and k and k[0] == "piv")}
    alias = types.ModuleType(LOADER_MODULE_NAME)
    g = globals()
    for k, v in list(g.items()):
        if isinstance(v, type) and v.__module__ in (__name__, LOADER_MODULE_NAME):
            v.__module__ = LOADER_MODULE_NAME
            setattr(alias, k, v)
    prev = sys.modules.get(LOADER_MODULE_NAME)
    sys.modules[LOADER_MODULE_NAME] = alias
    payload = dict(E=exps, saved_at=datetime.now(), loader_file=str(Path(globals().get("__file__", "CASCADES26_load_v10.py"))),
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


# %% ===== RUN CELLS (below: run the cells one by one; CASCADES26_plots_v5.py reads this file only down to here) =====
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



# %% ADC CHECK: effective ADC reference and true speed zero of every test (saved in the matching csv and the pkl) ==========
# Run after LOAD, before PHI + PRINT and SAVE. One line per test (estimates from the rest, the reversals of a sine, the gain), the day
# values, and adc_check_<date-time>.csv. Each test gets adc_vref_eff (+ _unc, _source) and omega_zero_count (+ _source, _unc_rpm):
# CASCADES26_plots_v5.py uses them when USE_EFFECTIVE_ADC / ZERO_OMEGA are True.
if RUN_ADC_CHECK:
    ADC_TABLE = adc_check(E)


# %% DEBUG: .edc of every test (which file, found or not, converts to rpm / A) ====================================
# Run after LOAD. Problems only: edc_check(E, only_problems=True). All the tests: edc_check(E). Without reading the usb: decode=False.
EDC_CHECK = edc_check(E, only_problems=True)

# %% PHI + PRINT: ice solid fraction, grain size / sampling height, temperature, videos attached to every test, overview csv, one print per test ==========
# all attached by load_expedition(). RELOAD_PHI / RELOAD_ICE_CHAR / RELOAD_VIDEOS / RELOAD_PIV re-read the phi results / ice summaries /
# LOG_videos.xlsx without reloading everything (then re-run SAVE).
if RELOAD_PHI:
    attach_phi(E.ref_pool if E.ref_pool is not None else E)
if RELOAD_ICE_CHAR:
    attach_ice_char(E.ref_pool if E.ref_pool is not None else E)
if RELOAD_VIDEOS:
    attach_videos(E.ref_pool if E.ref_pool is not None else E)
if RELOAD_PIV:
    PIV_RUNS = attach_piv(E.ref_pool if E.ref_pool is not None else E)
if SAVE_PHI_MATCH_CSV:
    save_metadata_matching(E)     # log_rheo_metadata_matching_<date-time>.csv (phi, ice, temperature, videos with their paths)
if SAVE_OVERVIEW_CSV:
    OVERVIEW_PATH, OVERVIEW = save_metadata_overview(E)   # test_metadata_overview_<date-time>.csv: ticks, what each test lacks
check_phi_consistency(E)          # re-reads the results csv and compares every attached phi value
check_ice_char_consistency(E)     # re-reads the ice characterisation summaries and compares every attached value
if PRINT_ALL_TESTS:
    print_all_tests(E)            # one block per test (reference days included), all the info of its Experiment


# %% SAVE the loaded expedition for CASCADES26_plots_v5.py ========================================================
# Saves E (+ reference pool, phi, temperature, matching, issues) as CACHE_FOLDER/expedition_<date-time>.pkl and expedition_latest.pkl.
CACHE_PATHS = save_expedition(E)


# %% DEBUG: phi vs station rebuilt from the tests (not saved) ======================================================
# Same layout as phi_methods_per_mode_station.png of the solid-fraction script: any difference = a linking problem.
# plot_phi_debug(E)


# %% Stop the console log (optional) =============================================
# stop_console_log()