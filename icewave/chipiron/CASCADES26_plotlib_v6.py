"""
CASCADES26_plotlib_v6.py -- ALL the functions of the CASCADES26 Chipiron plots (moved out of CASCADES26_plots_v7.py, content unchanged
except the changes listed below). It is imported by the plotting script CASCADES26_plots_v12.py, which only holds the settings and
the calls (one cell per plot). Do not run this file: edit the settings in the plotting script.

HOW THE SETTINGS REACH THE FUNCTIONS
    The UPPER-CASE names of the block DEFAULT SETTINGS below are the settings. Their values here are only defaults: the plotting script
    sets its own and calls apply_settings(globals()) at the top of every cell, which copies them here. Many functions read them as
    module globals (e.g. GEAR_RATIO, USE_EFFECTIVE_ADC, RAW_*, NL_*); local_settings(...) changes some of them for one block only.
    After editing THIS file in Spyder: importlib.reload(cp) (or restart the kernel), then re-run the cells.

CHANGES in v6 (compared with v4)
    - _di_smooth_deriv: time step = MEAN stamp spacing (new _di_dt), no longer the median. The phone stamps are quantised (8.3 or 12.4 ms
      for a 10 ms telemetry): the median gave 8.3 ms, dOmega/dt 20 % too large and J 20 % too small.
    - fit of the reference (_di_design, _di_fit_model, _di_fit_bootstrap; PLOT 4 and PLOT 7): lag of the current (DI_FIT_LAG, GM_FIT_LAG),
          I_mod = c0 + C tanh(Omega / Omega0) + b Omega + J dOmega/dt      tau dI_ref/dt + I_ref = I_mod      (tau = 0: the v4 model)
      tau fitted between 0 and DI_MAX_CURRENT_LAG_S. Checked on empty minus empty (13/11 11:11:08 and 13:31:13, 500 rpm, 0.5 Hz): largest
      leftover 0.049 A without it, 0.015 A with it.
    - grey band (DI_BAND, GM_BAND_ERR; new _di_ref_band, _di_band_eval): reference minus its OWN fit, averaged over the cycles, largest |value|
      at each |Omega| / Omega_max. Drawn on the Delta I panels of PLOT 4 and added to the systematic errors of Delta I, G', G'', tan(delta).
    - removed: GM_SHEARBAND_RADIUS (the strain always uses the blade radius of the day metadata).

CHANGES in v4 (compared with v3)
    - plot_moduli (PLOT 7): width of the sheared band taken TEST BY TEST from the PIV (loader v8), definition chosen by shearband_option
      (GM_SHEARBAND_OPTION: threshold | exp | gauss | plateau | plateau_d0 | plateau_lambda | best | fixed); tests without one: median of
      the day, flagged on the figure (new shear_band_for). Its uncertainty goes into gamma_0, G' and G''. New column of panels: delta used.
      R of the strain factor R / delta = blade radius of the day metadata, as before.
    - metadata_lines (PLOT 1): one line with the PIV / shear band of the test.

CHANGES in v3 (compared with v2)
    - plot_moduli (PLOT 7): quality of the lock-in fit checked and flagged (new _gm_phasor_stats, _gm_freq_check; settings GM_MIN_SNR,
      GM_MIN_R2_GDOT, GM_MAX_PHASE_DRIFT_DEG, GM_REFIT_FREQ, GM_DROP_FLAGGED): SNR of tau and gamma_dot, R^2 and A3/A1 of the motion,
      phase drift (real f != f_cmd -> refit at the measured f), lock-in amplitude / phase errors in the error bars, flagged tests marked x.

CHANGES in v2 (compared with CASCADES26_plotlib_v1.py)
    - amplitude_spectrum: noise="rest" now uses the noise SPECTRUM measured at rest (parts of the record before / after the test, same
      bins as the test spectrum; coloured noise kept), "local" = the old flat white level; sigma= given keeps the old white "rest".
      Returns level_f (noise level per bin) and noise_used. New helper _rest_pieces; new argument rest_window.
    - _floor follows the mode actually used (noise_used): "floor" as before (default everywhere, so the plots do not change).
    - new settings SH_FFT_NOISE (PLOT 1) and RAW_FFT_NOISE (PLOT 2 and PLOT 3), default "floor".
    - plot_test_sheet (PLOT 1) draws the floor of the plotted band (_floor, harmonics left out) like the other plots, instead of the
      median over every bin up to Nyquist.

CHANGES in v1 compared with the functions of CASCADES26_plots_v7.py
    - init() imports the loader (was done at import time); load_saved_expedition calls it if needed.
    - rheo_series: new column current_A_unc (ADC-reference part of the uncertainty of the current, current_adc_unc / _ao2).
    - save_figure: subfolders=False saves the png / pdf directly in the folder (PLOT 5 -> <FIGURES_FOLDER>/debug).
    - _di_fit_model also returns coef / names / om0 / terms (used by the new _di_fit_bootstrap).
    - plot_delta_i (PLOT 4): uncertainties of the fit parameters (bootstrap over the reference cycles) and of the ADC references (test
      and reference current, speed), the symmetry text says "mean blade speed (half-PWM-step drift)" instead of "Omega zero off".
    - new: apply_settings, init, current_adc_unc, _ao2, print_test_summary (was the loop of the PLOT 2 cell), plot_nl_days (was the
      loop of the PLOT 3 cell), _di_fit_bootstrap, plot_adc_debug (PLOT 5).
    - new: plot_ramps_delta_i (PLOT 6, + _ramp_bins, _wls_line, _slope_stat_sys, _local_slope, _ramp_items; settings RA_*),
      plot_moduli (PLOT 7, + _gm_lockin, _gm_complex_modulus; settings GM_*).

CONTENTS (sections below, in this order)
    0  default settings and constants
    1  setup: settings, loader, saved expedition
    2  ADC reference, speed zero and their uncertainties
    3  rheology conversion (current -> torque -> stress, speed -> shear rate) and the generic plot_rheo
    4  debug plots: ~500 rpm ramp, .edc check, speed + temperature
    5  general plotting toolkit (style, saving, selection of the tests, labels, file names)
    6  signal processing (noise, spectra, peaks, lock-in)
    7  up / down branches and cycles of ramps, steps and sweeps
    8  older time-series plots (plot_time_series, plot_time_fft; not used by a cell, can be called by hand)
    9  PLOT 0  grain size / sampling height vs station
    10 PLOT 1  test sheets
    11 PLOT 2  raw signals of several tests
    12 PLOT 3  harmonic content and main peaks of the sines of a day
    13 PLOT 4  Delta I = I - I_ref vs Omega (reference subtraction, cycle average, symmetry, uncertainties)
    14 PLOT 5  check of the effective ADC decoding
    15 PLOT 6  ramps: Delta I vs Omega, up / down branches, lin + log-log + local slope n (plot_ramps_delta_i)
    16 PLOT 7  sines: first-harmonic moduli G', G'', tan(delta) vs strain amplitude and frequency (plot_moduli)

See the docstring of CASCADES26_plots_v8.py for the physics (rheology conversion) and the docstring of each function for what it does.
"""

import contextlib
import pickle
import re
import sys
import textwrap
import types
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

_HERE = Path.cwd()                                   # only used by the defaults below (the plotting script sets the real paths)



# ##################################################################################################################################
# 0  DEFAULT SETTINGS (only defaults: the plotting script sets them, see apply_settings) AND CONSTANTS
# ##################################################################################################################################

# ======================= 0. LOADER AND SAVED EXPEDITION ============================================================================
LOADER_FILE = _HERE / "CASCADES26_load_v10.py"   # the loading / matching script (its definitions are read, its cells are not run)
CACHE_FILE = None                                    # None = <CACHE_FOLDER of the loader>/expedition_latest.pkl, or a dated .pkl

# ======================= 1. PATHS (every file / folder read or written) ==========================================================
TEMP_FIG_FOLDER = None                               # speed + temperature figures (None = <chipiron folder>/figs_speed_temperature)
RHEO_FIG_FOLDER = None                               # rheology plots (None = <chipiron folder>/figs_rheology)
RAMP_OUT_FOLDER = None                               # debug ramp plot (None = <chipiron folder>/figs_ramp_debug)
FIGURES_FOLDER = _HERE / "figures"
                                                     # PLOT sections: figures_png/ and figures_pdf/ are created inside

# ======================= 2. RUN SWITCHES (booleans and what is loaded) ============================================================
SAVE_TEMP_FIGS = False             # SPEED + TEMPERATURE cell: save one png per test (never overwrites)
SHOW_TEMP_FIGS = False             # SPEED + TEMPERATURE cell: show the figures (False: saved and closed)
CONVERT_SPEED_TO_BLADE = True     # rheology plots: motor rpm -> blade speed (gearhead ratio)
CONVERT_OMEGA2SHEAR_RATE = False   # rheology plots: blade speed -> shear rate [1/s] (implies CONVERT_SPEED_TO_BLADE)
CONVERT_I2TORQUE = False          # rheology plots: motor current [A] -> torque on the blade shaft [N m]
CONVERT_I2STRESS = False           # rheology plots: torque -> shear stress [Pa], uniform-stress vane (implies CONVERT_I2TORQUE)
CONVERT_I2FRICTION = False        # rheology plots: torque -> effective friction coefficient mu (granular model, wins over stress)
RHEO_SUBTRACT_REF = "empty_ref"   # rheology: reference whose current is subtracted (friction): None | "empty_ref" | "ninja_ref" | "saltwater_ref"
SAVE_RHEO_PLOTS = True           # rheology plots: save the png (never overwrites) in RHEO_FIG_FOLDER
SHOW_RHEO_PLOTS = True         # rheology plots: show them
DBG_SAVE = False                  # debug ramp plot (commented out at the bottom): save the png
DBG_SHOW = False                  # debug ramp plot: show the figure

# ======================= 3. HARDWARE: ADC, wiring, motor, gearhead =================================================================
DBG_ADC_VREF_VALID = 4.85 #5.06 old         # GENERAL ADC full scale [V]: used for every test when USE_EFFECTIVE_ADC is False,
                                  # and for the tests without an effective value (loader ADC CHECK not run / no estimate)
DBG_ADC_VREF_UNC = 0.0            # [V] uncertainty given to the general value (propagated to Omega when OMEGA_ADC_UNC)
USE_EFFECTIVE_ADC = True          # True: decode each test (and its reference) with ITS effective ADC reference (e.adc_vref_eff, loader
                                  # ADC CHECK); False: DBG_ADC_VREF_VALID for every test. See the cell ADC REFERENCE + OMEGA ZERO.
ZERO_OMEGA = True                 # True: speed shifted so that 0 is the TRUE 0 rpm of the test (reversal of a sine, else its rest)
OMEGA_ADC_UNC = True              # True: uncertainty of the ADC reference (and of the zero) propagated to Omega (bands of every plot)
GEAR_RATIO = 1183 / 18            # GP 52 C (223091): 65.72 motor turns per blade turn (motor speed / GEAR_RATIO = blade speed)
MOTOR_KM_NM_PER_A = 48.1e-3       # EC-i 52 (574741) torque constant [N m / A] (= 1 / speed constant 198 rpm/V)
GEAR_EFFICIENCY = 0.75            # GP 52 C MAXIMUM efficiency (3 stages); lower at small loads -> calibrate if possible
MOTOR_NO_LOAD_CURRENT_A = 0.716   # EC-i 52 no-load current at 4720 rpm (information only: the reference subtraction removes friction)
RHEO_KM_REL_UNC = 0.05            # relative uncertainty on the torque constant (motor tolerance)
RHEO_EFFICIENCY_REL_UNC = 0.15    # relative uncertainty on the gearhead efficiency (load dependent, not calibrated)

# ======================= 4. GEOMETRY / RHEOLOGY ===================================================================================
RHEO_BOTTOM_TERM = "auto"         # bottom (blade-tip) term of the vane torque: "auto" (only if the tip is in frazil) | True | False
TANK_SIZE_CM = (30.0, 30.0, 35.5) # frazil tank: square 30 x 30 cm, 35.5 cm high (README 10.5)
RHEO_TANK_RADIUS_CM = 15.0        # cylinder replacing the square tank for the gap correction (inscribed: 15 cm; same area: 16.9 cm)
RHEO_SHEAR_RATE_MODEL = "couette" # "couette" (2 Omega / (1 - (R/R_t)^2)) | "wide_gap" (2 Omega) | "shear_band" (R Omega / delta)
RHEO_SHEAR_BAND_CM = None         # delta, width of the sheared band at the vane edge [cm] (from the videos); needed by "shear_band"
RHEO_PRESSURE_PROFILE = "buoyant" # friction model: "buoyant" (floating frazil, P from the frazil / water interface up) | "hydrostatic"
RHEO_JANSSEN_K = 1.0              # friction model: Janssen coefficient K (paper: 1.0 +/- 0.5)
RHEO_JANSSEN_K_UNC = 0.5
RHO_ICE = 917.0                   # [kg/m3]
RHO_WATER = 1025.0                # sea water [kg/m3]
RHEO_RHO_EFF = None               # effective density of the granular pressure [kg/m3]; None = from phi_s and the profile (see docstring)
GRAIN_SIZE_MM = None              # grain size for the inertial number [mm]; None = e.grain_size (processed image csv, assumed in mm)
RHEO_GEOM_UNC_CM = 0.5            # uncertainty on the measured heights / radius [cm] (propagated to the stress)

# ======================= 9. PLOTTING PARAMETERS ===================================================================================
DBG_APPLY_EXCEPTIONS = True       # tests excluded in Exceptions.xlsx are NOT drawn (listed in the console)
TEMP_PLOT_STATUSES = ("matched", "split", "long_file", "shared", "partial")   # temperature statuses drawn in SPEED + TEMPERATURE
RHEO_FIG_DPI = 150                # dpi of the saved rheology plots
RAMP_TEST_TYPE = "ramp"           # debug ramp plot: test_type of the ramps
RAMP_RPM = 500.0                  # debug ramp plot: the ramp whose max speed is ~ this [rpm]
RAMP_RPM_TOL = 50.0               # debug ramp plot: |speed_max_rpm - RAMP_RPM| below this
EDC_GAIN_TOL = 0.05               # edc_ramp_check: |measured peak / planned peak - 1| above this = flagged
USE_TEX = False                   # PLOT sections: True = real LaTeX for all text (needs MiKTeX / TeX Live); False = LaTeX-looking maths
FIG_FONT_SIZE = 11                # PLOT sections: font size
FIG_DPI = 200                     # PLOT sections: dpi of the png
SAVE_PDF = False                  # PLOT sections: also save a pdf next to the png (False = png only, much faster for the sheets)
# ##################################################################################################################################

# ---- ADC reference + speed zero
OMEGA_REST_MARGIN_S = 0.5         # fallback zero: rest = t < -this before the first command
OMEGA_REST_ZERO_UNC_RPM = 3.0     # fallback zero uncertainty [rpm motor] (rest vs true zero, 15/11: within +-3 rpm)

# ---- PLOT 0
GS_COLS = ("grain_flocs", "grain_crystals")          # panels: grain_flocs | grain_crystals | crystal_intercept | sampling_height
GS_SHOW_OTHER_SAMPLES = True                         # re-reads the summaries (ICE_CHAR_ROOT of the loader)
GS_PLOT_HEIGHT = True                                # second figure: sampling height vs station
GS_SAVE = False

# ---- PLOT 1
# ---- WHICH TESTS (None = no restriction; one value or a list)
SH_DAYS = None                   # e.g. ["2026-11-15"]
SH_TESTS = None                   # e.g. [("2026-11-15", "10-23-16")]
SH_STATIONS = None
SH_MEDIA = None                   # e.g. ["frazil", "labgrown_frazil", "saltwater", "air-empty"]
SH_TEST_TYPES = None              # None = every type (unknown / rest too: sheet with the metadata only)
SH_EXTRA = {}                     # any other E.filter criterion
SH_INCLUDE_REFERENCES = True      # tests of the reference days too
SH_APPLY_EXCEPTIONS = True      # False = ALL tests (the excluded ones are marked EXCLUDED in the text)
SH_USABLE_ONLY = True          # False = undecodable usb too (sheet with the metadata, empty signal panels)
# ---- HOW
SH_PAIR_UPDOWN = True
SH_SPLIT_CYCLES = True            # a test whose input makes several up / down cycles -> one sheet per cycle
SH_PAIR_MAX_GAP_H = None          # pair only if the two tests started within this many hours (None = same day, any gap)
SH_REF = "empty_ref"              # current subtracted in row 4: "no_ref" | "empty_ref" | "ninja_ref" | "saltwater_ref"
SH_VREF = DBG_ADC_VREF_VALID
SH_T_MIN, SH_POST_S = -5.0, 5.0   # time window of the non-coloured tests: [T_MIN, end of the test + POST_S] s
SH_NOISE_SOURCE = "rest"          # bands of rows 1, 2, 4: noise with the motor at rest ("rest") | "local"
SH_TEMP_UNC_C = 1              # temperature band [°C] (Exelog accuracy), None = no band
SH_FFT_SEG_PERIODS = 8            # Welch segments of this many periods of the commanded frequency (None = one segment)
SH_FFT_DETREND, SH_FFT_WINDOW = "linear", "hann"
SH_FFT_LOGY, SH_FFT_FMAX = True, None
SH_FFT_NOISE = "floor"            # noise level of the spectra: "floor" (during the test) | "rest" (spectrum at rest) | "local" (white)
SH_MODEL = dict(GEAR_EFFICIENCY=0.75)   # conversion settings (only used by converted quantities)
SH_MAX_FIGURES = 1000
SH_USE_TEX = USE_TEX

# ---- PLOT 2
# ---- WHICH TESTS (None = no restriction; one value or a list)
RAW_DAYS = ["2026-11-15"]
RAW_TESTS = None                  # e.g. [("2026-11-15", "12-35-23")]  (':' accepted in the time)
RAW_STATIONS = None
RAW_TEST_TYPES = ["sine"]         # e.g. ["sine", "sweep"]
RAW_EXTRA = None    # any E.filter criterion: amp_rpm=500 | freq_hz=0.5 | freq_hz=[0.2, 0.5] | amp_rpm=between(450, 550)
RAW_PREDICATE = None              # any condition on the test, e.g. lambda e: e.temp_df is not None and len(e.videos) > 0
RAW_INCLUDE_REFERENCES = False    # tests of the reference days too
RAW_APPLY_EXCEPTIONS = True       # tests excluded in Exceptions.xlsx are not plotted
# ---- HOW
RAW_ONE_FIGURE_PER_TEST = True   # False: all the selected tests on the same sheet | True: one sheet per test
RAW_COLOR_BY = "freq_hz"          # "test" (one colour per test) | any test field: "freq_hz", "amp_rpm", "mean_rpm", "station", "time"...
RAW_CMAP = "viridis"              # colour map for numerical fields (freq_hz, amp_rpm...); text fields use tab10
RAW_SPEED_COL = "omega_rad_s"     # "omega_rad_s" (blade, rad/s) | "blade_rpm" | "motor_rpm"
RAW_SHOW_INPUT = True             # commanded speed (input log), dashed, in the Omega panel
RAW_T_MIN, RAW_POST_S = -5.0, 5.0 # time window: [T_MIN, end of the test + POST_S] s
RAW_TEMP_CHANNELS = None          # None = every channel of the test | e.g. ["Channel 2", "Channel 3"]
RAW_TEMP_COLORS = {"Channel 1": "tab:gray", "Channel 2": "tab:cyan", "Channel 3": "tab:blue", "Channel 4": "tab:purple"}
RAW_TEMP_UNC_C = 1                # temperature uncertainty [°C] (Exelog accuracy); None = not drawn
RAW_TEMP_UNC_STYLE = "bar"         # "bar": one error bar at the end of each curve (readable with many curves) | "band": band along it
RAW_NOISE_SOURCE = "rest"         # bands of I and Omega: "rest" (noise with the motor at rest) | "local"
RAW_LOGX = False                  # log time axis
RAW_LOGY = dict(I=False, W=False, T=False)   # log y per time panel (|I| and |Omega| are drawn in log)
RAW_FFT = True                    # spectra row for sines / sweeps
RAW_FFT_SEG_PERIODS = 8           # Welch segments of this many periods of f_command (None = one segment, finest resolution)
RAW_FFT_DETREND, RAW_FFT_WINDOW = "linear", "hann"
RAW_FFT_LOGX, RAW_FFT_LOGY = False, True
RAW_FFT_FMAX = "auto"             # [Hz] upper limit of the spectra: a number | "auto" (10 x the highest f_command) | None (Nyquist)
RAW_FFT_HARMONICS = 10            # dotted lines at f, 2f, ..., n f (0 = none); also the harmonics printed in the console
RAW_FFT_FLOOR = "plotted"         # noise level: "plotted" = median of the spectrum over the plotted band, harmonic bins left out
                                  # (the floor you see) | "all" = median over every bin up to Nyquist (lower: mostly high-f bins)
RAW_FFT_NOISE = "floor"           # noise level of the I / Omega spectra (PLOT 2 and PLOT 3): "floor" = noise DURING the test, read off
                                  # the spectrum (motor noise included: the right reference to call a peak real) | "rest" = noise
                                  # spectrum with the motor at rest (sensor only; rest = outside the test in [RAW_T_MIN, end + POST_S])
                                  # | "local" = white noise of the local std. Temperature spectra: always "floor" (rest too short)
RAW_PEAK_LABEL = True             # write the frequency of the main peak of each spectrum (if it stands RAW_PEAK_SNR above the floor)
RAW_PEAK_SNR = 10.0               # main peak / noise level needed to label it
RAW_PHI_ALL = True                # legend: every phi_s characterisation linked to the test (it1, it2...), headline marked *
RAW_T_FFT = True                  # sines / sweeps: 3rd spectrum = temperature (does T oscillate with the motor?)
RAW_T_FFT_CHANNELS = None         # None = the channels drawn in the T panel | e.g. ["Channel 3"]
RAW_T_FFT_SEG_PERIODS = None      # None = ONE segment = Hann-windowed FFT of the whole test (best for a tone in a short, slowly sampled
                                  # record) | n = Welch segments of n periods (smoother floor, coarser resolution)
RAW_T_LOCKIN_SIGMA = 5.0          # console: T 'follows the motor' if its lock-in amplitude at f_command is above this many sigma
RAW_T_PEAK_SNR = 5.0              # T spectrum: main peak / floor needed to label it (T records are short: lower than RAW_PEAK_SNR)
RAW_T_DETREND_ORDER = 1           # T spectrum + lock-in: polynomial (in t) removed from T over the test window before the FFT.
                                  # 0 = mean only, 1 = mean + linear drift (what was done before), 2 = also the curvature of a slow drift
RAW_T_PEAK_FMIN = "auto"          # [Hz] T main peak searched above this: "auto" = 4 frequency bins (4 / test duration) | a number | 0
RAW_VREF = DBG_ADC_VREF_VALID
RAW_SAVE, RAW_SAVE_PDF, RAW_SHOW = True, True, True
RAW_MAX_FIGURES = 40
RAW_USE_TEX = USE_TEX

# ---- PLOT 3
# ---- WHICH TESTS
NL_DAYS = ["2026-11-15"]          # one pair of figures per day
NL_STATIONS = None
NL_EXTRA = None                   # any E.filter criterion, e.g. dict(amp_rpm=between(400, 600))
NL_PREDICATE = None
NL_APPLY_EXCEPTIONS = True
# ---- WHAT
NL_N_HARMONICS = 7                # harmonics up to N
NL_K = None                       # None = 2, 3, ..., N (one row each) | e.g. [3, 5, 7] (odd only) | [3] (one row)
NL_FFT_SEG_PERIODS = RAW_FFT_SEG_PERIODS   # same spectra as PLOT 2 (Welch segments of this many periods)
NL_AMP_SOURCE = "input"           # "input": commanded amplitude on the blade | "measured": lock-in amplitude of Omega at f_cmd
NL_SPEED_COL = "omega_rad_s"      # Omega used for its spectrum and for the measured amplitude
NL_HOLLOW_BELOW_FLOOR = 3.0       # figure A: A_k < this x noise floor -> hollow marker (ratio = upper bound)
NL_T_CHANNELS = None              # None = every channel of the test | e.g. ["Channel 3"]
NL_T_MARKERS = {"Channel 1": "P", "Channel 2": "^", "Channel 3": "v", "Channel 4": "D"}
NL_PEAK_NORMALISED = False        # figure B: y = f_peak / f_cmd instead of f_peak
NL_CONNECT = False                # True: join the tests of a group by a thin line
NL_DODGE = 0.012                  # horizontal shift between I, Omega, T markers of one test (fraction of the x range)
NL_LOGX = dict(freq=False, amp=False)   # log x for the frequency axis / the amplitude axis
NL_LOGY_RATIO = False              # figure A: log y
NL_CMAP_AMP, NL_CMAP_FREQ = "plasma", "viridis"
NL_SAVE, NL_SAVE_PDF, NL_SHOW, NL_SAVE_CSV = True, False, True, False

# ---- PLOT 4
# ---- WHICH TESTS
DI_DAYS = ["2026-11-15"]
DI_TESTS = None                   # e.g. [("2026-11-15", "11-09-40")]
DI_STATIONS = None
DI_EXTRA = None                   # any E.filter criterion, e.g. dict(amp_rpm=50) | dict(freq_hz=[0.2, 0.5])
DI_PREDICATE = None
DI_APPLY_EXCEPTIONS = True
# ---- HOW
DI_METHOD = "fit_ref"             # "fit_ref" | "time_aligned" | "lookup" | "none" (see above)
DI_PHASE_AVG = True               # also average Delta I over the cycles (any method)
DI_SYMMETRY = True                # last panel: loop + its mirror by central symmetry, symmetrised loop +/- even part
DI_SYM_MAX_MEAN_RPM = 1.0         # symmetry only for sines with |mean_rpm| (motor) below this
DI_REF = "empty_ref"              # reference: "empty_ref" | "ninja_ref" | "saltwater_ref"
DI_VREF = None                    # None = the general logic (cell ADC REFERENCE + OMEGA ZERO: effective reference of each test if
                                  # USE_EFFECTIVE_ADC, else DBG_ADC_VREF_VALID). A number forces it as the GENERAL value for PLOT 4 only
                                  # (still replaced by the effective values when USE_EFFECTIVE_ADC is True).
DI_ZERO_SPEED_AT_REST = False     # extra local zeroing (Omega -= its mean at rest, test and reference). Leave False when ZERO_OMEGA is
                                  # True: the global zero (reversal of the sine) is better, and this would replace it by the rest mean
DI_REST_MARGIN_S = 0.5
DI_MIN_PWM_STEPS = 10             # sine amplitude in 8-bit PWM steps below which it is a staircase, not a sine
DI_SKIP_STAIRCASE = True          # True: staircase sines skipped | False: drawn, title marked STAIRCASE
DI_FIT_LAG = True                 # fit_ref: the model current goes through a first-order low-pass (time constant tau fitted) = lag of the current
DI_MAX_CURRENT_LAG_S = 0.06       # largest tau tried [s] (PLOT 4 and PLOT 7)
DI_BAND = True                    # fit_ref: grey band = what the reference minus its own fit leaves (Delta I inside it is not resolved), in the errors too
DI_FIT_POSITIVE = True            # fit_ref: C, b, J >= 0 (bounded least squares); False = free signs
DI_T_START = 0.0                  # [s] analysis window starts here after the first motor command (e.g. 2 periods: drop the start-up;
                                  # matters for the symmetry: the start-up transient is not symmetric)
DI_MAX_LAG_S = 1.0                # time_aligned: lags searched in [-DI_MAX_LAG_S, +DI_MAX_LAG_S]
DI_DERIV_SMOOTH_S = 0.2           # fit_ref / lookup: Savitzky-Golay window [s] for dOmega/dt (and the smoothed Omega)
DI_MODEL_TERMS = ("offset", "dry", "viscous", "inertia")   # fit_ref: drop a term to test whether it matters
DI_PHASE_BINS = 60                # phase bins per cycle (made even: the symmetry pairs bin j with bin j + n/2)
DI_SPEED_BINS = 25                # lookup: Omega bins over the reference's speed range
DI_SPEED_BIN_MIN = 5              # lookup: bins with fewer reference points are not used
DI_COLOR_BY_TIME = True
DI_CMAP = "viridis"
DI_UNC = True                     # uncertainties: noise at rest + ADC reference (test and reference current, speed) + fit
DI_FIT_BOOT = 100                 # fit_ref: bootstrap draws over the reference cycles for the fit uncertainty (0 = none)
DI_NOISE_SOURCE = "rest"
DI_SAVE, DI_SAVE_PDF, DI_SHOW = True, False, True
DI_MAX_FIGURES = 60
DI_USE_TEX = USE_TEX

# ---- PLOT 5: ADC decoding check (plot_adc_debug)
ADCDBG_DAYS = None                # e.g. ["2026-11-15"]
ADCDBG_TESTS = None               # e.g. [("2026-11-15", "12-17-49")]
ADCDBG_TEST_TYPES = None          # e.g. ["sine", "ramp"]
ADCDBG_EXTRA = None
ADCDBG_INCLUDE_REFERENCES = True
ADCDBG_APPLY_EXCEPTIONS = True
ADCDBG_GENERAL_VREF = DBG_ADC_VREF_VALID   # the "general" reference drawn in grey
ADCDBG_SPEED_COL = "motor_rpm"    # "motor_rpm" | "blade_rpm" | "omega_rad_s"
ADCDBG_ZERO_OMEGA = False         # False: raw decoding (a wrong reference shows as a zero offset too) | True: both zeroed
ADCDBG_SHOW_INPUT = True
ADCDBG_T_MIN, ADCDBG_POST_S = -5.0, 5.0
ADCDBG_TOL_V = 1e-3               # effective reference drawn only if it differs from the general one by more than this [V]
ADCDBG_SAVE, ADCDBG_SAVE_PDF, ADCDBG_SHOW = True, False, False
ADCDBG_MAX_FIGURES = 200

# ---- PLOT 6: ramps, Delta I vs Omega, lin + log-log + local slope (plot_ramps_delta_i)
RA_DAYS = None
RA_TESTS = None
RA_STATIONS = None
RA_MEDIA = None
RA_TEST_TYPES = ["ramp"]
RA_EXTRA = None
RA_PREDICATE = None
RA_APPLY_EXCEPTIONS = True
RA_GROUP_MODE = "cycle"           # "cycle" | "test" | "all"
RA_PAIR_MAX_GAP_H = None
RA_COLOR_BY = "ramp_time"         # "all" mode: "ramp_time" | "branch" | any test field
RA_CMAP = "viridis"
RA_REF = "empty_ref"
RA_REQUIRE_REF = True
RA_VREF = None
RA_SPEED_COL = "omega_rad_s"
RA_DROP_TOP_PLATEAU = False
RA_THETA_MIN_DEG = 0.0
RA_N_BINS = 30
RA_OMEGA_MIN = 0.01
RA_BIN_MIN = 5
RA_SIG = 2.0
RA_SLOPE_WINDOW = 5
RA_FIT_RANGE = None
RA_ADC_UNC = True
RA_SHOW_RAW = True
RA_RAW_EVERY = 5
RA_MODEL = dict(GEAR_EFFICIENCY=0.75)
RA_SAVE, RA_SAVE_PDF, RA_SHOW, RA_SAVE_CSV = True, True, True, False
RA_MAX_FIGURES = 60
RA_USE_TEX = USE_TEX

# ---- PLOT 7: sines, G' and G'' (plot_moduli)
GM_DAYS = None
GM_TESTS = None
GM_STATIONS = None
GM_EXTRA = None
GM_PREDICATE = None
GM_APPLY_EXCEPTIONS = True
GM_REF = "empty_ref"
GM_METHOD = "fit_ref"             # "fit_ref" | "none"
GM_MODEL_TERMS = ("offset", "dry", "viscous", "inertia")
GM_FIT_POSITIVE = True
GM_FIT_LAG = True                 # as DI_FIT_LAG
GM_BAND_ERR = True                # leftover of the reference fit (grey band of PLOT 4) added to the errors of G', G'' and tan(delta)
GM_DERIV_SMOOTH_S = 0.2
GM_FIT_BOOT = 100
GM_VREF = None
GM_MODEL = dict(GEAR_EFFICIENCY=0.75, RHEO_SHEAR_RATE_MODEL="shear_band", RHEO_SHEAR_BAND_CM=1.0, RHEO_BOTTOM_TERM="auto")
GM_BAND_UNC_CM = 0.5              # uncertainty of RHEO_SHEAR_BAND_CM (used only when delta is "fixed")
GM_SHEARBAND_OPTION = "gauss"     # "threshold" | "exp" | "gauss" | "plateau" | "plateau_d0" | "plateau_lambda" | "best" | "fixed"
GM_SHOW_DELTA = True              # 4th column of panels: delta used for each test
GM_T_START_PERIODS = 2.0
GM_MIN_PWM_STEPS = 10
GM_SKIP_STAIRCASE = True
GM_MIN_SAMPLES_PER_CYCLE = 8
GM_NL_THRESHOLD = 0.1
GM_MIN_SNR = 5.0                  # |phasor| / its noise below this (tau or gamma_dot) -> flagged "low SNR" (phase ~ 1/SNR rad)
GM_MIN_R2_GDOT = 0.95             # fraction of gamma_dot (offset + drift removed) explained by the sine at f below this -> flagged
GM_MAX_PHASE_DRIFT_DEG = 10.0     # phase of the motion drifting more than this over the record = real f != commanded f
GM_REFIT_FREQ = True              # True: then everything is refitted at the measured f (column f_fit_hz) | False: flagged only
GM_DROP_FLAGGED = False           # True: flagged tests left out of the figure (kept in the table) | False: drawn with a black x
GM_CHECK_REF = True
GM_FIGURE_BY = "date"
GM_LOGX = dict(gamma=True, freq=True)
GM_LOGY = True
GM_CMAP_FREQ, GM_CMAP_GAMMA = "viridis", "plasma"
GM_SAVE, GM_SAVE_PDF, GM_SHOW, GM_SAVE_CSV = True, True, True, True
GM_USE_TEX = USE_TEX




# ======================= constants (not settings) ==================================================================================
LOADER_MODULE_NAME = "cascades26_loader"          # same name as in the loader (classes of the pickled objects)
RUN_CELLS_MARKER = "# %% ===== RUN CELLS"         # the loader is read down to this line (definitions only)
LOADER = None                                     # the loader module, set by init()
FS_ADC = 1023                                     # ADC full scale in counts (2^bits - 1), set by init() from the loader
_FROM_LOADER = ("Experiment", "between", "ExperimentSet", "GEOM_DERIVED", "GEOM_FIELDS", "ROOT_FOLDER", "TEMP_CHANNEL_LABELS",
                "excluded_from_plots", "load_input_profile", "load_run", "test_onset_s", "usb_usable")   # bound here by init()
Experiment = between = ExperimentSet = GEOM_DERIVED = GEOM_FIELDS = ROOT_FOLDER = TEMP_CHANNEL_LABELS = None
excluded_from_plots = load_input_profile = load_run = test_onset_s = usb_usable = None
_AO1_CACHE = {}                                   # .edc path -> (V0, k) of the speed output
_AO2_CACHE = {}                                   # .edc path -> (V0, k) of the current output
_SHEAR_WARNED = set()                         # warnings already printed by shear_rate_factor
# Columns of rheo_series() that can be plotted -> (axis label, uncertainty column or None, family, short name for the file name)
QUANTITIES = {
    "t_s":             (r"$t$ (s)", None, "time", "t"),
    "motor_rpm":       (r"$\omega_\mathrm{motor}$ (rpm)", "motor_rpm_unc", "speed", "wmotor"),
    "blade_rpm":       (r"$\Omega$ (rpm)", "blade_rpm_unc", "speed", "Omega-rpm"),
    "omega_rad_s":     (r"$\Omega$ (rad s$^{-1}$)", "omega_rad_s_unc", "speed", "Omega"),
    "shear_rate_1_s":  (r"$\dot{\gamma}$ (s$^{-1}$)", "shear_rate_1_s_unc", "speed", "gammadot"),
    "theta_deg":       (r"$\theta$ ($^\circ$)", None, "angle", "theta"),
    "current_A":       (r"$I$ (A)", None, "current", "I"),
    "current_net_A":   (r"$\Delta I = I - I_\mathrm{ref}$ (A)", None, "current", "dI"),
    "torque_Nm":       (r"$\Gamma$ (N m)", "torque_Nm_unc", "load", "torque"),
    "stress_Pa":       (r"$\tau$ (Pa)", "stress_Pa_unc", "load", "tau"),
    "mu":              (r"$\mu$", "mu_unc", "load", "mu"),
    "inertial_number": (r"$\mathcal{I}$", None, "other", "Iin"),
}
# colours of the up / down phases (commanded |speed| or sweep amplitude increasing / decreasing)
UPDOWN_STYLE = {1: ("tab:red", r"commanded $|\omega|$ increasing"), -1: ("tab:blue", r"commanded $|\omega|$ decreasing"),
                0: ("0.45", "at rest")}
AMP_UPDOWN_STYLE = {1: ("tab:red", "amplitude increasing"), -1: ("tab:blue", "amplitude decreasing"), 0: ("tab:red", None)}
LINESTYLES = ["-", "--", "-.", ":"]
PAIR_STYLE = {"up": ("tab:red", "up"), "down": ("tab:blue", "down")}   # colours of the two tests of an up / down pair   # colours of the two tests of an up / down pair
OSCILLATORY_TYPES = ("sine", "sweep", "sweep_stepped")   # tests with a commanded frequency (Welch segments, f_command line)   # tests with a commanded frequency (Welch segments, f_command line)
UPDOWN_TYPES = ("sweep", "sweep_stepped", "ramp", "steps")   # tests whose input goes up and / or down: coloured by branch   # tests whose input goes up and / or down: coloured by branch
BRANCH_STYLE = {"up": ("tab:red", "up (input increasing)"), "down": ("tab:blue", "down (input decreasing, time reversed)"),
                "all": ("tab:green", None)}
TEMP_LS = {"Channel 1": "-", "Channel 2": "--", "Channel 3": "-.", "Channel 4": ":"}
ICE_COLS_LABEL = {"grain_flocs": "flocs analysis", "grain_crystals": "crystals analysis", "crystal_intercept": "crystal mean intercept",
                  "sampling_height": "frazil sampling height"}
FIELD_LABELS = {"freq_hz": (r"$f$", "Hz"), "amp_rpm": (r"$A$", "rpm"), "mean_rpm": (r"$\bar\omega$", "rpm"), "hold_rpm": (r"$\omega$", "rpm"),
                "duration_s": (r"$T_\mathrm{test}$", "s"), "cycles": (r"$N_\mathrm{cycles}$", "")}
DI_METHODS = ("fit_ref", "time_aligned", "lookup", "none")
DI_METHOD_LABEL = {"fit_ref": "fit of the reference", "time_aligned": "time-aligned reference", "lookup": "lookup table of the reference",
                   "none": "no subtraction"}



# ##################################################################################################################################
# 1  SETUP: settings of the plotting script, the loader (definitions only), the saved expedition
# ##################################################################################################################################

def apply_settings(ns):
    """Copy the settings of the plotting script into this module.
    ns = globals() of the plotting script: every UPPER-CASE name that is also a setting of this module (see DEFAULT SETTINGS) replaces
    the module value. Called at the top of every cell of the plotting script, so a setting edited there is used when the cell is re-run.
    Returns the list of names copied."""
    g = globals()
    done = []
    for k, v in ns.items():
        if k.isupper() and k in g and not k.startswith("_"):
            g[k] = v
            done.append(k)
    return done


@contextlib.contextmanager
def local_settings(**kw):
    """Temporarily replace module settings (RHEO_SHEAR_RATE_MODEL=..., GEAR_EFFICIENCY=...) for one plotting section, then restore them."""
    g, old = globals(), {}
    for k, v in kw.items():
        if k not in g:
            raise KeyError(f"local_settings: unknown setting '{k}'")
        old[k] = g[k]
        g[k] = v
    try:
        yield
    finally:
        g.update(old)


def import_loader(path=None):
    """Execute the loader file down to its RUN CELLS line (definitions and settings only: nothing is loaded, nothing is matched)
    as the module LOADER_MODULE_NAME, so that the saved Experiment objects can be rebuilt and its functions used here."""
    path = Path(path or LOADER_FILE)
    if not path.is_file():
        raise FileNotFoundError(f"loader not found: {path} (set LOADER_FILE)")
    src = path.read_text(encoding="utf-8")
    m = re.search("^" + re.escape(RUN_CELLS_MARKER), src, re.M)      # the marker at the START of a line (not its definition)
    if m is None:
        raise ValueError(f"{path.name} has no '{RUN_CELLS_MARKER}' line: not the split loader?")
    if str(path.parent) not in sys.path:
        sys.path.insert(0, str(path.parent))             # chipiron_helpers_v4, escon_edc_v3, chipiron_decode_v4 next to it
    mod = types.ModuleType(LOADER_MODULE_NAME)
    mod.__file__ = str(path)
    sys.modules[LOADER_MODULE_NAME] = mod
    exec(compile(src[:m.start()], str(path), "exec"), mod.__dict__)
    return mod


def init(loader_file=None):
    """Import the loader (definitions only, see import_loader) and bind here what the plots use from it: Experiment, between,
    ExperimentSet, GEOM_DERIVED, GEOM_FIELDS, ROOT_FOLDER, TEMP_CHANNEL_LABELS, excluded_from_plots, load_input_profile, load_run,
    test_onset_s, usb_usable, and the ADC resolution (FS_ADC). Must be called once before anything else (the plotting script does it).
    Returns the loader module."""
    global LOADER, FS_ADC
    LOADER = import_loader(loader_file)
    for name in _FROM_LOADER:
        globals()[name] = getattr(LOADER, name)
    FS_ADC = 2 ** getattr(LOADER, "ADC_BITS", 10) - 1
    return LOADER


def load_saved_expedition(path=None, loader=None):
    """-> (E, payload) from the pickle written by save_expedition() of the loader (default: expedition_latest.pkl)."""
    loader = loader or LOADER or init()
    path = Path(path or CACHE_FILE or loader.cache_folder() / "expedition_latest.pkl")
    if not path.is_file():
        raise FileNotFoundError(f"no saved expedition at {path}: run the LOAD and SAVE cells of {Path(LOADER_FILE).name} first")
    with open(path, "rb") as f:
        payload = pickle.load(f)
    E = payload["E"]
    print(f"[saved expedition] {path}  (saved {payload['saved_at']:%Y-%m-%d %H:%M:%S}, {len(E)} test(s), "
          f"{payload.get('n_pool', len(E)) - len(E)} more in the reference pool)")
    try:
        if Path(LOADER_FILE).stat().st_mtime > payload["saved_at"].timestamp():
            print(f"  ! {Path(LOADER_FILE).name} was modified after this save: re-run its LOAD + SAVE cells if the loading / matching changed")
    except OSError:
        pass
    return E, payload


# ##################################################################################################################################
# 2  ADC REFERENCE, SPEED ZERO AND THEIR UNCERTAINTIES (used by rheo_series through vref_for / omega_zero_and_unc / current_adc_unc)
#    speed n = (c Vref / FS - V0) / k ; ZERO_OMEGA subtracts the speed decoded at the true 0 rpm (loader ADC CHECK)
# ##################################################################################################################################

def _ao1(e):
    """(V0 [V], k [V per rpm]) of the speed output of the test: from the loader's ADC check, else read from its .edc. None if unknown."""
    a = getattr(e, "adc", None) or {}
    if a.get("V0_V") is not None and a.get("k_V_per_rpm"):
        return float(a["V0_V"]), float(a["k_V_per_rpm"])
    p = getattr(e, "edc_path", None)
    if p is None:
        return None
    if str(p) not in _AO1_CACHE:
        try:
            ao = LOADER.load_edc_quiet(p).ao[LOADER.WIRING.get("A1", "AO1")]
            _AO1_CACHE[str(p)] = (float(ao.offset_V), float(ao.slope_V_per_unit)) if ao.slope_V_per_unit else None
        except Exception:
            _AO1_CACHE[str(p)] = None
    return _AO1_CACHE[str(p)]


def _ao2(e):
    """(V0 [V], k [V per A]) of the CURRENT output read on A2 (WIRING of the loader, AO2) in the .edc of the test, or None.
    Used for the ADC-reference uncertainty of the current (see current_adc_unc). Cached per .edc file."""
    p = getattr(e, "edc_path", None)
    if p is None:
        return None
    if str(p) not in _AO2_CACHE:
        try:
            ao = LOADER.load_edc_quiet(p).ao[LOADER.WIRING.get("A2", "AO2")]
            _AO2_CACHE[str(p)] = (float(ao.offset_V), float(ao.slope_V_per_unit)) if ao.slope_V_per_unit else None
        except Exception:
            _AO2_CACHE[str(p)] = None
    return _AO2_CACHE[str(p)]


def vref_for(e, vref=None):
    """(Vref, dVref) [V] used to decode test e: its effective reference if USE_EFFECTIVE_ADC and it has one, else vref
    (default DBG_ADC_VREF_VALID) +/- DBG_ADC_VREF_UNC."""
    vref = DBG_ADC_VREF_VALID if vref is None else vref
    if USE_EFFECTIVE_ADC:
        v, u = getattr(e, "adc_vref_eff", None), getattr(e, "adc_vref_eff_unc", None)
        if v is not None and np.isfinite(v):
            return float(v), float(u or 0.0)
    return float(vref), float(DBG_ADC_VREF_UNC)


def omega_zero_rpm(e, vref, n_mot=None, t=None):
    """(zero [rpm motor] to subtract, its uncertainty [rpm], source) for test e decoded with vref."""
    zc, ao = getattr(e, "omega_zero_count", None), _ao1(e)
    if zc is not None and ao is not None:
        return (zc * vref / FS_ADC - ao[0]) / ao[1], float(getattr(e, "omega_zero_unc_rpm", None) or OMEGA_REST_ZERO_UNC_RPM), \
            f"loader ({getattr(e, 'omega_zero_source', None)})"
    if n_mot is not None and t is not None:
        m = (t < -OMEGA_REST_MARGIN_S) & np.isfinite(n_mot)
        if m.sum() >= 50:
            return float(np.mean(n_mot[m])), OMEGA_REST_ZERO_UNC_RPM, "rest mean (plotter)"
    return 0.0, np.nan, "none"


def omega_zero_and_unc(e, vref, dvref, n_mot, t):
    """Called by rheo_series: (motor rpm zeroed if ZERO_OMEGA, its ADC uncertainty [rpm] if OMEGA_ADC_UNC else 0)."""
    n_mot = np.asarray(n_mot, float)
    ao = _ao1(e)
    if ZERO_OMEGA:
        z, uz, _ = omega_zero_rpm(e, vref, n_mot, np.asarray(t, float))
        n = n_mot - z
        unc = np.hypot(np.abs(n) * dvref / vref, 0.0 if not np.isfinite(uz) else uz)
    else:
        n = n_mot
        unc = (np.abs(n + ao[0] / ao[1]) if ao is not None else np.full(len(n), np.nan)) * dvref / vref
    return n, (unc if OMEGA_ADC_UNC else np.zeros(len(n)))


def current_adc_unc(e, vref, dvref, current):
    """ADC-reference part of the uncertainty of the current [A], sample by sample (called by rheo_series -> column current_A_unc).
    The current is decoded as I = (c Vref / FS - V0) / k (AO2 offset V0 and scaling k of the .edc), so a relative error dVref / Vref on
    the reference gives  dI = |I + V0 / k| dVref / Vref.  With the usual AO2 (V0 = 1.999 V, k = 1.333 V/A) V0 / k = 1.5 A: the error is
    mostly a constant OFFSET (1.5 A x dVref / Vref, e.g. 2 mA for 7 mV on 4.7 V). Zeros if OMEGA_ADC_UNC is False, or the AO2 mapping /
    dVref is unknown."""
    current = np.asarray(current, float)
    ao = _ao2(e)
    if not OMEGA_ADC_UNC or ao is None or not vref or dvref is None or not np.isfinite(dvref):
        return np.zeros(len(current))
    return np.abs(current + ao[0] / ao[1]) * float(dvref) / float(vref)


def adc_summary(exps, vref=None):
    """One line per test: reference used (and where from), zero subtracted [rpm motor and rad/s blade], its uncertainty."""
    pool = sorted({id(x): x for x in (getattr(exps, "ref_pool", None) or exps)}.values(), key=lambda x: (x.date, x.time))
    n_eff = sum(getattr(e, "adc_vref_eff", None) is not None for e in pool)
    print(f"ADC REFERENCE + OMEGA ZERO: USE_EFFECTIVE_ADC={USE_EFFECTIVE_ADC}, ZERO_OMEGA={ZERO_OMEGA}, OMEGA_ADC_UNC={OMEGA_ADC_UNC}, "
          f"general Vref {DBG_ADC_VREF_VALID if vref is None else vref:g} V; {n_eff}/{len(pool)} test(s) have an effective value")
    if not any(hasattr(e, "adc_vref_eff") for e in pool):
        print("  ! this pickle predates the loader's ADC CHECK: run the loader's LOAD + ADC CHECK + SAVE cells. Until then the general "
              "Vref is used everywhere and the zero (if ZERO_OMEGA) is the mean speed at rest")
    for e in pool:
        v, dv = vref_for(e, vref)
        z, uz, src = omega_zero_rpm(e, v) if ZERO_OMEGA else (0.0, np.nan, "off")
        w = z / GEAR_RATIO * 2 * np.pi / 60
        print(f"  {e.date} {e.time} {e.test_type or '?':<8} Vref {v:.3f} +/- {dv:.3f} V [{getattr(e, 'adc_vref_source', None) or 'general'}]  "
              f"zero {z:+7.1f} rpm motor = {w:+.4f} rad/s blade (+/- {uz:.1f} rpm, {src})")


# ##################################################################################################################################
# 3  RHEOLOGY CONVERSION (current -> torque -> stress / friction, speed -> shear rate) AND THE GENERIC plot_rheo
# ##################################################################################################################################

def vane_area_m3(e):
    """(A, dA, c_bottom) with tau = Gamma / A [m^3] for the geometry of test e (side term over the length in frazil + bottom term),
    dA = uncertainty from RHEO_GEOM_UNC_CM on R and L. None if the geometry is incomplete. See RHEOLOGY CONVERSION in the docstring."""
    R, L = e.blade_radius_cm, e.blade_in_frazil_cm
    if R is None or L is None:
        return None
    cb = _bottom_coef(e)
    R, L, d = R / 100.0, L / 100.0, RHEO_GEOM_UNC_CM / 100.0
    A = 2 * np.pi * R ** 2 * L + cb * (2.0 / 3.0) * np.pi * R ** 3
    dA = np.hypot((4 * np.pi * R * L + cb * 2 * np.pi * R ** 2) * d, 2 * np.pi * R ** 2 * d)
    return (A, dA, cb) if A > 0 else None


def _bottom_coef(e):
    """1 if the bottom (blade-tip) term of the vane torque is counted for test e, else 0 (RHEO_BOTTOM_TERM: auto = only if the tip is in frazil)."""
    if RHEO_BOTTOM_TERM == "auto":
        return 1.0 if e.blade_tip_in == "frazil" else 0.0
    return 1.0 if RHEO_BOTTOM_TERM else 0.0


def shear_rate_factor(e):
    """gamma_dot / Omega for RHEO_SHEAR_RATE_MODEL (see SHEAR RATE in the docstring). "shear_band" without RHEO_SHEAR_BAND_CM -> "couette"."""
    R, m = e.blade_radius_cm, RHEO_SHEAR_RATE_MODEL
    if m == "shear_band":
        if RHEO_SHEAR_BAND_CM and R:
            return R / RHEO_SHEAR_BAND_CM
        if "band" not in _SHEAR_WARNED:
            print("  ! RHEO_SHEAR_RATE_MODEL = 'shear_band' but RHEO_SHEAR_BAND_CM is None: 'couette' used")
            _SHEAR_WARNED.add("band")
        m = "couette"
    if m == "couette" and RHEO_TANK_RADIUS_CM and R:
        k = 1.0 - (R / RHEO_TANK_RADIUS_CM) ** 2
        return 2.0 / k if k > 0 else np.nan
    return 2.0


def friction_denominator(e):
    """D [N m] with mu = Gamma / D (granular vane model, see FRICTION in the docstring), its relative uncertainty and the pressure at
    mid sheared length P_mid [Pa]. None if the geometry or phi_s is missing."""
    R, L, hw, ht, zt = (e.blade_radius_cm, e.blade_in_frazil_cm, e.water_height_cm, e.tank_height_cm, e.blade_tip_z_cm)
    phi = (e.phi or {}).get("phi_s")
    if None in (R, L, hw, ht, zt) or (phi is None and RHEO_RHO_EFF is None) or L <= 0:
        return None
    R, hw, ht, zt, L = R / 100, hw / 100, ht / 100, zt / 100, L / 100
    g = 9.81
    z0 = max(hw, zt)                                         # bottom of the sheared length (blade tip, or the frazil / water interface)
    if RHEO_PRESSURE_PROFILE == "buoyant":
        rho = RHEO_RHO_EFF if RHEO_RHO_EFF is not None else phi * (RHO_WATER - RHO_ICE)
        P = lambda z: rho * g * (z - hw)                     # 0 at the frazil / water interface, maximum at the surface
        intP = rho * g * ((ht - hw) ** 2 - (z0 - hw) ** 2) / 2
    else:
        rho = RHEO_RHO_EFF if RHEO_RHO_EFF is not None else phi * RHO_ICE
        P = lambda z: rho * g * (ht - z)                     # 0 at the surface, maximum at the blade tip
        intP = rho * g * (ht - z0) ** 2 / 2
    side = 2 * np.pi * R ** 2 * RHEO_JANSSEN_K * intP
    bot = _bottom_coef(e) * (2.0 / 3.0) * np.pi * R ** 3 * P(z0)
    D = side + bot
    if D <= 0:
        return None
    phi_unc = (e.phi or {}).get("phi_s_unc")
    rel_phi = (phi_unc / phi) if (RHEO_RHO_EFF is None and phi and phi_unc) else 0.0
    rel_K = side / D * RHEO_JANSSEN_K_UNC / RHEO_JANSSEN_K
    rel_L = side / D * 2 * (RHEO_GEOM_UNC_CM / 100) / L      # side ~ L^2
    return D, float(np.sqrt(rel_phi ** 2 + rel_K ** 2 + rel_L ** 2)), P(z0 + L / 2)


def grain_size_m(e):
    """Grain size [m] used for the inertial number: GRAIN_SIZE_MM if set, else e.grain_size (mm). None if unknown."""
    d = GRAIN_SIZE_MM if GRAIN_SIZE_MM is not None else e.grain_size
    return None if d is None or not np.isfinite(d) else d / 1000.0


def reference_for(e, ref_mode=None):
    """Reference test whose current is subtracted (RHEO_SUBTRACT_REF by default): first usable reference with the same input, or None."""
    ref_mode = RHEO_SUBTRACT_REF if ref_mode is None else ref_mode
    if not ref_mode or ref_mode == "no_ref" or e.is_reference:
        return None
    refs = e.ref_available.get(ref_mode) or []
    return refs[0] if refs else None


def rheo_series(e, ref=None, vref=None, convert_blade=None, convert_rate=None, convert_torque=None, convert_stress=None,
                convert_friction=None):
    """Time series of one test in rheology units (t = 0 at the first motor command, same axis as the reference).
    ADC: decoded with the effective reference of the test (and of its reference) when USE_EFFECTIVE_ADC, else with vref (default
    DBG_ADC_VREF_VALID); speed zeroed on the true 0 rpm when ZERO_OMEGA; *_unc of the speed columns = ADC-reference (+ zero)
    uncertainty when OMEGA_ADC_UNC (cell ADC REFERENCE + OMEGA ZERO; without that cell: general vref, no zeroing, unc 0). Columns:
        t_s, motor_rpm (+ _unc), blade_rpm, omega_rad_s, shear_rate_1_s, current_A (+ current_A_unc: ADC reference), current_ref_A (if ref), current_net_A (= current - ref),
        torque_Nm, torque_Nm_unc, stress_Pa, stress_Pa_unc, mu, mu_unc (friction model), theta_deg (blade angle since t = 0),
        inertial_number (if a grain size is known), and the generic aliases
        rate (+ rate_unc) = shear rate | blade rpm | motor rpm,   load (+ load_unc) = friction | stress | torque | net current
    chosen by the CONVERT_* booleans (or the arguments). df.attrs: rate_label, load_label, label, info (test fields), ref.
    None if the usb cannot be decoded in physical units (no .edc: rpm / A unknown)."""
    vref = DBG_ADC_VREF_VALID if vref is None else vref
    _vref_for = globals().get("vref_for", lambda x, v: (v, 0.0))          # cell ADC REFERENCE + OMEGA ZERO (if run)
    _omega_fix = globals().get("omega_zero_and_unc", lambda x, v, dv, n, t: (n, np.zeros(len(n))))
    cf = CONVERT_I2FRICTION if convert_friction is None else convert_friction
    cs = CONVERT_I2STRESS if convert_stress is None else convert_stress
    ct = (CONVERT_I2TORQUE if convert_torque is None else convert_torque) or cs or cf
    cr = CONVERT_OMEGA2SHEAR_RATE if convert_rate is None else convert_rate
    cbl = (CONVERT_SPEED_TO_BLADE if convert_blade is None else convert_blade) or cr
    v_adc, dv_adc = _vref_for(e, vref)                                    # effective ADC reference of this test (or the general one)
    a = load_run(e, vref=v_adc)
    if a is None or not len(a["t"]):
        return None
    if "rpm" not in a["ylab"]:
        print(f"  ! {e.date} {e.time}: no .edc -> speed / current not in physical units, no rheology conversion")
        return None
    n_mot, n_unc = _omega_fix(e, v_adc, dv_adc, np.asarray(a["speed"], float), np.asarray(a["t"], float))   # true zero + ADC uncertainty
    df = pd.DataFrame({"t_s": a["t"], "motor_rpm": n_mot, "current_A": a["current"]})
    df["motor_rpm_unc"] = n_unc
    _cur_unc = globals().get("current_adc_unc", lambda x, v, dv, i: np.zeros(len(i)))
    df["current_A_unc"] = _cur_unc(e, v_adc, dv_adc, df["current_A"].to_numpy(float))   # ADC-reference part (current_adc_unc)
    net = df["current_A"].to_numpy(float)
    if ref is not None:
        b = load_run(ref, vref=_vref_for(ref, vref)[0])               # the reference with ITS effective ADC reference
        if b is None or not len(b["t"]) or "rpm" not in b["ylab"]:
            print(f"  ! {e.date} {e.time}: reference {ref.date} {ref.time} not usable, nothing subtracted")
            ref = None
        else:
            o = np.argsort(b["t"])
            df["current_ref_A"] = np.interp(df["t_s"], b["t"][o], b["current"][o], left=np.nan, right=np.nan)
            net = net - df["current_ref_A"].to_numpy(float)
    df["current_net_A"] = net
    df["blade_rpm"] = df["motor_rpm"] / GEAR_RATIO
    df["omega_rad_s"] = df["blade_rpm"] * 2 * np.pi / 60.0
    df["shear_rate_1_s"] = shear_rate_factor(e) * df["omega_rad_s"]
    df["blade_rpm_unc"] = df["motor_rpm_unc"] / GEAR_RATIO
    df["omega_rad_s_unc"] = df["blade_rpm_unc"] * 2 * np.pi / 60.0
    df["shear_rate_1_s_unc"] = abs(shear_rate_factor(e)) * df["omega_rad_s_unc"]
    tt, om = df["t_s"].to_numpy(float), df["omega_rad_s"].to_numpy(float)
    th = np.concatenate([[0.0], np.cumsum(0.5 * (om[1:] + om[:-1]) * np.diff(tt))]) if len(tt) > 1 else np.zeros(len(tt))
    i0 = int(np.argmin(np.abs(tt)))
    df["theta_deg"] = np.degrees(th - th[i0])                # blade angle, 0 at the first motor command
    df["torque_Nm"] = GEAR_EFFICIENCY * GEAR_RATIO * MOTOR_KM_NM_PER_A * df["current_net_A"]
    rel_t = float(np.hypot(RHEO_KM_REL_UNC, RHEO_EFFICIENCY_REL_UNC))
    df["torque_Nm_unc"] = df["torque_Nm"].abs() * rel_t
    va = vane_area_m3(e)
    if va is not None:
        A, dA, cb = va
        df["stress_Pa"] = df["torque_Nm"] / A
        df["stress_Pa_unc"] = df["stress_Pa"].abs() * float(np.hypot(rel_t, dA / A))
    else:
        df["stress_Pa"] = np.nan
        df["stress_Pa_unc"] = np.nan
        if cs:
            print(f"  ! {e.date} {e.time}: geometry incomplete (radius / length in frazil): stress = NaN")
    fd = friction_denominator(e)
    if fd is not None:
        D, rel_D, P_mid = fd
        df["mu"] = df["torque_Nm"] / D
        df["mu_unc"] = df["mu"].abs() * float(np.hypot(rel_t, rel_D))
        d = grain_size_m(e)
        df["inertial_number"] = df["shear_rate_1_s"].abs() * d / np.sqrt(P_mid / RHO_ICE) if (d and P_mid > 0) else np.nan
    else:
        df["mu"] = df["mu_unc"] = df["inertial_number"] = np.nan
        if cf:
            print(f"  ! {e.date} {e.time}: geometry or phi_s missing: friction coefficient = NaN")
    if cr:
        df["rate"], df["rate_unc"], lab = df["shear_rate_1_s"], df["shear_rate_1_s_unc"], r"$\dot\gamma$ (s$^{-1}$)"
    elif cbl:
        df["rate"], df["rate_unc"], lab = df["blade_rpm"], df["blade_rpm_unc"], r"$\Omega_\mathrm{blade}$ (rpm)"
    else:
        df["rate"], df["rate_unc"], lab = df["motor_rpm"], df["motor_rpm_unc"], r"$\omega_\mathrm{motor}$ (rpm)"
    if cf:
        df["load"], df["load_unc"], llab = df["mu"], df["mu_unc"], r"$\mu$ (friction model)"
    elif cs:
        df["load"], df["load_unc"], llab = df["stress_Pa"], df["stress_Pa_unc"], r"$\tau$ (Pa)"
    elif ct:
        df["load"], df["load_unc"], llab = df["torque_Nm"], df["torque_Nm_unc"], r"$\Gamma$ (N m)"
    else:
        df["load"], df["load_unc"], llab = df["current_net_A"], np.nan, (r"$I - I_\mathrm{ref}$ (A)" if ref is not None else r"$I$ (A)")
    df.attrs.update(rate_label=lab, load_label=llab, label=f"{e.date[5:]} {e.time} st{e.station or '-'}", adc_vref=v_adc, adc_vref_unc=dv_adc,
                    info=e.info(), ref=None if ref is None else f"{ref.date} {ref.time} ({ref.ref_type})",
                    vane=None if va is None else dict(A_m3=va[0], dA_m3=va[1], bottom_term=va[2]),
                    friction=None if fd is None else dict(D_Nm=fd[0], rel_unc=fd[1], P_mid_Pa=fd[2]))
    return df


def rheo_table(exps, ref_mode=None, vref=None, **convert):
    """One row per test of `exps` (usb decodable, .edc available): identity, test parameters, phi_s (+ unc), geometry, temperature means
    (T_mean_<channel>), the reference used, and a summary of rheo_series over the test (0 <= t <= duration_s):
        rate_mean, rate_max, load_mean, load_mean_unc, load_max, load_max_unc (99th percentile of |load|), load_std.
    `convert` = convert_blade / convert_rate / convert_torque / convert_stress / convert_friction (default: the CONVERT_* booleans).
    Also: theta_max_deg (largest blade angle reached), mu_mean, inertial_number_mean."""
    rows, labels = [], {}
    for e in exps:
        ref = reference_for(e, ref_mode)
        s = rheo_series(e, ref=ref, vref=vref, **convert)
        if s is None:
            continue
        labels = dict(rate=s.attrs["rate_label"], load=s.attrs["load_label"])
        t1 = e.duration_s if e.duration_s else s["t_s"].max()
        w = s[(s["t_s"] >= 0) & (s["t_s"] <= t1)]
        if w.empty:
            continue
        absl = w["load"].abs()
        i_max = (absl - absl.quantile(0.99)).abs().idxmin()
        rel = (w["load_unc"] / w["load"].abs()).replace([np.inf], np.nan)
        r = {k: getattr(e, k) for k in ("date", "time", "station", "medium", "test_type", "test_key", "freq_hz", "amp_rpm", "mean_rpm",
                                         "hold_rpm", "speed_min_rpm", "speed_max_rpm", "duration_s", "is_reference", "ref_type")}
        p = e.phi or {}
        r.update(phi_s=p.get("phi_s"), phi_s_unc=p.get("phi_s_unc"), phi_iteration=p.get("matched_iteration"),
                 **{k: getattr(e, k) for k in GEOM_FIELDS + GEOM_DERIVED},
                 **{f"T_mean_{k.replace(' ', '')}": v for k, v in e.temp_mean_c.items()},
                 ref=s.attrs["ref"], excluded=excluded_from_plots(e),
                 rate_mean=w["rate"].mean(), rate_max=w["rate"].abs().max(),
                 load_mean=w["load"].mean(), load_mean_unc=float(np.nanmean(w["load_unc"])) if w["load_unc"].notna().any() else np.nan,
                 load_max=float(absl.quantile(0.99)), load_max_unc=float(absl.quantile(0.99) * rel.loc[i_max]) if pd.notna(rel.loc[i_max]) else np.nan,
                 load_std=w["load"].std(), theta_max_deg=float(w["theta_deg"].abs().max()),
                 mu_mean=w["mu"].mean(), inertial_number_mean=w["inertial_number"].mean())
        rows.append(r)
    out = pd.DataFrame(rows)
    out.attrs.update(rate_label=labels.get("rate", "rate"), load_label=labels.get("load", "load"))
    return out


def _axis_label(data, col):
    """Axis label: the physical label of rate / load (+ suffix _mean / _max), else the column name."""
    a = data[0].attrs if isinstance(data, list) and data else getattr(data, "attrs", {})
    for base in ("rate", "load"):
        if col == base or col.startswith(base + "_"):
            return a.get(f"{base}_label", base) + ("" if col == base else f"  [{col[len(base) + 1:]}]")
    return {"t_s": r"$t$ (s)", "phi_s": r"$\phi_s$", "theta_deg": r"$\theta$ (deg)", "mu": r"$\mu$",
            "inertial_number": r"$I$"}.get(col, col)


def plot_rheo(data, x, y, group=None, kind="line", logx=False, logy=False, title=None, name=None, ax=None, save=None, show=None):
    """GENERIC rheology plot. data = a DataFrame (e.g. rheo_table(...): one point per row) or a list of DataFrames (rheo_series of
    several tests: one curve each). x, y = column names. Uncertainties are ALWAYS drawn when the columns <x>_unc / <y>_unc exist
    (band for kind="line", error bars for kind="scatter"). group = column (DataFrame) or test field (list of series, e.g. "station",
    "medium", "freq_hz") used for the colour and the legend. Saved in RHEO_FIG_FOLDER as <name>.png if save (default SAVE_RHEO_PLOTS)."""
    save = SAVE_RHEO_PLOTS if save is None else save
    show = SHOW_RHEO_PLOTS if show is None else show
    if data is None or (isinstance(data, list) and not data) or (isinstance(data, pd.DataFrame) and data.empty):
        print("[rheo plot] nothing to plot (empty selection, or no decodable usb / .edc)")
        return None
    fig, ax = (plt.subplots(figsize=(8, 5.5), layout="constrained") if ax is None else (ax.figure, ax))
    if isinstance(data, list):
        pieces = [(d.attrs.get("info", {}).get(group) if group else None, d.attrs.get("label", ""), d) for d in data]
    else:
        pieces = [(k, f"{group} = {k}", g) for k, g in data.groupby(group, dropna=False)] if group else [(None, None, data)]
    keys = list(dict.fromkeys(str(k) for k, _, _ in pieces))
    cmap = plt.get_cmap("tab10" if len(keys) <= 10 else "tab20")
    seen = set()
    for k, lab, d in pieces:
        if x not in d.columns or y not in d.columns:
            print(f"[rheo plot] column '{x}' or '{y}' missing (available: {list(d.columns)})")
            continue
        col = cmap(keys.index(str(k)) % cmap.N)
        leg = (f"{group} = {k}" if isinstance(data, list) and group else lab)
        leg = None if (isinstance(data, list) and group and str(k) in seen) else leg
        seen.add(str(k))
        xv, yv = d[x].to_numpy(float), d[y].to_numpy(float)
        xe = d[f"{x}_unc"].to_numpy(float) if f"{x}_unc" in d.columns and d[f"{x}_unc"].notna().any() else None
        ye = d[f"{y}_unc"].to_numpy(float) if f"{y}_unc" in d.columns and d[f"{y}_unc"].notna().any() else None
        if kind == "line":
            ax.plot(xv, yv, lw=0.9, color=col, label=leg)
            if ye is not None:
                ax.fill_between(xv, yv - ye, yv + ye, color=col, alpha=0.2, lw=0)
            if xe is not None:
                ax.fill_betweenx(yv, xv - xe, xv + xe, color=col, alpha=0.1, lw=0)
        else:
            ax.errorbar(xv, yv, xerr=xe, yerr=ye, fmt="o", ms=5, color=col, ecolor=col, elinewidth=1, capsize=2, label=leg)
    ax.set_xlabel(_axis_label(data, x))
    ax.set_ylabel(_axis_label(data, y))
    if logx:
        ax.set_xscale("log")
    if logy:
        ax.set_yscale("log")
    ax.grid(alpha=0.3)
    if ax.get_legend_handles_labels()[0]:
        ax.legend(fontsize=7, ncol=2 if len(keys) > 8 else 1)
    if title:
        ax.set_title(title, fontsize=9)
    if save:
        out = Path(RHEO_FIG_FOLDER or ROOT_FOLDER.parent / "figs_rheology")
        try:
            out.mkdir(parents=True, exist_ok=True)
            base = name or f"rheo_{y}_vs_{x}"
            path, k = out / f"{base}.png", 2
            while path.exists():                              # never overwrite
                path = out / f"{base}_{k}.png"
                k += 1
            fig.savefig(path, dpi=RHEO_FIG_DPI)
            print(f"  saved {path}")
        except OSError as exc:
            print(f"  could not save the figure ({exc})")
    if show:
        plt.show()
    return fig


# ##################################################################################################################################
# 4  DEBUG PLOTS: the ~500 rpm ramp, the .edc check, speed + temperature vs time
# ##################################################################################################################################

def ramp_tests(exps):
    """(tests, references) of the ramp whose max speed is ~RAMP_RPM, from the whole pool (reference days included)."""
    pool = exps.ref_pool if getattr(exps, "ref_pool", None) is not None else exps
    uniq = sorted({id(e): e for e in pool}.values(), key=lambda e: (e.date, e.time))
    is_r = lambda e: (e.test_type == RAMP_TEST_TYPE and e.speed_max_rpm is not None
                      and abs(abs(e.speed_max_rpm) - RAMP_RPM) <= RAMP_RPM_TOL)
    sel = [e for e in uniq if is_r(e)]
    return [e for e in sel if not e.is_reference], [e for e in sel if e.is_reference]


def plot_ramp_debug(exps, vref=None, quantity="speed", pre_s=3.0, post_s=2.0, save=True, show=False, out_folder=None):
    """ONE figure to check the data: the ~500 rpm ramp, decoded with the single valid ADC scaling `vref`.
    left  = every non-reference test (colour = station, legend with phi), right = every reference test (colour = reference type);
    dotted = INPUT curve (commanded speed rebuilt from the input log) of each test. Nothing is excluded (the Exceptions workbook only
    adds ' [excluded]' to the legend)."""
    vref = DBG_ADC_VREF_VALID if vref is None else vref
    tests, refs = ramp_tests(exps)
    if DBG_APPLY_EXCEPTIONS:
        bad = [e for e in tests + refs if excluded_from_plots(e)]
        if bad:
            print(f"[ramp debug] NOT drawn (excluded: Exceptions workbook or PLOT_EXCLUDE_TESTS): "
                  + ", ".join(f"{e.date} {e.time}" for e in bad))
        tests, refs = [e for e in tests if e not in bad], [e for e in refs if e not in bad]
    allr = tests + refs
    print("\n" + "=" * 100)
    print(f"DEBUG RAMP PLOT: test_type={RAMP_TEST_TYPE}, |speed_max_rpm - {RAMP_RPM:g}| <= {RAMP_RPM_TOL:g}; ADC Vref = {vref:g} V; "
          f"{len(tests)} test(s) + {len(refs)} reference(s)")
    print("=" * 100)
    if not allr:
        pool = exps.ref_pool if getattr(exps, "ref_pool", None) is not None else exps
        seen = pd.Series([e.speed_max_rpm for e in pool if e.test_type == RAMP_TEST_TYPE]).value_counts()
        print(f"  no ramp found. speed_max_rpm of the ramps loaded: {dict(seen)}  (adjust RAMP_RPM / RAMP_RPM_TOL)")
        return None
    for e in allr:
        print(f"  {'REF ' if e.is_reference else 'test'} {e.date} {e.time} st:{e.station or '-':<5} {e.medium:<15} "
              f"{e.ref_type or '':<14} {e.params_str()}"
              + (f"  phi={e.phi['phi_s']:.3f}" if e.phi and e.phi.get('phi_s') is not None else ""))
    t_end = max([e.duration_s for e in allr if e.duration_s] + [1.0]) + post_s
    fig, (axl, axr) = plt.subplots(1, 2, figsize=(15, 6), sharex=True, sharey=True, layout="constrained")
    cmap, ls_cycle = plt.get_cmap("tab10"), ["-", "--", "-.", ":"]
    ref_col = {"empty_ref": "k", "ninja_ref": "tab:green", "saltwater_ref": "tab:blue"}
    stations = sorted({str(e.station or e.medium) for e in tests})
    ylab, n_drawn = None, 0
    inputs_done = {"l": False, "r": False}
    for ax, group, key in ((axl, tests, "l"), (axr, refs, "r")):
        seen = {}
        for e in group:
            tag = f"{e.date[5:]} {e.time} st{e.station or '-'}" if not e.is_reference else f"{e.date[5:]} {e.time} {e.ref_type}"
            if e.phi and e.phi.get("phi_s") is not None:
                tag += rf" $\phi_s$={e.phi['phi_s']:.2f}"
            col = ref_col.get(e.ref_type, "0.4") if e.is_reference else cmap(stations.index(str(e.station or e.medium)) % 10)
            k = seen[col] = seen.get(col, -1) + 1
            inp = load_input_profile(e, -pre_s, t_end)
            if inp is not None:
                ax.plot(inp[0], inp[1], color="0.25" if not e.is_reference else col, ls=":", lw=1.3, zorder=1,
                        label="INPUT (commanded speed)" if not inputs_done[key] else None)
                inputs_done[key] = True
            a = load_run(e, vref=vref)
            if a is None:
                print(f"  ! {e.date} {e.time}: usb not decodable at Vref {vref:g}: measured curve not drawn")
                continue
            w = (a["t"] >= -pre_s) & (a["t"] <= t_end)
            ax.plot(a["t"][w], a[quantity if quantity == "speed" else "current"][w], lw=1.1, color=col, ls=ls_cycle[k % 4], label=tag)
            ylab = a["ylab"] if quantity == "speed" else a["ilab"]
            n_drawn += 1
        ax.grid(alpha=0.3)
        ax.set_xlabel(r"$t$ (s)")
        ax.legend(fontsize=6, ncol=2 if len(group) > 8 else 1)
    axl.set_ylabel(ylab or quantity)
    axl.set_title(f"tests ({len(tests)}), colour = station", fontsize=9)
    axr.set_title(f"references ({len(refs)}), colour = reference type", fontsize=9)
    fig.suptitle(rf"DEBUG {RAMP_RPM:g} rpm ramp | ADC $V_\mathrm{{ref}}$ = {vref:g} V | {n_drawn} measured curve(s)", fontsize=10)
    if save:
        out = Path(out_folder or RAMP_OUT_FOLDER or ROOT_FOLDER.parent / "figs_ramp_debug")
        try:
            out.mkdir(parents=True, exist_ok=True)
            base = f"ramp{RAMP_RPM:g}rpm_debug_vref{str(vref).replace('.', 'p')}"
            path, k = out / f"{base}.png", 2
            while path.exists():                              # never overwrite
                path = out / f"{base}_{k}.png"
                k += 1
            fig.savefig(path, dpi=150)
            print(f"  saved {path}")
        except OSError as exc:
            print(f"  could not save the figure ({exc})")
    if show:
        plt.show()
    return fig


def edc_ramp_check(exps, vref=None, tol=None):
    """Is the saved .edc (edc_used.txt) what was really running? For every ramp test of the ~RAMP_RPM family (excluded ones included, flagged):
      planned mapping  = rpm / duty pairs written by the planner in the notes of the input log ('0.0 rpm (10.00 %) -> 500.0 rpm (25.15 %)')
      edc mapping      = slope / offset of the saved .edc (e.cfg)       -> MAP flag if they differ by > 2 %
      gain             = measured peak speed (99th percentile, decoded with the saved .edc and `vref`) / planned peak speed
                         -> GAIN flag if |gain - 1| > tol (EDC_GAIN_TOL)
    A proportional error of the speed over the whole ramp (gain != 1) with a correct decode = a different configuration was loaded
    in the ESCON than the one saved/used for planning."""
    vref = DBG_ADC_VREF_VALID if vref is None else vref
    tol = EDC_GAIN_TOL if tol is None else tol
    tests, refs = ramp_tests(exps)
    rx = re.compile(r"(-?\d+(?:\.\d+)?)\s*rpm\s*\((-?\d+(?:\.\d+)?)\s*%\)")
    out = []
    print("\n" + "=" * 100)
    print(f"EDC CHECK (ramps ~{RAMP_RPM:g} rpm, ADC Vref {vref:g} V): planned mapping vs saved .edc, measured vs planned peak")
    print("=" * 100)
    for e in sorted(tests + refs, key=lambda e: (e.date, e.time)):
        pairs = set()
        if e.inputs is not None:
            for n in e.inputs["note"].astype(str):
                pairs |= {(float(a), float(b)) for a, b in rx.findall(str(n))}
        pairs = sorted(pairs, key=lambda p: p[1])
        slope_pl = (pairs[-1][0] - pairs[0][0]) / (pairs[-1][1] - pairs[0][1]) if len(pairs) >= 2 and pairs[-1][1] != pairs[0][1] else None
        cfg = e.cfg
        flags = []
        if slope_pl is not None and cfg is not None and abs(cfg.slope - slope_pl) > 0.02 * abs(slope_pl):
            flags.append("MAP")
        a, inp = load_run(e, vref=vref), load_input_profile(e, -3.0, None)
        gain = None
        if a is not None and inp is not None and np.nanmax(inp[1]) > 0:
            gain = float(np.nanpercentile(a["speed"], 99) / np.nanmax(inp[1]))
            if abs(gain - 1) > tol:
                flags.append("GAIN")
        if excluded_from_plots(e):
            flags.append("excluded")
        out.append(dict(date=e.date, time=e.time, edc=e.edc_name, planned_slope=slope_pl, edc_slope=None if cfg is None else cfg.slope,
                        edc_offset=None if cfg is None else cfg.offset, gain=gain, flags=",".join(flags)))
        print(f"  {e.date} {e.time} {'REF ' if e.is_reference else 'test'} edc={e.edc_name or '-'}\n"
              f"      planned: {slope_pl if slope_pl is None else f'{slope_pl:.3f}'} rpm/% (pairs {pairs[:2]}{'...' if len(pairs) > 2 else ''}) | "
              f"saved edc: " + ("none" if cfg is None else f"slope {cfg.slope:.3f} rpm/%, offset {cfg.offset:.1f} rpm") +
              f" | measured/planned peak = {'?' if gain is None else f'{gain:.3f}'}   {'<-- ' + ','.join(flags) if flags else ''}")
    return pd.DataFrame(out)


def plot_speed_temperature(e, vref=None, channels=None, pre_s=10.0, post_s=10.0, save=True, show=False, out_folder=None):
    """ONE test: top = measured rotational speed (usb, decoded with `vref` + the saved .edc), bottom = temperature channels of the
    matched Exelog file (labels = TEMP_CHANNEL_LABELS: where each probe measures), on the SAME time axis: t = 0 at the first motor
    command (laptop clock; the Exelog times are shifted by e.temp_offset_s). Grey band = test window (/start../stop). Saved as
    <TEMP_FIG_FOLDER>/<date>_<time>_speed_temperature.png (never overwrites). Returns the figure, or None (no temperature, or usb not
    decodable: nothing is drawn)."""
    if e.temp_df is None:
        print(f"  ! {e.date} {e.time}: no temperature file matched, nothing to plot")
        return None
    vref = DBG_ADC_VREF_VALID if vref is None else vref
    a = load_run(e, vref=vref)
    if a is None or not len(a["t"]):
        print(f"  ! {e.date} {e.time}: usb not decodable, not plotted")
        return None
    on = test_onset_s(e) or 0.0
    w0, w1 = e.temp_window
    t_ref = (e.log_window[0] if e.log_window is not None else w0) + pd.Timedelta(seconds=on)
    lo = (w0 - t_ref).total_seconds() - pre_s
    hi = (w1 - t_ref).total_seconds() + post_s
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11, 6.5), sharex=True, layout="constrained")
    w = (a["t"] >= lo) & (a["t"] <= hi)
    ax1.plot(a["t"][w], a["speed"][w], lw=0.9, color="tab:blue", label="measured (usb)")
    ylab = a["ylab"]
    T = e.temp_df
    tt = (T["time"] - t_ref).dt.total_seconds()
    m = (tt >= lo) & (tt <= hi)
    cols = [c for c in (channels or e.temp_columns) if c in T.columns]
    for c in cols:
        ax2.plot(tt[m], T.loc[m, c], ".-", ms=2.5, lw=0.8, label=TEMP_CHANNEL_LABELS.get(c, c))
    for ax in (ax1, ax2):
        ax.axvspan((w0 - t_ref).total_seconds(), (w1 - t_ref).total_seconds(), color="0.85", alpha=0.5, zorder=0)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7, ncol=2, loc="upper right")
    ax1.set_ylabel(ylab)
    ax2.set_ylabel(r"$T$ ($^\circ$C)")
    ax2.set_xlabel(r"$t$ (s) since the first motor command")
    ax2.set_xlim(lo, hi)
    xc = "" if e.temp_xcorr_r is None else f", xcorr r = {e.temp_xcorr_r:.2f} ({e.temp_xcorr_channel})"
    fig.suptitle(f"{e.date} {e.time} | {e.medium} st {e.station or '-'} | {e.test_type}: {e.params_str()}\n"
                 f"{Path(e.temp_file).name} [{e.temp_status}] | Exelog clock shifted by {e.temp_offset_s:+.1f} s "
                 f"[{e.temp_offset_source}{xc}]" + (" | EXCLUDED in Exceptions.xlsx" if excluded_from_plots(e) else ""),
                 fontsize=9)
    if save:
        out = Path(out_folder or TEMP_FIG_FOLDER or ROOT_FOLDER.parent / "figs_speed_temperature")
        try:
            out.mkdir(parents=True, exist_ok=True)
            base = f"{e.date}_{e.time}_speed_temperature"
            path, k = out / f"{base}.png", 2
            while path.exists():                              # never overwrite
                path = out / f"{base}_{k}.png"
                k += 1
            fig.savefig(path, dpi=150)
            print(f"  saved {path}")
        except OSError as exc:
            print(f"  could not save the figure ({exc})")
    if show:
        plt.show()
    return fig


def plot_all_speed_temperature(exps, statuses=("matched", "split", "long_file", "shared", "partial"), vref=None, save=True, show=True,
                               apply_exceptions=True, include_reference_pool=True, out_folder=None):
    """plot_speed_temperature for every test whose temperature status is in `statuses` (reference days included).
    Tests excluded in Exceptions.xlsx / PLOT_EXCLUDE_TESTS are skipped (listed) when apply_exceptions, and so are the tests whose usb
    cannot be decoded (usb_usable). Figures not shown are closed."""
    pool = exps.ref_pool if (include_reference_pool and getattr(exps, "ref_pool", None) is not None) else exps
    tests = sorted({id(e): e for e in pool}.values(), key=lambda e: (e.date, e.time))
    sel = [e for e in tests if e.temp_df is not None and e.temp_status in statuses]
    bad = [e for e in sel if apply_exceptions and excluded_from_plots(e)]
    undec = [(e, usb_usable(e)[1]) for e in sel if e not in bad and not usb_usable(e)[0]]
    print("\n" + "=" * 100)
    print(f"SPEED + TEMPERATURE: {len(sel)} test(s) with a temperature file (status in {statuses}), {len(bad)} excluded, "
          f"{len(undec)} usb not decodable")
    print("=" * 100)
    if bad:
        print("  NOT drawn (Exceptions workbook / PLOT_EXCLUDE_TESTS): " + ", ".join(f"{e.date} {e.time}" for e in bad))
    for e, why in undec:
        print(f"  NOT drawn (usb not decodable): {e.date} {e.time} ({why})")
    skip = {id(e) for e in bad} | {id(e) for e, _ in undec}
    figs = []
    for e in sel:
        if id(e) in skip:
            continue
        print(f"  {e.date} {e.time} {e.temp_status:<9} {Path(e.temp_file).name:<14} offset {e.temp_offset_s:+.1f} s [{e.temp_offset_source}]")
        fig = plot_speed_temperature(e, vref=vref, save=save, show=False, out_folder=out_folder)
        if fig is not None:
            figs.append(fig)
            if not show:
                plt.close(fig)
    if show and figs:
        plt.show()
    return figs


# ##################################################################################################################################
# 5  GENERAL PLOTTING TOOLKIT: style, saving, selection of the tests, labels, file names, input profile, temperature
# ##################################################################################################################################

def set_plot_style(use_tex=None):
    """LaTeX-looking figures: Computer Modern maths (mathtext), serif text, grid on. use_tex=True runs the real LaTeX (needs a LaTeX
    install on the machine: MiKTeX / TeX Live)."""
    use_tex = USE_TEX if use_tex is None else use_tex
    plt.rcParams.update({"text.usetex": bool(use_tex), "mathtext.fontset": "cm", "font.family": "serif",
                         "font.serif": ["CMU Serif", "Computer Modern Roman", "Times New Roman", "DejaVu Serif"],
                         "font.size": FIG_FONT_SIZE, "legend.fontsize": FIG_FONT_SIZE - 3, "axes.grid": True, "grid.alpha": 0.3,
                         "axes.unicode_minus": True})
    if use_tex:
        plt.rcParams["text.latex.preamble"] = r"\usepackage{amsmath}"


def tex_text(s):
    """Escape _ % & # outside $...$ when the real LaTeX is used (legend entries with medium names, dates...)."""
    s = str(s)
    if not plt.rcParams.get("text.usetex"):
        return s
    parts = s.split("$")
    for i in range(0, len(parts), 2):
        parts[i] = re.sub(r"(?<!\\)([_%&#])", r"\\\1", parts[i])
    return "$".join(parts)


def file_safe(s):
    """Only letters, digits, '.', '_', '-' in file names."""
    return re.sub(r"-{2,}", "-", re.sub(r"[^A-Za-z0-9._-]+", "-", str(s))).strip("-.")


def save_figure(fig, name, save=True, folder=None, dpi=None, pdf=None, subfolders=True):
    """Save fig as <folder>/figures_png/<name>.png and, if pdf (default SAVE_PDF), <folder>/figures_pdf/<name>.pdf
    (folder = FIGURES_FOLDER; subfolders=False: both directly in folder). Never overwrites: _2, _3... is added (same suffix for the png and the pdf). Returns (png, pdf or None) or None."""
    if not save:
        return None
    pdf = SAVE_PDF if pdf is None else pdf
    root = Path(folder or FIGURES_FOLDER)
    dpng, dpdf = (root / "figures_png", root / "figures_pdf") if subfolders else (root, root)
    try:
        dpng.mkdir(parents=True, exist_ok=True)
        if pdf:
            dpdf.mkdir(parents=True, exist_ok=True)
        base = file_safe(name)
        stem, k = base, 2
        while (dpng / f"{stem}.png").exists() or (dpdf / f"{stem}.pdf").exists():
            stem, k = f"{base}_{k}", k + 1
        png = dpng / f"{stem}.png"
        fig.savefig(png, dpi=dpi or FIG_DPI, bbox_inches="tight")
        out_pdf = None
        if pdf:
            out_pdf = dpdf / f"{stem}.pdf"
            fig.savefig(out_pdf, bbox_inches="tight")
        print(f"  saved {png.name}{' (+ pdf)' if pdf else ''} in {root}")
        return png, out_pdf
    except OSError as exc:
        print(f"  could not save the figure ({exc})")
        return None


def _as_list(v):
    """None -> None, one value -> [value], an iterable -> list (selection arguments that accept one value or a list)."""
    return None if v is None else [v] if isinstance(v, (str, int, float)) else list(v)


def select_tests(exps, days=None, tests=None, stations=None, media=None, test_types=None, extra=None, include_references=False,
                 references_only=False, apply_exceptions=True, usable_only=True, predicate=None):
    """Tests to plot. days / stations / media / test_types: None = all, or one value / a list. tests: None or [(date, 'HH-MM-SS'), ...]
    (':' accepted). extra: dict of any ExperimentSet.filter criterion. Excluded (Exceptions.xlsx) and undecodable tests are removed and listed."""
    pool = exps.ref_pool if ((include_references or references_only) and getattr(exps, "ref_pool", None) is not None) else exps
    out = sorted({id(e): e for e in pool}.values(), key=lambda e: (e.date, e.time))
    if references_only:
        out = [e for e in out if e.is_reference]
    elif not include_references:
        out = [e for e in out if not e.is_reference]
    want = {(d, str(t).replace(":", "-")) for d, t in tests} if tests else None
    for attr, vals in (("date", _as_list(days)), ("station", _as_list(stations)), ("medium", _as_list(media)),
                       ("test_type", _as_list(test_types))):
        if vals is not None:
            out = [e for e in out if str(getattr(e, attr)) in {str(v) for v in vals}]
    if want is not None:
        out = [e for e in out if (e.date, e.time) in want]
        missing = want - {(e.date, e.time) for e in out}
        if missing:
            print(f"  ! tests asked for but not in the selection (wrong time, or filtered by the other criteria): {sorted(missing)}")
    if extra:
        sub = ExperimentSet(out)
        out = list(sub.filter(**extra))
    if predicate is not None:
        out = [e for e in out if predicate(e)]
    if apply_exceptions:
        bad = [e for e in out if excluded_from_plots(e)]
        if bad:
            print("  not plotted (Exceptions.xlsx / PLOT_EXCLUDE_TESTS): " + ", ".join(f"{e.date} {e.time}" for e in bad))
        out = [e for e in out if e not in bad]
    if usable_only:
        bad = [e for e in out if not usb_usable(e)[0]]
        for e in bad:
            print(f"  not plotted (usb not decodable): {e.date} {e.time} ({usb_usable(e)[1]})")
        out = [e for e in out if e not in bad]
    return out


def test_label(e, with_phi=True):
    """Short legend text of a test: 'MM-DD HH:MM:SS st<station>' (+ reference type, + headline phi_s if with_phi)."""
    lab = f"{e.date[5:]} {e.time.replace('-', ':')} st{e.station or '-'}"
    if e.is_reference:
        lab += f" {e.ref_type}"
    if with_phi and e.phi and e.phi.get("phi_s") is not None:
        lab += rf" $\phi_s = {e.phi['phi_s']:.2f}$"
    return lab


def _pm(v, u=None, fmt=".3g", unit=""):
    """'v ± u unit' (uncertainty to 2 significant figures, value to the same decimal), 'v unit' without uncertainty, '-' if none."""
    try:
        if v is None or not np.isfinite(float(v)):
            return "-"
    except (TypeError, ValueError):
        return str(v)
    if u is not None and np.isfinite(u) and u > 0:
        d = max(0, 1 - int(np.floor(np.log10(u))))
        s = f"{v:.{d}f} ± {u:.{d}f}"
    else:
        s = f"{v:{fmt}}"
    return s + (f" {unit}" if unit else "")


def _fname(p):
    """File name of a Windows or Unix path written as text."""
    return re.split(r"[\\/]", str(p))[-1]


def _phi_text(e, all_iterations=True):
    """'phi_s it1 = 0.33 ± 0.03 (-1.2 h)*, it2 = ...' (* = headline, the one used elsewhere; h = sample time - test start)."""
    p = e.phi or {}
    if not p:
        return ""
    if not all_iterations or not p.get("iterations"):
        return rf"$\phi_s$ = {_pm(p.get('phi_s'), p.get('phi_s_unc'))}"
    bits = []
    for k, v in sorted(p["iterations"].items()):
        bits.append(f"it{k} {_pm(v.get('phi_s'), v.get('phi_s_unc'))} ({v.get('gap_h', 0):+.1f} h)"
                    + ("*" if k == p.get("matched_iteration") else ""))
    return r"$\phi_s$ " + ", ".join(bits)


def _test_text(e, all_phi=True):
    """Legend text of a test: day, time, station + every phi_s characterisation."""
    lab = f"{e.date[5:]} {e.time.replace('-', ':')} st{e.station or '-'}" + (f" {e.ref_type}" if e.is_reference else "")
    ph = _phi_text(e, all_phi)
    return lab + (f" | {ph}" if ph else "")


def _sel_tag(tests):
    """Part of a file name that says which tests are in a figure."""
    if len(tests) == 1:
        e = tests[0]
        return f"{e.date}_{e.time}_st{e.station or 'none'}"
    dates = sorted({e.date for e in tests})
    sts = sorted({str(e.station) for e in tests if e.station})
    if len(tests) <= 3 and len(dates) == 1:                  # e.g. an up / down pair: both times
        return f"{dates[0]}_" + "_and_".join(e.time for e in sorted(tests, key=lambda e: e.time)) + \
               (f"_st{'-'.join(sts)}" if sts else "_stnone") + f"_{tests[0].test_type}"
    d = dates[0] if len(dates) == 1 else f"{dates[0]}_to_{dates[-1]}"
    s = ("_st" + "-".join(sts)) if 0 < len(sts) <= 4 else (f"_{len(sts)}stations" if sts else "")
    types = sorted({e.test_type for e in tests})
    return f"{len(tests)}tests_{d}{s}_" + "-".join(types)


def figure_name(prefix, ys, x, tests, ref_mode=None, logx=False, logy=False, extra=None):
    """<prefix>_<y1-y2>_vs_<x>_<tests>_<ref>_<lin|logx|logy|loglog>[_<extra>]"""
    ys_s = "-".join(QUANTITIES.get(c, (0, 0, 0, c))[3] for c in ys)
    xs = QUANTITIES.get(x, (0, 0, 0, x))[3]
    ref = f"ref-{ref_mode.replace('_ref', '')}" if ref_mode and ref_mode != "no_ref" else "noref"
    lx, ly = bool(logx), bool(logy)
    log = "loglog" if lx and ly else "logx" if lx else "logy" if ly else "lin"
    return "_".join([prefix, f"{ys_s}_vs_{xs}", _sel_tag(tests), ref, log] + ([extra] if extra else []))


def _model_tag(cols):
    """Model part of the file name, only for the quantities that depend on a model."""
    bits = []
    if "shear_rate_1_s" in cols:
        bits.append(f"rate-{RHEO_SHEAR_RATE_MODEL}" + (f"{RHEO_SHEAR_BAND_CM:g}cm" if RHEO_SHEAR_RATE_MODEL == "shear_band"
                                                        and RHEO_SHEAR_BAND_CM else ""))
    if "mu" in cols or "inertial_number" in cols:
        bits.append(f"mu-{RHEO_PRESSURE_PROFILE}-K{RHEO_JANSSEN_K:g}")
    if any(c in cols for c in ("torque_Nm", "stress_Pa", "mu")):
        bits.append(f"eff{GEAR_EFFICIENCY:g}")
    return "_".join(bits) or None


def outside_legend(fig, handles, title=None):
    """One legend for the whole figure, OUTSIDE the axes, on the right."""
    if not handles:
        return None
    kw = dict(handles=handles, title=tex_text(title) if title else None, frameon=False,
              title_fontsize=plt.rcParams["legend.fontsize"] + 1, alignment="left")
    try:
        return fig.legend(loc="outside right upper", **kw)    # matplotlib >= 3.7 with layout="constrained"
    except (ValueError, TypeError):
        return fig.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), **kw)


def commanded_profile(e, col, t_min, t_max):
    """Commanded speed rebuilt from the input log, converted to column col (motor_rpm / blade_rpm / omega_rad_s / shear_rate_1_s).
    (t, value) or None."""
    p = load_input_profile(e, t_min=t_min, t_max=t_max)
    if p is None:
        return None
    t, m = p
    conv = {"motor_rpm": 1.0, "blade_rpm": 1.0 / GEAR_RATIO, "omega_rad_s": 2 * np.pi / 60.0 / GEAR_RATIO,
            "shear_rate_1_s": shear_rate_factor(e) * 2 * np.pi / 60.0 / GEAR_RATIO}
    return (t, m * conv[col]) if col in conv else None


def _temperature_rel(e):
    """Temperature DataFrame with t_s = s since the first motor command (same axis as the usb), or None."""
    if e.temp_df is None:
        return None
    on = test_onset_s(e) or 0.0
    w0 = e.temp_window[0] if e.temp_window else e.window[0]
    t_ref = (e.log_window[0] if e.log_window is not None else w0) + pd.Timedelta(seconds=on)
    T = e.temp_df.copy()
    T["t_s"] = (T["time"] - t_ref).dt.total_seconds()
    return T


# ##################################################################################################################################
# 6  SIGNAL PROCESSING: noise, uncertainty bands, amplitude spectra, peaks, lock-in
# ##################################################################################################################################

def noise_sigma(t, y, window_s=1.0):
    """Local measurement noise (1 sigma) of a signal, from the sample-to-sample differences over a sliding window of window_s:
    1.4826 * MAD(diff) / sqrt(2) (robust: steps of a staircase and the trend of a ramp barely change it); rolling std of the
    differences / sqrt(2) where the MAD is 0 (quantised signal)."""
    y = np.asarray(y, float)
    t = np.asarray(t, float)
    if len(y) < 5:
        return np.full(len(y), np.nan)
    dt = np.nanmedian(np.diff(t))
    w = max(5, int(round(window_s / dt))) if np.isfinite(dt) and dt > 0 else 5
    d = pd.Series(np.diff(y, prepend=np.nan))
    med = d.rolling(w, center=True, min_periods=3).median()
    mad = (d - med).abs().rolling(w, center=True, min_periods=3).median()
    sig = 1.4826 * mad / np.sqrt(2)
    alt = d.rolling(w, center=True, min_periods=3).std() / np.sqrt(2)
    sig = sig.where(sig > 0, alt)
    return sig.bfill().ffill().to_numpy(float)


def rest_sigma(s, col, t_end, margin_s=0.5, min_points=8):
    """Noise (1 sigma) of column col measured while the motor is at rest: t < -margin_s (before the first command) and
    t > t_end + margin_s (after the test). Robust 1.4826 x MAD on each rest period, then RMS of the two. None if no rest period
    has min_points samples."""
    t = s["t_s"].to_numpy(float)
    y = s[col].to_numpy(float)
    sig = []
    for m in ((t < -margin_s) & np.isfinite(y), (t > t_end + margin_s) & np.isfinite(y)):   # each rest period on its own:
        if m.sum() >= min_points:                                                            # the level can differ before / after
            r = y[m] - np.median(y[m])
            sig.append(1.4826 * np.median(np.abs(r)))
    return float(np.sqrt(np.mean(np.square(sig)))) if sig else None


def total_uncertainty(s, col, window_s=1.0, noise_source="rest", t_end=None, sigma=None):
    """Band drawn around column col of a rheo_series: sqrt(propagated uncertainty^2 + noise^2) (only noise for the raw signals).
    sigma given (e.g. from the spectrum floor, see amplitude_spectrum): that noise, constant. Else noise_source
    "rest": sensor noise measured at rest before / after the test (constant band; needs t_end = test duration),
    falls back to "local" if there are not enough rest samples. "local": sliding estimate from sample-to-sample differences
    (fine for slow signals, OVERESTIMATES the noise of sines that are fast compared with the sampling)."""
    if sigma is None and noise_source == "rest" and t_end is not None:
        sigma = rest_sigma(s, col, t_end)
    sig = np.full(len(s), sigma) if sigma is not None and np.isfinite(sigma) else noise_sigma(s["t_s"], s[col], window_s)
    uc = QUANTITIES.get(col, (None, None))[1]
    if uc and uc in s.columns and s[uc].notna().any():
        return np.sqrt(np.nan_to_num(s[uc].to_numpy(float)) ** 2 + np.nan_to_num(sig) ** 2)
    return sig


def _rest_pieces(t, y, t0, t1, margin_s=0.5, min_points=32):
    """Rest parts of a record: t < t0 - margin_s (before the first command) and t > t1 + margin_s (after the test), each as (t, y)
    if it has >= min_points finite samples. t0 / t1 = the analysis window of the spectrum (None = no rest on that side)."""
    out = []
    for m in ((t < t0 - margin_s) if t0 is not None else None, (t > t1 + margin_s) if t1 is not None else None):
        if m is not None and m.sum() >= min_points:
            out.append((t[m], y[m]))
    return out


def amplitude_spectrum(t, y, t0=None, t1=None, detrend="linear", window="hann", sigma=None, seg_s=None, noise="floor",
                       rest_window=None):
    """One-sided amplitude spectrum of y(t) between t0 and t1 (scipy.signal.welch, scaling="spectrum": a sine of amplitude a gives a
    peak of height a, up to 15 % less between two bins), and the NOISE LEVEL that goes with it, i.e. the RMS amplitude that the noise
    alone gives in one bin of THIS spectrum (same window, same segment length). Three ways to get it (noise=):

      "floor"  noise DURING the test, read off the spectrum itself: median of A (peaks are a few bins), corrected to an RMS level
               (median / mean of chi^2 with 2 n_seg dof, Wilson-Hilferty). _floor() redoes it over the plotted band, harmonics left out.
      "rest"   noise measured with the MOTOR AT REST, as a SPECTRUM: the parts of the record before t0 - 0.5 s and after t1 + 0.5 s
               (pass the whole series, not only the test window) -> their power spectral density S(f) (Welch, same window, shorter
               segments if needed), interpolated on f, converted to this spectrum:  level(f) = sqrt(2 S(f) ENBW),
               ENBW = fs sum(w^2) / (sum w)^2 = noise bandwidth of one bin [Hz]. Coloured noise is kept (level depends on f).
               rest_window = (start, end) of the motor activity if it differs from (t0, t1), e.g. one cycle of a test analysed
               alone: the rest is then taken outside (start - 0.5 s, end + 0.5 s), never in another cycle.
               If sigma is given instead: white noise of that std, level = 2 sigma sqrt(sum w^2) / sum w (flat; the old "rest").
               Not enough rest samples (< 32 on both sides, e.g. temperature at 1 Hz): falls back to "floor" (noise_used says so).
      "local"  white noise of the std estimated from the signal by noise_sigma (1 s sliding window): flat level (old "rest" without sigma).
    -> dict(f, A, level, level_f, sigma, n_seg, df, noise, noise_used, noise_note) or None.
       level   = one number: median of level_f over all bins ("floor": the corrected median of A);
       level_f = noise level per bin (array; constant for "floor" / "local" / white "rest");
       sigma   = std of the white noise that would give `level` (for comparison with the time-domain bands);
       noise_used = the mode actually used ("floor", "rest_spectrum", "rest_white", "local"); _floor() follows it."""
    try:
        from scipy.signal import welch, get_window
    except ImportError as exc:
        raise ImportError("amplitude_spectrum needs scipy (pip install scipy)") from exc
    t_all, y_all = np.asarray(t, float), np.asarray(y, float)
    ok = np.isfinite(t_all) & np.isfinite(y_all)
    t_all, y_all = t_all[ok], y_all[ok]
    o = np.argsort(t_all)
    t_all, y_all = t_all[o], y_all[o]
    m = np.ones(len(t_all), bool)
    if t0 is not None:
        m &= t_all >= t0
    if t1 is not None:
        m &= t_all <= t1
    t, y = t_all[m], y_all[m]
    if len(t) < 16:
        return None
    dt = float(np.median(np.diff(t)))
    if not dt > 0:
        return None
    fs = 1.0 / dt
    tg = np.arange(t[0], t[-1], dt)
    yg = np.interp(tg, t, y)
    n = len(yg)
    nperseg = n if not seg_s else int(min(n, max(16, round(seg_s / dt))))
    noverlap = nperseg // 2 if nperseg < n else 0
    win = window if window else "boxcar"
    det = {"linear": "linear", "mean": "constant", None: False}.get(detrend, "linear")
    f, Pxx = welch(yg, fs=fs, window=win, nperseg=nperseg, noverlap=noverlap, detrend=det, scaling="spectrum",
                   average="mean", return_onesided=True)
    A = np.sqrt(2.0 * Pxx)
    f, A = f[1:], A[1:]                                       # f = 0 dropped (mean / trend removed)
    n_seg = 1 if nperseg >= n else 1 + (n - nperseg) // (nperseg - noverlap)
    w = get_window(win, nperseg)
    k = 2 * np.sqrt((w ** 2).sum()) / w.sum()                 # white noise of std sigma -> level = k sigma
    enbw = fs * (w ** 2).sum() / w.sum() ** 2                 # noise bandwidth of one bin [Hz] (Hann: 1.5 / (nperseg dt))
    chi2_corr = np.sqrt((1 - 1 / (9 * n_seg)) ** 3)           # median -> RMS of the noise amplitude in one bin
    used, note, level_f, rest_corr, n_rest_seg = noise, None, None, 1.0, 0
    if noise == "rest" and sigma is None:
        S, n_rest_seg = [], 0                                 # PSD of each rest piece, on f; total number of rest segments
        r0, r1 = rest_window if rest_window is not None else (t0, t1)
        for tr, yr in _rest_pieces(t_all, y_all, r0, r1):
            dtr = float(np.median(np.diff(tr)))
            if not dtr > 0 or abs(dtr / dt - 1) > 0.2:        # not the same sampling as the test: skip
                continue
            gr = np.arange(tr[0], tr[-1], dt)
            yr_g = np.interp(gr, tr, yr)
            npr = int(min(nperseg, max(32, len(yr_g) // 2)))  # shorter segments than the test if the rest is short (>= 3 averages)
            fr, Sr = welch(yr_g, fs=fs, window=win, nperseg=npr, noverlap=npr // 2, detrend=det, scaling="density",
                           average="mean", return_onesided=True)
            S.append((len(yr_g), np.interp(f, fr[1:], Sr[1:])))  # flat outside the rest resolution (below its first bin)
            n_rest_seg += 1 + (len(yr_g) - npr) // (npr - npr // 2) if len(yr_g) > npr else 1
        if S:
            wts = np.array([nn for nn, _ in S], float)
            S_f = (wts[:, None] * np.array([s for _, s in S])).sum(0) / wts.sum()
            level_f = np.sqrt(2.0 * S_f * enbw)
            used = "rest_spectrum"
            rest_corr = np.sqrt((1 - 1 / (9 * n_rest_seg)) ** 3)  # a median over bins of this (noisy) estimate -> RMS
            note = (f"rest spectrum from {len(S)} rest part(s), {int(wts.sum())} samples; resolution "
                    f"{fs / min(int(min(nperseg, max(32, nn // 2))) for nn, _ in S):.3g} Hz (flat below)")
        else:
            used, note = "floor", "not enough rest samples (< 32 before and after, or other sampling): spectrum floor used"
    elif noise == "rest":                                     # sigma given: white noise of that std
        used = "rest_white"
    if used in ("rest_white", "local"):
        sig = sigma if (used == "rest_white") else float(np.nanmedian(noise_sigma(tg, yg, 1.0)))
        level_f = np.full(len(f), k * sig if np.isfinite(sig) else np.nan)
    elif used == "floor":
        level_f = np.full(len(f), float(np.median(A)) / chi2_corr)
    level = float(np.nanmedian(level_f)) / rest_corr
    return dict(f=f, A=A, level=level, level_f=level_f, sigma=level / k if np.isfinite(level) else np.nan, n_seg=n_seg,
                df=1.0 / (nperseg * dt), noise=noise, noise_used=used, noise_note=note, rest_corr=rest_corr, n_rest_seg=n_rest_seg)


def _floor(sp, f_cmd, fmax, harmonics, fs=None):
    """Noise level of a spectrum over the PLOTTED band [0, fmax], consistent with the mode amplitude_spectrum used (sp["noise_used"]):
      "floor"          median of A over the band, the bins within 2 bins of f_cmd, 2 f_cmd, ..., harmonics x f_cmd left out (folded
                       below Nyquist if fs is given: slowly sampled temperature), corrected to an RMS level (chi^2, 2 n_seg dof).
                       Fewer than 5 bins left -> sp["level"].
      "rest_spectrum"  median over the band of the noise spectrum measured at rest (motor off: nothing to leave out), corrected to an
                       RMS level the same way (chi^2 with 2 x the number of rest segments). Few rest bins fall in a narrow band:
                       this level is noisier than the "floor" one (a 4.5 s rest at 100 Hz: ~0.4 Hz resolution, ~4 segments).
      "rest_white" / "local"  white noise: the same at every f -> sp["level"]."""
    f, A, df = sp["f"], sp["A"], sp["df"]
    used = sp.get("noise_used", "floor")                      # old dicts (no key) = "floor"
    m = f <= (fmax or f[-1])
    if used == "rest_spectrum":
        v = sp["level_f"][m]
        return float(np.nanmedian(v)) / sp.get("rest_corr", 1.0) if np.isfinite(v).any() else sp["level"]
    if used in ("rest_white", "local"):
        return sp["level"]
    if f_cmd:
        for h in range(1, max(harmonics, 1) + 1):
            m &= np.abs(f - (h * f_cmd if fs is None else _alias(h * f_cmd, fs))) > 2 * df
    if m.sum() < 5:
        return sp["level"]
    return float(np.median(A[m])) / np.sqrt((1 - 1 / (9 * sp["n_seg"])) ** 3)


def _main_peak(sp, fmax, fmin=None):
    """(f_peak, A_peak, df) of the largest peak in (max(1.5 df, fmin), fmax], f refined by a parabola through log A at the 3 top bins.
    The refinement is only applied to a true local maximum and is limited to +-0.5 bin (otherwise the bin centre is kept)."""
    f, A, df = sp["f"], sp["A"], sp["df"]
    m = np.flatnonzero((f > max(1.5 * df, fmin or 0.0)) & (f <= (fmax or f[-1])))
    if len(m) < 3:
        return None
    i = int(m[np.argmax(A[m])])
    fp, Ap = f[i], A[i]
    if 0 < i < len(A) - 1 and np.all(A[i - 1:i + 2] > 0):
        a, b, c = np.log(A[i - 1:i + 2])
        den = a - 2 * b + c
        if den < 0 and b >= max(a, c):
            d = float(np.clip(0.5 * (a - c) / den, -0.5, 0.5))
            fp, Ap = f[i] + d * df, float(np.exp(b - 0.25 * (a - c) * d))
    return float(fp), float(Ap), float(df)


def _alias(f, fs):
    """Frequency at which a tone f appears when sampled at fs (folded into [0, fs / 2])."""
    return abs(f - fs * round(f / fs))


def _lockin(t, y, f):
    """Amplitude of the component of y at EXACTLY f (least-squares fit of a sin(2 pi f t) + b cos(2 pi f t) + linear drift):
    (A, dA). dA from the residual scatter, sqrt(2 / N) sigma_res (white-noise assumption: optimistic if the residual is correlated).
    Valid even if f is above the Nyquist frequency of y (the fit uses the actual sample times), except when f is a multiple of the
    sampling rate (the sampled sine is then constant: undetectable)."""
    t, y = np.asarray(t, float), np.asarray(y, float)
    m = np.isfinite(t) & np.isfinite(y)
    t, y = t[m] - t[m][0], y[m]
    if len(y) < 8:
        return np.nan, np.nan
    X = np.column_stack([np.sin(2 * np.pi * f * t), np.cos(2 * np.pi * f * t), np.ones_like(t), t])
    coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ coef
    sig = np.std(r, ddof=4) if len(y) > 4 else np.nan
    return float(np.hypot(coef[0], coef[1])), float(sig * np.sqrt(2.0 / len(y)))


def _harmonic_amps(sp, f_cmd, n):
    """[A(f), A(2f), ..., A(n f)]: max of the spectrum within 1 bin of each harmonic (nan beyond Nyquist)."""
    f, A, df = sp["f"], sp["A"], sp["df"]
    out = []
    for h in range(1, n + 1):
        w = np.abs(f - h * f_cmd) <= df
        out.append(float(A[w].max()) if w.any() else np.nan)
    return out


# ##################################################################################################################################
# 7  UP / DOWN BRANCHES AND CYCLES (ramps, steps, sweeps)
# ##################################################################################################################################

def _fill_phase(sgn):
    """+1 / -1 / 0 per sample -> each 0 takes the last non-zero value before it (forward fill), the leading zeros the first
    non-zero value (backward fill). All zeros stay zeros."""
    sgn = np.asarray(sgn, int)
    nz = sgn != 0
    if not nz.any():
        return sgn
    idx = np.maximum.accumulate(np.where(nz, np.arange(len(sgn)), 0))
    out = np.where(np.maximum.accumulate(nz), sgn[idx], 0)
    out[: int(np.argmax(nz))] = sgn[int(np.argmax(nz))]
    return out


def updown_phase(e, t):
    """+1 where the commanded |speed| has last INCREASED, -1 where it has last DECREASED, sampled on t (the rest before the
    first change takes the phase of that change). Works for continuous ramps, staircases (a plateau keeps the direction of the
    step that led to it) and sines (sign of the acceleration of |speed|: flips every quarter period). None if the input log
    cannot be rebuilt."""
    p = load_input_profile(e, t_min=float(np.nanmin(t)) - 5.0, t_max=float(np.nanmax(t)) + 5.0)
    if p is None or len(p[0]) < 2:
        return None
    o = np.argsort(p[0], kind="stable")
    mag = np.abs(np.interp(t, p[0][o], p[1][o]))
    dm = np.diff(mag, prepend=0.0)                    # motor at rest before the first sample
    tol = 1e-6 * max(1.0, float(np.nanmax(mag)))
    return _fill_phase(np.sign(np.where(np.abs(dm) > tol, dm, 0.0)))


def amp_updown_phase(e, t, periods=2.0, rel_tol=0.01):
    """SWEEPS: +1 where the commanded oscillation AMPLITUDE is increasing, -1 where it is decreasing, sampled on t.
    Envelope of the commanded |speed - mean| = running max over one period (centred); its change over `periods` periods is
    compared with rel_tol x the largest amplitude. The start-up from rest and the stop are ignored (the rest before / after
    takes the phase of the first / last part of the sweep). None if the input log cannot be rebuilt or the frequency is unknown."""
    if not e.freq_hz:
        return None
    p = load_input_profile(e, t_min=float(np.nanmin(t)) - 5.0, t_max=float(np.nanmax(t)) + 5.0)
    if p is None or len(p[0]) < 2:
        return None
    o = np.argsort(p[0], kind="stable")
    tp, yp = p[0][o], p[1][o]
    P = 1.0 / e.freq_hz
    dt = P / 200.0
    g = np.arange(tp[0], tp[-1] + dt, dt)
    if len(g) > 5_000_000:                            # very long sweep: coarser grid
        dt = (tp[-1] - tp[0]) / 5_000_000
        g = np.arange(tp[0], tp[-1] + dt, dt)
    y = np.abs(np.interp(g, tp, yp) - (e.mean_rpm or 0.0))
    w = max(3, int(round(P / dt)))
    env = pd.Series(y).rolling(w, center=True, min_periods=1).max().to_numpy()
    lag = max(1, int(round(periods * P / dt)))
    d = env - np.r_[np.full(lag, np.nan), env[:-lag]]
    on = np.flatnonzero(y > rel_tol * max(y.max(), 1e-12))
    sgn = np.zeros(len(g), int)
    if len(on):
        valid = (g >= g[on[0]] + periods * P + P / 2) & (g <= g[on[-1]] - P / 2) & np.isfinite(d)
        tol = rel_tol * env.max()
        sgn[valid] = np.sign(np.where(np.abs(d[valid]) > tol, d[valid], 0.0)).astype(int)
    sgn = _fill_phase(sgn)
    if not (sgn != 0).any() and e.direction in ("up", "down"):
        sgn[:] = 1 if e.direction == "up" else -1    # too short / too slow to see the change: the direction of the input log
    return sgn[np.clip(np.searchsorted(g, t), 0, len(g) - 1)]


def _direction_of(e):
    """'up' / 'down' for a test that goes ONE way (ramp, steps, continuous or stepped sweep), else None."""
    return e.direction if e.direction in ("up", "down") else None


def protocol_key(e, rpm_round=0, f_round=3):
    """Signature of 'the same test on the same sample', direction left out: day, medium, station (or reference type),
    test type and the parameters of the input (low / high values sorted, so an up ramp and a down ramp get the same key).
    None for tests without a direction (sines, holds, up-and-down in one test)."""
    if _direction_of(e) is None:
        return None
    r = lambda v, d: None if v is None or (isinstance(v, float) and not np.isfinite(v)) else round(float(v), d)
    sample = (e.date, e.medium, str(e.station) if e.station else None, e.ref_type)
    t = e.test_type
    if t in ("ramp", "steps"):
        lo, hi = sorted([r(e.speed_min_rpm, rpm_round) or 0.0, r(e.speed_max_rpm, rpm_round) or 0.0])
        return sample + (t, lo, hi, e.n_levels, e.ramp_shape if t == "ramp" else None, r(e.plateau_s, 0))
    if t in ("sweep", "sweep_stepped"):
        lo, hi = sorted([r(e.amp_start_rpm, rpm_round) or 0.0, r(e.amp_end_rpm, rpm_round) or 0.0])
        extra = (r(e.duration_s, 0),) if t == "sweep" else (e.n_levels, r(e.cycles, 1))
        return sample + (t, r(e.mean_rpm, rpm_round), lo, hi, e.sweep_shape, r(e.freq_hz, f_round)) + extra
    return None


def updown_groups(tests, max_gap_h=None):
    """Figure groups: [up, down] for every UP test that has a DOWN partner with the same protocol_key (same day, same sample,
    same input, opposite direction; the closest one in time, within max_gap_h hours if given), [e] for every other test.
    Ordered by the time of their first test."""
    tests = sorted(tests, key=lambda e: (e.date, e.time))
    by_key = {}
    for e in tests:
        k = protocol_key(e)
        if k is not None:
            by_key.setdefault(k, []).append(e)
    paired, groups = set(), []
    for k, es in by_key.items():
        ups = [e for e in es if _direction_of(e) == "up"]
        downs = [e for e in es if _direction_of(e) == "down"]
        cand = sorted(((abs((u.start - d.start).total_seconds()), i, j) for i, u in enumerate(ups) for j, d in enumerate(downs)))
        used_u, used_d = set(), set()
        for gap, i, j in cand:                       # closest pairs first
            if i in used_u or j in used_d or (max_gap_h is not None and gap > max_gap_h * 3600):
                continue
            used_u.add(i)
            used_d.add(j)
            groups.append([ups[i], downs[j]])
            paired |= {id(ups[i]), id(downs[j])}
    groups += [[e] for e in tests if id(e) not in paired]
    return sorted(groups, key=lambda g: min((x.date, x.time) for x in g))


def _segments(ax, t, y, band, phase, style_ls, lw=1.0, style=None):
    """Draw y(t) with its band, one colour per phase (style: {phase: (colour, label)}), segments joined at the transitions."""
    style = UPDOWN_STYLE if style is None else style
    for ph, (col, _) in style.items():
        m = phase == ph
        if not m.any():
            continue
        mm = m | np.r_[m[1:], False]                       # include the first point of the next phase: no gap
        yy = np.where(mm, y, np.nan)
        ax.plot(t, yy, color=col, ls=style_ls, lw=lw)
        if band is not None:
            ax.fill_between(t, yy - band, yy + band, where=mm, color=col, alpha=0.2, lw=0)


def _command_signal(e, t_lo=-1e7):
    """(t, s) on a regular grid: the quantity whose rise / fall defines up / down. Ramps / steps: |commanded speed| [rpm];
    sweeps: envelope of the commanded oscillation |speed - mean| (running max over one period). None if the input log cannot be rebuilt."""
    p = load_input_profile(e, t_min=t_lo)
    if p is None or len(p[0]) < 2:
        return None
    o = np.argsort(p[0], kind="stable")
    tp, yp = p[0][o], p[1][o]
    osc = e.test_type in ("sweep", "sweep_stepped") and e.freq_hz
    dt = min(0.05, 1.0 / (40.0 * e.freq_hz)) if osc else 0.05
    n = int((tp[-1] - tp[0]) / dt) + 1
    if n > 4_000_000:
        dt = (tp[-1] - tp[0]) / 4_000_000
    g = np.arange(tp[0], tp[-1] + dt, dt)
    y = np.interp(g, tp, yp)
    if osc:
        y = np.abs(y - (e.mean_rpm or 0.0))
        w = max(3, int(round(1.0 / e.freq_hz / dt)))
        y = pd.Series(y).rolling(w, center=True, min_periods=1).max().to_numpy()
    else:
        y = np.abs(y)
    return g, y


def branch_cycles(e, flat_frac=0.05, top_tol=0.01, low_frac=0.03, min_cycle_s=1.0):
    """CYCLES of ONE test, read from its INPUT, each with its up / down branches: [[(branch, t0, t1), ...], ...] (test time axis,
    t = 0 at the first motor command). A cycle = a stretch where the input is above low_frac x its maximum (|speed| for ramps / steps,
    oscillation amplitude for sweeps), between two returns to rest. Inside a cycle:
      input rises to the top of the cycle, then falls  -> [("up", start, end of the top), ("down", start of the top, end)]
      only rises / only falls                         -> [("up", start, end)] / [("down", start, end)]
    e.g. ramp 0 -> 2640 rpm in 90 s, plateau, back to 0 in 90 s, then the same in 60 s and in 30 s -> 3 cycles of [up, down].
    Sines, holds, flat inputs, no input log -> [[("all", None, None)]]. 'rise' / 'fall' = the input needs more than flat_frac of the
    cycle to reach / leave the top (within top_tol of the cycle maximum)."""
    if e.test_type not in UPDOWN_TYPES:
        return [[("all", None, None)]]
    sig = _command_signal(e)
    if sig is None:
        d = e.direction if e.direction in ("up", "down") else "all"
        return [[(d, 0.0, e.duration_s)]] if d != "all" else [[("all", None, None)]]
    g, s = sig
    smax = float(np.nanmax(s))
    if not smax > 0:
        return [[("all", None, None)]]
    high = s > low_frac * smax
    idx = np.flatnonzero(np.diff(np.r_[0, high.astype(int), 0]))
    cycles = []
    for i0, i1 in zip(idx[::2], idx[1::2] - 1):               # runs of 'above rest'
        a_, b_ = float(g[i0]), float(g[i1])
        if b_ - a_ < min_cycle_s:
            continue
        seg = s[i0:i1 + 1]
        cmax = float(seg.max())
        top = np.flatnonzero(seg >= cmax * (1 - top_tol))
        tf, tl = float(g[i0 + top[0]]), float(g[i0 + top[-1]])
        span = b_ - a_
        rises, falls = (tf - a_) > flat_frac * span, (b_ - tl) > flat_frac * span
        if rises and falls:
            cycles.append([("up", a_, tl), ("down", tf, b_)])
        elif rises:
            cycles.append([("up", a_, b_)])
        elif falls:
            cycles.append([("down", a_, b_)])
        else:
            cycles.append([("all", a_, b_)])
    return cycles or [[("all", None, None)]]


def branch_segments(e, **kw):
    """All the branches of a test, every cycle (see branch_cycles)."""
    return [b for c in branch_cycles(e, **kw) for b in c]


def _aligned(t, branch, t0, t1):
    """Time of a branch on the common axis: up -> t - t0 ; down -> t1 - t (REVERSED, so that it lies on the up branch); all -> t."""
    t = np.asarray(t, float)
    if branch == "up":
        return t - t0
    if branch == "down":
        return t1 - t
    return t


def _in(t, branch, t0, t1, t_min, t_max):
    """Mask of the samples of t inside a branch [t0, t1] (up / down / one cycle), else inside the plotting window [t_min, t_max]."""
    t = np.asarray(t, float)
    if branch in ("up", "down") or (t0 is not None and t1 is not None):
        return (t >= t0) & (t <= t1)
    return (t >= t_min) & (t <= t_max)


# ##################################################################################################################################
# 8  OLDER TIME-SERIES PLOTS (not used by a cell of the plotting script; can be called by hand)
# ##################################################################################################################################

def plot_time_series(tests, panels, x="t_s", ref_mode="empty_ref", vref=None, t_min=-5.0, t_max=None, one_figure_per_test=True,
                     color_by="updown", show_input=True, show_ref_current=True, noise_window_s=1.0, noise_source="rest", logx=False, logy=False,
                     model=None, save=True, show=True, max_figures=40, prefix="timeseries", use_tex=None, figwidth=9.0, panel_height=2.4):
    """Stacked panels (one per column of `panels`) against x for the tests given. See the PLOT 1 section for the meaning of the
    arguments. model = dict of module settings used for the conversions (RHEO_SHEAR_RATE_MODEL, GEAR_EFFICIENCY...)."""
    set_plot_style(use_tex)
    vref = DBG_ADC_VREF_VALID if vref is None else vref
    figs = []
    with local_settings(**(model or {})):
        data = []
        for e in tests:
            ref = reference_for(e, ref_mode or "no_ref")
            if ref_mode and ref_mode != "no_ref" and ref is None and any(c in panels for c in ("current_net_A", "torque_Nm", "stress_Pa", "mu")):
                print(f"  ! {e.date} {e.time}: no {ref_mode} with the same input: nothing subtracted (Delta I = I)")
            s = rheo_series(e, ref=ref, vref=vref, convert_blade=False, convert_rate=False, convert_torque=False,
                            convert_stress=False, convert_friction=False)
            if s is None:
                print(f"  ! {e.date} {e.time}: no physical units (no .edc / usb not decodable): skipped")
                continue
            t1 = t_max if t_max is not None else (e.duration_s or float(s["t_s"].max())) + 5.0
            s = s[(s["t_s"] >= t_min) & (s["t_s"] <= t1)].reset_index(drop=True)
            if s.empty:
                continue
            for c in panels:
                if c not in s.columns or s[c].isna().all():
                    print(f"  ! {e.date} {e.time}: '{c}' is empty (geometry / phi / reference missing?)")
            data.append((e, ref, s, t1, e.duration_s or float(s["t_s"].max())))
        if not data:
            print("[plot] nothing to plot")
            return figs
        groups = [[d] for d in data] if one_figure_per_test else [data]
        if len(groups) > max_figures:
            print(f"[plot] {len(groups)} figures asked for: only the first {max_figures} are drawn (raise max_figures, or filter)")
            groups = groups[:max_figures]
        logy_set = set(panels) if logy is True else set() if not logy else set(_as_list(logy))
        for grp in groups:
            gtests = [d[0] for d in grp]
            fig, axes = plt.subplots(len(panels), 1, sharex=True, figsize=(figwidth, panel_height * len(panels) + 0.8),
                                     layout="constrained", squeeze=False)
            axes = axes[:, 0]
            keys = list(dict.fromkeys(str(test_label(e) if color_by in ("test", "updown") else e.info().get(color_by, getattr(e, color_by, None)))
                                      for e in gtests))
            cmap = plt.get_cmap("tab10" if len(keys) <= 10 else "tab20")
            handles = {}
            for k_test, (e, ref, s, t1, dur) in enumerate(grp):
                key = str(test_label(e) if color_by in ("test", "updown") else e.info().get(color_by, getattr(e, color_by, None)))
                col = cmap(keys.index(key) % cmap.N)
                ls = LINESTYLES[k_test % len(LINESTYLES)] if color_by == "updown" else "-"
                xv = s[x].to_numpy(float)
                phase = updown_phase(e, s["t_s"].to_numpy(float)) if color_by == "updown" else None
                if color_by == "updown" and phase is None:
                    print(f"  ! {e.date} {e.time}: input log not rebuilt: no up/down colours (grey)")
                    phase = np.zeros(len(s), int)
                for ax, c in zip(axes, panels):
                    if c not in s.columns or s[c].isna().all():
                        continue
                    yv = s[c].to_numpy(float)
                    band = total_uncertainty(s, c, noise_window_s, noise_source, dur)
                    if color_by == "updown":
                        _segments(ax, xv, yv, band, phase, ls)
                        for ph in (1, -1, 0):
                            if not (phase == ph).any():
                                continue
                            handles.setdefault(("ph", ph), plt.Line2D([], [], color=UPDOWN_STYLE[ph][0], label=UPDOWN_STYLE[ph][1]))
                        if len(grp) > 1:
                            handles.setdefault(("t", k_test), plt.Line2D([], [], color="k", ls=ls, label=tex_text(test_label(e))))
                    else:
                        ax.plot(xv, yv, color=col, lw=1.0)
                        ax.fill_between(xv, yv - band, yv + band, color=col, alpha=0.2, lw=0)
                        handles.setdefault(("k", key), plt.Line2D([], [], color=col,
                                                                   label=tex_text(key if color_by == "test" else f"{color_by} = {key}")))
                    if c == "current_A" and show_ref_current and "current_ref_A" in s.columns and s["current_ref_A"].notna().any():
                        ax.plot(xv, s["current_ref_A"], color="0.2", ls=(0, (4, 2)), lw=0.9)
                        handles.setdefault(("ref",), plt.Line2D([], [], color="0.2", ls=(0, (4, 2)), lw=0.9,
                                                                 label=tex_text(f"reference current ({ref_mode})")))
                    if show_input and x == "t_s" and QUANTITIES.get(c, (0, 0, ""))[2] == "speed":
                        p = commanded_profile(e, c, t_min, t1)
                        if p is not None:
                            ax.plot(p[0], p[1], color="k", ls=":", lw=1.1, zorder=5)
                            handles.setdefault(("in",), plt.Line2D([], [], color="k", ls=":", lw=1.1, label="commanded"))
            for ax, c in zip(axes, panels):
                ax.set_ylabel(QUANTITIES.get(c, (c,))[0])
                ax.grid(True, alpha=0.3)
                if c in logy_set:
                    ax.set_yscale("log")
                if logx:
                    ax.set_xscale("log")
            axes[-1].set_xlabel(QUANTITIES.get(x, (x,))[0])
            if handles:
                axes[0].legend(handles=list(handles.values()), loc="best", ncol=2 if len(handles) > 6 else 1)
            name = figure_name(prefix, panels, x, gtests, ref_mode, logx, bool(logy_set), _model_tag(panels))
            save_figure(fig, name, save)
            figs.append(fig)
            if not show:
                plt.close(fig)
    if show and figs:
        plt.show()
    return figs


def plot_time_fft(tests, current_col="current_A", speed_col="omega_rad_s", ref_mode="empty_ref", vref=None, t_min=-5.0, t_max=None,
                  fft_t0=0.0, fft_t1=None, fft_detrend="linear", fft_window="hann", fft_logx=False, fft_logy=True,
                  fft_fmax=None, fft_seg_periods=None, fft_noise="floor", mark_command_freq=True, logx=False, logy=False,
                  one_figure_per_test=True, pair_updown=True, pair_max_gap_h=None, color_by=None, noise_window_s=1.0,
                  noise_source="spectrum", model=None, save=True, show=True, max_figures=40, prefix="timefft", use_tex=None,
                  legend_outside=True):
    """One figure for EVERY test type, MEASURED signals only: I(t) and Omega(t) (left column) + their amplitude spectra (right column,
    Welch segments of fft_seg_periods periods of the commanded frequency) ONLY for sines and sweeps. Ramps / steps / holds: the two
    time panels only (file prefix "timeseries" instead of "timefft"), band = noise at rest.
    pair_updown (with one_figure_per_test): an UP test and the DOWN test of the same protocol on the same sample (updown_groups) are
    drawn on the SAME figure, up in red, down in blue. Other tests: one figure each, coloured by color_by.
    color_by: one mode for all tests, or a dict {test_type: mode}; modes: "none" (one colour), "updown_amp" (sweeps: amplitude
    increasing / decreasing), "updown" (commanded |speed| increasing / decreasing), or a test field ("station", "date"...).
    fft_noise: "floor" (noise level from the spectrum itself) | "rest" (noise measured at rest).
    noise_source (time bands): "spectrum" (sigma of the spectrum floor: noise during the test) | "rest" | "local". See PLOT 1."""
    set_plot_style(use_tex)
    vref = DBG_ADC_VREF_VALID if vref is None else vref
    color_by = color_by if color_by is not None else {"sine": "none", "sweep": "updown_amp", "sweep_stepped": "updown_amp",
                                                      "ramp": "updown", "steps": "updown", "hold": "none"}
    mode_of = (lambda e: color_by.get(e.test_type, "none")) if isinstance(color_by, dict) else (lambda e: color_by)
    figs = []
    with local_settings(**(model or {})):
        data = {}
        for e in tests:
            ref = reference_for(e, ref_mode or "no_ref")
            s = rheo_series(e, ref=ref, vref=vref, convert_blade=False, convert_rate=False, convert_torque=False,
                            convert_stress=False, convert_friction=False)
            if s is None:
                print(f"  ! {e.date} {e.time}: no physical units (no .edc / usb not decodable): skipped")
                continue
            dur = e.duration_s or float(s["t_s"].max())
            t1 = t_max if t_max is not None else dur + 5.0
            f1 = fft_t1 if fft_t1 is not None else dur
            seg_s = fft_seg_periods / e.freq_hz if (fft_seg_periods and e.freq_hz and e.test_type in OSCILLATORY_TYPES) else None
            spec = {c: (amplitude_spectrum(s["t_s"], s[c], fft_t0, f1, fft_detrend, fft_window,
                                           sigma=rest_sigma(s, c, dur) if fft_noise == "rest" else None, seg_s=seg_s, noise=fft_noise)
                        if e.test_type in OSCILLATORY_TYPES else None)          # Fourier only for sines / sweeps
                    for c in (current_col, speed_col)}
            s = s[(s["t_s"] >= t_min) & (s["t_s"] <= t1)].reset_index(drop=True)
            if s.empty:
                continue
            data[id(e)] = (e, s, spec, dur)
        if not data:
            print("[plot] nothing to plot")
            return figs
        kept = [e for e in tests if id(e) in data]
        if not one_figure_per_test:
            groups = [kept]
        elif pair_updown:
            groups = updown_groups(kept, pair_max_gap_h)
            n_pairs = sum(len(g) == 2 for g in groups)
            print(f"  {n_pairs} up / down pair(s) drawn together: "
                  + (", ".join(f"{g[0].date} {g[0].time} + {g[1].time}" for g in groups if len(g) == 2) or "none"))
        else:
            groups = [[e] for e in kept]
        if len(groups) > max_figures:
            print(f"[plot] {len(groups)} figures asked for: only the first {max_figures} are drawn")
            groups = groups[:max_figures]
        logy_set = {current_col, speed_col} if logy is True else set() if not logy else set(_as_list(logy))
        field_key = lambda e: str(e.info().get(mode_of(e), getattr(e, mode_of(e), None)))
        for gtests in groups:
            grp = [data[id(e)] for e in gtests]
            is_pair = pair_updown and one_figure_per_test and len(grp) == 2
            has_fft = any(x.test_type in OSCILLATORY_TYPES for x in gtests)   # sines / sweeps: 2 x 2 ; others: 2 x 1 (time only)
            fig, ax = plt.subplots(2, 2 if has_fft else 1, figsize=(12, 6.5) if has_fft else (8.5, 6.5), layout="constrained",
                                   squeeze=False)
            ax[0, 0].sharex(ax[1, 0])
            if has_fft:
                ax[0, 1].sharex(ax[1, 1])
            keys = list(dict.fromkeys(test_label(e) if mode_of(e) in ("none", "test", "updown", "updown_amp") else field_key(e)
                                      for e, _, _, _ in grp))
            cmap = plt.get_cmap("tab10" if len(keys) <= 10 else "tab20")
            handles = {}
            for k_test, (e, s, spec, dur) in enumerate(grp):
                mode = "pair" if is_pair else mode_of(e)
                key = test_label(e) if mode in ("none", "test", "updown", "updown_amp", "pair") else field_key(e)
                col = PAIR_STYLE[_direction_of(e)][0] if mode == "pair" else cmap(keys.index(key) % cmap.N)
                ls = LINESTYLES[k_test % len(LINESTYLES)] if len(grp) > 1 and mode in ("updown", "updown_amp") else "-"
                t = s["t_s"].to_numpy(float)
                phase, style = None, None
                if mode in ("updown", "updown_amp"):
                    phase = updown_phase(e, t) if mode == "updown" else amp_updown_phase(e, t)
                    style = UPDOWN_STYLE if mode == "updown" else AMP_UPDOWN_STYLE
                    if phase is None:
                        print(f"  ! {e.date} {e.time}: input log not rebuilt: one colour instead of up / down")
                        mode = "none"
                    elif mode == "updown":
                        style = {**UPDOWN_STYLE, 0: (UPDOWN_STYLE[1][0], None)}   # no grey: a test with no change = "increasing"
                for row, c in enumerate((current_col, speed_col)):
                    a = ax[row, 0]
                    sp = spec[c]
                    sig = sp["sigma"] if (sp is not None and noise_source == "spectrum") else None
                    src_ = noise_source if noise_source != "spectrum" else ("local" if sp is not None else "rest")   # no spectrum: noise at rest
                    y = s[c].to_numpy(float)
                    band = total_uncertainty(s, c, noise_window_s, src_, dur, sigma=sig)
                    if phase is not None and mode in ("updown", "updown_amp"):
                        _segments(a, t, y, band, phase, ls, style=style)
                    else:
                        a.plot(t, y, color=col, ls=ls, lw=1.0)
                        a.fill_between(t, y - band, y + band, color=col, alpha=0.25, lw=0)
                    if not has_fft:
                        continue
                    b = ax[row, 1]
                    if sp is not None:
                        f, A = sp["f"], sp["A"]
                        if fft_fmax:
                            keep = f <= fft_fmax
                            f, A = f[keep], A[keep]
                        b.plot(f, A, color=col if mode not in ("updown", "updown_amp") else "0.2", ls=ls, lw=0.9)
                        if np.isfinite(sp["level"]):
                            b.axhline(sp["level"], color=col if mode == "pair" else "0.3", ls=(0, (4, 2)), lw=0.8)
                            handles.setdefault(("nz",), plt.Line2D([], [], color="0.3", ls=(0, (4, 2)), lw=0.8,
                                                                    label="noise level" + (" (spectrum floor)" if fft_noise == "floor" else " (at rest)")))
                    if mark_command_freq and e.freq_hz and e.test_type in OSCILLATORY_TYPES:
                        b.axvline(e.freq_hz, color="0.3", ls=":", lw=1.0)
                        handles.setdefault(("f",), plt.Line2D([], [], color="0.3", ls=":", lw=1.0, label=r"$f_\mathrm{command}$"))
                if mode == "pair":
                    handles.setdefault(("pair", k_test), plt.Line2D([], [], color=col,
                                                                     label=tex_text(f"{PAIR_STYLE[_direction_of(e)][1]}: {test_label(e)}")))
                elif mode in ("updown", "updown_amp"):
                    for ph in (1, -1):
                        if (phase == ph).any() and style[ph][1]:
                            handles.setdefault(("ph", mode, ph), plt.Line2D([], [], color=style[ph][0], label=style[ph][1]))
                    if len(grp) > 1:
                        handles.setdefault(("t", k_test), plt.Line2D([], [], color="k", ls=ls, label=tex_text(test_label(e))))
                else:
                    lab_k = "measured" if len(grp) == 1 else (key if mode in ("none", "test") else f"{mode} = {key}")
                    handles.setdefault(("k", key), plt.Line2D([], [], color=col, ls=ls, label=tex_text(lab_k)))
            for row, c in enumerate((current_col, speed_col)):
                lab = QUANTITIES.get(c, (c,))[0]
                ax[row, 0].set_ylabel(lab)
                sym = lab.split(" (")[0].replace("$", "")
                unit = lab[len(lab.split(" (")[0]):].strip()
                for a in ax[row]:
                    a.grid(True, alpha=0.3)
                if c in logy_set:
                    ax[row, 0].set_yscale("log")
                if logx:
                    ax[row, 0].set_xscale("log")
                if has_fft:
                    ax[row, 1].set_ylabel(rf"$|\widehat{{{sym.split('=')[-1].strip()}}}|$ {unit}")
                    if fft_logy:
                        ax[row, 1].set_yscale("log")
                    if fft_logx:
                        ax[row, 1].set_xscale("log")
            ax[1, 0].set_xlabel(r"$t$ (s) since the first motor command")
            if has_fft:
                ax[1, 1].set_xlabel(r"$f$ (Hz)")
            e0 = gtests[0]
            if len(gtests) == 1:
                title = test_label(e0) + f"\n{e0.test_type}: {e0.params_str()}"
            elif is_pair:
                title = (f"{e0.date[5:]} st{e0.station or '-'}{' ' + e0.ref_type if e0.ref_type else ''}: "
                         f"{e0.test_type} up / down pair\n" + re.sub(r",?\s*\b(up|down)\b,?", ",", e0.params_str()).strip(", "))
            else:
                title = None
            if legend_outside:
                outside_legend(fig, list(handles.values()), title)
            elif handles:
                ax[0, 0].legend(handles=list(handles.values()), loc="best", title=tex_text(title) if title else None)
            ft = None
            if has_fft:
                ft = ("fft-loglog" if fft_logx and fft_logy else "fft-logx" if fft_logx else "fft-logy" if fft_logy else "fft-lin")
                if fft_seg_periods:
                    ft += f"-welch{fft_seg_periods:g}T"
            name = figure_name((prefix if has_fft else "timeseries") + ("-updown" if is_pair else ""), [current_col, speed_col], "t",
                               gtests, ref_mode, logx, bool(logy_set), "_".join(x for x in (ft, _model_tag([current_col, speed_col])) if x))
            save_figure(fig, name, save)
            figs.append(fig)
            if not show:
                plt.close(fig)
    if show and figs:
        plt.show()
    return figs


# ##################################################################################################################################
# 9  PLOT 0: grain size / sampling height of the samples matched to the tests vs station
# ##################################################################################################################################

def ice_matched_table(exps):
    """One row per (station or labgrown day, quantity): the value attached to the tests (headline of e.ice_char), its sample,
    the number of tests carrying it."""
    pool = exps.ref_pool if getattr(exps, "ref_pool", None) is not None else exps
    rows = {}
    for e in {id(x): x for x in pool}.values():
        ic = getattr(e, "ice_char", None) or {}
        if ic.get("status") != "matched":
            continue
        lab = str(e.station) if (e.medium == "frazil" and e.station) else f"{ic['station']} {e.medium.replace('_frazil', '')} {e.date[5:]}"
        for col, r in ic.get("headline", {}).items():
            k = (lab, col)
            if k not in rows:
                rows[k] = dict(label=lab, station=ic["station"], col=col, sample=r["sample"], value=r["value"], unc=r["unc"],
                               n_photos=r["n_photos"], parameter=r["parameter"], units=r["units"], n_tests=0, days=set())
            rows[k]["n_tests"] += 1
            rows[k]["days"].add(e.date[5:])
    return pd.DataFrame(rows.values())


def _station_order(lab):
    """Sort key of the station labels: numerical station first ('101' < '202'), labgrown / other labels after."""
    m = re.match(r"(\d+)", str(lab))
    return (int(m.group(1)) if m else 10 ** 6, " " in str(lab), str(lab))


def plot_ice_vs_station(exps, cols=("grain_flocs", "grain_crystals"), show_other_samples=True, save=True, name=None, use_tex=None):
    """Value attached to the tests (filled star, error bar = summary uncertainty) vs station, one panel per quantity, number of tests
    written next to it. show_other_samples: every other sample of the same station in the summaries (open grey circles), to compare
    with plot_ice_characterization."""
    set_plot_style(use_tex)
    D = ice_matched_table(exps)
    if D.empty:
        print("[ice] no test carries a grain size / sampling height (pickle saved by a loader older than v2?)")
        return None
    S = None
    if show_other_samples:
        try:
            S = LOADER.load_ice_char_summaries(verbose=False)
        except Exception as exc:
            print(f"  ! summaries not re-read ({exc}): other samples not shown")
    labels = sorted(D["label"].unique(), key=_station_order)
    fig, axs = plt.subplots(1, len(cols), figsize=(5.5 * len(cols) + 2, 4.8), layout="constrained", squeeze=False)
    cmap = plt.get_cmap("tab10")
    samples = sorted(D["sample"].unique())
    for a, col in zip(axs[0], cols):
        d = D[D["col"] == col]
        if S is not None and len(S):
            kind, ana = {"grain_flocs": ("grain", "flocs"), "grain_crystals": ("grain", "crystals"),
                         "crystal_intercept": ("grain", "crystals"), "sampling_height": ("vertical", "height")}[col]
            par = LOADER.ICE_CHAR_PARAMS[col]
            for i, lab in enumerate(labels):
                st = D.loc[D["label"] == lab, "station"].iloc[0]
                used = set(d.loc[d["label"] == lab, "sample"])
                o = S[(S["Station"] == st) & (S["Kind"] == kind) & (S["Analysis"] == ana) & (S["Parameter"] == par) & ~S["Sample"].isin(used)]
                if len(o):
                    a.errorbar(np.full(len(o), float(i)), o["Value"], yerr=o["Uncertainty"], fmt="o", mfc="white", mec="0.55",
                               ecolor="0.7", ms=5, capsize=2, zorder=1)
        for _, r in d.iterrows():
            i = labels.index(r["label"])
            c = cmap(samples.index(r["sample"]) % 10)
            a.errorbar(i, r["value"], yerr=r["unc"], fmt="*", ms=12, color=c, capsize=3, zorder=3)
            a.annotate(f"{r['n_tests']} tests", (i, r["value"]), xytext=(6, -10), textcoords="offset points", fontsize=7, color=c)
        a.set_xticks(range(len(labels)))
        a.set_xticklabels(labels, rotation=30, ha="right")
        a.set_xlim(-0.6, len(labels) - 0.4)
        a.set_title(ICE_COLS_LABEL.get(col, col), fontsize=10)
        u = d["units"].iloc[0] if len(d) else "mm"
        a.set_ylabel(f"{d['parameter'].iloc[0] if len(d) else LOADER.ICE_CHAR_PARAMS[col]} ({u})".replace("_", " "))
        a.set_xlabel("station (tests run on it)")
    h = [plt.Line2D([], [], ls="none", marker="*", ms=10, color=cmap(samples.index(s) % 10), label=tex_text(f"{s} (attached to the tests)"))
         for s in samples]
    if S is not None:
        h.append(plt.Line2D([], [], ls="none", marker="o", mfc="white", mec="0.55", label="other samples of the station (not used)"))
    outside_legend(fig, h)
    save_figure(fig, name or ("ice_" + "-".join(cols) + "_vs_station_matched"), save)
    return fig


# ##################################################################################################################################
# 10 PLOT 1: test sheets (one figure per test or per up / down pair, all signals + all metadata)
# ##################################################################################################################################

def metadata_lines(e, ref_used=None, branches=None, cycle=None):
    """Every piece of metadata of a test, as text lines (with uncertainties when they exist). cycle = (k, n) when the sheet shows
    cycle k of n of the test."""
    L = []
    m = e.meta or {}
    br = "" if not branches else "  [" + ", ".join(
        f"{b}" + (f" {t1 - t0:.0f} s" if t0 is not None and t1 is not None else "") for b, t0, t1 in branches) + "]"
    if cycle:
        br += f"  CYCLE {cycle[0]}/{cycle[1]} (t = {min(x[1] for x in branches):.0f}..{max(x[2] for x in branches):.0f} s of the test)"
    L.append(f"{e.date} {e.time.replace('-', ':')} | station {e.station or '-'} | {e.medium}"
             + (f" | REFERENCE {e.ref_type}" if e.is_reference else "") + (" | EXCLUDED (Exceptions.xlsx)" if excluded_from_plots(e) else "")
             + f" | {e.test_type}: {e.params_str() or '-'}{br}")
    L.append(f"blade: {e.blade or '-'} (R = {_pm(e.blade_radius_cm, unit='cm')}, H = {_pm(e.blade_height_cm, unit='cm')}) | "
             f"emergence {_pm(e.blade_emergence_cm, unit='cm')} | immersed {_pm(e.blade_immersed_cm, unit='cm')} | "
             f"in frazil {_pm(e.blade_in_frazil_cm, unit='cm')} | in water {_pm(e.blade_in_water_cm, unit='cm')} | "
             f"tip at z = {_pm(e.blade_tip_z_cm, unit='cm')} (in {e.blade_tip_in or '-'})")
    hf = (e.tank_height_cm - e.water_height_cm) if (e.tank_height_cm is not None and e.water_height_cm is not None) else None
    L.append(f"tank: water + frazil height {_pm(e.tank_height_cm, unit='cm')} | water layer {_pm(e.water_height_cm, unit='cm')} "
             f"(end of day {_pm(e.water_height_end_cm, unit='cm')}) | frazil layer {_pm(hf, unit='cm')} | frazil thickness at the end "
             f"{_pm(m.get('frazil_thickness_end_cm'), unit='cm')} | lab T {_pm(m.get('lab_temp_c'), unit='°C')} | frazil T (metadata) "
             + (", ".join(f"{k} {v:g}" for k, v in (m.get('frazil_temps_c') or {}).items()) or "-"))
    p = e.phi or {}
    if p:
        its = "; ".join(f"it{k}: {_pm(v['phi_s'], v['phi_s_unc'])} ({v['sample_date']} {v['sample_time']}, {v['gap_h']:+.1f} h)"
                        for k, v in p.get("iterations", {}).items())
        L.append(f"phi_s = {_pm(p.get('phi_s'), p.get('phi_s_unc'))} [M{p.get('method')}, {p.get('salinity_mode')}, air {p.get('air_mode')}; "
                 f"sample {p.get('station')} {p.get('sample_date')} {p.get('sample_time')}, {p.get('gap_h', 0):+.1f} h] | all: {its}")
    else:
        L.append("phi_s: none" + ("" if e.medium in ("frazil", "labgrown_frazil") else f" ({e.medium})"))
    ic = getattr(e, "ice_char", None) or {}
    if ic.get("status") == "matched":
        h = ic.get("headline", {})
        part = lambda k, lab: (f"{lab} {_pm(h[k]['value'], h[k]['unc'], unit='mm')} ({h[k]['sample']}, {h[k]['n_photos']:g} ph.)"
                               if k in h else f"{lab} -")
        L.append(f"ice ({ic.get('source')}): " + " | ".join([part("grain_flocs", "flocs d_eq"), part("grain_crystals", "crystals d_eq"),
                                                              part("crystal_intercept", "intercept"), part("sampling_height", "sampling height")]))
    else:
        L.append(f"ice characterisation: {ic.get('status', 'not attached (loader < v2?)')}"
                 + (f" (other samples: {', '.join(f'{s} [{u}]' for s, u in ic.get('other_samples', []))})" if ic.get("other_samples") else ""))
    refs = " | ".join(f"{rt.replace('_ref', '')}: " + (", ".join(f"{r.date[5:]} {r.time}" for r in v[:3]) + (f" (+{len(v) - 3})" if len(v) > 3 else "")
                                                         if v else "-") for rt, v in (e.ref_available or {}).items())
    L.append(f"references with the same input: {refs or ('this test IS a reference' if e.is_reference else '-')} | subtracted: "
             + (f"{ref_used.ref_type} {ref_used.date} {ref_used.time}" if ref_used is not None else "none"))
    if e.temp_df is not None:
        xc = "" if e.temp_xcorr_r is None else f", r = {e.temp_xcorr_r:.2f}"
        L.append(f"temperature: {Path(e.temp_file).name} [{e.temp_status}], clock offset {e.temp_offset_s:+.1f} s ({e.temp_offset_source}{xc}), "
                 f"coverage {e.temp_coverage:.0%} | means: " + ", ".join(f"{TEMP_CHANNEL_LABELS.get(k, k).split(' (')[0].replace('Channel ', 'ch')}"
                                                                      f" {v:.2f}" for k, v in e.temp_mean_c.items()) + " °C")
    else:
        L.append("temperature: no Exelog file matched")
    vs, cal = getattr(e, "videos", None), getattr(e, "video_calibration", None)
    if vs is None:
        L.append("video: not attached (expedition saved by a loader older than v4: re-run its LOAD + SAVE)")
    elif vs:
        L.append(f"video: MATCHED, {len(vs)} file(s): " + " | ".join(
            f"{v['camera'] or '?'}, fixed cam {v['fixed'] or '?'}, drift {'yes' if v['drift'] else 'no'}"
            + ("" if v["duration_s"] is None else f", {v['duration_s']:.0f} s") + f": {_fname(v['path'])}" for v in vs)
                 + (f" | ruler video that day: {', '.join(_fname(c['path']) for c in cal)}" if cal else " | no ruler video that day"))
    else:
        L.append("video: none matched" + (f" (ruler video that day: {', '.join(_fname(c['path']) for c in cal)})" if cal else ""))
    pv, sbd = getattr(e, "piv", None), getattr(e, "shear_band", None) or {}
    if pv:
        L.append(f"PIV: {pv['video']}, status {pv['result'].get('status')} | shear band (mm): "
                 + (", ".join(f"{k} {_pm(x['mm'], x['unc_mm'])}{' (lower bound)' if x['lower_bound'] else ''}" for k, x in sbd.items()
                              if k in ("threshold", "exp", "gauss", "plateau")) or "-") + (f" | {len(pv['warnings'])} warning(s)" if pv["warnings"] else ""))
    L.append(f"acquisition: usb {_pm(e.usb_duration_s, fmt='.1f', unit='s')} ({len(e.usb_files)} part(s)), input log "
             f"{_pm(e.log_duration_s, fmt='.1f', unit='s')}, edc {e.edc_name or '-'}, sampling {_pm(e.sampling_period_ms, fmt='g', unit='ms')} | "
             f"{len(e.issues)} issue(s)" + (": " + " / ".join(e.issues[:3]) if e.issues else ""))
    return L


def plot_test_sheet(group, ref_mode="empty_ref", vref=None, t_min=-5.0, post_s=5.0, fft_seg_periods=8, fft_detrend="linear",
                    fft_window="hann", fft_logy=True, fft_fmax=None, fft_noise=None, noise_source="rest", temp_unc_c=None, model=None,
                    save=True, prefix="sheet", wrap=170, use_tex=None, branches=None, cycle=None):
    """ONE figure for one test or one up / down pair of tests (updown_groups): saved, closed, returned.
      1  I(t)        measured current                     (band = noise at rest)
      2  Omega(t)    measured blade speed + INPUT dashed   (band = noise at rest)
      3  T(t)        Exelog channels (only if a temperature file is matched; line style = channel)
      4  I - I_ref vs Omega   (the ref_mode reference with the same input; I if none)
      5  amplitude spectra of I and Omega (Welch, segments of fft_seg_periods periods; sines and sweeps only)
      6  text: every metadata of the test(s), video matched or not included
    Up / down (sweeps, ramps, steps): a branch is 'up' when its INPUT increases (|speed|, or the amplitude of a sweep), 'down' when it
    decreases (branch_segments). Up = red, down = blue; a test going up then down is split; down branches are drawn against REVERSED
    time (t_end - t) so that they lie on the up branch (hysteresis). Other tests: one colour, ordinary time.
    branches = {id(test): [(branch, t0, t1), ...]} to draw only part of a test (one CYCLE, see branch_cycles), cycle = (k, n)."""
    set_plot_style(use_tex)
    vref = DBG_ADC_VREF_VALID if vref is None else vref
    fft_noise = SH_FFT_NOISE if fft_noise is None else fft_noise
    with local_settings(**(model or {})):
        items = []                                         # (e, ref, series or None, branches, duration, T)
        for e in group:
            ref = reference_for(e, ref_mode or "no_ref")
            s = None
            try:
                s = rheo_series(e, ref=ref, vref=vref, convert_blade=False, convert_rate=False, convert_torque=False,
                                convert_stress=False, convert_friction=False)
            except Exception as exc:
                print(f"  ! {e.date} {e.time}: usb not read ({type(exc).__name__}: {exc})")
            dur = e.duration_s or (float(s["t_s"].max()) if s is not None else 0.0)
            br = (branches or {}).get(id(e)) or branch_segments(e)
            items.append((e, ref, s, br, dur, _temperature_rel(e)))
        has_T = any(T is not None for *_, T in items)
        has_fft = any(e.test_type in OSCILLATORY_TYPES and s is not None for e, _, s, *_ in items)
        coloured = any(b != "all" for *_, br, _, _ in items for b, _, _ in br)
        text = []
        for e, ref, s, br, *_ in items:
            if text:
                text.append("")
            for ln in metadata_lines(e, ref, br, cycle):
                text += textwrap.wrap(ln, wrap, subsequent_indent="    ") or [""]
        rows = ["I", "W"] + (["T"] if has_T else []) + ["dI"] + (["F"] if has_fft else []) + ["txt"]
        hr = {"I": 1.0, "W": 1.0, "T": 0.9, "dI": 1.3, "F": 1.1, "txt": 0.075 * len(text) + 0.15}
        fig = plt.figure(figsize=(12, 2.3 * sum(hr[r] for r in rows) + 0.5), layout="constrained")
        gs = fig.add_gridspec(len(rows), 2, height_ratios=[hr[r] for r in rows])
        ax = {}
        for i, r in enumerate(rows):
            if r == "F":
                ax["FI"], ax["FW"] = fig.add_subplot(gs[i, 0]), fig.add_subplot(gs[i, 1])
            elif r in ("I", "W", "T") and "I" in ax:
                ax[r] = fig.add_subplot(gs[i, :], sharex=ax["I"])
            else:
                ax[r] = fig.add_subplot(gs[i, :])
        handles = {}
        cmap = plt.get_cmap("tab10")
        for k, (e, ref, s, br, dur, T) in enumerate(items):
            ls_test = LINESTYLES[k % len(LINESTYLES)] if (len(items) > 1 and not coloured) else "-"   # up / down: colour only
            t_max = dur + post_s
            for b, t0, t1 in br:
                col = BRANCH_STYLE[b][0] if b != "all" else cmap(k % 10)
                lab_b = BRANCH_STYLE[b][1]
                if b != "all":
                    handles.setdefault(("b", b), plt.Line2D([], [], color=col, label=lab_b))
                if len(items) > 1 and not coloured:
                    handles.setdefault(("t", k), plt.Line2D([], [], color=col, ls=ls_test, label=tex_text(test_label(e))))
                elif len(items) > 1:
                    handles.setdefault(("t", k), plt.Line2D([], [], color=col, label=tex_text(f"{b}: {test_label(e)}")))
                if s is not None:
                    tt = s["t_s"].to_numpy(float)
                    w = _in(tt, b, t0, t1, t_min, t_max)
                    xa = _aligned(tt[w], b, t0, t1)
                    o = np.argsort(xa)
                    for key, c in (("I", "current_A"), ("W", "omega_rad_s")):
                        y = s[c].to_numpy(float)[w][o]
                        band = total_uncertainty(s, c, 1.0, noise_source, dur)[w][o]
                        ax[key].plot(xa[o], y, color=col, ls=ls_test, lw=0.9)
                        ax[key].fill_between(xa[o], y - band, y + band, color=col, alpha=0.2, lw=0)
                    p = commanded_profile(e, "omega_rad_s", -1e7, None)
                    if p is not None:
                        wp = _in(p[0], b, t0, t1, t_min, t_max)
                        xp = _aligned(p[0][wp], b, t0, t1)
                        op = np.argsort(xp, kind="stable")
                        ax["W"].plot(xp[op], p[1][wp][op], color=col if b != "all" else "k", ls=(0, (3, 2)), lw=1.0, alpha=0.9)
                        handles.setdefault(("in",), plt.Line2D([], [], color="0.3", ls=(0, (3, 2)), label="input (commanded)"))
                    yd = s["current_net_A"].to_numpy(float)[w]
                    xd = s["omega_rad_s"].to_numpy(float)[w]
                    bd = total_uncertainty(s, "current_net_A", 1.0, noise_source, dur)[w]
                    ax["dI"].errorbar(xd, yd, yerr=bd, fmt="none", ecolor=col, alpha=0.08, elinewidth=0.6)
                    ax["dI"].plot(xd, yd, ".", ms=1.5, color=col, alpha=0.6)
                    if "F" in rows and e.test_type in OSCILLATORY_TYPES:
                        a0, a1 = (t0, t1) if t0 is not None else (0.0, dur)
                        seg = fft_seg_periods / e.freq_hz if (fft_seg_periods and e.freq_hz) else None
                        for key, c in (("FI", "current_A"), ("FW", "omega_rad_s")):
                            sp = amplitude_spectrum(s["t_s"], s[c], a0, a1, fft_detrend, fft_window, seg_s=seg, noise=fft_noise,
                                                    rest_window=(0.0, dur))
                            if sp is None:
                                continue
                            f, A = sp["f"], sp["A"]
                            if fft_fmax:
                                f, A = f[f <= fft_fmax], A[f <= fft_fmax]
                            ax[key].plot(f, A, color=col, ls=ls_test, lw=0.9)
                            lv = _floor(sp, e.freq_hz, fft_fmax, 10)       # floor of the plotted band, harmonics left out
                            if np.isfinite(lv):
                                ax[key].axhline(lv, color=col, ls=(0, (4, 2)), lw=0.7)
                            if e.freq_hz:
                                ax[key].axvline(e.freq_hz, color="0.3", ls=":", lw=1.0)
                        handles.setdefault(("nz",), plt.Line2D([], [], color="0.3", ls=(0, (4, 2)), lw=0.7, label=f"spectrum noise level ({fft_noise})"))
                        handles.setdefault(("f",), plt.Line2D([], [], color="0.3", ls=":", label=r"$f_\mathrm{command}$"))
                if T is not None and "T" in ax:
                    wT = _in(T["t_s"], b, t0, t1, t_min, t_max)
                    xT = _aligned(T["t_s"].to_numpy(float)[wT], b, t0, t1)
                    oT = np.argsort(xT)
                    for c in e.temp_columns:
                        if c not in T.columns:
                            continue
                        yT = T[c].to_numpy(float)[wT][oT]
                        ax["T"].plot(xT[oT], yT, color=col, ls=TEMP_LS.get(c, "-"), lw=0.9, marker=".", ms=2)
                        if temp_unc_c:
                            ax["T"].fill_between(xT[oT], yT - temp_unc_c, yT + temp_unc_c, color=col, alpha=0.15, lw=0)
                        handles.setdefault(("T", c), plt.Line2D([], [], color="0.3", ls=TEMP_LS.get(c, "-"),
                                                                label=tex_text(TEMP_CHANNEL_LABELS.get(c, c))))
            if "T" in ax and not ax["T"].lines:
                ax["T"].text(0.5, 0.5, "no temperature sample in this time window", transform=ax["T"].transAxes,
                             ha="center", va="center", color="0.4")
            if s is None:
                ax["I"].text(0.5, 0.5, f"{e.date} {e.time}: usb not decodable / no .edc", transform=ax["I"].transAxes,
                             ha="center", va="center", color="0.4")
        tlab = (r"$t$ (s) from the start of each branch (down branches: time reversed)" if coloured
                else r"$t$ (s) since the first motor command")
        ax["I"].set_ylabel(QUANTITIES["current_A"][0])
        ax["W"].set_ylabel(QUANTITIES["omega_rad_s"][0])
        for r in ("I", "W", "T"):
            if r in ax:
                ax[r].tick_params(labelbottom=False)
        ax[[r for r in ("I", "W", "T") if r in ax][-1]].tick_params(labelbottom=True)
        ax[[r for r in ("I", "W", "T") if r in ax][-1]].set_xlabel(tlab)
        if "T" in ax:
            ax["T"].set_ylabel(r"$T$ ($^\circ$C)")
        refs_used = {f"{r.ref_type}" for _, r, *_ in items if r is not None}
        ax["dI"].set_xlabel(QUANTITIES["omega_rad_s"][0])
        ax["dI"].set_ylabel(QUANTITIES["current_net_A"][0] if refs_used else r"$I$ (A) (no reference with the same input)")
        if "FI" in ax:
            ax["FI"].set_ylabel(r"$|\widehat{I}|$ (A)")
            ax["FW"].set_ylabel(r"$|\widehat{\Omega}|$ (rad s$^{-1}$)")
            for a in (ax["FI"], ax["FW"]):
                a.set_xlabel(r"$f$ (Hz)")
                if fft_logy:
                    a.set_yscale("log")
        ax["txt"].axis("off")
        ax["txt"].text(0.0, 1.0, "\n".join(text), va="top", ha="left", family="monospace", fontsize=7, transform=ax["txt"].transAxes)
        if handles:
            order = {"b": 0, "t": 1, "in": 2, "T": 3, "nz": 4, "f": 5}
            hs = [h for _, h in sorted(handles.items(), key=lambda kv: order.get(kv[0][0], 9))]
            ax["I"].legend(handles=hs, fontsize=7, loc="upper left", bbox_to_anchor=(1.0, 1.0), frameon=False)
        tests = [it[0] for it in items]
        name = "_".join([prefix, _sel_tag(tests)] + ([f"cycle{cycle[0]}of{cycle[1]}"] if cycle else [])
                        + [f"ref-{ref_mode.replace('_ref', '')}" if ref_mode and ref_mode != "no_ref" else "noref"])
        save_figure(fig, name, save)
        plt.close(fig)
    return fig


def plot_all_test_sheets(tests, pair_updown=True, pair_max_gap_h=None, split_cycles=True, max_figures=1000, **kw):
    """plot_test_sheet for every test. An UP test and the DOWN test of the same protocol on the same sample share one sheet.
    split_cycles: a test whose input makes several cycles (rest -> up -> top -> down -> rest, several times) gets ONE SHEET PER CYCLE,
    each with its up and down branches (branch_cycles)."""
    groups = updown_groups(tests, pair_max_gap_h) if pair_updown else [[e] for e in tests]
    jobs = []                                                # (group, branches, cycle)
    for g in groups:
        cyc = branch_cycles(g[0]) if (split_cycles and len(g) == 1) else None
        if cyc and len(cyc) > 1:
            jobs += [(g, {id(g[0]): c}, (k, len(cyc))) for k, c in enumerate(cyc, 1)]
        else:
            jobs.append((g, None, None))
    print(f"[sheets] {len(tests)} test(s) -> {len(jobs)} figure(s): {sum(len(g) == 2 for g in groups)} up / down pair(s) of tests, "
          f"{sum(1 for _, _, c in jobs if c)} sheet(s) from tests split into cycles")
    for i, (g, br, cyc) in enumerate(jobs[:max_figures], 1):
        print(f"  {i}/{min(len(jobs), max_figures)} " + " + ".join(f"{e.date} {e.time} {e.test_type}" for e in g)
              + (f"  cycle {cyc[0]}/{cyc[1]}" if cyc else ""))
        try:
            plot_test_sheet(g, branches=br, cycle=cyc, **kw)
        except Exception as exc:
            print(f"  !! {' + '.join(f'{e.date} {e.time}' for e in g)}: sheet failed ({type(exc).__name__}: {exc})")
            plt.close("all")
    return groups


# ##################################################################################################################################
# 11 PLOT 2: raw signals of several tests on one sheet (I, Omega, T, spectra)
# ##################################################################################################################################

def _field_value(e, field):
    """Value of a test field used for the colours of PLOT 2 ('test' = the legend text of the test, else e.info()[field])."""
    return _test_text(e, RAW_PHI_ALL) if field == "test" else e.info().get(field, getattr(e, field, None))


def _field_text(field, v):
    """Legend text 'symbol = value unit' of a field value (FIELD_LABELS), or the test text for field 'test'."""
    if field == "test":
        return str(v)
    sym, unit = FIELD_LABELS.get(field, (field.replace("_", " "), ""))
    vs = f"{v:g}" if isinstance(v, (int, float, np.number)) and not isinstance(v, bool) else str(v)
    return f"{sym} = {vs}" + (f" {unit}" if unit else "")


def _colours(tests, field, cmap_name):
    """{id(test): (colour, legend text)}: numerical field -> sequential colour map (sorted values), text -> tab10."""
    vals = [_field_value(e, field) for e in tests]
    uniq = list(dict.fromkeys(vals))
    num = field != "test" and all(isinstance(v, (int, float, np.number)) and not isinstance(v, bool) and np.isfinite(v) for v in uniq)
    if num:
        uniq = sorted(uniq)
        cm = plt.get_cmap(cmap_name)
        col = {v: cm(0.0 if len(uniq) == 1 else 0.9 * i / (len(uniq) - 1)) for i, v in enumerate(uniq)}
    else:
        cm = plt.get_cmap("tab10" if len(uniq) <= 10 else "tab20")
        col = {v: cm(i % cm.N) for i, v in enumerate(uniq)}
    return {id(e): (col[v], _field_text(field, v)) for e, v in zip(tests, vals)}, uniq


def _ordered(handles):
    """Legend order: colours, tests, input, noise level, f_command."""
    order = {"c": 0, "t": 1, "in": 2, "nz": 4, "f": 5}
    return [h for _, h in sorted(handles.items(), key=lambda kv: order.get(kv[0][0], 9))]


def _hat_label(col):
    """Axis label of the amplitude spectrum of column col: |^X| with the unit of X (from QUANTITIES)."""
    lab = QUANTITIES.get(col, (col,))[0]
    sym = lab.split(" (")[0].replace("$", "")
    return rf"$|\widehat{{{sym}}}|$ {lab[len(lab.split(' (')[0]):].strip()}"


def _abs_label(lab):
    """Axis label |X| (unit) from the label X (unit): used when a time panel is drawn in log scale."""
    head = lab.split(" (")[0]
    return lab.replace(head, "$|" + head.strip("$") + "|$")


def plot_raw_sheet(tests, one_figure_per_test=False, color_by="test", cmap="viridis", speed_col="omega_rad_s", show_input=True,
                   t_min=-5.0, post_s=5.0, temp_channels=None, temp_colors=None, temp_unc_c=None, temp_unc_style="bar", noise_source="rest", logx=False,
                   logy=None, fft=True, fft_seg_periods=8, fft_detrend="linear", fft_window="hann", fft_logx=False, fft_logy=True,
                   fft_fmax="auto", fft_harmonics=3, fft_floor="plotted", fft_noise=None, peak_label=True, peak_snr=10.0, phi_all=True, t_fft=True, t_fft_channels=None,
                   t_fft_seg_periods=None, t_lockin_sigma=5.0, t_peak_snr=5.0, t_detrend_order=2, t_peak_fmin="auto", vref=None, save=True,
                   save_pdf=True, show=True, max_figures=40, use_tex=None, prefix="raw"):
    """PLOT 1 canvas without the metadata text: I(t), Omega(t) + input, T(t) (colour = channel, line style = test), spectra of I and
    Omega side by side (sines / sweeps), all the tests on one sheet coloured by `color_by` (or one sheet per test). Returns the figures."""
    set_plot_style(use_tex)
    vref = DBG_ADC_VREF_VALID if vref is None else vref
    logy = {"I": False, "W": False, "T": False, **(logy or {})}
    fft_noise = RAW_FFT_NOISE if fft_noise is None else fft_noise
    temp_colors = temp_colors or {}
    data = []
    for e in tests:
        s = rheo_series(e, ref=None, vref=vref, convert_blade=False, convert_rate=False, convert_torque=False,
                        convert_stress=False, convert_friction=False)
        if s is None:
            print(f"  ! {e.date} {e.time}: no physical units (no .edc / usb not decodable): skipped")
            continue
        dur = e.duration_s or float(s["t_s"].max())
        s = s[(s["t_s"] >= t_min) & (s["t_s"] <= dur + post_s)].reset_index(drop=True)
        if not s.empty:
            data.append((e, s, dur, _temperature_rel(e)))
    if not data:
        print("[raw] nothing to plot")
        return []
    groups = [[d] for d in data] if one_figure_per_test else [data]
    if len(groups) > max_figures:
        print(f"[raw] {len(groups)} figures asked for: only the first {max_figures} are drawn")
        groups = groups[:max_figures]
    figs = []
    for grp in groups:
        gtests = [d[0] for d in grp]
        has_T = any(T is not None for *_, T in grp)
        has_F = fft and any(e.test_type in OSCILLATORY_TYPES and e.freq_hz for e in gtests)
        has_FT = has_F and has_T and t_fft
        rows = ["I", "W"] + (["T"] if has_T else []) + (["F"] if has_F else [])
        hr = {"I": 1.0, "W": 1.0, "T": 0.9, "F": 1.1}
        fig = plt.figure(figsize=(13.5 if has_FT else 12, 2.3 * sum(hr[r] for r in rows) + 0.5), layout="constrained")
        gs = fig.add_gridspec(len(rows), 6, height_ratios=[hr[r] for r in rows])
        ax = {}
        for i, r in enumerate(rows):
            if r == "F" and has_FT:                                # spectra of I, Omega and T side by side
                ax["FI"], ax["FW"], ax["FT"] = (fig.add_subplot(gs[i, 0:2]), fig.add_subplot(gs[i, 2:4]), fig.add_subplot(gs[i, 4:6]))
            elif r == "F":
                ax["FI"], ax["FW"] = fig.add_subplot(gs[i, 0:3]), fig.add_subplot(gs[i, 3:6])
            elif r == "I":
                ax[r] = fig.add_subplot(gs[i, :])
            else:
                ax[r] = fig.add_subplot(gs[i, :], sharex=ax["I"])
        field = color_by if len(gtests) > 1 else "test"
        cols, _ = _colours(gtests, field, cmap)
        n_same, handles, t_handles = {}, {}, {}
        n_peak, peaks, tpeaks, t_peak_handles = {"FI": 0, "FW": 0}, {}, [], []
        fmax = (10 * max(x.freq_hz for x in gtests if x.freq_hz) if (has_F and fft_fmax == "auto") else
                None if fft_fmax == "auto" else fft_fmax)
        k_T = 0                                                    # index of the test among those with a temperature file
        for e, s, dur, T in grp:
            c, lab = cols[id(e)]
            k = n_same[lab] = n_same.get(lab, -1) + 1             # several tests with the same colour: line style
            ls = LINESTYLES[k % len(LINESTYLES)]
            alone = field != "test" and sum(cols[id(x)][1] == lab for x in gtests) == 1   # one test with this colour: name it here
            handles.setdefault(("c", lab), plt.Line2D([], [], color=c, label=tex_text(lab + (f" | {_test_text(e, phi_all)}" if alone else ""))))
            if k > 0 or (field != "test" and sum(cols[id(x)][1] == lab for x in gtests) > 1):
                handles.setdefault(("t", id(e)), plt.Line2D([], [], color=c, ls=ls, label=tex_text(_test_text(e, phi_all))))
            t = s["t_s"].to_numpy(float)
            for key, qc in (("I", "current_A"), ("W", speed_col)):
                y = s[qc].to_numpy(float)
                band = total_uncertainty(s, qc, 1.0, noise_source, dur)
                if logy[key]:
                    y = np.abs(y)
                ax[key].plot(t, y, color=c, ls=ls, lw=0.9)
                ax[key].fill_between(t, y - band, y + band, color=c, alpha=0.2, lw=0)
            if show_input:
                p = commanded_profile(e, speed_col, t_min, dur + post_s)
                if p is not None:
                    ax["W"].plot(p[0], np.abs(p[1]) if logy["W"] else p[1], color=c, ls=(0, (4, 2)), lw=1.0, alpha=0.9)
                    handles.setdefault(("in",), plt.Line2D([], [], color="0.3", ls=(0, (4, 2)), label="input (commanded)"))
            if T is not None and "T" in ax:
                lsT = LINESTYLES[k_T % len(LINESTYLES)]
                k_T += 1
                wT = (T["t_s"] >= t_min) & (T["t_s"] <= dur + post_s)
                drawn = False
                for j, ch in enumerate(temp_channels or e.temp_columns):
                    if ch not in T.columns or not T.loc[wT, ch].notna().any():
                        continue
                    cT = temp_colors.get(ch, plt.get_cmap("tab10")(j % 10))
                    xT, yT = T.loc[wT, "t_s"].to_numpy(float), T.loc[wT, ch].to_numpy(float)
                    ax["T"].plot(xT, yT, color=cT, ls=lsT, lw=0.9, marker=".", ms=2)
                    if temp_unc_c and temp_unc_style == "band":
                        ax["T"].fill_between(xT, yT - temp_unc_c, yT + temp_unc_c, color=cT, alpha=0.12, lw=0)
                    elif temp_unc_c and np.isfinite(yT).any():
                        i_last = np.flatnonzero(np.isfinite(yT))[-1]              # staggered so that the bars do not overlap
                        ax["T"].errorbar(xT[i_last] + 0.6 * (k_T - 1) + 0.15 * j, yT[i_last], yerr=temp_unc_c, color=cT, ls="none",
                                         capsize=2.5, elinewidth=0.9)
                    t_handles.setdefault(("ch", ch), plt.Line2D([], [], color=cT, marker=".", label=tex_text(TEMP_CHANNEL_LABELS.get(ch, ch))))
                    drawn = True
                    if "FT" in ax and e.test_type in OSCILLATORY_TYPES and e.freq_hz and (t_fft_channels is None or ch in t_fft_channels):
                        mT = (T["t_s"] >= 0) & (T["t_s"] <= dur) & T[ch].notna()
                        tt_, yy_ = T.loc[mT, "t_s"].to_numpy(float), T.loc[mT, ch].to_numpy(float)
                        if len(tt_) < 16:
                            continue
                        if t_detrend_order is not None and t_detrend_order >= 0:     # remove the slow drift BEFORE the FFT
                            tc_ = (tt_ - tt_.mean()) / max(np.ptp(tt_), 1e-9)
                            yy_ = yy_ - np.polyval(np.polyfit(tc_, yy_, int(t_detrend_order)), tc_)
                        fsT = 1.0 / float(np.median(np.diff(tt_)))
                        segT = t_fft_seg_periods / e.freq_hz if t_fft_seg_periods else None
                        sp = amplitude_spectrum(tt_, yy_, None, None, fft_detrend, fft_window, seg_s=segT, noise="floor")
                        if sp is None:
                            continue
                        fmT = min(fmax or np.inf, fsT / 2)
                        fT_, AT_ = sp["f"][sp["f"] <= fmT], sp["A"][sp["f"] <= fmT]
                        ax["FT"].plot(fT_, AT_, color=cT, ls=lsT, lw=0.9)
                        lvT = _floor(sp, e.freq_hz, fmT, fft_harmonics or 1, fs=fsT) if fft_floor == "plotted" else sp["level"]
                        if np.isfinite(lvT):
                            ax["FT"].axhline(lvT, color=cT, ls=(0, (4, 2)), lw=0.7)
                        fa = _alias(e.freq_hz, fsT)
                        ax["FT"].axvline(fa, color="0.3", ls=":", lw=0.9, alpha=0.8)        # f_command (folded): grey, not a channel colour
                        fminT = 4 * sp["df"] if t_peak_fmin == "auto" else (t_peak_fmin or 0.0)
                        pkT = _main_peak(sp, fmT, fminT)
                        if fminT > 1.5 * sp["df"]:
                            ax["FT"].axvspan(0, fminT, color="0.85", alpha=0.5, lw=0, zorder=0)   # band not searched for the peak
                        tag = f"{ch.replace('Channel ', 'ch')} {e.time.replace('-', ':')}"
                        if pkT is None:
                            t_peak_handles.append(plt.Line2D([], [], color=cT, ls=lsT, label=tex_text(f"{tag}: no peak")))
                        else:
                            snr = pkT[1] / lvT if np.isfinite(lvT) and lvT > 0 else np.nan
                            strong = np.isfinite(snr) and snr >= t_peak_snr
                            ax["FT"].axvline(pkT[0], color=cT, ls=lsT, lw=1.1 if strong else 0.8, alpha=0.9 if strong else 0.45)
                            if strong and peak_label:
                                ax["FT"].plot(pkT[0], pkT[1] * 1.6 if fft_logy else pkT[1], marker="v", ms=5, color=cT, ls="none")
                            t_peak_handles.append(plt.Line2D([], [], color=cT, ls=lsT, alpha=1 if strong else 0.45,
                                label=tex_text(f"{tag}: ") + rf"$f_\mathrm{{peak}}$ = {_pm(pkT[0], pkT[2] / 2, unit='Hz')}"
                                      + (f" ({snr:.0f}x floor)" if np.isfinite(snr) else "") + ("" if strong else " weak")))
                        A_l, dA_l = _lockin(tt_, yy_, e.freq_hz)
                        tpeaks.append((e, ch, fsT, fa, pkT, lvT, A_l, dA_l, len(tt_), sp["df"]))
                if drawn:
                    t_handles[("ls", id(e))] = plt.Line2D([], [], color="0.3", ls=lsT, label=tex_text(test_label(e, with_phi=False)))
            if "FI" in ax and e.test_type in OSCILLATORY_TYPES and e.freq_hz:
                seg = fft_seg_periods / e.freq_hz if fft_seg_periods else None
                for key, qc in (("FI", "current_A"), ("FW", speed_col)):
                    sp = amplitude_spectrum(s["t_s"], s[qc], 0.0, dur, fft_detrend, fft_window, seg_s=seg, noise=fft_noise)
                    if sp is None:
                        continue
                    f, A = sp["f"], sp["A"]
                    if fmax:
                        f, A = f[f <= fmax], A[f <= fmax]
                    ax[key].plot(f, A, color=c, ls=ls, lw=0.9)
                    level = _floor(sp, e.freq_hz, fmax, fft_harmonics or 1) if fft_floor == "plotted" else sp["level"]
                    if np.isfinite(level):
                        ax[key].axhline(level, color=c, ls=(0, (4, 2)), lw=0.7)
                    pk = _main_peak(sp, fmax)
                    if pk is not None and peak_label and np.isfinite(level) and pk[1] >= peak_snr * level:
                        fp, Ap, dfp = pk
                        ax[key].plot(fp, Ap * 1.6 if fft_logy else Ap, marker="v", ms=5, color=c, ls="none")
                        ax[key].text(0.98, 0.96 - 0.085 * n_peak[key], rf"$f_\mathrm{{peak}}$ = {_pm(fp, dfp / 2, unit='Hz')}",
                                     transform=ax[key].transAxes, ha="right", va="top", color=c, fontsize=7,
                                     bbox=dict(facecolor="white", edgecolor="none", alpha=0.8, pad=1))
                        n_peak[key] += 1
                    peaks.setdefault(id(e), {})[key] = (pk, level, _harmonic_amps(sp, e.freq_hz, max(fft_harmonics or 0, 5)))
                    for h in range(1, (fft_harmonics or 0) + 1):
                        ax[key].axvline(h * e.freq_hz, color=c, ls=":", lw=0.9 if h == 1 else 0.6, alpha=0.8 if h == 1 else 0.5)
                handles.setdefault(("nz",), plt.Line2D([], [], color="0.3", ls=(0, (4, 2)), lw=0.7, label="noise level (" + {
                    "rest_spectrum": "spectrum at rest", "rest_white": "white, at rest", "local": "white, local"}.get(
                    (sp or {}).get("noise_used"), "spectrum floor") + ")"))
                if fft_harmonics:
                    handles.setdefault(("f",), plt.Line2D([], [], color="0.3", ls=":",
                                                           label=r"$f_\mathrm{command}$" + (rf", ..., ${fft_harmonics}f$" if fft_harmonics > 1 else "")))
        # ---- axes
        ax["I"].set_ylabel(_abs_label(QUANTITIES["current_A"][0]) if logy["I"] else QUANTITIES["current_A"][0])
        wl = QUANTITIES.get(speed_col, (speed_col,))[0]
        ax["W"].set_ylabel(_abs_label(wl) if logy["W"] else wl)
        time_rows = [r for r in ("I", "W", "T") if r in ax]
        for r in time_rows:
            ax[r].grid(True, alpha=0.3)
            ax[r].tick_params(labelbottom=(r == time_rows[-1]))
            if logy[r]:
                ax[r].set_yscale("log")
        if logx:
            ax["I"].set_xscale("log")
        ax[time_rows[-1]].set_xlabel(r"$t$ (s) since the first motor command")
        if "T" in ax:
            ax["T"].set_ylabel(r"$T$ ($^\circ$C)")
            hT = [h for k_, h in t_handles.items() if k_[0] == "ch"]
            hT += [h for k_, h in t_handles.items() if k_[0] == "ls"] if sum(k_[0] == "ls" for k_ in t_handles) > 1 else []
            if hT:
                ax["T"].legend(handles=hT, fontsize=7, loc="upper left", bbox_to_anchor=(1.0, 1.0), frameon=False)
            else:
                ax["T"].text(0.5, 0.5, "no temperature sample in this time window", transform=ax["T"].transAxes,
                             ha="center", va="center", color="0.4")
        if "FI" in ax:
            for key, qc in (("FI", "current_A"), ("FW", speed_col)):
                ax[key].set_ylabel(_hat_label(qc))
                ax[key].set_xlabel(r"$f$ (Hz)")
                ax[key].grid(True, alpha=0.3)
                if fft_logy:
                    ax[key].set_yscale("log")
                if fft_logx:
                    ax[key].set_xscale("log")
        if "FT" in ax:
            ax["FT"].set_ylabel(r"$|\widehat{T}|$ ($^\circ$C)")
            ax["FT"].set_xlabel(r"$f$ (Hz)  [grey dotted: $f_\mathrm{cmd}$ folded; coloured: peaks]")
            ax["FT"].grid(True, alpha=0.3)
            if fft_logy:
                ax["FT"].set_yscale("log")
            if fft_logx:
                ax["FT"].set_xscale("log")
            if t_peak_handles:                                     # one line per channel (and test), next to the channel legend
                ax["FT"].legend(handles=t_peak_handles, fontsize=7, loc="upper left", bbox_to_anchor=(1.0, 1.0), frameon=False,
                                title=f"main peak of each channel (weak: < {t_peak_snr:g}x floor)", title_fontsize=7)
            if not ax["FT"].lines:
                ax["FT"].text(0.5, 0.5, "no temperature spectrum\n(< 16 samples in the test window)", transform=ax["FT"].transAxes,
                              ha="center", va="center", color="0.4")
        ax["I"].legend(handles=_ordered(handles), fontsize=7, loc="upper left", bbox_to_anchor=(1.0, 1.0), frameon=False)
        extra = [f"colour-{field}" if len(gtests) > 1 else None,
                 (("fft-loglog" if fft_logx and fft_logy else "fft-logx" if fft_logx else "fft-logy" if fft_logy else "fft-lin")
                  + (f"-welch{fft_seg_periods:g}T" if fft_seg_periods else "")) if "FI" in ax else None]
        name = figure_name(prefix, ["current_A", speed_col] + (["T"] if "T" in ax else []), "t_s", gtests, None, logx,
                           any(logy.values()), "_".join(x for x in extra if x) or None)
        if peaks:                                                  # main peak and harmonic content of every spectrum
            print("  spectra: main peak (± half a bin), and A(k f) / A(f) for k = 2, 3, ... (odd k large = square-ish, saturating signal)")
            for e in gtests:
                for key, qc in (("FI", "I"), ("FW", "Omega")):
                    pk, level, hamp = peaks.get(id(e), {}).get(key, (None, np.nan, []))
                    if pk is None:
                        continue
                    rel = ", ".join(f"{h}f {a / hamp[0]:.3f}" for h, a in enumerate(hamp[1:], 2) if np.isfinite(a) and hamp[0] > 0)
                    print(f"    {e.date} {e.time} f_cmd {e.freq_hz:g} Hz | {qc:<5} f_peak {_pm(pk[0], pk[2] / 2, unit='Hz')}, "
                          f"peak / floor {pk[1] / level:.0f} | {rel}")
        if tpeaks:                                                 # does the temperature oscillate with the motor?
            print("  temperature at f_command: lock-in amplitude (fit of a sine at exactly f_command + linear drift on the test window)")
            for e, ch, fsT, fa, pkT, lvT, A_l, dA_l, n, dfT in tpeaks:
                nsig = A_l / dA_l if dA_l and np.isfinite(dA_l) and dA_l > 0 else np.nan
                fold = "" if abs(fa - e.freq_hz) < 1e-9 else f", seen at {fa:.3g} Hz (folded: T sampled at {fsT:.3g} Hz)"
                blind = fa < dfT or abs(fa - fsT / 2) < dfT         # folds onto 0 Hz or onto Nyquist: amplitude (partly) invisible
                pkt = ("none" if pkT is None else f"{_pm(pkT[0], pkT[2] / 2, unit='Hz')}"
                       + (f" (peak / floor {pkT[1] / lvT:.0f}" + (")" if pkT[1] >= t_peak_snr * lvT else f", weak: < {t_peak_snr:g})")
                          if np.isfinite(lvT) and lvT > 0 else ""))
                if blind:
                    at = "CANNOT TELL: f_command folds onto " + ("0 Hz" if fa < dfT else "the Nyquist frequency") + \
                         f" at this T sampling rate ({fsT:.3g} Hz): the oscillation would be (partly) invisible"
                else:
                    at = (f"at f_cmd {_pm(A_l, dA_l, unit='°C')} ({nsig:.1f} sigma, {n} samples) -> "
                          + ("FOLLOWS the motor" if nsig >= t_lockin_sigma else "no oscillation detected at f_command"))
                print(f"    {e.date} {e.time} f_cmd {e.freq_hz:g} Hz{fold} | {ch}: main peak {pkt} | {at}")
        save_figure(fig, name, save, pdf=save_pdf)
        figs.append(fig)
        if not show:
            plt.close(fig)
    if show and figs:
        plt.show()
    return figs


def print_test_summary(tests, header="[raw]"):
    """Console: one line per selected test with what it carries (test parameters, every phi_s characterisation, grain sizes, sampling
    height, temperature file yes / no, number of videos). Used by PLOT 2."""
    print(f"{header} {len(tests)} test(s):")
    for e in tests:                                   # what each selected test carries (phi, ice, temperature, video)
        p = e.phi or {}
        print(f"  {e.date} {e.time} {e.test_type}: {e.params_str()} | {_phi_text(e).replace('$', '').replace(chr(92) + 'phi_s', 'phi_s')} | "
              f"crystals {_pm(e.grain_crystals_mm, e.grain_crystals_unc_mm, unit='mm')} | flocs {_pm(e.grain_flocs_mm, e.grain_flocs_unc_mm, unit='mm')} | "
              f"sampling height {_pm(e.sampling_height_mm, e.sampling_height_unc_mm, unit='mm')} | T {'yes' if e.temp_df is not None else 'no'} | "
              f"video {len(getattr(e, 'videos', []) or [])}")


# ##################################################################################################################################
# 12 PLOT 3: sines of a day, harmonic content A_k / A_1 and main peak frequencies
# ##################################################################################################################################

def _nl_cols(reps, cmap):
    """{value: colour} for the sorted distinct values `reps` along the colour map `cmap` (PLOT 3)."""
    reps = sorted(set(reps))
    cm = plt.get_cmap(cmap)
    return {r: cm(0.0 if len(reps) == 1 else 0.9 * i / (len(reps) - 1)) for i, r in enumerate(reps)}


def _nl_t_peak(e, T, ch, dur, fmax):
    """Main peak of one temperature channel over the test window, exactly as in PLOT 2: (f, A, df, snr) or None."""
    m = (T["t_s"] >= 0) & (T["t_s"] <= dur) & T[ch].notna()
    tt, yy = T.loc[m, "t_s"].to_numpy(float), T.loc[m, ch].to_numpy(float)
    if len(tt) < 16:
        return None
    if RAW_T_DETREND_ORDER is not None and RAW_T_DETREND_ORDER >= 0:
        tc = (tt - tt.mean()) / max(np.ptp(tt), 1e-9)
        yy = yy - np.polyval(np.polyfit(tc, yy, int(RAW_T_DETREND_ORDER)), tc)
    fs = 1.0 / float(np.median(np.diff(tt)))
    seg = RAW_T_FFT_SEG_PERIODS / e.freq_hz if RAW_T_FFT_SEG_PERIODS else None
    sp = amplitude_spectrum(tt, yy, None, None, RAW_FFT_DETREND, RAW_FFT_WINDOW, seg_s=seg, noise="floor")
    if sp is None:
        return None
    fm = min(fmax or np.inf, fs / 2)
    fmin = 4 * sp["df"] if RAW_T_PEAK_FMIN == "auto" else (RAW_T_PEAK_FMIN or 0.0)
    pk = _main_peak(sp, fm, fmin)
    lv = _floor(sp, e.freq_hz, fm, RAW_FFT_HARMONICS or 1, fs=fs) if RAW_FFT_FLOOR == "plotted" else sp["level"]
    if pk is None:
        return None
    return pk[0], pk[1], pk[2], (pk[1] / lv if np.isfinite(lv) and lv > 0 else np.nan)


def nl_collect(tests, n_harm, speed_col="omega_rad_s", seg_periods=8, t_channels=None):
    """One row per test: input f and blade amplitude, measured amplitude, A_k / A_1 and A_k / floor of I and Omega,
    main peaks of I, Omega and of each temperature channel (f, half bin, peak / floor, weak)."""
    rows = []
    for e in tests:
        if not e.freq_hz:
            continue
        s = rheo_series(e, ref=None, vref=RAW_VREF, convert_blade=False, convert_rate=False, convert_torque=False,
                        convert_stress=False, convert_friction=False)
        if s is None:
            print(f"  ! {e.date} {e.time}: no physical units: skipped")
            continue
        dur = e.duration_s or float(s["t_s"].max())
        fmax = 10 * e.freq_hz if RAW_FFT_FMAX == "auto" else RAW_FFT_FMAX
        r = dict(date=e.date, time=e.time, station=e.station, freq_hz=float(e.freq_hz), amp_rpm=e.amp_rpm,
                 amp_in_rad_s=(abs(e.amp_rpm) / GEAR_RATIO * 2 * np.pi / 60 if e.amp_rpm is not None else np.nan))
        w = (s["t_s"] >= 0) & (s["t_s"] <= dur)
        r["amp_meas_rad_s"] = _lockin(s.loc[w, "t_s"].to_numpy(float), s.loc[w, speed_col].to_numpy(float), e.freq_hz)[0]
        seg = seg_periods / e.freq_hz if seg_periods else None
        for q, qc in (("I", "current_A"), ("W", speed_col)):
            sp = amplitude_spectrum(s["t_s"], s[qc], 0.0, dur, RAW_FFT_DETREND, RAW_FFT_WINDOW, seg_s=seg, noise=RAW_FFT_NOISE)
            if sp is None:
                continue
            lv = _floor(sp, e.freq_hz, fmax, max(RAW_FFT_HARMONICS or 1, n_harm)) if RAW_FFT_FLOOR == "plotted" else sp["level"]
            hamp = _harmonic_amps(sp, e.freq_hz, n_harm)
            for k in range(2, n_harm + 1):
                a = hamp[k - 1]
                r[f"{q}_A{k}/A1"] = a / hamp[0] if hamp[0] > 0 and np.isfinite(a) else np.nan
                r[f"{q}_A{k}/floor"] = a / lv if np.isfinite(lv) and lv > 0 and np.isfinite(a) else np.nan
            pk = _main_peak(sp, fmax)
            if pk is not None:
                snr = pk[1] / lv if np.isfinite(lv) and lv > 0 else np.nan
                r.update({f"{q}_fpeak": pk[0], f"{q}_fpeak_halfbin": pk[2] / 2, f"{q}_peak/floor": snr,
                          f"{q}_weak": not (np.isfinite(snr) and snr >= RAW_PEAK_SNR)})
        T = _temperature_rel(e)
        if T is not None:
            for ch in (t_channels or e.temp_columns or []):
                if ch not in T.columns:
                    continue
                pk = _nl_t_peak(e, T, ch, dur, fmax)
                if pk is None:
                    continue
                c = ch.replace("Channel ", "T")
                r.update({f"{c}_fpeak": pk[0], f"{c}_fpeak_halfbin": pk[2] / 2, f"{c}_peak/floor": pk[3],
                          f"{c}_weak": not (np.isfinite(pk[3]) and pk[3] >= RAW_T_PEAK_SNR)})
        rows.append(r)
    return pd.DataFrame(rows)


def _nl_axes_setup(a, xkey, logx):
    """Grid and optional log x axis of a PLOT 3 panel (logx = NL_LOGX, xkey = 'freq' or 'amp')."""
    a.grid(True, alpha=0.3)
    if logx.get(xkey):
        a.set_xscale("log")


def _nl_dodge(x, i, n, span, logx):
    """Shift marker i of n around x by NL_DODGE of the x range (multiplicative on a log axis)."""
    d = (i - (n - 1) / 2) * NL_DODGE
    return x * (10 ** (d * span)) if logx else x + d * span


def plot_nl_day(df, day, k_list, amp_col, logx, logy_ratio, connect, save, save_pdf, show):
    """Figure A (harmonic ratios) and figure B (main peak frequencies) of one day. Returns (figA, figB)."""
    set_plot_style(RAW_USE_TEX)
    df = df.copy()
    df["amp_grp"], df["freq_grp"] = df[amp_col].round(6), df["freq_hz"].round(6)   # exact values: no merging of 493 and 500 rpm
    ca, cf = _nl_cols(df["amp_grp"].dropna(), NL_CMAP_AMP), _nl_cols(df["freq_grp"].dropna(), NL_CMAP_FREQ)
    amp_lab = r"$\Omega_\mathrm{amp}$ (rad s$^{-1}$)" + (" [input, blade]" if amp_col == "amp_in_rad_s" else " [measured]")
    f_lab = r"$f_\mathrm{cmd}$ (Hz)"
    # (x column, x key for log, colour group column, colours, legend text)
    sides = [("freq_hz", "freq", "amp_grp", ca, lambda v: rf"$\Omega_\mathrm{{amp}}$ = {v:.3g} rad/s"),
             (amp_col, "amp", "freq_grp", cf, lambda v: rf"$f$ = {v:g} Hz")]
    span = {c: (np.log10(df[c].max() / df[c].min()) if logx.get(k) and df[c].min() > 0 else (df[c].max() - df[c].min()) or 1.0)
            for c, k, *_ in sides}
    q_mark = {"I": ("o", r"$I$"), "W": ("s", r"$\Omega$")}
    # ---------------- figure A: A_k / A_1
    figA, axA = plt.subplots(len(k_list), 2, figsize=(12, 2.6 * len(k_list) + 0.8), layout="constrained", squeeze=False)
    for row, k in enumerate(k_list):
        for col, (xc, xk, gcol, cols, glab) in enumerate(sides):
            a = axA[row, col]
            for g, sub in df.groupby(gcol):
                sub = sub.sort_values(xc)
                for iq, q in enumerate(("I", "W")):
                    yc, fc = f"{q}_A{k}/A1", f"{q}_A{k}/floor"
                    if yc not in sub:
                        continue
                    x = _nl_dodge(sub[xc].to_numpy(float), iq, 2, span[xc], logx.get(xk))
                    y = sub[yc].to_numpy(float)
                    hollow = sub[fc].to_numpy(float) < NL_HOLLOW_BELOW_FLOOR
                    if connect and len(sub) > 1:
                        a.plot(x, y, color=cols[g], lw=0.7, alpha=0.5, ls="-" if q == "I" else "--")
                    a.scatter(x[~hollow], y[~hollow], marker=q_mark[q][0], s=30, color=cols[g], edgecolors=cols[g], zorder=3)
                    a.scatter(x[hollow], y[hollow], marker=q_mark[q][0], s=30, facecolors="none", edgecolors=cols[g], zorder=3)
            _nl_axes_setup(a, xk, logx)
            if logy_ratio:
                a.set_yscale("log")
            a.set_ylabel(rf"$A_{{{k}}} / A_1$")
            if row == len(k_list) - 1:
                a.set_xlabel(f_lab if xc == "freq_hz" else amp_lab)
    for col, (xc, xk, gcol, cols, glab) in enumerate(sides):
        h = [plt.Line2D([], [], color=cols[g], marker="o", ls="none", label=tex_text(glab(g))) for g in sorted(cols)]
        h += [plt.Line2D([], [], color="0.3", marker="o", ls="-" if connect else "none", label=tex_text("current I")),
              plt.Line2D([], [], color="0.3", marker="s", ls="--" if connect else "none", label=tex_text("blade speed Omega")),
              plt.Line2D([], [], color="0.3", marker="o", ls="none", mfc="none",
                         label=tex_text(f"hollow: A_k < {NL_HOLLOW_BELOW_FLOOR:g} x noise floor (upper bound)"))]
        axA[0, col].legend(handles=h, fontsize=7, loc="lower left", bbox_to_anchor=(0, 1.02), ncol=2, frameon=False)
    figA.suptitle(tex_text(f"{day}: harmonic content of the sine tests (Welch, {NL_FFT_SEG_PERIODS} periods per segment)"), fontsize=10)
    # ---------------- figure B: main peak frequencies
    tq = sorted({c.split("_")[0] for c in df.columns if c.startswith("T") and c.endswith("_fpeak")})
    quants = [("I", "o", "current I"), ("W", "s", "blade speed Omega")] + \
             [(t, NL_T_MARKERS.get(f"Channel {t[1:]}", "^"), f"T channel {t[1:]}") for t in tq]
    sidesB = [sides[1], sides[0]]                          # left: vs amplitude (colour f), right: vs frequency (colour amplitude)
    figB, axB = plt.subplots(1, 2, figsize=(12, 4.6), layout="constrained", squeeze=False)
    weak_list = []
    for col, (xc, xk, gcol, cols, glab) in enumerate(sidesB):
        a = axB[0, col]
        for g, sub in df.groupby(gcol):
            sub = sub.sort_values(xc)
            for iq, (q, mk, _) in enumerate(quants):
                if f"{q}_fpeak" not in sub:
                    continue
                ok = sub[f"{q}_fpeak"].notna().to_numpy()
                if not ok.any():
                    continue
                s2 = sub[ok]
                x = _nl_dodge(s2[xc].to_numpy(float), iq, len(quants), span[xc], logx.get(xk))
                y = s2[f"{q}_fpeak"].to_numpy(float)
                dy = s2[f"{q}_fpeak_halfbin"].to_numpy(float)
                if NL_PEAK_NORMALISED:
                    y, dy = y / s2["freq_hz"].to_numpy(float), dy / s2["freq_hz"].to_numpy(float)
                weak = s2[f"{q}_weak"].astype(bool).to_numpy()
                if connect and len(s2) > 1:
                    a.plot(x, y, color=cols[g], lw=0.6, alpha=0.35)
                a.errorbar(x, y, yerr=dy, fmt="none", ecolor=cols[g], elinewidth=0.7, alpha=0.7)
                a.scatter(x[~weak], y[~weak], marker=mk, s=34, color=cols[g], zorder=3)
                a.scatter(x[weak], y[weak], marker=mk, s=34, facecolors="none", edgecolors=cols[g], zorder=3)
                if col == 0:
                    weak_list += [(r_["date"], r_["time"], q, r_[f"{q}_fpeak"], r_[f"{q}_peak/floor"]) for _, r_ in s2[weak].iterrows()]
        if xc == "freq_hz":                                # reference lines: peak at f or at 2 f
            xs = np.geomspace(df["freq_hz"].min() / 1.2, df["freq_hz"].max() * 1.2, 100)
            for m_, ls_ in ((1, ":"), (2, "--")):
                a.plot(xs, np.full_like(xs, m_) if NL_PEAK_NORMALISED else m_ * xs, color="0.5", ls=ls_, lw=0.8, zorder=1)
        _nl_axes_setup(a, xk, logx)
        a.set_xlabel(f_lab if xc == "freq_hz" else amp_lab)
        a.set_ylabel(r"$f_\mathrm{peak} / f_\mathrm{cmd}$" if NL_PEAK_NORMALISED else r"$f_\mathrm{peak}$ (Hz)")
        h = [plt.Line2D([], [], color=cols[g], marker="o", ls="none", label=tex_text(glab(g))) for g in sorted(cols)]
        h += [plt.Line2D([], [], color="0.3", marker=mk, ls="none", label=tex_text(lab)) for _, mk, lab in quants]
        h += [plt.Line2D([], [], color="0.3", marker="o", ls="none", mfc="none", label=tex_text("hollow: WEAK peak (below the label threshold)"))]
        if xc == "freq_hz":
            h += [plt.Line2D([], [], color="0.5", ls=":", label=tex_text("f_peak = f_cmd")),
                  plt.Line2D([], [], color="0.5", ls="--", label=tex_text("f_peak = 2 f_cmd"))]
        a.legend(handles=h, fontsize=7, loc="lower left", bbox_to_anchor=(0, 1.02), ncol=2, frameon=False)
    figB.suptitle(tex_text(f"{day}: main peak of the spectra of the sine tests (T: max {RAW_T_DETREND_ORDER}-order drift removed, "
                           f"peaks searched above 4 bins; T sampled ~1 Hz: peaks above 0.5 Hz appear folded)"), fontsize=9)
    if weak_list:
        print(f"  ! {day}: {len(weak_list)} WEAK peak(s) (hollow markers): their frequency is probably noise")
        for d, t, q, fp, snr in weak_list:
            print(f"      {d} {t} {q:<3} f_peak {fp:.4g} Hz, peak / floor {snr:.1f}")
    tag = f"{day}_sine_N{max(k_list)}_{'ampin' if amp_col == 'amp_in_rad_s' else 'ampmeas'}"
    for fig, nm in ((figA, f"nonlin_Ak-over-A1_vs_f_and_amp_{tag}"), (figB, f"peaks_fpeak_vs_amp_and_f_{tag}")):
        save_figure(fig, nm, save, pdf=save_pdf)
        if not show:
            plt.close(fig)
    return figA, figB


def plot_nl_days(exps, days=None):
    """PLOT 3 driver: for every day of `days` (default NL_DAYS), select its sine tests (NL_STATIONS, NL_EXTRA, NL_PREDICATE,
    NL_APPLY_EXCEPTIONS), collect the spectra (nl_collect), save the table if NL_SAVE_CSV and draw the two figures (plot_nl_day).
    All the settings are the NL_* / RAW_* settings of this module (apply_settings). Returns (list of figures, {day: table})."""
    figs, tables = [], {}
    for day in (days or NL_DAYS):
        sel = select_tests(exps, days=[day], stations=NL_STATIONS, test_types=["sine"], extra=NL_EXTRA, include_references=False,
                           apply_exceptions=NL_APPLY_EXCEPTIONS, predicate=NL_PREDICATE)
        print(f"[nonlin] {day}: {len(sel)} sine test(s)")
        df_nl = nl_collect(sel, NL_N_HARMONICS, NL_SPEED_COL, NL_FFT_SEG_PERIODS, NL_T_CHANNELS)
        if df_nl.empty:
            print("  nothing to plot")
            continue
        tables[day] = df_nl
        if NL_SAVE_CSV and NL_SAVE:
            p = Path(FIGURES_FOLDER) / f"nonlin_peaks_table_{day}_N{NL_N_HARMONICS}.csv"
            p.parent.mkdir(parents=True, exist_ok=True)
            df_nl.to_csv(p, index=False, encoding="utf-8-sig")
            print(f"  table saved: {p}")
        amp_col = "amp_in_rad_s" if NL_AMP_SOURCE == "input" else "amp_meas_rad_s"
        k_list = NL_K or list(range(2, NL_N_HARMONICS + 1))
        figs += plot_nl_day(df_nl, day, [k for k in k_list if 2 <= k <= NL_N_HARMONICS], amp_col, NL_LOGX, NL_LOGY_RATIO,
                            NL_CONNECT, NL_SAVE, NL_SAVE_PDF, NL_SHOW)
    if NL_SHOW and figs:
        plt.show()
    return figs, tables


# ##################################################################################################################################
# 13 PLOT 4: Delta I = I - I_ref vs Omega (reference subtraction, cycle average, central symmetry, uncertainties)
# ##################################################################################################################################

def _di_lag(t, w, tr, wr, max_lag):
    """Lag L (s) maximising the correlation of w(t) and wr(t + L) over the common window. (L, r), nan if impossible."""
    t, w, tr, wr = (np.asarray(x, float) for x in (t, w, tr, wr))
    o = np.argsort(tr)
    tr, wr = tr[o], wr[o]
    dt = float(np.median(np.diff(t))) if len(t) > 1 else np.nan
    if not np.isfinite(dt) or dt <= 0 or len(tr) < 10:
        return np.nan, np.nan
    best = (np.nan, -np.inf)
    for L in np.arange(-max_lag, max_lag + dt / 2, dt):
        y = np.interp(t + L, tr, wr, left=np.nan, right=np.nan)
        m = np.isfinite(y) & np.isfinite(w)
        if m.sum() < 0.5 * len(t):
            continue
        a, b = w[m] - w[m].mean(), y[m] - y[m].mean()
        den = np.sqrt((a * a).sum() * (b * b).sum())
        r = (a * b).sum() / den if den > 0 else np.nan
        if np.isfinite(r) and r > best[1]:
            best = (float(L), float(r))
    return best


def _di_dt(t):
    """Sampling step [s] = MEAN spacing of the time stamps, gaps (> 5 x the median) left out. Not the median: the phone stamps are quantised
    (about 8.3 or 12.4 ms for a 10 ms telemetry), so their median is 8.3 ms, 20 % too short."""
    d = np.diff(np.asarray(t, float))
    d = d[np.isfinite(d) & (d >= 0)]
    if not len(d):
        return np.nan
    med = np.median(d)
    return float(np.mean(d[d <= 5 * med])) if med > 0 else float(np.mean(d))


def _di_smooth_deriv(t, w, win_s):
    """(smoothed Omega, dOmega/dt) by Savitzky-Golay (order 2) over win_s seconds."""
    from scipy.signal import savgol_filter
    t, w = np.asarray(t, float), np.asarray(w, float)
    dt = _di_dt(t)
    n = max(5, int(round(win_s / dt)))
    n += 1 - n % 2                                         # odd window
    n = min(n, len(w) if len(w) % 2 else len(w) - 1)
    if n < 5:
        return w, np.gradient(w, t)
    return savgol_filter(w, n, 2), savgol_filter(w, n, 2, deriv=1, delta=dt)


def _di_lowpass(x, tau, dt):
    """First-order low-pass of time constant tau [s] on samples dt [s] apart (starts at its steady state)."""
    if not tau or not dt or tau <= 0:
        return x
    from scipy.signal import lfilter
    a = float(np.exp(-dt / tau))
    x = np.where(np.isfinite(x), x, 0.0)
    return lfilter([1 - a], [1, -a], x, zi=[a * x[0]])[0]


def _di_design(w, dw, om0, terms, tau=0.0, dt=None):
    """Design matrix of the friction model for speeds w, accelerations dw and width om0, with the columns of `terms`
    (offset -> 1, dry -> tanh(w / om0), viscous -> w, inertia -> dw). With tau > 0 and dt (consecutive samples dt apart) every column but
    the offset goes through a first-order low-pass (lag of the measured current); without dt: steady state. -> (X, parameter names)."""
    f_ = lambda x: _di_lowpass(x, tau, dt)
    cols, names = [], []
    if "offset" in terms:
        cols.append(np.ones_like(w)); names.append("c0")
    if "dry" in terms:
        cols.append(f_(np.tanh(w / om0))); names.append("C")
    if "viscous" in terms:
        cols.append(f_(w)); names.append("b")
    if "inertia" in terms:
        cols.append(f_(dw)); names.append("J")
    return np.column_stack(cols), names


def _di_fit_model(w, dw, i, terms, positive=True, dt=None):
    """Least squares of I = c0 + C tanh(Omega / Omega0) + b Omega + J dOmega/dt; Omega0 by a grid search (the rest is linear).
    positive: C, b, J >= 0 (scipy lsq_linear), c0 free. With "lag" in terms and dt [s] (step of the consecutive samples): the current also
    follows that model through a first-order low-pass of time constant tau [s], searched in turn with Omega0.
    -> dict(params, Omega0, tau, dt, rms, at_bound, predict(w, dw, dt=None), coef, names, om0, terms) or None.
    predict with dt: consecutive samples dt apart (lag included); without dt: steady state (no lag)."""
    m = np.isfinite(w) & np.isfinite(dw) & np.isfinite(i)
    w, dw, i = w[m], dw[m], i[m]
    if len(i) < 20:
        return None
    wmax = np.nanmax(np.abs(w)) or 1.0
    use_lag = "lag" in terms and dt is not None and np.isfinite(dt) and dt > 0

    def solve(om0, tau):
        X, names = _di_design(w, dw, om0, terms, tau, dt)
        if positive:
            from scipy.optimize import lsq_linear
            lb = [-np.inf if n == "c0" else 0.0 for n in names]
            coef = lsq_linear(X, i, bounds=(lb, [np.inf] * len(names))).x
        else:
            coef, *_ = np.linalg.lstsq(X, i, rcond=None)
        return float(np.sqrt(np.mean((i - X @ coef) ** 2))), float(om0), float(tau), coef, names

    pick = lambda fits: min(fits, key=lambda x: x[0])
    grid = np.geomspace(1e-3, 1.0, 40) * wmax if "dry" in terms else [1.0]
    best = pick([solve(o, 0.0) for o in grid])
    if use_lag:
        taus = np.arange(0.0, DI_MAX_CURRENT_LAG_S + 1e-9, 0.0025)
        for _ in range(4):                                 # Omega0 and tau in turn until neither changes
            old = best[1:3]
            best = pick([best] + [solve(best[1], x) for x in taus])
            best = pick([best] + [solve(o, best[2]) for o in grid])
            if best[1:3] == old:
                break
    rms, om0, tau, coef, names = best
    at_bound = [n for n, c in zip(names, coef) if positive and n != "c0" and abs(c) < 1e-12]
    return dict(params=dict(zip(names, map(float, coef))), Omega0=float(om0), tau=tau, dt=dt, rms=rms, at_bound=at_bound,
                coef=np.asarray(coef, float), names=names, om0=float(om0), terms=tuple(terms),   # for the bootstrap
                predict=lambda w_, dw_, dt=None: _di_design(np.asarray(w_, float), np.asarray(dw_, float), om0, terms, tau, dt)[0] @ coef)


def _di_fit_bootstrap(fit, w, dw, i, t, f, positive=True, n_boot=100, seed=0):
    """Uncertainty of the parameters of the reference fit (_di_fit_model) by a BOOTSTRAP OVER CYCLES: the cycles of the reference
    (cycle number = floor(f t)) are drawn with replacement, the linear parameters (c0, C, b, J) are refitted with Omega0 (and tau) kept at the
    best value, n_boot times. Why cycles and not samples: the residuals of the model are correlated inside a cycle (the model is not
    exact), so the textbook covariance sigma^2 (X^T X)^-1 with N ~ 10^4 samples would be far too small; resampling whole cycles keeps
    that correlation. -> array (n_boot x number of parameters) of refitted coefficients, or None (fewer than 4 cycles)."""
    w, dw, i, t = (np.asarray(x, float) for x in (w, dw, i, t))
    m = np.isfinite(w) & np.isfinite(dw) & np.isfinite(i) & np.isfinite(t)
    w, dw, i, t = w[m], dw[m], i[m], t[m]
    cyc = np.floor(f * t).astype(int)
    ids = np.unique(cyc)
    if len(ids) < 4 or not n_boot or n_boot < 2:
        return None
    X, names = _di_design(w, dw, fit["om0"], fit["terms"], fit["tau"], fit["dt"])
    idx = {c: np.flatnonzero(cyc == c) for c in ids}
    rng = np.random.default_rng(seed)
    lb = [-np.inf if n == "c0" else 0.0 for n in names]
    out = []
    for _ in range(int(n_boot)):
        pick = np.concatenate([idx[c] for c in rng.choice(ids, len(ids), replace=True)])
        if positive:
            from scipy.optimize import lsq_linear
            out.append(lsq_linear(X[pick], i[pick], bounds=(lb, [np.inf] * len(names))).x)
        else:
            out.append(np.linalg.lstsq(X[pick], i[pick], rcond=None)[0])
    return np.array(out)


def _di_phase_avg(t, cols, f, lag, nbins, t0, t1):
    """Cycle average of each column vs phase of the commanded sine, phase = 2 pi f (t - lag) mod 2 pi, on [t0 + lag, t1 + lag].
    -> (phase centres, {col: (mean, standard error)})."""
    t = np.asarray(t, float)
    m = (t >= t0 + lag) & (t <= t1 + lag)
    ph = np.mod(2 * np.pi * f * (t[m] - lag), 2 * np.pi)
    k = np.minimum((ph / (2 * np.pi) * nbins).astype(int), nbins - 1)
    cyc = np.floor(f * (t[m] - lag)).astype(int)
    out = {}
    for name, y in cols.items():
        y = np.asarray(y, float)[m]
        mean, se = np.full(nbins, np.nan), np.full(nbins, np.nan)
        for b in range(nbins):
            sel = (k == b) & np.isfinite(y)
            if sel.sum() < 2:
                continue
            per_cycle = pd.Series(y[sel]).groupby(cyc[sel]).mean().to_numpy()   # one value per cycle, then statistics over cycles
            mean[b] = per_cycle.mean()
            se[b] = per_cycle.std(ddof=1) / np.sqrt(len(per_cycle)) if len(per_cycle) > 1 else np.nan
        out[name] = (mean, se)
    return (np.arange(nbins) + 0.5) * 2 * np.pi / nbins, out


def _di_branch(W_s, dW):
    """+1 accelerating (|Omega| increasing: Omega and dOmega/dt of the same sign), -1 decelerating."""
    return np.where(np.sign(W_s) * np.sign(dW) >= 0, 1, -1)


def _di_lookup(Wr, br, Ir, nbins, nmin):
    """Lookup table: {branch: (bin centres, median I_ref)} on the reference's speed range (bins with < nmin points dropped)."""
    ok = np.isfinite(Wr) & np.isfinite(Ir)
    edges = np.linspace(np.nanmin(Wr[ok]), np.nanmax(Wr[ok]), nbins + 1)
    cen = 0.5 * (edges[:-1] + edges[1:])
    out = {}
    for b in (1, -1):
        m = ok & (br == b)
        k = np.clip(np.digitize(Wr[m], edges) - 1, 0, nbins - 1)
        g = pd.Series(Ir[m]).groupby(k)
        med, cnt = g.median(), g.size()
        keep = cnt.index[cnt >= nmin]
        out[b] = (cen[keep.to_numpy()], med.loc[keep].to_numpy())
    return out, edges


def _di_lookup_eval(tab, W, br):
    """Lookup method: reference current read in the table (_di_lookup) at the speeds W of the test, on its branch br
    (+1 accelerating / -1 decelerating); NaN outside the table."""
    out = np.full(len(W), np.nan)
    for b, (c, v) in tab.items():
        m = br == b
        if len(c) >= 2:
            out[m] = np.interp(W[m], c, v, left=np.nan, right=np.nan)
    return out


def _di_rest_speed(s, margin_s):
    """Mean blade speed at rest before the first command [rad/s] (nan if fewer than 10 samples)."""
    m = (s["t_s"] < -margin_s) & s["omega_rad_s"].notna()
    return float(s.loc[m, "omega_rad_s"].mean()) if m.sum() >= 10 else np.nan


def _di_pwm_steps(e):
    """Sine amplitude in 8-bit PWM steps: amp_rpm / (slope [rpm/%] x 100/255). Slope from the test's .edc (66 rpm/% if unknown)."""
    slope = getattr(getattr(e, "cfg", None), "slope", None) or 66.0
    return abs(e.amp_rpm) / (abs(slope) * 100.0 / 255.0) if e.amp_rpm else np.nan


def _di_ref_band(tr, Wr, resid, f, t0, t1, nbins=60, nenv=10):
    """What the fit of the reference leaves unexplained: resid = I_ref - fit, averaged over the cycles in nbins phase bins, then the largest
    |value| in each of nenv bins of |Omega| / max |Omega| (both directions and both branches together).
    -> dict(x = |Omega| / max, half = half width [A], peak = largest leftover [A], rms = rms of the averaged leftover [A]) or None."""
    if not np.isfinite(t1 - t0) or t1 - t0 < 2 / f:
        return None
    _, a = _di_phase_avg(tr, dict(D=resid, W=Wr), f, 0.0, nbins, t0, t1)
    D, W = a["D"][0], a["W"][0]
    ok = np.isfinite(D) & np.isfinite(W)
    if ok.sum() < nbins // 2:
        return None
    D, x = np.abs(D[ok]), np.abs(W[ok]) / np.max(np.abs(W[ok]))
    k = np.minimum((x * nenv).astype(int), nenv - 1)
    cen = np.array([(j + 0.5) / nenv for j in range(nenv) if (k == j).any()])
    half = np.array([D[k == j].max() for j in range(nenv) if (k == j).any()])
    return dict(x=cen, half=half, peak=float(D.max()), rms=float(np.sqrt(np.mean(D ** 2))))


def _di_band_eval(band, W, wmax):
    """Half width [A] of the band (_di_ref_band) at the speeds W of a test whose largest |Omega| is wmax."""
    return np.interp(np.minimum(np.abs(np.asarray(W, float)) / wmax, 1.0), band["x"], band["half"])


def _di_symmetry(W, D, Dse):
    """Central symmetry of a cycle-averaged loop (n phase bins, n even: bin j and bin j + n/2 are half a period apart).
    Mirror of the loop: (Omega_m, dI_m)[j] = (-Omega, -dI)[j + n/2]: on the loop if the response is direction-blind and the zeros are right.
    -> dict(Wm, Dm      mirror of the loop
            Wsym, Dsym  symmetrised loop = odd part, (x[j] - x[j + n/2]) / 2
            err         error bar of Dsym = |even part of dI| (+) standard error of the average, per bin
            omega_off   mean even part of Omega = MEAN BLADE SPEED over a cycle [rad/s] (with a correct zero: the real
                        drift of the motion, e.g. the half-PWM-step drift of the sines centred on 50 % duty)
            i_off       mean even part of dI = constant current offset [A]
            shape_rms   rms of (even part of dI - i_off) = asymmetry of the shape [A]
            odd_amp     max |Dsym| (to compare the errors with) [A])"""
    n = len(D)
    h = n // 2
    Wp, Dp, Dsep = np.roll(W, -h), np.roll(D, -h), np.roll(Dse, -h)
    eW, eD = 0.5 * (W + Wp), 0.5 * (D + Dp)
    oD = 0.5 * (D - Dp)
    ok = np.isfinite(eW) & np.isfinite(eD)
    stat = 0.5 * np.hypot(np.nan_to_num(Dse), np.nan_to_num(Dsep))
    i_off = float(np.mean(eD[ok])) if ok.any() else np.nan
    return dict(Wm=-Wp, Dm=-Dp, Wsym=0.5 * (W - Wp), Dsym=oD, err=np.hypot(np.abs(eD), stat),
                omega_off=float(np.mean(eW[ok])) if ok.any() else np.nan, i_off=i_off,
                shape_rms=float(np.sqrt(np.mean((eD[ok] - i_off) ** 2))) if ok.any() else np.nan,
                odd_amp=float(np.nanmax(np.abs(oD))) if np.isfinite(oD).any() else np.nan)


def _closed(x, y):
    """Finite points of a loop, closed (first point repeated at the end)."""
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    return (np.append(x, x[:1]), np.append(y, y[:1])) if len(x) else (x, y)


def plot_delta_i(tests, method="fit_ref", phase_avg=True, symmetry=True, ref_mode="empty_ref", t_start=0.0, max_lag=1.0,
                 deriv_smooth_s=0.2, model_terms=DI_MODEL_TERMS, phase_bins=60, speed_bins=25, speed_bin_min=5, sym_max_mean_rpm=1.0,
                 color_by_time=True, cmap="viridis", unc=True, fit_boot=100, noise_source="rest", vref=None, zero_speed=False, fit_lag=None,
                 band=None,
                 rest_margin_s=0.5, min_pwm_steps=10, skip_staircase=True, fit_positive=True, save=True, save_pdf=True, show=True,
                 max_figures=60, use_tex=None):
    """PLOT 4: one figure per sine test, Delta I vs Omega with the reference subtracted by `method` (fit_ref | time_aligned | lookup |
    none), + the cycle average (phase_avg) + the central-symmetry panel (symmetry). See the PLOT 4 header of the plotting script.
    Uncertainties (unc=True), each printed separately in the console:
      noise      current noise of the test at rest (total_uncertainty, noise_source)
      ADC test   ADC-reference uncertainty of the test current (current_adc_unc: |I + V0/k| dVref / Vref)
      ADC ref    the same for the reference current that is subtracted (its own effective reference)
      fit        fit_ref only: spread of the model prediction over a bootstrap of the reference cycles (_di_fit_bootstrap, fit_boot draws)
      band       fit_ref with band=True (DI_BAND): leftover of the reference minus its own fit (_di_ref_band), grey band around Delta I = 0
      Omega      omega_rad_s_unc of rheo_series (ADC reference + speed zero) -> horizontal error bars
    fit_lag (DI_FIT_LAG): the model of the reference includes the lag tau of the current (_di_fit_model).
    Panel (b): every sample, error bar = all of them in quadrature. Panel (c): standard error over the cycles (+) the systematic parts
    (ADC test, ADC ref, fit: they do not average out over the cycles). Panel (d) uses the error of (c). Returns the figures."""
    if method not in DI_METHODS:
        raise ValueError(f"DI_METHOD must be one of {DI_METHODS}, not {method!r}")
    set_plot_style(use_tex)
    fit_lag = DI_FIT_LAG if fit_lag is None else fit_lag
    use_bandI = DI_BAND if band is None else band
    model_terms = tuple(model_terms) + (("lag",) if fit_lag and "lag" not in model_terms else ())
    vref = DBG_ADC_VREF_VALID if vref is None else vref
    phase_bins = int(phase_bins) + int(phase_bins) % 2          # even: bin j and j + n/2 are half a period apart
    kw = dict(vref=vref, convert_blade=False, convert_rate=False, convert_torque=False, convert_stress=False, convert_friction=False)
    to_rpm_motor = 60 / (2 * np.pi) * GEAR_RATIO
    figs = []
    for e in tests:
        if len(figs) >= max_figures:
            print(f"[dI] {max_figures} figures drawn: the others are skipped (DI_MAX_FIGURES)")
            break
        if not e.freq_hz:
            print(f"  ! {e.date} {e.time}: no commanded frequency: skipped")
            continue
        f = float(e.freq_hz)
        ref = None
        if method != "none":
            ref = reference_for(e, ref_mode)
            if ref is None:
                print(f"  ! {e.date} {e.time}: no {ref_mode} with the same input ({e.params_str()}): skipped")
                continue
        s = rheo_series(e, ref=None, **kw)
        sr = rheo_series(ref, ref=None, **kw) if ref is not None else None
        if s is None or (ref is not None and sr is None):
            print(f"  ! {e.date} {e.time}: test" + (f" or reference {ref.date} {ref.time}" if ref is not None else "")
                  + " without physical units: skipped")
            continue
        steps = _di_pwm_steps(e)
        stair = np.isfinite(steps) and steps < min_pwm_steps
        if stair:
            print(f"  ! {e.date} {e.time}: amplitude {steps:.1f} PWM steps (< {min_pwm_steps:g}): STAIRCASE, not a sine"
                  + (": skipped" if skip_staircase else ": drawn anyway, do not trust it"))
            if skip_staircase:
                continue
        z_t = z_r = 0.0
        if zero_speed:                                      # extra local zero = the rest before the first command
            z_t = _di_rest_speed(s, rest_margin_s)
            z_t = 0.0 if not np.isfinite(z_t) else z_t
            s = s.assign(omega_rad_s=s["omega_rad_s"] - z_t)
            if sr is not None:
                z_r = _di_rest_speed(sr, rest_margin_s)
                z_r = 0.0 if not np.isfinite(z_r) else z_r
                sr = sr.assign(omega_rad_s=sr["omega_rad_s"] - z_r)
        dur = e.duration_s or float(s["t_s"].max())
        v_t = s.attrs.get("adc_vref", vref)
        v_r = sr.attrs.get("adc_vref", vref) if sr is not None else None
        dv_r = sr.attrs.get("adc_vref_unc", 0.0) if sr is not None else 0.0
        z_glob = "true zero (ZERO_OMEGA)" if globals().get("ZERO_OMEGA") and "omega_zero_and_unc" in globals() else "not zeroed"
        t, W, I = (s[c].to_numpy(float) for c in ("t_s", "omega_rad_s", "current_A"))
        w = (t >= t_start) & (t <= dur)
        W_s, dW = _di_smooth_deriv(t, W, deriv_smooth_s)
        if sr is not None:
            sr = sr.sort_values("t_s").reset_index(drop=True)
            tr, Wr, Ir = (sr[c].to_numpy(float) for c in ("t_s", "omega_rad_s", "current_A"))
            dur_r = ref.duration_s or float(sr["t_s"].max())
            wr = (tr >= t_start) & (tr <= dur_r)
        # ---- subtraction
        lag, r_lag, L, fit, tab, gband = np.nan, np.nan, 0.0, None, None, None
        if method == "none":
            d = I.copy()
        elif method == "time_aligned":
            lag, r_lag = _di_lag(t[w], W[w], tr, Wr, max_lag)
            L = lag if np.isfinite(lag) else 0.0
            d = I - np.interp(t + L, tr, Ir, left=np.nan, right=np.nan)
        elif method == "fit_ref":
            Wr_s, dWr = _di_smooth_deriv(tr, Wr, deriv_smooth_s)
            fit = _di_fit_model(Wr_s[wr], dWr[wr], Ir[wr], model_terms, fit_positive, dt=_di_dt(tr))
            if fit is None:
                print(f"  ! {e.date} {e.time}: fit of the reference {ref.date} {ref.time} failed (too few points): skipped")
                continue
            d = I - fit["predict"](W_s, dW, _di_dt(t))
            if use_bandI:                                   # leftover of the reference (whole cycles after the start-up)
                gband = _di_ref_band(tr, Wr, Ir - fit["predict"](Wr_s, dWr, fit["dt"]), f, max(t_start, 2 / f), dur_r, phase_bins)
        else:                                               # lookup
            Wr_s, dWr = _di_smooth_deriv(tr, Wr, deriv_smooth_s)
            tab, _ = _di_lookup(Wr[wr], _di_branch(Wr_s, dWr)[wr], Ir[wr], speed_bins, speed_bin_min)
            d = I - _di_lookup_eval(tab, W, _di_branch(W_s, dW))
        # ---- uncertainties of Delta I (each part kept apart for the console)
        n_s = len(t)
        zeros = np.zeros(n_s)
        u_noise = np.asarray(total_uncertainty(s, "current_A", 1.0, noise_source, dur), float) if unc else zeros
        u_adc_t = s["current_A_unc"].to_numpy(float) if (unc and "current_A_unc" in s.columns) else zeros
        I_sub = I - d                                       # the reference current subtracted at each test sample (0 for "none")
        u_adc_r = current_adc_unc(ref, v_r, dv_r, I_sub) if (unc and ref is not None) else zeros
        u_fit, boot = zeros, None
        if unc and fit is not None and fit_boot:
            boot = _di_fit_bootstrap(fit, Wr_s[wr], dWr[wr], Ir[wr], tr[wr], f, fit_positive, fit_boot)
            if boot is not None:
                Xt, _ = _di_design(W_s, dW, fit["om0"], fit["terms"], fit["tau"], _di_dt(t))
                u_fit = (Xt @ boot.T).std(axis=1, ddof=1)
        wmax_t = float(np.nanpercentile(np.abs(W[w]), 99.5)) if w.any() else np.nan
        u_band = _di_band_eval(gband, W, wmax_t) if (unc and gband is not None) else zeros
        u_sys = np.sqrt(u_adc_t ** 2 + u_adc_r ** 2 + u_fit ** 2 + u_band ** 2)  # systematic parts: they do not average out over the cycles
        u_tot = np.hypot(u_noise, u_sys)
        u_W = s["omega_rad_s_unc"].to_numpy(float) if (unc and "omega_rad_s_unc" in s.columns) else zeros
        p_std = dict(zip(fit["names"], boot.std(axis=0, ddof=1))) if (fit is not None and boot is not None) else {}
        # ---- cycle average (shown if phase_avg; also needed by the symmetry)
        sym_ok = symmetry and e.mean_rpm is not None and abs(e.mean_rpm) <= sym_max_mean_rpm
        avg = sym = None
        if phase_avg or sym_ok:
            ph, a_ = _di_phase_avg(t, dict(D=d, W=W, U=u_sys, UW=u_W), f, 0.0, phase_bins, t_start, dur)
            avg = dict(ph=ph, D=a_["D"][0], Dse_stat=a_["D"][1], W=a_["W"][0],
                       Dse=np.hypot(np.nan_to_num(a_["D"][1]), np.nan_to_num(a_["U"][0])),
                       Wse=np.hypot(np.nan_to_num(a_["W"][1]), np.nan_to_num(a_["UW"][0])))
            if sym_ok:
                sym = _di_symmetry(avg["W"], avg["D"], avg["Dse"])
        # ---- console
        print(f"  {e.date} {e.time} {e.params_str()} | {method}" + (f" | ref {ref.date} {ref.time}" if ref is not None else "")
              + f" | {steps:.0f} PWM steps | ADC Vref test {v_t:.3f} V" + (f", ref {v_r:.3f} V" if v_r is not None else "") + f" | Omega {z_glob}")
        if zero_speed:
            print(f"      speed zero at rest: test {z_t:+.4f} rad/s, reference {z_r:+.4f} rad/s removed "
                  f"({z_t * to_rpm_motor:+.1f} / {z_r * to_rpm_motor:+.1f} rpm motor)")
        if method == "time_aligned":
            print(f"      lag (Omega_ref shifted onto Omega_test) {lag:+.3f} s = {lag * f * 360:+.0f} deg of the period, r = {r_lag:.3f}")
        if fit:
            p = fit["params"]
            print("      fit of I_ref: " + ", ".join(f"{k} = {_pm(v, p_std.get(k))}" for k, v in p.items())
                  + f", Omega0 = {fit['Omega0']:.3g} rad/s, current lag tau = {1e3 * fit['tau']:.1f} ms | rms residual {fit['rms']:.4f} A (I_ref rms {np.sqrt(np.nanmean(Ir[wr] ** 2)):.4f} A)"
                  + (f" | bootstrap over the reference cycles: {len(boot)} draws" if boot is not None else "")
                  + (f" | at 0 (term not supported by the data): {', '.join(fit['at_bound'])}" if fit["at_bound"] else ""))
        if method == "lookup":
            print(f"      lookup: {int((w & ~np.isfinite(d)).sum())} of {int(w.sum())} test samples without a reference value")
        if unc:
            med = lambda x: float(np.nanmedian(x[w])) if np.isfinite(x[w]).any() else np.nan
            print(f"      uncertainty of Delta I (median over the test): noise {med(u_noise):.4f} A | ADC ref. of the test {med(u_adc_t):.4f} A"
                  f" | ADC ref. of the reference {med(u_adc_r):.4f} A | fit {med(u_fit):.4f} A | band {med(u_band):.4f} A -> total {med(u_tot):.4f} A"
                  f" | Omega {med(u_W):.4f} rad/s")
        if gband is not None:
            msg = f"      grey band (reference minus its own fit): largest leftover {gband['peak']:.4f} A, rms {gband['rms']:.4f} A"
            if avg is not None:
                okb = np.isfinite(avg["D"]) & np.isfinite(avg["W"])
                out_ = np.abs(avg["D"][okb]) > _di_band_eval(gband, avg["W"][okb], wmax_t)
                msg += f" | {100 * out_.mean():.0f} % of the averaged loop is outside it (resolved)"
            print(msg)
        if avg is not None:
            print(f"      Omega amplitude (cycle average) +{np.nanmax(avg['W']):.4g} / {np.nanmin(avg['W']):.4g} rad/s")
        if sym is not None:
            print(f"      symmetry: mean blade speed {sym['omega_off']:+.4f} rad/s ({sym['omega_off'] * to_rpm_motor:+.1f} rpm motor; "
                  f"half-PWM-step drift = real motion, not a zero error) | current offset {sym['i_off']:+.4f} A | "
                  f"shape asymmetry rms {sym['shape_rms']:.4f} A | symmetrised loop max |dI| {sym['odd_amp']:.4f} A")
        elif symmetry:
            print(f"      symmetry: not applicable (mean {e.mean_rpm} rpm, not 0)")
        # ---- figure
        panels = (["ref"] if method != "none" else []) + ["raw"] + (["avg"] if phase_avg else []) + (["sym"] if symmetry else [])
        nr, nc = (1, len(panels)) if len(panels) <= 3 else (2, 2)
        fig, axs = plt.subplots(nr, nc, figsize=(5.9 * nc, 4.7 * nr + 0.6), layout="constrained", squeeze=False)
        ax = dict(zip(panels, axs.ravel()))
        lab = dict(zip(panels, "abcd"))
        xlab = r"$\Omega_\mathrm{blade}$ (rad s$^{-1}$)"
        ylab = r"$I$ (A)" if method == "none" else r"$\Delta I = I - I_\mathrm{ref}$ (A)"
        if "ref" in ax:                                     # (a) the reference as used by the method
            a = ax["ref"]
            if method in ("fit_ref", "lookup"):
                a.plot(Wr[wr], Ir[wr], ".", ms=1.5, color="0.55", alpha=0.6, label=tex_text(f"I_ref ({ref.ref_type}, {ref.date[5:]} {ref.time})"))
                a.set_xlabel(xlab)
                a.set_ylabel(r"$I_\mathrm{ref}$ (A)")
            if method == "fit_ref":
                a.plot(Wr_s[wr], fit["predict"](Wr_s[wr], dWr[wr], fit["dt"]), ".", ms=1.2, color="tab:red", alpha=0.5, label="model on the ref motion")
                ww = np.linspace(np.nanmin(Wr[wr]), np.nanmax(Wr[wr]), 400)
                a.plot(ww, fit["predict"](ww, np.zeros_like(ww)), "-", color="k", lw=1.2, label=r"model at $d\Omega/dt = 0$")
                if boot is not None:                        # spread of the model at dOmega/dt = 0 over the bootstrap
                    Xw, _ = _di_design(ww, np.zeros_like(ww), fit["om0"], fit["terms"])
                    sw = (Xw @ boot.T).std(axis=1, ddof=1)
                    yw = fit["predict"](ww, np.zeros_like(ww))
                    a.fill_between(ww, yw - sw, yw + sw, color="k", alpha=0.25, lw=0, label=r"$\pm 1\sigma$ (bootstrap over cycles)")
                p = fit["params"]
                units = {"c0": "A", "C": "A", "b": "A s/rad", "J": r"A s$^2$/rad"}
                txt = "\n".join([f"{k} = {_pm(v, p_std.get(k))} {units[k]}" for k, v in p.items()]
                                + [rf"$\Omega_0$ = {fit['Omega0']:.3g} rad/s", f"current lag {1e3 * fit['tau']:.1f} ms", f"rms residual {fit['rms']:.3g} A"]
                                + ([f"at 0: {', '.join(fit['at_bound'])}"] if fit["at_bound"] else []))
                a.text(0.02, 0.98, tex_text(txt), transform=a.transAxes, va="top", fontsize=7,
                       bbox=dict(facecolor="white", edgecolor="0.8", alpha=0.85))
                a.set_title(r"(a) fit of the reference: " + (r"$\tau\,\dot I + I = $" if fit_lag else r"$I = $")
                            + r"$c_0 + C\tanh(\Omega/\Omega_0) + b\,\Omega + J\,\dot\Omega$", fontsize=9)
            elif method == "lookup":
                for b, ls_, nm in ((1, "-", "accelerating"), (-1, "--", "decelerating")):
                    c_, v_ = tab[b]
                    a.plot(c_, v_, ls_, color="tab:green", lw=1.4, marker="o", ms=2.5, label=f"table ({nm})")
                a.set_title(f"(a) lookup table of the reference ({speed_bins} bins, median)", fontsize=9)
            else:                                           # time_aligned: alignment check on the first periods
                m = (t >= t_start) & (t <= t_start + min(3.0 / f, dur))
                a.plot(t[m], W[m], color="tab:blue", lw=1.0, label=r"$\Omega_\mathrm{test}(t)$")
                a.plot(t[m], np.interp(t[m] + L, tr, Wr, left=np.nan, right=np.nan), "--", color="k", lw=1.0,
                       label=r"$\Omega_\mathrm{ref}(t + \mathrm{lag})$")
                a.set_xlabel(r"$t$ (s) since the first motor command")
                a.set_ylabel(xlab)
                a.set_title(f"(a) time alignment of the reference: lag {L:+.3f} s, r = {r_lag:.3f}", fontsize=9)
            a.legend(fontsize=7, loc="lower right", markerscale=2)
        a = ax["raw"]                                       # (b) every sample
        m = w & np.isfinite(d)
        if unc:
            a.errorbar(W[m], d[m], xerr=u_W[m], yerr=u_tot[m], fmt="none", ecolor="0.5", alpha=0.05, elinewidth=0.6, zorder=1)
        if color_by_time:
            sc = a.scatter(W[m], d[m], c=t[m], cmap=cmap, s=2.5, lw=0, zorder=2, vmin=t_start, vmax=dur)
            fig.colorbar(sc, ax=a, label=r"$t$ (s) since the first motor command", pad=0.01)
        else:
            a.plot(W[m], d[m], ".", ms=2, color="tab:blue")
        if phase_avg and avg is not None:
            a.plot(*_closed(avg["W"], avg["D"]), "-", color="k", lw=1.3, zorder=3, label=f"cycle average ({phase_bins} bins)")
            a.legend(fontsize=7, loc="best")
        a.set_title(f"({lab['raw']}) {DI_METHOD_LABEL[method]}: every sample"
                    + (" (error bars: noise, ADC refs" + (", fit" if boot is not None else "") + (", band" if gband is not None else "") + ")" if unc else ""), fontsize=9)
        if "avg" in ax:                                     # (c) cycle average alone
            a = ax["avg"]
            ok = np.isfinite(avg["D"]) & np.isfinite(avg["W"])
            a.errorbar(avg["W"][ok], avg["D"][ok], xerr=avg["Wse"][ok], yerr=avg["Dse"][ok], fmt="none", ecolor="0.6", elinewidth=0.7, zorder=1)
            sc = a.scatter(avg["W"][ok], avg["D"][ok], c=avg["ph"][ok], cmap="twilight", s=16, zorder=2, vmin=0, vmax=2 * np.pi)
            a.plot(*_closed(avg["W"], avg["D"]), "-", color="0.4", lw=0.6, zorder=1)
            fig.colorbar(sc, ax=a, label="phase of the commanded sine (rad)", pad=0.01)
            a.set_title(f"({lab['avg']}) cycle average ({phase_bins} bins), error bars = s.e. over the cycles (+) systematic", fontsize=9)
        if "sym" in ax:                                     # (d) central symmetry
            a = ax["sym"]
            if sym is None:
                a.text(0.5, 0.5, f"central symmetry not applicable:\nmean speed {e.mean_rpm} rpm (not 0)", transform=a.transAxes,
                       ha="center", va="center", color="0.4")
            else:
                a.plot(*_closed(avg["W"], avg["D"]), "-", color="tab:blue", lw=1.2, label="cycle-averaged loop")
                a.plot(*_closed(sym["Wm"], sym["Dm"]), "--", color="tab:red", lw=1.2, label=r"mirror $(-\Omega, -\Delta I)$")
                ok = np.isfinite(sym["Wsym"]) & np.isfinite(sym["Dsym"])
                a.errorbar(sym["Wsym"][ok], sym["Dsym"][ok], yerr=sym["err"][ok], fmt="o", ms=2.5, color="k", ecolor="0.35",
                           elinewidth=0.8, capsize=1.5, zorder=3, label="symmetrised loop $\\pm$ even part")
                a.plot(*_closed(sym["Wsym"], sym["Dsym"]), "-", color="k", lw=0.6, zorder=2)
                txt = (f"mean blade speed {sym['omega_off']:+.3g} rad/s ({sym['omega_off'] * to_rpm_motor:+.1f} rpm motor)\n"
                       f"   = half-PWM-step drift (real motion, not a zero error)\n"
                       f"current offset {sym['i_off']:+.3g} A\nshape asymmetry rms {sym['shape_rms']:.3g} A\n"
                       f"symmetrised max $|\\Delta I|$ {sym['odd_amp']:.3g} A")
                a.text(0.02, 0.98, txt, transform=a.transAxes, va="top", fontsize=7, bbox=dict(facecolor="white", edgecolor="0.8", alpha=0.85))
                a.legend(fontsize=7, loc="lower right")
            a.set_title(f"({lab['sym']}) central symmetry: loop vs its mirror, gap = error", fontsize=9)
        ys = [d[w][np.isfinite(d[w])]] + ([avg["D"][np.isfinite(avg["D"])]] if avg is not None else [])
        ys = np.concatenate([y for y in ys if len(y)]) if any(len(y) for y in ys) else np.array([])
        for k_, a in ax.items():
            a.grid(True, alpha=0.3)
            if k_ == "ref":
                continue
            a.set_xlabel(xlab)
            a.set_ylabel(ylab)
            a.axhline(0, color="0.3", lw=0.7, ls=":")
            a.axvline(0, color="0.3", lw=0.7, ls=":")
            if gband is not None:                           # what the subtraction cannot resolve
                xb = np.linspace(-wmax_t, wmax_t, 201)
                hb = _di_band_eval(gband, xb, wmax_t)
                a.fill_between(xb, -hb, hb, color="0.45", alpha=0.35, lw=0, zorder=2.5 if k_ == "raw" else 0.5,
                               label="not resolved (reference minus its own fit)")
                for sg in (-1, 1):
                    a.plot(xb, sg * hb, "-", color="0.2", lw=0.8, zorder=2.6 if k_ == "raw" else 0.6)
                a.legend(fontsize=7, loc="lower right" if k_ == "sym" else "upper left")
            if len(ys):
                lo, hi = np.percentile(ys, [0.2, 99.8])
                if gband is not None:
                    lo, hi = min(lo, -gband["peak"]), max(hi, gband["peak"])
                pad = 0.08 * (hi - lo or 1.0)
                a.set_ylim(lo - pad, hi + pad)
        for a in axs.ravel()[len(panels):]:
            a.axis("off")
        fig.suptitle(tex_text(f"{_test_text(e, RAW_PHI_ALL)} | {e.test_type}: {e.params_str()} | {DI_METHOD_LABEL[method]}"
                              + (f" ({ref_mode} {ref.date} {ref.time})" if ref is not None else "")
                              + f" | Vref {v_t:.3f}" + (f" / ref {v_r:.3f}" if v_r is not None else "") + f" V | Omega {z_glob}"
                              + (" | + zeroed at rest" if zero_speed else "")
                              + (f" | STAIRCASE ({steps:.1f} PWM steps): not valid" if stair else "")),
                     fontsize=9, color="tab:red" if stair else "k")
        extra = (method + ("_lag" if fit is not None and fit_lag else "") + ("_band" if gband is not None else "") + ("_phaseavg" if phase_avg else "") + ("_sym" if symmetry else "") + ("_unc" if unc else "")
                 + ("_zeroed" if (zero_speed or z_glob.startswith("true")) else "")
                 + ("_vrefeff" if globals().get("USE_EFFECTIVE_ADC") else f"_vref{vref:g}".replace(".", "p")))
        name = figure_name("sine", ["current_net_A"], "omega_rad_s", [e], ref_mode if method != "none" else "no_ref", False, False, extra)
        save_figure(fig, name, save, pdf=save_pdf)
        figs.append(fig)
        if not show:
            plt.close(fig)
    if show and figs:
        plt.show()
    return figs


# ##################################################################################################################################
# 14 PLOT 5: check of the effective ADC decoding (general vs effective reference, with the input)
# ##################################################################################################################################

def plot_adc_debug(tests, general_vref=None, speed_col="motor_rpm", zero_omega=False, show_input=True, t_min=-5.0, post_s=5.0,
                   tol_v=1e-3, save=True, save_pdf=False, show=False, folder=None, max_figures=200, use_tex=None):
    """PLOT 5 (debug of the effective ADC decoding): ONE figure per test, I(t) (top) and the speed (bottom) decoded TWICE from the same
    ADC counts:
      grey    with the general reference general_vref (default DBG_ADC_VREF_VALID, e.g. 4.85 V)
      colour  with the test's effective reference (loader ADC CHECK, e.adc_vref_eff), drawn only if it differs by more than tol_v
      black dashed  the commanded speed (input log), if show_input
    zero_omega: speed zeroed on the true 0 rpm (ZERO_OMEGA logic) for both curves, or raw decoding (False, default: shows the zero
    error of a wrong reference too). Console + title, for each decoding (see _cmp): speed at rest before the first command (0 if the
    decoding is right, with zero_omega False), gain = std(measured) / std(input) over the test (1 if the scale is right), offset =
    mean(measured - input) (the real half-PWM-step drift of the sines, ~ -12.9 rpm motor) and rms(measured - input).
    Saved directly in `folder` (default <FIGURES_FOLDER>/debug, no figures_png subfolder). Returns (figures, DataFrame of the numbers)."""
    set_plot_style(use_tex)
    general_vref = DBG_ADC_VREF_VALID if general_vref is None else float(general_vref)
    folder = Path(folder) if folder else Path(FIGURES_FOLDER) / "debug"
    kw = dict(ref=None, convert_blade=False, convert_rate=False, convert_torque=False, convert_stress=False, convert_friction=False)
    figs, rows = [], []
    for e in tests:
        if len(figs) >= max_figures:
            print(f"[adc debug] {max_figures} figures drawn: the others are skipped (ADCDBG_MAX_FIGURES)")
            break
        with local_settings(ZERO_OMEGA=zero_omega, USE_EFFECTIVE_ADC=False):
            s_g = rheo_series(e, vref=general_vref, **kw)
        with local_settings(ZERO_OMEGA=zero_omega, USE_EFFECTIVE_ADC=True):
            s_e = rheo_series(e, vref=general_vref, **kw)
        if s_g is None:
            print(f"  ! {e.date} {e.time}: no physical units (no .edc / usb not decodable): skipped")
            continue
        v_e = s_e.attrs.get("adc_vref") if s_e is not None else None
        dv_e = s_e.attrs.get("adc_vref_unc") if s_e is not None else None
        same = v_e is None or abs(v_e - general_vref) <= tol_v
        dur = e.duration_s or float(s_g["t_s"].max())
        p = commanded_profile(e, speed_col, t_min, dur + post_s) if show_input else None

        def _cmp(s):
            """Decoded speed vs input: rest = mean speed before the first command (t < -0.5 s: 0 rpm if the decoding is right);
            gain = std(measured) / std(commanded) over the test (1 if the scale is right; lag-independent); offset = mean(measured -
            commanded) over the test (for sines centred on 50 % duty: the real half-PWM-step drift, ~ -12.9 rpm motor);
            rms = rms(measured - commanded) over the test (includes the motor lag and that drift)."""
            out = dict(rest=np.nan, gain=np.nan, offset=np.nan, rms=np.nan)
            if s is None:
                return out
            tt, y = s["t_s"].to_numpy(float), s[speed_col].to_numpy(float)
            mr = (tt < -0.5) & np.isfinite(y)
            if mr.sum() >= 10:
                out["rest"] = float(np.mean(y[mr]))
            if p is None or len(p[0]) < 2:
                return out
            mm = (tt >= 0) & (tt <= dur) & np.isfinite(y)
            o = np.argsort(p[0], kind="stable")
            cmd = np.interp(tt[mm], p[0][o], p[1][o])
            if np.std(cmd) > 0:
                out["gain"] = float(np.std(y[mm]) / np.std(cmd))
            out["offset"] = float(np.mean(y[mm] - cmd))
            out["rms"] = float(np.sqrt(np.mean((y[mm] - cmd) ** 2)))
            return out

        c_g = _cmp(s_g)
        c_e = _cmp(None if same else s_e)
        unit = QUANTITIES.get(speed_col, (speed_col,))[0].split("(")[-1].rstrip(")")
        fmt = lambda c: f"rest {c['rest']:+.3g} | gain {c['gain']:.4f} | offset {c['offset']:+.3g} | rms {c['rms']:.3g} ({unit})"
        rows.append(dict(date=e.date, time=e.time, test_type=e.test_type, vref_general=general_vref, vref_eff=v_e, vref_eff_unc=dv_e,
                         vref_source=getattr(e, "adc_vref_source", None),
                         **{f"{k}_general": v for k, v in c_g.items()}, **{f"{k}_eff": v for k, v in c_e.items()}))
        print(f"  {e.date} {e.time} {e.test_type:<8} general {general_vref:.3f} V: {fmt(c_g)}"
              + ("   (effective = general: one curve)" if same else
                 f"\n      {'':<17}effective {v_e:.3f} V [{getattr(e, 'adc_vref_source', None)}]: {fmt(c_e)}"))
        fig, (a1, a2) = plt.subplots(2, 1, figsize=(11, 6.5), sharex=True, layout="constrained")
        for a, c, ylab in ((a1, "current_A", QUANTITIES["current_A"][0]), (a2, speed_col, QUANTITIES.get(speed_col, (speed_col,))[0])):
            for s_, col, lw, lab_ in ((s_g, "0.45", 1.0, f"general Vref {general_vref:.3f} V"),
                                      (None if same else s_e, "tab:red", 0.9,
                                       f"effective Vref {v_e:.3f}" + (f" ± {dv_e:.3f}" if dv_e else "") + " V")):
                if s_ is None:
                    continue
                ww = (s_["t_s"] >= t_min) & (s_["t_s"] <= dur + post_s)
                a.plot(s_.loc[ww, "t_s"], s_.loc[ww, c], color=col, lw=lw, label=lab_)
            a.set_ylabel(ylab)
            a.grid(True, alpha=0.3)
        if p is not None:
            a2.plot(p[0], p[1], color="k", ls=(0, (4, 2)), lw=1.0, label="input (commanded)")
        a2.set_xlabel(r"$t$ (s) since the first motor command")
        a1.legend(fontsize=7, loc="upper right")
        a2.legend(fontsize=7, loc="upper right")
        fig.suptitle(tex_text(f"{_test_text(e, RAW_PHI_ALL)} | {e.test_type}: {e.params_str()} | ADC decoding check, speed "
                              + ("zeroed" if zero_omega else "not zeroed") + f"\ngeneral {general_vref:.3f} V: {fmt(c_g)}"
                              + ("" if same else f"\neffective {v_e:.3f} V: {fmt(c_e)}")), fontsize=9)
        name = f"adcdebug_{_sel_tag([e])}_{QUANTITIES.get(speed_col, (0, 0, 0, speed_col))[3]}_vref{general_vref:g}".replace(".", "p")
        save_figure(fig, name, save, folder=folder, pdf=save_pdf, subfolders=False)
        figs.append(fig)
        if not show:
            plt.close(fig)
    if show and figs:
        plt.show()
    return figs, pd.DataFrame(rows)



# ##################################################################################################################################
# 15 PLOT 6: ramps, Delta I = I - I_ref vs Omega, up / down branches, lin + log-log + local slope n = d ln(Delta I) / d ln(Omega)
# ##################################################################################################################################
RAMP_ABS_LABEL = {"omega_rad_s": r"$|\Omega|$ (rad s$^{-1}$)", "blade_rpm": r"$|\Omega|$ (rpm)",
                  "motor_rpm": r"$|\omega_\mathrm{motor}|$ (rpm)", "shear_rate_1_s": r"$|\dot{\gamma}|$ (s$^{-1}$)"}
RAMP_MARKERS = ["o", "s", "^", "D", "v", "P", "X", "<", ">"]


def _ramp_bins(x, y, y_sys, x_unc, edges, bin_min):
    """Log bins of |Omega| (PLOT 6): mean x and y per bin; statistical error of y = std / sqrt(n) (noise + scatter in the bin),
    systematic = mean ADC-reference error of Delta I in the bin (does not average out), total = both in quadrature;
    x error = std / sqrt(n) (+) mean speed uncertainty (ADC reference + zero). Bins with fewer than bin_min samples are dropped."""
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (x >= lo) & (x < hi) & np.isfinite(x) & np.isfinite(y)
        n = int(m.sum())
        if n < max(2, bin_min):
            continue
        se = float(np.std(y[m], ddof=1) / np.sqrt(n))
        sy = float(np.nanmean(y_sys[m])) if y_sys is not None else 0.0
        xu = float(np.hypot(np.std(x[m], ddof=1) / np.sqrt(n), np.nanmean(x_unc[m]) if x_unc is not None else 0.0))
        rows.append(dict(omega=float(x[m].mean()), omega_unc=xu, omega_lo=lo, omega_hi=hi, n=n, dI=float(y[m].mean()),
                         dI_stat=se, dI_sys=sy, dI_unc=float(np.hypot(se, sy))))
    return pd.DataFrame(rows)


def _wls_line(lx, ly, sl):
    """Weighted straight line ly = n lx + c (sl = 1 sigma of ly). -> (n, sigma_n, c); sigma_n scaled by sqrt(chi2_red) if > 1."""
    w = 1.0 / sl ** 2
    A = np.vstack([lx, np.ones_like(lx)]).T
    C = np.linalg.inv(A.T @ (A * w[:, None]))
    p = C @ (A.T @ (w * ly))
    dof = len(lx) - 2
    chi = float(np.sum(w * (ly - A @ p) ** 2) / dof) if dof > 0 else 1.0
    return float(p[0]), float(np.sqrt(C[0, 0] * max(1.0, chi))), float(p[1])


def _slope_stat_sys(x, y, stat, sys):
    """Power-law exponent of y(x) through the points given: n and its statistical error (weights = stat), and its SYSTEMATIC error
    from the ADC offset, which is the same for every bin (correlated): every y shifted by +sys and by -sys, n refitted,
    sigma_sys = half the change (one-sided if y - sys <= 0 somewhere). -> (n, sigma_stat, sigma_sys, c)."""
    lx = np.log(x)
    n, dn, c = _wls_line(lx, np.log(y), stat / y)
    ns = []
    for sh in (+1, -1):
        yy = y + sh * sys
        if np.all(yy > 0):
            ns.append(_wls_line(lx, np.log(yy), stat / yy)[0])
    dsys = (abs(ns[0] - ns[1]) / 2 if len(ns) == 2 else abs(ns[0] - n) if ns else np.nan) if np.any(sys > 0) else 0.0
    return n, dn, dsys, c


def _local_slope(b, ok, window):
    """n = d ln(Delta I) / d ln(Omega) at every valid bin: weighted line through `window` neighbouring valid bins in log-log
    (at least 3, fewer at the ends of the branch), statistical errors as weights; the ADC offset (same for every bin) gives the
    systematic part (_slope_stat_sys). -> (n, sigma_n total, sigma_n stat, sigma_n sys) arrays (NaN where not computed)."""
    n, dn, dst, dsy = (np.full(len(b), np.nan) for _ in range(4))
    idx = np.flatnonzero(ok)
    h = max(1, int(window) // 2)
    if len(idx) < 3:
        return n, dn, dst, dsy
    x, y = b["omega"].to_numpy(float), b["dI"].to_numpy(float)
    st, sy = b["dI_stat"].to_numpy(float), b["dI_sys"].to_numpy(float)
    for k, j in enumerate(idx):
        sel = idx[max(0, k - h): k + h + 1]
        if len(sel) < 3:
            continue
        n[j], dst[j], dsy[j], _ = _slope_stat_sys(x[sel], y[sel], st[sel], sy[sel])
        dn[j] = np.hypot(dst[j], dsy[j]) if np.isfinite(dsy[j]) else np.inf
    return n, dn, dst, dsy


def _ramp_items(e, branches, drop_top_plateau):
    """[(branch, t0, t1, cycle k, n cycles)] of one test (branch_cycles, or the cycles given). drop_top_plateau: a cycle with up AND
    down loses its top plateau (branch_cycles puts it in both: up = start..end of the top, down = start of the top..end)."""
    cyc = branches if branches is not None else branch_cycles(e)
    out = []
    for k, c in enumerate(cyc, 1):
        c = [x for x in c if x[0] in ("up", "down") and x[1] is not None]
        up = [x for x in c if x[0] == "up"]
        dn = [x for x in c if x[0] == "down"]
        if drop_top_plateau and up and dn:
            c = [("up", up[0][1], dn[0][1]), ("down", up[0][2], dn[0][2])]
        out += [(b, t0, t1, k, len(cyc)) for b, t0, t1 in c]
    return out


def plot_ramps_delta_i(tests, group_mode="cycle", pair_max_gap_h=None, ref_mode="empty_ref", require_ref=True, vref=None,
                       speed_col="omega_rad_s", drop_top_plateau=False, theta_min_deg=0.0, n_bins=30, omega_min=None, bin_min=5,
                       sig=2.0, slope_window=5, fit_range=None, adc_unc=True, color_by="ramp_time", cmap="viridis",
                       show_raw=True, raw_every=5, model=None, save=True, save_pdf=None, save_csv=False, show=True, max_figures=60,
                       use_tex=None, prefix="ramp"):
    """PLOT 6. RAMPS (and steps): Delta I = I - I_ref vs blade speed (rheo_series with the reference: same time axis, t = 0 at the first
    motor command; ADC reference and speed zero as in the cell ADC REFERENCE + OMEGA ZERO). One figure = 3 panels:
      (a) lin      Delta I vs |Omega|: every sample (light dots) + the binned mean of each branch (error bars)
      (b) log-log  same binned points; hollow = not significant (Delta I < sig x its error, or |Omega| < sig x its error);
                   dashed line = power-law fit Delta I = a |Omega|^n over fit_range (printed)
      (c) local slope n = d ln(Delta I) / d ln(Omega) vs |Omega| (log x): weighted line through slope_window neighbouring significant
                   bins; dotted: n = 1 (Newtonian-like), n = 0 (rate independent, yield / friction plateau)
    Branches from the INPUT (branch_cycles): up = commanded |speed| increasing (red), down = decreasing (blue).
    group_mode  "cycle": one figure per up / down pair of tests (updown_groups) or per cycle of a test (several ramps in one file)
                "test":  one figure per test (or pair), all its cycles (marker / line style = cycle)
                "all":   every selected ramp on one figure, colour = color_by ("ramp_time" = duration of the branch, "branch", or any
                         test field: "station", "date", "speed_max_rpm"...), up = filled / solid, down = open / dashed
    Sign: a branch turning backwards (median Omega < 0) is flipped, (Omega, Delta I) -> (-Omega, -Delta I): axes in |Omega|.
    Uncertainties (adc_unc): Delta I per bin = std / sqrt(n) (noise + scatter) (+) ADC reference of the test current (current_A_unc of
    rheo_series) and of the reference current (current_adc_unc with ITS effective reference): systematic, does not average out.
    Omega per bin = std / sqrt(n) (+) <speed_col>_unc (ADC reference + zero, OMEGA_ADC_UNC). n: weights = statistical errors
    (x sqrt(chi2_red) when > 1); the ADC offset, the SAME for every bin, gives a separate systematic error (all bins shifted by +/- it,
    n refitted); error bars of (c) = both in quadrature (table: n_local_stat, n_local_sys).
    theta_min_deg: UP branches only, samples before the blade has turned this much since the start of the branch are dropped (start-up
    transient: torque peak ~10 deg, steady after ~50 deg in the granular vane paper).
    Returns (figures, {figure name: table of the binned values + local slope}).
    """
    set_plot_style(use_tex)
    figs, tables = [], {}
    up_c, dn_c = BRANCH_STYLE["up"][0], BRANCH_STYLE["down"][0]
    kw = dict(vref=vref, convert_blade=False, convert_rate=False, convert_torque=False, convert_stress=False, convert_friction=False)
    with local_settings(**(model or {})):
        # ---- read every test once
        data = {}
        for e in tests:
            ref = reference_for(e, ref_mode or "no_ref")
            if ref is None and ref_mode and ref_mode != "no_ref":
                if require_ref:
                    print(f"  ! {e.date} {e.time}: no {ref_mode} with the same input ({e.params_str()}): skipped (RA_REQUIRE_REF)")
                    continue
                print(f"  ! {e.date} {e.time}: no {ref_mode} with the same input: nothing subtracted (Delta I = I)")
            s = rheo_series(e, ref=ref, **kw)
            if s is None:
                print(f"  ! {e.date} {e.time}: no physical units (no .edc / usb not decodable): skipped")
                continue
            if ref is not None and "current_ref_A" not in s.columns:
                ref = None                                   # rheo_series could not use it (already printed)
                if require_ref:
                    continue
            if speed_col not in s.columns:
                raise KeyError(f"speed column '{speed_col}' not in rheo_series ({list(s.columns)})")
            ysys, v_r = None, None
            if adc_unc:
                ysys = s["current_A_unc"].to_numpy(float) if "current_A_unc" in s.columns else np.zeros(len(s))
                if ref is not None:
                    v_r, dv_r = vref_for(ref, vref)
                    ysys = np.hypot(ysys, current_adc_unc(ref, v_r, dv_r, s["current_ref_A"].to_numpy(float)))
            data[id(e)] = (e, ref, s, ysys, s.attrs.get("adc_vref"), v_r)
        kept = [e for e in tests if id(e) in data]
        if not kept:
            print("[ramps dI] nothing to plot")
            return figs, tables
        # ---- figures (jobs): [(tests, {id(test): cycles or None}, cycle tag)]
        groups = updown_groups(kept, pair_max_gap_h)
        jobs = []
        if group_mode == "all":
            jobs = [(kept, None, None)]
        else:
            for g in groups:
                cyc = branch_cycles(g[0]) if len(g) == 1 else None
                if group_mode == "cycle" and cyc and len(cyc) > 1:
                    jobs += [(g, {id(g[0]): [c]}, f"cycle{k}of{len(cyc)}") for k, c in enumerate(cyc, 1)]
                else:
                    jobs.append((g, None, None))
        print(f"[ramps dI] {len(kept)} test(s), {sum(len(g) == 2 for g in groups)} up / down pair(s) -> {len(jobs)} figure(s)")
        if len(jobs) > max_figures:
            print(f"  only the first {max_figures} figures are drawn (raise RA_MAX_FIGURES, or filter)")
            jobs = jobs[:max_figures]
        for jtests, jbranches, ctag in jobs:
            # ---- curves = one per branch (per cycle, per test)
            curves = []
            for kt, e in enumerate(jtests):
                e, ref, s, ysys, v_t, v_r = data[id(e)]
                t = s["t_s"].to_numpy(float)
                X = s[speed_col].to_numpy(float)
                Y = s["current_net_A"].to_numpy(float)
                XU = s[f"{speed_col}_unc"].to_numpy(float) if f"{speed_col}_unc" in s.columns else None
                TH = s["theta_deg"].to_numpy(float)
                for b, t0, t1, kc, nc in _ramp_items(e, (jbranches or {}).get(id(e)), drop_top_plateau):
                    m = (t >= t0) & (t <= t1) & np.isfinite(X) & np.isfinite(Y)
                    if b == "up" and theta_min_deg and m.any():
                        th = TH[m]
                        keep = np.abs(th - th[0]) >= theta_min_deg
                        m[np.flatnonzero(m)[~keep]] = False
                    if m.sum() < 5:
                        continue
                    sgn = -1.0 if np.nanmedian(X[m]) < 0 else 1.0
                    curves.append(dict(e=e, ref=ref, branch=b, cycle=(kc, nc), set=(kt, kc), dur=float(t1 - t0), flip=sgn < 0,
                                       x=sgn * X[m], y=sgn * Y[m], ysys=None if ysys is None else ysys[m],
                                       xu=None if XU is None else XU[m], v_t=v_t, v_r=v_r))
            if not curves:
                print("  ! " + " + ".join(f"{e.date} {e.time}" for e in jtests) + ": no up / down branch found in the input log")
                continue
            # ---- common log bins
            xmax = max(float(np.nanmax(c["x"])) for c in curves)
            x0 = omega_min if omega_min else 1e-2 * xmax
            if not (0 < x0 < xmax):
                print(f"  ! RA_OMEGA_MIN = {x0} is not below the largest speed {xmax:.3g}: no bins")
                continue
            edges = np.geomspace(x0, xmax * (1 + 1e-9), int(n_bins) + 1)
            # ---- style of each curve
            sets = list(dict.fromkeys(c["set"] for c in curves))
            if group_mode == "all":
                if color_by == "branch":
                    keyf = lambda c: c["branch"]
                elif color_by == "ramp_time":
                    keyf = lambda c: round(c["dur"])
                else:
                    keyf = lambda c: c["e"].info().get(color_by, getattr(c["e"], color_by, None))
                keys = list(dict.fromkeys(keyf(c) for c in curves))
                numeric = all(isinstance(k, (int, float, np.integer, np.floating)) and not isinstance(k, bool) and np.isfinite(k)
                              for k in keys)
                if color_by == "branch":
                    colf = lambda c: up_c if c["branch"] == "up" else dn_c
                elif numeric and len(keys) > 1:
                    cm, lo, hi = plt.get_cmap(cmap), min(keys), max(keys)
                    colf = lambda c: cm(0.9 * (keyf(c) - lo) / (hi - lo))
                else:
                    cm = plt.get_cmap("tab10")
                    colf = lambda c: cm(keys.index(keyf(c)) % 10)
            many = len({id(x["e"]) for x in curves}) > 1
            for c in curves:
                k = sets.index(c["set"])
                if group_mode == "all":
                    c["col"], c["ls"] = colf(c), ("-" if c["branch"] == "up" else "--")
                    c["mk"], c["filled"] = RAMP_MARKERS[0] if c["branch"] == "up" else RAMP_MARKERS[1], c["branch"] == "up"
                else:
                    c["col"], c["ls"] = (up_c if c["branch"] == "up" else dn_c), LINESTYLES[k % len(LINESTYLES)]
                    c["mk"], c["filled"] = RAMP_MARKERS[k % len(RAMP_MARKERS)], True
                cyc = f", cycle {c['cycle'][0]}/{c['cycle'][1]}" if c["cycle"][1] > 1 else ""
                c["label"] = tex_text(f"{c['branch']} {c['dur']:.0f} s{cyc}" + (f": {test_label(c['e'])}" if many else ""))
            # ---- figure
            fig, (axL, axG, axN) = plt.subplots(1, 3, figsize=(17, 5.0), layout="constrained")
            handles, rows = [], []
            refs = sorted({c["ref"].ref_type for c in curves if c["ref"] is not None})
            vt = sorted({round(c["v_t"], 3) for c in curves if c["v_t"] is not None})
            vr = sorted({round(c["v_r"], 3) for c in curves if c["v_r"] is not None})
            print("  " + " + ".join(f"{e.date} {e.time} {e.test_type}" for e in jtests) + (f"  {ctag}" if ctag else "")
                  + f"  ({len(curves)} branch(es), bins {x0:.3g}..{xmax:.3g}, ref {', '.join(refs) or 'none'}"
                  + f", ADC Vref test {'/'.join(f'{v:.3f}' for v in vt)} V" + (f", ref {'/'.join(f'{v:.3f}' for v in vr)} V" if vr else "") + ")")
            for c in curves:
                b = _ramp_bins(c["x"], c["y"], c["ysys"], c["xu"], edges, bin_min)
                col, mfc = c["col"], (c["col"] if c["filled"] else "white")
                if show_raw:
                    axL.plot(c["x"][::max(1, raw_every)], c["y"][::max(1, raw_every)], ".", ms=1.2, color=col, alpha=0.15, zorder=1)
                if b.empty:
                    print(f"    {c['label']}: no bin with >= {bin_min} samples")
                    continue
                ok = (b["dI"] > sig * b["dI_unc"]) & (b["omega"] > sig * b["omega_unc"].fillna(0))
                b["significant"] = ok
                b["n_local"], b["n_local_unc"], b["n_local_stat"], b["n_local_sys"] = _local_slope(b, ok.to_numpy(), slope_window)
                axL.errorbar(b["omega"], b["dI"], yerr=b["dI_unc"], xerr=b["omega_unc"], color=col, ls=c["ls"], lw=1.1, marker=c["mk"],
                             ms=4, mfc=mfc, mec=col, elinewidth=0.8, capsize=1.5, zorder=3)
                pos = b["dI"] > 0
                for sub, face in ((b[pos & ok], mfc), (b[pos & ~ok], "white")):
                    if len(sub):
                        axG.errorbar(sub["omega"], sub["dI"], yerr=np.minimum(sub["dI_unc"], 0.999 * sub["dI"]),
                                     xerr=sub["omega_unc"], fmt=c["mk"], ms=4, color=col, mfc=face, mec=col, elinewidth=0.8, capsize=1.5)
                axG.plot(b["omega"][pos], b["dI"][pos], color=col, ls=c["ls"], lw=0.8, alpha=0.6)
                fin = np.isfinite(b["n_local"])
                if fin.any():
                    axN.errorbar(b["omega"][fin], b["n_local"][fin], yerr=b["n_local_unc"][fin], color=col, ls=c["ls"], lw=1.0,
                                 marker=c["mk"], ms=4, mfc=mfc, mec=col, elinewidth=0.8, capsize=1.5)
                fit_txt = ""
                if fit_range is not None:
                    fm = ok & pos & (b["omega"] >= fit_range[0]) & (b["omega"] <= fit_range[1])
                    if fm.sum() >= 3:
                        nf, dst_f, dsy_f, cf = _slope_stat_sys(*(b[k][fm].to_numpy(float) for k in ("omega", "dI", "dI_stat", "dI_sys")))
                        xx = np.geomspace(fit_range[0], min(fit_range[1], xmax), 50)
                        axG.plot(xx, np.exp(cf) * xx ** nf, color=col, ls=(0, (5, 2)), lw=1.2, alpha=0.9)
                        b["n_fit"], b["n_fit_stat"], b["n_fit_sys"] = nf, dst_f, dsy_f
                        fit_txt = (f" | power-law fit over {fit_range}: n = {nf:.3f} +/- {dst_f:.3f} (stat) +/- {dsy_f:.3f} (ADC offset)"
                                   f" ({int(fm.sum())} bins)")
                    else:
                        fit_txt = f" | power-law fit: < 3 significant bins in {fit_range}"
                nl = b["n_local"][fin]
                print(f"    {c['label']}: {len(b)} bins ({int(ok.sum())} significant), Delta I = {b['dI'].min():.3g}..{b['dI'].max():.3g} A"
                      f" (ADC offset {b['dI_sys'].median():.3g} A)" + (f", local n = {nl.min():.2f}..{nl.max():.2f}" if len(nl) else "") + fit_txt)
                handles.append(plt.Line2D([], [], color=col, ls=c["ls"], marker=c["mk"], mfc=mfc, mec=col, label=c["label"]))
                rows.append(b.assign(date=c["e"].date, time=c["e"].time, station=c["e"].station, branch=c["branch"],
                                     cycle=c["cycle"][0], ramp_s=c["dur"], flipped=c["flip"],
                                     ref=None if c["ref"] is None else f"{c['ref'].ref_type} {c['ref'].date} {c['ref'].time}"))
            for nv, lab in ((1.0, r"$n = 1$ (Newtonian-like)"), (0.0, r"$n = 0$ (rate independent)")):
                axN.axhline(nv, color="0.35", ls=":", lw=1.0)
                handles.append(plt.Line2D([], [], color="0.35", ls=":", label=lab))
            handles.append(plt.Line2D([], [], ls="none", marker="o", mfc="white", mec="0.3",
                                      label=rf"log-log: hollow = below ${sig:g}\,\sigma$ (not used for $n$)"))
            if fit_range is not None:
                handles.append(plt.Line2D([], [], color="0.3", ls=(0, (5, 2)), label=tex_text(f"power-law fit, {fit_range[0]:g}-{fit_range[1]:g}")))
            flipped = any(c["flip"] for c in curves)
            has_ref = bool(refs)
            ylab = (r"$\Delta I = I - I_\mathrm{ref}$" if has_ref else r"$I$") + (r" $\times\,\mathrm{sgn}(\Omega)$" if flipped else "") + " (A)"
            xlab = RAMP_ABS_LABEL.get(speed_col, QUANTITIES.get(speed_col, (speed_col,))[0])
            sym = r"\Delta I" if has_ref else "I"
            for a in (axL, axG, axN):
                a.set_xlabel(xlab)
                a.grid(True, which="both" if a is not axL else "major", alpha=0.3)
            axL.set_ylabel(ylab)
            axG.set_ylabel(ylab)
            axG.set_xscale("log")
            axG.set_yscale("log")
            axN.set_xscale("log")
            axN.set_ylabel(rf"$n = \mathrm{{d}}\ln {sym} \,/\, \mathrm{{d}}\ln \Omega$")
            axN.set_xlim(axG.get_xlim())                      # same |Omega| range as the log-log panel
            outside_legend(fig, handles)
            xs = QUANTITIES.get(speed_col, (0, 0, 0, speed_col))[3]
            name = "_".join([prefix, f"dI_vs_{xs}", _sel_tag(list(jtests))] + ([ctag] if ctag else [])
                            + [f"ref-{refs[0].replace('_ref', '')}" if refs else "noref", "lin-loglog-slope", group_mode,
                               f"w{int(slope_window)}"] + (["noplateau"] if drop_top_plateau else [])
                            + ([f"theta{theta_min_deg:g}"] if theta_min_deg else [])
                            + (["vrefeff"] if USE_EFFECTIVE_ADC else [f"vref{DBG_ADC_VREF_VALID if vref is None else vref:g}".replace(".", "p")]))
            save_figure(fig, name, save, pdf=save_pdf)
            tab = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
            tables[name] = tab
            if save_csv and save and len(tab):
                try:
                    d = Path(FIGURES_FOLDER) / "tables_csv"
                    d.mkdir(parents=True, exist_ok=True)
                    tab.to_csv(d / f"{file_safe(name)}.csv", index=False, encoding="utf-8-sig")
                    print(f"  saved {file_safe(name)}.csv in {d}")
                except OSError as exc:
                    print(f"  could not save the table ({exc})")
            figs.append(fig)
            if not show:
                plt.close(fig)
    if show and figs:
        plt.show()
    return figs, tables


# ##################################################################################################################################
# 16 PLOT 7: sines, first-harmonic moduli G' and G'' (Delta I -> torque -> stress, Omega -> shear rate -> strain, lock-in at f)
# ##################################################################################################################################

SHEARBAND_OPTIONS = ("threshold", "exp", "gauss", "plateau", "plateau_d0", "plateau_lambda", "best", "fixed")
SHEARBAND_LABEL = {"threshold": r"$\delta_\mathrm{b}$ (threshold)", "exp": r"$\delta_\mathrm{b} = \lambda$ (exp. fit)", "gauss": r"$\delta_\mathrm{b} = w$ (gaussian fit)",
                   "plateau": r"$\delta_\mathrm{b} = d_0 + \lambda_p$ (plateau fit)", "plateau_d0": r"$\delta_\mathrm{b} = d_0$ (plateau fit)",
                   "plateau_lambda": r"$\delta_\mathrm{b} = \lambda_p$ (plateau fit)", "best": r"$\delta_\mathrm{b}$ (best fit of each test)", "fixed": r"$\delta_\mathrm{b}$ (set by hand)"}
SHEARBAND_SOURCE = {"test": "measured on the test (PIV)", "lower bound": "measured on the test, LOWER BOUND", "day median": "DAY MEDIAN",
                    "fixed": "set by hand"}


BAND_RING = {"day median": ("s", "k"), "fixed": ("D", "tab:red"), "lower bound": ("^", "tab:blue")}   # drawn around the marker


def _finite_or_none(x):
    """float(x) if finite and not 0, else None."""
    try:
        return float(x) if x is not None and np.isfinite(float(x)) and float(x) != 0 else None
    except (TypeError, ValueError):
        return None


def shear_band_for(e, option, fixed_cm=None, fixed_unc_cm=0.0):
    """Width of the sheared band used for test e -> dict(mm, unc_mm, source, n, note) or None.
      source "test"         the test's own PIV value for that option (e.shear_band, loader v8)
             "lower bound"  same, but the threshold delta is only a lower bound (band larger than the ROI)
             "day median"   no value for this test: median of the tests of the same day (e.shear_band_day; its uncertainty = scatter
                            between the tests (+) typical uncertainty of one value)
             "fixed"        option "fixed", or no PIV at all that day: fixed_cm +/- fixed_unc_cm (RHEO_SHEAR_BAND_CM of the model)"""
    if option not in SHEARBAND_OPTIONS:
        raise ValueError(f"shearband_option must be one of {SHEARBAND_OPTIONS}, not {option!r}")
    if option != "fixed":
        own = (getattr(e, "shear_band", None) or {}).get(option)
        if own:
            return dict(mm=own["mm"], unc_mm=own["unc_mm"] if own["unc_mm"] is not None else np.nan,
                        source="lower bound" if own["lower_bound"] else "test", n=1, note=e.piv["video"] + (f" [{own['model']}]" if "model" in own else ""))
        day = (getattr(e, "shear_band_day", None) or {}).get(option)
        if day:
            return dict(mm=day["mm"], unc_mm=day["unc_mm"], source="day median", n=day["n"], note=f"{day['n']} test(s) of {e.date}")
    if not fixed_cm:
        return None
    return dict(mm=10.0 * fixed_cm, unc_mm=10.0 * fixed_unc_cm, source="fixed", n=0,
                note="" if option == "fixed" else f"no '{option}' shear band on {e.date}")


def _gm_lockin(t, y, f, harmonics=(1,)):
    """Complex amplitudes of y(t) at h f for h in harmonics: least squares of y = c0 + c1 (t - <t>) + sum_h a_h sin(2 pi h f t)
    + b_h cos(2 pi h f t), with y_h = b_h - i a_h, so that the component is Re(y_h exp(i 2 pi h f t)). The SAME t must be used for
    every signal compared (phases are relative to t = 0). -> ({h: complex}, residual std) or (None, nan) if too few samples."""
    t, y = np.asarray(t, float), np.asarray(y, float)
    m = np.isfinite(t) & np.isfinite(y)
    t, y = t[m], y[m]
    if len(y) < 2 * len(harmonics) + 4:
        return None, np.nan
    cols = [np.ones_like(t), t - t.mean()]
    for h in harmonics:
        cols += [np.sin(2 * np.pi * h * f * t), np.cos(2 * np.pi * h * f * t)]
    X = np.column_stack(cols)
    coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ coef
    out = {h: complex(coef[3 + 2 * i], -coef[2 + 2 * i]) for i, h in enumerate(harmonics)}
    return out, float(np.std(res, ddof=X.shape[1])) if len(y) > X.shape[1] else np.nan


def _gm_complex_modulus(t, tau, gdot, f):
    """G* = tau_hat / gamma_hat at f, with gamma_hat = gdot_hat / (i omega): G* = i omega tau_hat / gdot_hat (G' = Re, G'' = Im).
    -> (G*, tau_hat, gdot_hat) or (nan, nan, nan)."""
    a, _ = _gm_lockin(t, tau, f)
    b, _ = _gm_lockin(t, gdot, f)
    if a is None or b is None or b[1] == 0:
        return complex(np.nan, np.nan), complex(np.nan, np.nan), complex(np.nan, np.nan)
    return 1j * 2 * np.pi * f * a[1] / b[1], a[1], b[1]


def _gm_phasor_stats(t, y, f):
    """Quality of the phasor of y at f (PLOT 7 checks). Least squares of y = c0 + c1 (t - <t>) + sine + cosine at f and at 3 f, with
    the covariance of the coefficients (sigma_res^2 (X^T X)^-1, white-noise assumption):
      Y      complex amplitude at f (same convention as _gm_lockin: y = Re(Y exp(i 2 pi f t)))
      sY     noise of each component of Y (= amplitude noise; phase noise = sY / |Y| rad)
      snr    |Y| / sY
      r2     fraction of the variance of y, offset and drift removed, explained by the sine at f (1 = a clean sine)
      a31    |Y(3 f)| / |Y(f)| (distortion)
    -> dict or None (too few samples / zero amplitude)."""
    t, y = np.asarray(t, float), np.asarray(y, float)
    m = np.isfinite(t) & np.isfinite(y)
    t, y = t[m], y[m]
    if len(y) < 12:
        return None
    w = 2 * np.pi * f
    X0 = np.column_stack([np.ones_like(t), t - t.mean()])
    X1 = np.column_stack([X0, np.sin(w * t), np.cos(w * t)])
    X3 = np.column_stack([X1, np.sin(3 * w * t), np.cos(3 * w * t)])
    ss = lambda X: float(np.sum((y - X @ np.linalg.lstsq(X, y, rcond=None)[0]) ** 2))
    coef, *_ = np.linalg.lstsq(X3, y, rcond=None)
    res = y - X3 @ coef
    dof = len(y) - X3.shape[1]
    s2 = float(np.sum(res ** 2) / dof)
    try:
        C = s2 * np.linalg.inv(X3.T @ X3)
    except np.linalg.LinAlgError:
        return None
    Y = complex(coef[3], -coef[2])
    if abs(Y) == 0:
        return None
    sY = float(np.sqrt(0.5 * (C[2, 2] + C[3, 3])))
    ss0 = ss(X0)
    return dict(Y=Y, sY=sY, snr=abs(Y) / sY if sY > 0 else np.inf, dphi=sY / abs(Y),
                r2=1.0 - ss(X1) / ss0 if ss0 > 0 else np.nan, a31=abs(complex(coef[5], -coef[4])) / abs(Y), sigma_res=float(np.sqrt(s2)))


def _gm_freq_check(t, y, f, t0, n_cyc, min_samples):
    """Is the oscillation really at f? Phase of y at f fitted cycle by cycle (_gm_lockin on each period [t0 + k/f, t0 + (k+1)/f]),
    unwrapped, straight line vs time: a slope s [rad/s] means the true frequency is f + s / (2 pi) (a constant phase = f right).
    -> dict(f_meas, rel, drift_deg = phase change over the record, scatter_deg = scatter of the cycle phases about the line, n)
    or None (fewer than 3 usable cycles)."""
    ph, tc = [], []
    for k in range(n_cyc):
        m = (t >= t0 + k / f) & (t < t0 + (k + 1) / f)
        if m.sum() < max(min_samples, 8):
            continue
        Y, _ = _gm_lockin(t[m], y[m], f)
        if Y is None or abs(Y[1]) == 0:
            continue
        ph.append(np.angle(Y[1]))
        tc.append(t0 + (k + 0.5) / f)
    if len(ph) < 3:
        return None
    ph, tc = np.unwrap(np.array(ph)), np.array(tc)
    sl, c0 = np.polyfit(tc, ph, 1)
    df = sl / (2 * np.pi)
    return dict(f_meas=f + df, rel=df / f, drift_deg=float(np.degrees(sl * (tc[-1] - tc[0]))),
                scatter_deg=float(np.degrees(np.std(ph - (c0 + sl * tc), ddof=2))) if len(ph) > 3 else np.nan, n=len(ph))


def plot_moduli(tests, method="fit_ref", ref_mode="empty_ref", model_terms=DI_MODEL_TERMS, fit_positive=True, deriv_smooth_s=0.2,
                fit_boot=100, vref=None, model=None, band_unc_cm=0.5, t_start_periods=2.0, min_pwm_steps=10, skip_staircase=True,
                min_samples_per_cycle=8, nl_threshold=0.1, check_ref=True, figure_by="date", logx=None, logy=True,
                cmap_freq="viridis", cmap_gamma="plasma", save=True, save_pdf=True, show=True, save_csv=True, use_tex=None, prefix="moduli",
                min_snr=None, min_r2_gdot=None, max_phase_drift_deg=None, refit_freq=None, drop_flagged=None, shearband_option=None, show_delta=None,
                fit_lag=None, band_err=None):
    """PLOT 7. First-harmonic moduli of the SINE tests.
    1. Delta I(t) = I_test(t) - I_model(Omega_test, dOmega_test/dt): the reference (ref_mode, same input) fitted by
       I = c0 + C tanh(Omega / Omega0) + b Omega + J dOmega/dt (as PLOT 4 "fit_ref") and evaluated on the test's real motion. The J term
       removes the inertia of vane + gearhead + motor, which would otherwise appear as a NEGATIVE G'. method "none": nothing subtracted.
    2. Stress  tau = GEAR_EFFICIENCY * GEAR_RATIO * MOTOR_KM * Delta I / A   (uniform-stress vane, A = vane_area_m3: side over the
       length in frazil + bottom term per RHEO_BOTTOM_TERM).
       Rate    gamma_dot = shear_rate_factor * Omega  (RHEO_SHEAR_RATE_MODEL; "shear_band": R / delta).
       delta   shearband_option (default GM_SHEARBAND_OPTION), test by test from the PIV (see shear_band_for): "threshold" (10 % of the edge
               speed left), "exp" (lambda), "gauss" (w), "plateau" (d0 + lambda_p), "plateau_d0", "plateau_lambda", "best", or "fixed" =
               RHEO_SHEAR_BAND_CM +/- band_unc_cm for every test. A test without its own value takes the DAY MEDIAN (black square around the
               marker); a day without any PIV takes the fixed value (red diamond). G', G'' ~ delta and gamma_0 ~ 1 / delta: changing the
               definition moves them all by the same factor; tan(delta) does not depend on it.
       R       radius of the vane used that day (day metadata, blade_radius_cm), for the strain and for the stress.
    3. Lock-in at the commanded f (fit of sin + cos at exactly f + offset + linear drift, same samples for tau and gamma_dot), on
       [t_start_periods / f, end of the test]:  G* = i omega tau_hat / gamma_dot_hat,  G' = Re G*, G'' = Im G*,
       gamma_0 = |gamma_dot_hat| / omega, tau_0 = |tau_hat|, tan(delta) = G'' / G', |eta*| = |G*| / omega, phase = arg G*.
    Uncertainties (each kept in the table):
       stat    scatter of G* (and tan delta, gamma_0) over the CYCLES (lock-in cycle by cycle): standard error
       fit     spread of G* over the bootstrap of the reference fit (fit_boot draws over the reference cycles, as PLOT 4)
       scale   torque constant + gearhead efficiency + vane area (stress), R and delta (strain factor; uncertainty of the delta of each test):
               multiply G' and G'' (|G*|) but CANCEL in tan(delta) and in the phase
       ADC     the effective ADC reference scales I and Omega alike: cancels in G*, enters gamma_0 only
    Nonlinearity: A3 / A1 of tau (lock-in at 3 f); above nl_threshold -> hollow marker (first-harmonic, LAOS-type modulus).
    QUALITY OF THE FIT (v3; the defaults None = the GM_* settings):
       frequency  phase of gamma_dot cycle by cycle (_gm_freq_check): drift > max_phase_drift_deg over the record = real f != f_cmd ->
                  everything refitted at f_meas (refit_freq; column f_fit_hz) or flagged
       SNR        |tau_hat| and |gamma_dot_hat| / their noise (_gm_phasor_stats) < min_snr -> flagged "low SNR"
       motion     R^2 of the sine in gamma_dot < min_r2_gdot, or A3/A1 of gamma_dot > nl_threshold -> flagged
       noise      the phasor noise gives amplitude and PHASE errors of G', G'', tan(delta) (lock-in errors); the noise part of each error
                  bar = max(cycle-to-cycle standard error, lock-in error) (same noise estimated twice: never added; the lock-in value
                  is used when there are < 3 cycles, and is the lower one when the noise is correlated)
       flagged    tests drawn with a black x (or left out of the figure: drop_flagged); columns flags / flagged in the table
    check_ref: the same lock-in on the REFERENCE minus its own fit (should give ~0): ratio |G*_ref residual| / |G*_test| printed and
    tabulated (a large value = the subtraction, or a phase lag between the current and speed outputs, limits the result).
    One figure per value of figure_by (test field, e.g. "date", "station"; None = one figure), 2 x 3 panels: G', G'', tan(delta) vs
    gamma_0 (colour f) and vs f (colour gamma_0), + a 4th column with the delta used (show_delta). Log axes: negative values drawn as |value| with a down triangle.
    Returns (figures, table)."""
    if method not in ("fit_ref", "none"):
        raise ValueError(f"GM_METHOD must be 'fit_ref' or 'none', not {method!r}")
    min_snr = GM_MIN_SNR if min_snr is None else min_snr
    min_r2_gdot = GM_MIN_R2_GDOT if min_r2_gdot is None else min_r2_gdot
    max_phase_drift_deg = GM_MAX_PHASE_DRIFT_DEG if max_phase_drift_deg is None else max_phase_drift_deg
    refit_freq = GM_REFIT_FREQ if refit_freq is None else refit_freq
    drop_flagged = GM_DROP_FLAGGED if drop_flagged is None else drop_flagged
    shearband_option = GM_SHEARBAND_OPTION if shearband_option is None else shearband_option
    show_delta = GM_SHOW_DELTA if show_delta is None else show_delta
    if shearband_option not in SHEARBAND_OPTIONS:
        raise ValueError(f"shearband_option must be one of {SHEARBAND_OPTIONS}, not {shearband_option!r}")
    set_plot_style(use_tex)
    fit_lag = GM_FIT_LAG if fit_lag is None else fit_lag
    band_err = GM_BAND_ERR if band_err is None else band_err
    model_terms = tuple(model_terms) + (("lag",) if fit_lag and "lag" not in model_terms else ())
    logx = {"gamma": True, "freq": True, **(logx or {})}
    kw = dict(vref=vref, convert_blade=False, convert_rate=False, convert_torque=False, convert_stress=False, convert_friction=False)
    rows, groups = [], {}
    with local_settings(**(model or {})):
        k_I2T = GEAR_EFFICIENCY * GEAR_RATIO * MOTOR_KM_NM_PER_A
        rel_torque = float(np.hypot(RHEO_KM_REL_UNC, RHEO_EFFICIENCY_REL_UNC))
        use_band = RHEO_SHEAR_RATE_MODEL == "shear_band"
        show_delta = show_delta and use_band
        fixed_txt = f"{RHEO_SHEAR_BAND_CM:g} +/- {band_unc_cm:g} cm" if RHEO_SHEAR_BAND_CM else "none (RHEO_SHEAR_BAND_CM = None)"
        tag_model = (f"rate-{RHEO_SHEAR_RATE_MODEL}" + ("" if not use_band else f"{RHEO_SHEAR_BAND_CM or 0:g}cm" if shearband_option == "fixed"
                                                        else f"-{shearband_option}")
                     + f"_eff{GEAR_EFFICIENCY:g}")
        print(f"[moduli] {len(tests)} sine test(s) | {method}" + (f" ({ref_mode})" if method != "none" else "")
              + f" | torque = {GEAR_EFFICIENCY:g} x {GEAR_RATIO:.2f} x {MOTOR_KM_NM_PER_A * 1e3:.1f} mNm/A x Delta I"
              + f" | rate model {RHEO_SHEAR_RATE_MODEL}" + (f", delta: {shearband_option}" + (f" = {fixed_txt}" if shearband_option == "fixed" else
                                                            f" (test, else day median, else {fixed_txt}), R from the day metadata") if use_band else
                                                            f" (GM_SHEARBAND_OPTION not used: it needs RHEO_SHEAR_RATE_MODEL = 'shear_band')")
              + f" | bottom term {RHEO_BOTTOM_TERM}")
        if use_band and shearband_option != "fixed" and not any(getattr(e, "shear_band_day", None) for e in tests):
            print("  ! NO shear band in the saved expedition: run the loader v8 (LOAD + SAVE) after the PIV. Fixed delta used for every test")
        if method == "none":
            print("  ! method 'none': the inertia of the drive is NOT removed -> G' is biased (negative contribution J omega^2)")
        for e in tests:
            if not e.freq_hz:
                print(f"  ! {e.date} {e.time}: no commanded frequency: skipped")
                continue
            f = float(e.freq_hz)
            om = 2 * np.pi * f
            steps = _di_pwm_steps(e)
            if np.isfinite(steps) and steps < min_pwm_steps:
                print(f"  ! {e.date} {e.time}: {steps:.1f} PWM steps (< {min_pwm_steps:g}): staircase, not a sine"
                      + (": skipped" if skip_staircase else ": kept, do not trust it"))
                if skip_staircase:
                    continue
            va = vane_area_m3(e)
            if va is None:
                print(f"  ! {e.date} {e.time}: geometry incomplete (blade radius / length in frazil): no stress, skipped")
                continue
            A, dA, cb = va
            sb, R = None, _finite_or_none(e.blade_radius_cm)
            if use_band:
                sb = shear_band_for(e, shearband_option, RHEO_SHEAR_BAND_CM, band_unc_cm)
                if sb is None:
                    print(f"  ! {e.date} {e.time}: no shear band for this test nor this day, and RHEO_SHEAR_BAND_CM is None: skipped")
                    continue
                k_rate = 10.0 * R / sb["mm"]
            else:
                k_rate = shear_rate_factor(e)
            if not np.isfinite(k_rate):
                print(f"  ! {e.date} {e.time}: shear-rate factor undefined (blade radius >= tank radius?): skipped")
                continue
            ref = None
            if method != "none":
                ref = reference_for(e, ref_mode)
                if ref is None:
                    print(f"  ! {e.date} {e.time}: no {ref_mode} with the same input ({e.params_str()}): skipped")
                    continue
            s = rheo_series(e, ref=None, **kw)
            sr = rheo_series(ref, ref=None, **kw) if ref is not None else None
            if s is None or (ref is not None and sr is None):
                print(f"  ! {e.date} {e.time}: test or reference without physical units: skipped")
                continue
            dur = e.duration_s or float(s["t_s"].max())
            t0 = t_start_periods / f
            n_cyc = int(np.floor(f * (dur - t0)))
            if n_cyc < 1:
                print(f"  ! {e.date} {e.time}: fewer than one full period after {t_start_periods:g} periods: skipped")
                continue
            t1 = t0 + n_cyc / f                               # whole periods only
            t, W, I = (s[c].to_numpy(float) for c in ("t_s", "omega_rad_s", "current_A"))
            W_s, dW = _di_smooth_deriv(t, W, deriv_smooth_s)
            w = (t >= t0) & (t < t1) & np.isfinite(W) & np.isfinite(I)
            fit = boot = None
            if method == "fit_ref":
                sr = sr.sort_values("t_s").reset_index(drop=True)
                tr, Wr, Ir = (sr[c].to_numpy(float) for c in ("t_s", "omega_rad_s", "current_A"))
                dur_r = ref.duration_s or float(sr["t_s"].max())
                wr = (tr >= t0) & (tr <= dur_r)
                Wr_s, dWr = _di_smooth_deriv(tr, Wr, deriv_smooth_s)
                fit = _di_fit_model(Wr_s[wr], dWr[wr], Ir[wr], model_terms, fit_positive, dt=_di_dt(tr))
                if fit is None:
                    print(f"  ! {e.date} {e.time}: fit of the reference failed: skipped")
                    continue
                dI = I - fit["predict"](W_s, dW, _di_dt(t))
                if fit_boot:
                    boot = _di_fit_bootstrap(fit, Wr_s[wr], dWr[wr], Ir[wr], tr[wr], f, fit_positive, fit_boot)
            else:
                dI = I.copy()
            tau = k_I2T * dI / A
            gdot = k_rate * W
            # ---- frequency check: phase of the motion cycle by cycle; refit at the measured f if it drifts
            flags = []
            fq = _gm_freq_check(t[w], gdot[w], f, t0, n_cyc, min_samples_per_cycle)
            drift = fq["drift_deg"] if fq else np.nan
            fL, refit = f, False
            if fq and max_phase_drift_deg is not None and abs(drift) > max_phase_drift_deg:
                if refit_freq:
                    fL, refit = float(fq["f_meas"]), True
                else:
                    flags.append(f"phase drift {drift:+.0f} deg (f_meas / f_cmd - 1 = {fq['rel']:+.2e})")
            omL = 2 * np.pi * fL
            # ---- global lock-in (at fL: the commanded f, or the measured one after a refit)
            G, tau_h, gd_h = _gm_complex_modulus(t[w], tau[w], gdot[w], fL)
            if not np.isfinite(G.real):
                print(f"  ! {e.date} {e.time}: lock-in failed: skipped")
                continue
            h3, _ = _gm_lockin(t[w], tau[w], fL, harmonics=(1, 3))
            # ---- quality of the two phasors: SNR, R^2, distortion of the motion; lock-in errors of G', G'', tan(delta)
            qt, qg = _gm_phasor_stats(t[w], tau[w], fL), _gm_phasor_stats(t[w], gdot[w], fL)
            if qt is None or qg is None:
                flags.append("phasor statistics failed")
                nz_Gp = nz_Gpp = nz_td = np.nan
            else:
                if qt["snr"] < min_snr:
                    flags.append(f"low SNR tau ({qt['snr']:.1f} < {min_snr:g})")
                if qg["snr"] < min_snr:
                    flags.append(f"low SNR gamma_dot ({qg['snr']:.1f} < {min_snr:g})")
                if min_r2_gdot is not None and qg["r2"] < min_r2_gdot:
                    flags.append(f"motion not sinusoidal (R2 {qg['r2']:.3f} < {min_r2_gdot:g})")
                if qg["a31"] > nl_threshold:
                    flags.append(f"motion distorted (gamma_dot A3/A1 {qg['a31']:.3f})")
                rel_amp, dphi = float(np.hypot(1 / qt["snr"], 1 / qg["snr"])), float(np.hypot(qt["dphi"], qg["dphi"]))
                dl = np.angle(G)
                nz_Gp = abs(G) * float(np.hypot(rel_amp * np.cos(dl), dphi * np.sin(dl)))
                nz_Gpp = abs(G) * float(np.hypot(rel_amp * np.sin(dl), dphi * np.cos(dl)))
                nz_td = dphi / np.cos(dl) ** 2 if np.cos(dl) != 0 else np.inf
            a31 = abs(h3[3]) / abs(h3[1]) if h3 and abs(h3[1]) > 0 else np.nan
            # ---- cycle by cycle (statistical error)
            Gc, tdc, g0c = [], [], []
            for k in range(n_cyc):
                mc = w & (t >= t0 + k / f) & (t < t0 + (k + 1) / f)
                if mc.sum() < min_samples_per_cycle:
                    continue
                gk, _, gdk = _gm_complex_modulus(t[mc], tau[mc], gdot[mc], fL)
                if np.isfinite(gk.real):
                    Gc.append(gk)
                    tdc.append(gk.imag / gk.real if gk.real != 0 else np.nan)
                    g0c.append(abs(gdk) / omL)
            Gc = np.array(Gc)
            se = lambda x: float(np.nanstd(x, ddof=1) / np.sqrt(np.isfinite(x).sum())) if np.isfinite(x).sum() > 2 else np.nan
            st_Gp, st_Gpp = (se(Gc.real), se(Gc.imag)) if len(Gc) else (np.nan, np.nan)
            st_td, st_g0 = se(np.array(tdc)), se(np.array(g0c))
            # ---- bootstrap of the reference fit (systematic, same for every cycle)
            bt_Gp = bt_Gpp = bt_td = 0.0
            if boot is not None:
                Xt, _ = _di_design(W_s, dW, fit["om0"], fit["terms"], fit["tau"], _di_dt(t))
                Gb = []
                for row in boot:
                    tau_b = k_I2T * (I - Xt @ row) / A
                    Gb.append(_gm_complex_modulus(t[w], tau_b[w], gdot[w], fL)[0])
                Gb = np.array(Gb)
                bt_Gp, bt_Gpp = float(np.nanstd(Gb.real, ddof=1)), float(np.nanstd(Gb.imag, ddof=1))
                bt_td = float(np.nanstd(Gb.imag / Gb.real, ddof=1))
            # ---- leftover of the reference fit (grey band of PLOT 4), taken as if ALL of it were a sine at f with an unknown phase
            bd_G = 0.0
            if band_err and fit is not None and abs(gd_h) > 0:
                gb = _di_ref_band(tr, Wr, Ir - fit["predict"](Wr_s, dWr, fit["dt"]), f, t0, dur_r)
                if gb is not None:
                    bd_G = float(abs(k_I2T) * np.sqrt(2) * gb["rms"] / A * omL / abs(gd_h))
            # ---- scale errors
            rel_k = 0.0
            if use_band:
                rel_k = float(np.hypot(RHEO_GEOM_UNC_CM / R, np.nan_to_num(sb["unc_mm"]) / sb["mm"]))
            elif R:
                rel_k = RHEO_GEOM_UNC_CM / R                 # rough: the gap models also depend on R
            rel_G = float(np.sqrt(rel_torque ** 2 + (dA / A) ** 2 + rel_k ** 2))
            v_t, dv_t = s.attrs.get("adc_vref"), s.attrs.get("adc_vref_unc") or 0.0
            rel_v = dv_t / v_t if v_t else 0.0
            Gp, Gpp = G.real, G.imag
            g0 = abs(gd_h) / omL
            nz = lambda st_, lk_: float(np.nanmax([st_, lk_])) if np.isfinite([st_, lk_]).any() else np.nan   # noise part, never added twice
            nGp, nGpp, ntd = nz(st_Gp, nz_Gp), nz(st_Gpp, nz_Gpp), nz(st_td, nz_td)
            tau0 = abs(tau_h)
            tand = Gpp / Gp if Gp != 0 else np.nan
            row = dict(date=e.date, time=e.time, station=e.station, medium=e.medium, phi_s=(e.phi or {}).get("phi_s"),
                       phi_s_unc=(e.phi or {}).get("phi_s_unc"), freq_hz=f, amp_rpm=e.amp_rpm, mean_rpm=e.mean_rpm, pwm_steps=steps,
                       n_cycles=len(Gc), t_window_s=(t0, t1), gamma0=g0,
                       gamma0_unc=float(np.hypot(np.nan_to_num(st_g0), g0 * np.hypot(rel_k, rel_v))),
                       tau0_Pa=tau0, tau0_unc_Pa=tau0 * float(np.hypot(rel_torque, dA / A)),
                       Gp_Pa=Gp, Gpp_Pa=Gpp, Gp_stat=st_Gp, Gpp_stat=st_Gpp, Gp_fit=bt_Gp, Gpp_fit=bt_Gpp,
                       Gp_scale=abs(Gp) * rel_G, Gpp_scale=abs(Gpp) * rel_G,
                       Gp_lockin=nz_Gp, Gpp_lockin=nz_Gpp, tand_lockin=nz_td,
                       Gp_unc=float(np.sqrt(np.nan_to_num(nGp) ** 2 + bt_Gp ** 2 + bd_G ** 2 + (Gp * rel_G) ** 2)),
                       Gpp_unc=float(np.sqrt(np.nan_to_num(nGpp) ** 2 + bt_Gpp ** 2 + bd_G ** 2 + (Gpp * rel_G) ** 2)),
                       tand=tand, tand_unc=float(np.sqrt(np.nan_to_num(ntd) ** 2 + bt_td ** 2 + (bd_G / Gp) ** 2 * (1 + tand ** 2))) if Gp != 0 else np.nan,
                       G_band=bd_G,
                       phase_deg=float(np.degrees(np.angle(G))), Gstar_Pa=abs(G), eta_star_Pa_s=abs(G) / omL,
                       f_fit_hz=fL, freq_refit=refit, phase_drift_deg=drift,
                       f_meas_rel=fq["rel"] if fq else np.nan, cycle_phase_scatter_deg=fq["scatter_deg"] if fq else np.nan,
                       snr_tau=qt["snr"] if qt else np.nan, snr_gdot=qg["snr"] if qg else np.nan,
                       r2_tau=qt["r2"] if qt else np.nan, r2_gdot=qg["r2"] if qg else np.nan,
                       gdot_A3_over_A1=qg["a31"] if qg else np.nan,
                       phase_unc_deg=float(np.degrees(np.hypot(qt["dphi"], qg["dphi"]))) if (qt and qg) else np.nan,
                       flags=" | ".join(flags) or None, flagged=bool(flags),
                       tau_A3_over_A1=a31, nonlinear=bool(np.isfinite(a31) and a31 > nl_threshold),
                       strain_factor=k_rate, vane_A_m3=A, bottom_term=cb, rel_scale_unc=rel_G, adc_vref=v_t,
                       ref=None if ref is None else f"{ref.ref_type} {ref.date} {ref.time}")
            if use_band:
                row.update(shearband_option=shearband_option, band_mm=sb["mm"], band_unc_mm=sb["unc_mm"], band_source=sb["source"], band_n=sb["n"],
                           band_note=sb["note"], strain_radius_cm=R,
                           piv_warnings=" | ".join((getattr(e, "piv", None) or {}).get("warnings") or []) or None)
            if fit is not None:
                row.update({f"fit_{k_}": v_ for k_, v_ in fit["params"].items()}, fit_Omega0=fit["Omega0"], fit_lag_ms=1e3 * fit["tau"], fit_rms_A=fit["rms"])
                J = fit["params"].get("J")
                if J is not None:                            # size of the inertia correction, in stress units, vs the result
                    row["inertia_tau_Pa"] = k_I2T * J * omL * abs(_gm_lockin(t[w], W[w], fL)[0][1]) / A
            if check_ref and fit is not None:                # the reference minus its own fit: should give ~0
                wr2 = (tr >= t0) & (tr < t0 + int(np.floor(f * (dur_r - t0))) / f)
                tau_r = k_I2T * (Ir - fit["predict"](Wr_s, dWr, fit["dt"])) / A
                Gr = _gm_complex_modulus(tr[wr2], tau_r[wr2], k_rate * Wr[wr2], fL)[0]
                row["ref_check_ratio"] = abs(Gr) / abs(G) if abs(G) > 0 else np.nan
                row["ref_check_phase_deg"] = float(np.degrees(np.angle(Gr)))
            rows.append(row)
            groups.setdefault(str(getattr(e, figure_by, None)) if figure_by else "all", []).append(len(rows) - 1)
            print(f"  {e.date} {e.time} f {f:g} Hz, amp {e.amp_rpm:g} rpm ({steps:.0f} PWM steps), {len(Gc)} cycles | "
                  f"gamma0 {_pm(g0, row['gamma0_unc'])} | tau0 {_pm(tau0, row['tau0_unc_Pa'])} Pa | "
                  f"G' {_pm(Gp, row['Gp_unc'])} Pa | G'' {_pm(Gpp, row['Gpp_unc'])} Pa | tan d {_pm(tand, row['tand_unc'])} | "
                  f"A3/A1 {a31:.3f}" + (" NONLINEAR" if row["nonlinear"] else "")
                  + (f" | inertia tau {row['inertia_tau_Pa']:.3g} Pa" if "inertia_tau_Pa" in row else "")
                  + (f" | current lag {row['fit_lag_ms']:.1f} ms, band error on G {bd_G:.3g} Pa" if fit is not None else "")
                  + (f" | ref check {row['ref_check_ratio']:.2f} x |G*|, {row['ref_check_phase_deg']:+.0f} deg" if "ref_check_ratio" in row else "")
                  + (f"\n      delta = {_pm(sb['mm'], sb['unc_mm'])} mm [{SHEARBAND_SOURCE[sb['source']]}{': ' + sb['note'] if sb['note'] else ''}]"
                     f", R = {R:g} cm, R / delta = {k_rate:.3g}" if use_band else "")
                  + f"\n      fit quality: SNR tau {row['snr_tau']:.0f}, gamma_dot {row['snr_gdot']:.0f} | R2 gamma_dot {row['r2_gdot']:.3f}, "
                    f"tau {row['r2_tau']:.3f} | phase unc {row['phase_unc_deg']:.1f} deg | phase drift {drift:+.1f} deg"
                  + (f" -> REFIT at {fL:.5g} Hz (f_cmd {f:g})" if refit else "")
                  + (f"\n      ! FLAGGED: {row['flags']}" if flags else ""))
    T = pd.DataFrame(rows)
    figs = []
    if T.empty:
        print("[moduli] nothing to plot")
        return figs, T
    print("  errors: stat = scatter over cycles, fit = bootstrap of the reference fit, band = leftover of that fit, scale = torque constant + efficiency + vane "
          f"area + strain factor ({100 * T['rel_scale_unc'].median():.0f} %: moves G' and G'' together, cancels in tan delta)")
    # ---------------- figures
    if use_band:
        for src, g in T.groupby("band_source", sort=False):
            if src != "test" and shearband_option != "fixed":
                print(f"  ! delta = {SHEARBAND_SOURCE[src]} for {len(g)} test(s): " + ", ".join(f"{d} {t_}" for d, t_ in zip(g["date"], g["time"])))
        bad = T[T["piv_warnings"].notna() & T["band_source"].isin(["test", "lower bound"])] if shearband_option != "fixed" else T.iloc[:0]
        for r in bad.itertuples():
            print(f"  ! PIV of {r.date} {r.time}: {r.piv_warnings}")
    cols = (("Gp_Pa", "Gp_unc", r"$G'$ (Pa)"), ("Gpp_Pa", "Gpp_unc", r"$G''$ (Pa)"), ("tand", "tand_unc", r"$\tan\delta = G''/G'$"))
    if show_delta:
        cols += (("band_mm", "band_unc_mm", SHEARBAND_LABEL[shearband_option] + " (mm)"),)
    from matplotlib.colors import LogNorm, Normalize
    from matplotlib.cm import ScalarMappable
    nfl = int(T["flagged"].sum())
    if nfl:
        print(f"  {nfl} test(s) FLAGGED (fit quality): " + ", ".join(f"{d} {t_}" for d, t_ in zip(T.loc[T['flagged'], 'date'], T.loc[T['flagged'], 'time']))
              + (" -> left out of the figures (GM_DROP_FLAGGED)" if drop_flagged else " -> drawn with a black x"))
    for gkey, idx in groups.items():
        D = T.iloc[idx]
        if drop_flagged:
            D = D[~D["flagged"]]
            if D.empty:
                continue
        fig, axs = plt.subplots(2, len(cols), figsize=(16 / 3 * len(cols), 9), layout="constrained")
        for r_, (xc, xu, xlab, xk, cc, clab, cm_) in enumerate(
                (("gamma0", "gamma0_unc", r"$\gamma_0$ (strain amplitude)", "gamma", "freq_hz", r"$f$ (Hz)", cmap_freq),
                 ("freq_hz", None, r"$f$ (Hz)", "freq", "gamma0", r"$\gamma_0$", cmap_gamma))):
            cv = D[cc].to_numpy(float)
            lognorm = logx.get("freq" if cc == "freq_hz" else "gamma") and np.all(cv > 0) and cv.max() > cv.min()
            norm = (LogNorm if lognorm else Normalize)(vmin=cv.min(), vmax=cv.max() if cv.max() > cv.min() else cv.min() + 1)
            colours = plt.get_cmap(cm_)(norm(cv))
            for c_, (yc, yu, ylab) in enumerate(cols):
                a = axs[r_, c_]
                x, y = D[xc].to_numpy(float), D[yc].to_numpy(float)
                ex = D[xu].to_numpy(float) if xu else None
                ey = D[yu].to_numpy(float)
                neg = y < 0
                log_c = logy and c_ < 3                       # delta (4th column): linear axis
                yp = np.abs(y) if log_c else y
                nl = D["nonlinear"].to_numpy(bool)
                fl = D["flagged"].to_numpy(bool)
                for i in range(len(D)):
                    a.errorbar(x[i], yp[i], xerr=None if ex is None else ex[i], yerr=ey[i], fmt="none", ecolor=colours[i],
                               elinewidth=0.8, capsize=2, alpha=0.7, zorder=1)
                    a.scatter(x[i], yp[i], marker="v" if (log_c and neg[i]) else "o", s=38, zorder=3, linewidths=1.2,
                              facecolors="none" if nl[i] else colours[i], edgecolors=colours[i])
                    if use_band and D["band_source"].iloc[i] in BAND_RING and shearband_option != "fixed":
                        mk, ec = BAND_RING[D["band_source"].iloc[i]]
                        a.scatter(x[i], yp[i], marker=mk, s=130, facecolors="none", edgecolors=ec, linewidths=1.2, zorder=2)
                    if fl[i]:
                        a.scatter(x[i], yp[i], marker="x", s=55, color="k", linewidths=1.3, zorder=4)
                if logx.get(xk):
                    a.set_xscale("log")
                    a.xaxis.set_minor_formatter(plt.NullFormatter())   # no overlapping minor labels (few decades)
                if log_c:
                    a.set_yscale("log")
                elif c_ == 3:
                    a.set_ylim(bottom=0)
                elif c_ < 2:
                    a.axhline(0, color="0.3", lw=0.7, ls=":")
                if c_ == 2:
                    a.axhline(1, color="0.3", lw=0.8, ls=":")             # G'' = G'
                a.set_xlabel(xlab)
                a.set_ylabel(_abs_label(ylab) if log_c else ylab)
                a.grid(True, which="both", alpha=0.3)
            fig.colorbar(ScalarMappable(norm=norm, cmap=cm_), ax=axs[r_, :].tolist(), label=clab, pad=0.01)
        h = [plt.Line2D([], [], ls="none", marker="o", mfc="0.4", mec="0.4", label=rf"$A_3/A_1$ of $\tau$ $\leq$ {nl_threshold:g}"),
             plt.Line2D([], [], ls="none", marker="o", mfc="none", mec="0.4",
                        label=rf"$A_3/A_1 >$ {nl_threshold:g}: first-harmonic (LAOS) modulus")]
        if logy and (D[[c for c, _, _ in cols[:3]]].to_numpy(float) < 0).any():
            h.append(plt.Line2D([], [], ls="none", marker="v", mfc="0.4", mec="0.4", label=r"negative value ($|\cdot|$ drawn)"))
        if D["flagged"].any():
            h.append(plt.Line2D([], [], ls="none", marker="x", color="k", label="flagged fit (see the table: flags)"))
        if use_band and shearband_option != "fixed":
            for src, (mk, ec) in BAND_RING.items():
                g = D[D["band_source"] == src]
                if len(g):
                    val = (", ".join(f"{d[5:]}: {_pm(m_, u_)} mm (n = {n_})" for d, m_, u_, n_ in
                                     g[["date", "band_mm", "band_unc_mm", "band_n"]].drop_duplicates("date").itertuples(index=False))
                           if src == "day median" else f"{_pm(g['band_mm'].iloc[0], g['band_unc_mm'].iloc[0])} mm" if src == "fixed" else "")
                    lab = {"day median": "no shear band for this test: DAY MEDIAN, ", "fixed": "no shear band that day: value set by hand, ",
                           "lower bound": "width is a lower bound"}[src]
                    h.append(plt.Line2D([], [], ls="none", marker=mk, ms=11, mfc="none", mec=ec, label=lab + val))
        h.append(plt.Line2D([], [], color="0.3", ls=":", label=r"$\tan\delta = 1$"))
        outside_legend(fig, h)
        tests_g = [e for e in tests if any((e.date, e.time) == (d, tm) for d, tm in zip(D["date"], D["time"]))]
        name = "_".join([prefix, "Gp-Gpp-tand_vs_gamma0-and-f", _sel_tag(tests_g) if tests_g else gkey,
                         f"ref-{ref_mode.replace('_ref', '')}" if method != "none" else "noref", method, tag_model,
                         "loglog" if logy else "lin", "vrefeff" if USE_EFFECTIVE_ADC else "vrefgen"])
        save_figure(fig, name, save, pdf=save_pdf)
        if save_csv and save:
            try:
                d = Path(FIGURES_FOLDER) / "tables_csv"
                d.mkdir(parents=True, exist_ok=True)
                D.to_csv(d / f"{file_safe(name)}.csv", index=False, encoding="utf-8-sig")
                print(f"  table saved: {file_safe(name)}.csv in {d}")
            except OSError as exc:
                print(f"  could not save the table ({exc})")
        figs.append(fig)
        if not show:
            plt.close(fig)
    if show and figs:
        plt.show()
    return figs, T