"""
CASCADES26_plots_v12.py -- every plot of the CASCADES26 Chipiron tests, from the expedition SAVED by CASCADES26_load_v10.py
(no loading, no matching here: run the loader once, then plot as often as you like).

THIS FILE = SETTINGS + CALLS ONLY. All the functions are in CASCADES26_plotlib_v6.py (imported as cp, same folder as this file).
    Every cell starts with its own settings, then cp.apply_settings(globals()) copies the settings into the library, then the calls.
    Run the cells in order: SETUP, LOAD SAVED EXPEDITION, ADC REFERENCE + OMEGA ZERO, then any PLOT cell.
    After editing CASCADES26_plotlib_v6.py: importlib.reload(cp) (or restart the kernel) and re-run SETUP + LOAD.

HOW IT WORKS
    1. CASCADES26_load_v10.py (LOAD -> PHI + PRINT -> SAVE cells) writes <chipiron folder>/expedition_cache/expedition_latest.pkl.
    2. Here, the cell LOAD SAVED EXPEDITION reads the definitions of the loader (down to its "RUN CELLS" line: nothing is loaded or
       matched again) and the saved file -> E, the same ExperimentSet as in the loader (reference pool, phi, temperature, videos, issues).
       The usb data are still read lazily from ROOT_FOLDER when a plot needs them (the data folder must be reachable).
    3. Run the PLOT cells you want. Every PLOT section has its OWN settings at its top: selection of the tests, conversions and
       models, log axes, saving. Figures have no title and are saved twice: FIGURES_FOLDER/figures_png/<name>.png and
       FIGURES_FOLDER/figures_pdf/<name>.pdf, <name> = what vs what, which tests, reference subtracted, lin/log, model (never
       overwritten).
    Settings of the loading / matching (paths, references, phi, temperature, Exceptions.xlsx...) are in the loader; the ones here
    are only used by the plots and the rheology conversion. Exceptions.xlsx is re-read every time this script starts.

====================================================================================================================================
RHEOLOGY CONVERSION (current -> torque -> stress, motor speed -> blade speed -> shear rate), see rheo_series()
====================================================================================================================================
    Drive (Maxon product list): EC-i 52 motor (574741), GP 52 C planetary gearhead 1183/18 = 65.72:1 (223091), ESCON 70/10 then 50/10.
    ESCON AnOUT1 = actual speed averaged (MOTOR shaft, rpm), AnOUT2 = actual current averaged (A), converted by the .edc.
    SPEED      blade speed  Omega = 2 pi / 60 * n_motor / GEAR_RATIO                                  [rad/s]
    TORQUE     on the blade shaft  Gamma = GEAR_EFFICIENCY * GEAR_RATIO * MOTOR_KM * (I - I_ref)       [N m]
               MOTOR_KM = 48.1 mNm/A (torque constant), GEAR_EFFICIENCY = 0.75 is the gearhead MAXIMUM efficiency: the real one is
               lower at small loads -> calibrate it if possible. I_ref = current of the matched reference test (RHEO_SUBTRACT_REF, e.g.
               the empty-motor test with the same input) interpolated on the same time axis: removes motor / gear / bearing friction.
    GEOMETRY   from the metadata txt (GEOMETRY_OVERRIDES wins), heights from the tank floor (tank 30 x 30 cm, 35.5 cm high):
                   L_immersed = blade height - emergence,  z_tip = total height - L_immersed (height of the blade tip),
                   L_frazil = total height - max(water height, z_tip) (blade length IN FRAZIL: the only part that shears the sample),
                   L_water = max(0, water height - z_tip),  blade_tip_in = "frazil" if z_tip >= water height else "water".
    STRESS (CONVERT_I2STRESS, yield-stress convention): vane (4 blades) = cylinder of radius R with a UNIFORM stress tau on it:
                   Gamma = tau * (2 pi R^2 L_frazil + c_bottom * (2/3) pi R^3)      ->  tau = Gamma / A_vane          [Pa]
               side term + bottom term (disc at the blade tip), NO top term (the top of the blades is in the air). c_bottom = 1 if the
               tip is in frazil, 0 if in the bottom water (RHEO_BOTTOM_TERM = "auto" | True | False).
    FRICTION (CONVERT_I2FRICTION, granular convention of Wierzchalek, Gauthier & Darbois Texier, arXiv:2506.11762, Eqs. 2-3, after
               Daniel et al. 2008): the stress on the cylinder is mu * K * P(z), with P the granular pressure, increasing along the blade.
                   Gamma = mu * [ 2 pi R^2 K * integral(P dz over L_frazil) + c_bottom * (2/3) pi R^3 * P(z_tip) ]   ->  mu = Gamma / D
               (paper, vane fully buried, depth h, P = rho_g g z: Gamma_side = K pi R^2 mu rho_g g (H + h)^2, Gamma_bot = (2 pi/3) R^3 mu
               rho_g g (H + h); here the blades come out of the sample, so the sheared column starts at the free surface, h = 0).
               Pressure profile RHEO_PRESSURE_PROFILE:
                 "buoyant"     floating frazil on its water layer: the ice is lighter than the water, the grains are pushed UP and the
                               contact pressure grows from 0 at the frazil / water interface to the surface, P = rho_eff g (z - h_water),
                               rho_eff = phi_s (rho_water - rho_ice) ~ 40 kg/m3 for phi_s = 0.4 (freeboard neglected);
                 "hydrostatic" dense grains (paper): P = rho_eff g (depth below the surface), rho_eff = phi_s rho_ice.
               phi_s = headline phi of the test (no phi -> no friction). K = RHEO_JANSSEN_K = 1 +/- 0.5 (paper).
    SHEAR RATE RHEO_SHEAR_RATE_MODEL:
                 "couette"     Newtonian, vane in a cylinder of radius R_t: gamma_dot = 2 Omega / (1 - (R/R_t)^2); the square 30 x 30 cm
                               tank is replaced by its inscribed cylinder, R_t = 15 cm (R = 10 cm -> gamma_dot = 3.6 Omega).
                 "wide_gap"    Newtonian, infinite medium: gamma_dot = 2 Omega (shear-thinning, index n: 2 Omega / n).
                 "shear_band"  granular (paper): the sample is sheared in a band of width delta at the vane edge, gamma_dot = R Omega / delta
                               (RHEO_SHEAR_BAND_CM, e.g. from the surface videos; paper: delta ~ 16 grain diameters).
               Inertial number (granular): I = gamma_dot d / sqrt(P_mid / rho_ice), P_mid = pressure at mid sheared length, d = grain size.
    ANGLE      theta = integral of Omega dt [deg]. Paper: the torque reaches its stationary value only after theta ~ 50 deg (peak at ~10 deg).
               Small-amplitude sines (blade amplitude of a few degrees) never leave this transient: they probe the solid-like response.
    UNCERTAINTIES torque: relative RHEO_KM_REL_UNC (+) RHEO_EFFICIENCY_REL_UNC; stress: + geometry (RHEO_GEOM_UNC_CM on R and L);
               friction: + K (RHEO_JANSSEN_K_UNC) + phi_s uncertainty + geometry.
    The plots use the booleans CONVERT_SPEED_TO_BLADE, CONVERT_OMEGA2SHEAR_RATE, CONVERT_I2TORQUE, CONVERT_I2STRESS, CONVERT_I2FRICTION:
    the generic columns "rate" and "load" of rheo_series() / rheo_table() hold the converted quantity (load: friction > stress > torque
    > current, the first one switched on), or the raw one (motor rpm, current in A).

DEPENDENCIES  CASCADES26_plotlib_v6.py, CASCADES26_load_v10.py (+ what it needs: chipiron_helpers_v4.py, escon_edc_v3.py, chipiron_decode_v4.py) in
              LOADER_FILE's folder, numpy, pandas, matplotlib.
"""

#%% SETUP: settings, library, loader (run first) ====================================================================================
import sys
from pathlib import Path

try:
    _HERE = Path(__file__).resolve().parent
except NameError:                                    # Spyder / VS Code interactive cell: no __file__
    _HERE = Path.cwd()

# ##################################################################################################################################
#                                                USER CONFIGURATION (plots only)
# ##################################################################################################################################

# ======================= 0. LOADER AND SAVED EXPEDITION ============================================================================
LOADER_FILE = _HERE / "CASCADES26_load_v10.py"   # the loading / matching script (its definitions are read, its cells are not run)
CACHE_FILE = Path(r"C:\Users\Gulliver\Desktop\matilde\CASCADES26\git_clone_turbotice_icewave\icewave\icewave\chipiron\Phonefleet_data\expedition_latest.pkl")                                 # None = <CACHE_FOLDER of the loader>/expedition_latest.pkl, or a dated .pkl

# ======================= 1. PATHS (every file / folder read or written) ==========================================================
TEMP_FIG_FOLDER = None                               # speed + temperature figures (None = <chipiron folder>/figs_speed_temperature)
RHEO_FIG_FOLDER = None                               # rheology plots (None = <chipiron folder>/figs_rheology)
RAMP_OUT_FOLDER = None                               # debug ramp plot (None = <chipiron folder>/figs_ramp_debug)
FIGURES_FOLDER = Path(r"C:\Users\Gulliver\Desktop\matilde\CASCADES26\git_clone_turbotice_icewave\icewave\icewave\chipiron\Phonefleet_data\2026-11-15\figures")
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
ADC_FALLBACK_IF_NOT_FOLLOWING = True   # True: a test where the motor did NOT follow the command (loader v7 ADC CHECK,
                                  # e.adc_motor_follows False) is decoded with e.adc_vref_fallback = Vref of the CLOSEST RELIABLE test
                                  # of the same day, ONLY IF it has no good value of its own (the zero at rest does not need the motor
                                  # to follow, so it is kept). False: loader's effective value.
                                  # Applied in the cell ADC REFERENCE + OMEGA ZERO (re-run it after changing this).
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

if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))
import CASCADES26_plotlib_v6 as cp                  # all the functions (see its docstring)
cp.apply_settings(globals())
LOADER = cp.init(LOADER_FILE)                        # the loader's definitions (nothing is loaded or matched)
from cascades26_loader import between               # for the selections below, e.g. RAW_EXTRA = dict(amp_rpm=between(450, 550))


# %% LOAD SAVED EXPEDITION ===========================================================================================================
# E = the ExperimentSet saved by the loader (no reloading / matching). Re-run this cell after a new SAVE in the loader.
cp.apply_settings(globals())
E, E_INFO = cp.load_saved_expedition()


# %% ADC REFERENCE + OMEGA ZERO (run after LOAD SAVED EXPEDITION, before the plots) ================================================
# The speed is decoded from ADC counts c:  n_motor = (c * Vref / FS - V0) / k   (FS = 1023, V0 / k = AO1 offset / scaling of the .edc).
# * ADC reference (USE_EFFECTIVE_ADC): True -> each test (and its reference) is decoded with ITS effective reference, found by the
#   loader's ADC CHECK (e.adc_vref_eff +/- e.adc_vref_eff_unc); a test without one keeps the general DBG_ADC_VREF_VALID.
#   False -> DBG_ADC_VREF_VALID (+/- DBG_ADC_VREF_UNC) for every test, as before.
# * Speed zero (ZERO_OMEGA): True -> n_motor -= the speed decoded at the test's TRUE 0 rpm, i.e. its ADC count e.omega_zero_count
#   (reversal of a sine where resolved, else the rest before the first command), decoded with the same reference. Without a loader
#   zero (old pickle), the mean speed at rest (t < -OMEGA_REST_MARGIN_S) is used. False -> speed as decoded.
# * Uncertainty of Omega (OMEGA_ADC_UNC): from dn/dVref:
#       zeroed:      dn = |n| dVref / Vref  (+) zero uncertainty (e.omega_zero_unc_rpm, or OMEGA_REST_ZERO_UNC_RPM)     (+) = quadrature
#       not zeroed:  dn = |n + V0 / k| dVref / Vref   (the zero moves too: large, e.g. ~ 1800 rpm x 0.03 / 4.7 = 12 rpm at 0 rpm with the
#                    1800 rpm .edc)
#   -> columns motor_rpm_unc, blade_rpm_unc, omega_rad_s_unc, shear_rate_1_s_unc of rheo_series (the error bands of the plots).
#   It does NOT include the scatter of the speed signal itself.
OMEGA_REST_MARGIN_S = 0.5         # fallback zero: rest = t < -this before the first command
OMEGA_REST_ZERO_UNC_RPM = 3.0     # fallback zero uncertainty [rpm motor] (rest vs true zero, 15/11: within +-3 rpm)
# * Motor not following (ADC_FALLBACK_IF_NOT_FOLLOWING, section 3): the loader flags the tests whose speed did not follow the command
#   (lag, distorted speed, top level not reached, current at the limit, gain above the zero estimate) and stores for them the Vref of
#   the closest reliable test of the same day (e.adc_vref_fallback +/- e.adc_vref_fallback_unc, grown by the assumed drift per hour).
#   True -> that value replaces e.adc_vref_eff for the flagged tests that have NO good value of their own (source "FALLBACK ..." in the
#   summary below). A flagged test with its own zero estimate (loader source "test (zero_rest...)") keeps it: only the gain estimate needs
#   the motor to follow, and the loader has already dropped it. The loader's value is kept in e._adc_eff_loader.


def apply_adc_fallback(exps, use):
    """Put back the loader's effective Vref of every test, then (use = True) replace it by the stored same-day fallback for the tests
    flagged 'motor not following'. Returns the flagged tests."""
    pool = sorted({id(x): x for x in (getattr(exps, "ref_pool", None) or exps)}.values(), key=lambda x: (x.date, x.time))
    flagged = []
    def own_zero(x):                                                   # the loader's value is the test's own, from its zero only
        src = str(x._adc_eff_loader[2])
        return src.startswith("test (") and "zero" in src and "gain" not in src
    for e in pool:
        if not hasattr(e, "_adc_eff_loader"):
            e._adc_eff_loader = (getattr(e, "adc_vref_eff", None), getattr(e, "adc_vref_eff_unc", None), getattr(e, "adc_vref_source", None))
        e.adc_vref_eff, e.adc_vref_eff_unc, e.adc_vref_source = e._adc_eff_loader
        if getattr(e, "adc_motor_follows", None) is not False:
            continue
        flagged.append(e)
        fb = getattr(e, "adc_vref_fallback", None)
        if own_zero(e):                                                # its own zero is valid whatever the motor did
            continue
        if use and fb is not None and fb == fb:                        # fb == fb: not NaN
            e.adc_vref_eff, e.adc_vref_eff_unc = float(fb), float(e.adc_vref_fallback_unc or 0.0)
            e.adc_vref_source = f"FALLBACK, motor not following: {e.adc_vref_fallback_source}"
    if not any(hasattr(e, "adc_motor_follows") and e.adc_motor_follows is not None for e in pool):
        print("[adc fallback] no test has a follow check: pickle saved by a loader < v7 (re-run its LOAD + ADC CHECK + SAVE)")
    print(f"[adc fallback] {len(flagged)} test(s) flagged 'motor not following'"
          + (", own zero kept, else closest reliable Vref of the day:" if use else ", loader's effective Vref kept (switch off):"))
    for e in flagged:
        fb = getattr(e, "adc_vref_fallback", None)
        old = e._adc_eff_loader
        print(f"  {e.date} {e.time} {e.test_type or '?':<8} loader {old[0] if old[0] is None else f'{old[0]:.3f}'} V [{old[2]}] | fallback "
              + (f"{fb:.3f} +/- {e.adc_vref_fallback_unc:.3f} V [{e.adc_vref_fallback_source}]" if fb is not None
                 else f"none ({getattr(e, 'adc_vref_fallback_source', None)}): loader's value kept")
              + ("  <- own zero kept" if own_zero(e) else "  <- fallback used" if use and fb is not None else ""))
    return flagged


cp.apply_settings(globals())
ADC_NOT_FOLLOWING = apply_adc_fallback(E, ADC_FALLBACK_IF_NOT_FOLLOWING)
cp.adc_summary(E)


# %% PLOT 0 - GRAIN SIZE (and sampling height) OF THE SAMPLES MATCHED TO THE TESTS vs station =======================================
# Value attached to the tests by the loader (e.ice_char, filled stars, error bar = uncertainty of the summary csv), number of tests next
# to it; open grey circles = the other samples of the same station (not used), as in plot_ice_characterization, to compare.
GS_COLS = ("grain_flocs", "grain_crystals")          # panels: grain_flocs | grain_crystals | crystal_intercept | sampling_height
GS_SHOW_OTHER_SAMPLES = True                         # re-reads the summaries (ICE_CHAR_ROOT of the loader)
GS_PLOT_HEIGHT = True                                # second figure: sampling height vs station
GS_SAVE = True
cp.apply_settings(globals())
GS_FIG = cp.plot_ice_vs_station(E, cols=GS_COLS, show_other_samples=GS_SHOW_OTHER_SAMPLES, save=GS_SAVE)
if GS_PLOT_HEIGHT:
    GS_FIG_H = cp.plot_ice_vs_station(E, cols=("sampling_height",), show_other_samples=GS_SHOW_OTHER_SAMPLES, save=GS_SAVE)
print(cp.ice_matched_table(E).drop(columns="days").to_string(index=False))


# %% PLOT 1 - TEST SHEETS: one figure per test (or per up / down pair) with ALL its signals and ALL its metadata (saved, not shown) ===
# Rows: 1 I(t) | 2 Omega(t) + input (dashed) | 3 T(t) if a temperature file is matched | 4 I - I_ref vs Omega | 5 spectra of I and Omega
# (Welch, sines and sweeps only) | 6 text: station / day / medium, blades, heights, phi, grain size, sampling height, references,
# temperature, acquisition, issues.
# UP / DOWN (sweeps, ramps, steps only): a branch is 'up' when its INPUT increases (|speed|, or the amplitude of a sweep), 'down' when
# it decreases. Up = red, down = blue, on the SAME figure:
#   - an up test and the down test of the same protocol on the same sample (same day, station, type, parameters) share one sheet;
#   - a test whose input makes several cycles (e.g. ramp up 90 s / plateau / down 90 s, then 60 s, then 30 s) -> ONE SHEET PER CYCLE;
#   - inside a cycle, the input going up then down is split at the top (the top plateau ends the up branch and starts the down one);
#   - down branches are drawn against REVERSED time (t_end - t): they lie on the up branch, so hysteresis shows directly.
# Sines and holds: one colour, ordinary time (t = 0 at the first motor command).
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
SH_MODEL = dict(GEAR_EFFICIENCY=0.75)   # conversion settings (only used by converted quantities)
SH_MAX_FIGURES = 1000
SH_USE_TEX = USE_TEX
cp.apply_settings(globals())
SH_SEL = cp.select_tests(E, days=SH_DAYS, tests=SH_TESTS, stations=SH_STATIONS, media=SH_MEDIA, test_types=SH_TEST_TYPES, extra=SH_EXTRA,
                         include_references=SH_INCLUDE_REFERENCES, apply_exceptions=SH_APPLY_EXCEPTIONS, usable_only=SH_USABLE_ONLY)
SH_GROUPS = cp.plot_all_test_sheets(SH_SEL, pair_updown=SH_PAIR_UPDOWN, pair_max_gap_h=SH_PAIR_MAX_GAP_H, split_cycles=SH_SPLIT_CYCLES,
                                    max_figures=SH_MAX_FIGURES,
                                    ref_mode=SH_REF, vref=SH_VREF, t_min=SH_T_MIN, post_s=SH_POST_S, fft_seg_periods=SH_FFT_SEG_PERIODS,
                                    fft_detrend=SH_FFT_DETREND, fft_window=SH_FFT_WINDOW, fft_logy=SH_FFT_LOGY, fft_fmax=SH_FFT_FMAX,
                                    noise_source=SH_NOISE_SOURCE, temp_unc_c=SH_TEMP_UNC_C, model=SH_MODEL, use_tex=SH_USE_TEX)


# %% PLOT 2 - RAW SIGNALS OF SEVERAL TESTS ON ONE SHEET: I(t), Omega(t) + input, T(t), spectra of I and Omega =========================
# Same canvas as the PLOT 1 sheets, without the metadata text, and ALL the selected tests on the same figure (colour = RAW_COLOR_BY):
#   row 1  I(t)                 measured current            (band = noise at rest)
#   row 2  Omega(t)             measured blade speed, input dashed in the same colour (band = noise at rest)
#   row 3  T(t)                 Exelog channels: colour = CHANNEL (labelled in the panel), line style = test (only if a file is matched)
#   row 4  |I^|(f), |Omega^|(f) amplitude spectra side by side (Welch, segments of RAW_FFT_SEG_PERIODS periods; sines and sweeps only)
#                               dashed horizontal = noise level of each test, dotted vertical = f_command and its harmonics
# Raw signals: no reference subtracted, no rheology conversion. t = 0 at the first motor command (laptop clock), temperature on the
# same axis. Saved as FIGURES_FOLDER/figures_png (+ figures_pdf).
# ---- WHICH TESTS (None = no restriction; one value or a list)
RAW_DAYS = ["2026-11-15"]
RAW_TESTS = None                  # e.g. [("2026-11-15", "12-35-23")]  (':' accepted in the time)
RAW_STATIONS = None
RAW_TEST_TYPES = None         # e.g. ["sine", "sweep"]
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
RAW_SAVE, RAW_SAVE_PDF, RAW_SHOW = True, False, False
RAW_MAX_FIGURES = 40
RAW_USE_TEX = USE_TEX
cp.apply_settings(globals())
RAW_SEL = cp.select_tests(E, days=RAW_DAYS, tests=RAW_TESTS, stations=RAW_STATIONS, test_types=RAW_TEST_TYPES, extra=RAW_EXTRA,
                          include_references=RAW_INCLUDE_REFERENCES, apply_exceptions=RAW_APPLY_EXCEPTIONS, predicate=RAW_PREDICATE)
cp.print_test_summary(RAW_SEL)
RAW_FIGS = cp.plot_raw_sheet(RAW_SEL, one_figure_per_test=RAW_ONE_FIGURE_PER_TEST, color_by=RAW_COLOR_BY, cmap=RAW_CMAP,
                             speed_col=RAW_SPEED_COL, show_input=RAW_SHOW_INPUT, t_min=RAW_T_MIN, post_s=RAW_POST_S,
                             temp_channels=RAW_TEMP_CHANNELS, temp_colors=RAW_TEMP_COLORS, temp_unc_c=RAW_TEMP_UNC_C, temp_unc_style=RAW_TEMP_UNC_STYLE,
                             noise_source=RAW_NOISE_SOURCE, logx=RAW_LOGX, logy=RAW_LOGY, fft=RAW_FFT, fft_seg_periods=RAW_FFT_SEG_PERIODS,
                             fft_detrend=RAW_FFT_DETREND, fft_window=RAW_FFT_WINDOW, fft_logx=RAW_FFT_LOGX, fft_logy=RAW_FFT_LOGY,
                             fft_fmax=RAW_FFT_FMAX, fft_harmonics=RAW_FFT_HARMONICS, fft_floor=RAW_FFT_FLOOR, peak_label=RAW_PEAK_LABEL,
                             peak_snr=RAW_PEAK_SNR, phi_all=RAW_PHI_ALL, t_fft=RAW_T_FFT, t_fft_channels=RAW_T_FFT_CHANNELS,
                             t_fft_seg_periods=RAW_T_FFT_SEG_PERIODS, t_lockin_sigma=RAW_T_LOCKIN_SIGMA,
                             t_peak_snr=RAW_T_PEAK_SNR, t_detrend_order=RAW_T_DETREND_ORDER,
                             t_peak_fmin=RAW_T_PEAK_FMIN, vref=RAW_VREF, save=RAW_SAVE,
                             save_pdf=RAW_SAVE_PDF, show=RAW_SHOW, max_figures=RAW_MAX_FIGURES, use_tex=RAW_USE_TEX)


# %% PLOT 3 - SINES OF ONE DAY: HARMONIC CONTENT (A_k / A_1) AND MAIN PEAK FREQUENCIES vs input frequency and input amplitude ======
# For every sine test of each day in NL_DAYS, from the same spectra as PLOT 2 (Welch for I and Omega, one Hann FFT for T):
#   figure A  "nonlin"  A_k / A_1 for k in NL_K (A_k = spectrum at k f_cmd, max within 1 bin), I = circles, Omega = squares.
#                       One ROW per k. Left: vs input frequency, colour = input amplitude. Right: vs input amplitude, colour = frequency.
#                       Hollow marker: A_k below NL_HOLLOW_BELOW_FLOOR x the noise floor -> the ratio is an upper bound (noise), not a harmonic.
#   figure B  "peaks"   main peak frequency of I (circle), Omega (square) and of every temperature channel (one marker per channel).
#                       Left: vs input amplitude, colour = frequency. Right: vs input frequency, colour = amplitude (+ y = f, y = 2f).
#                       Hollow marker = WEAK peak (below RAW_PEAK_SNR x floor for I / Omega, RAW_T_PEAK_SNR x floor for T): also
#                       listed in the console. Error bars = +-half a frequency bin.
# Input amplitude = commanded amplitude converted to the BLADE (amp_rpm / GEAR_RATIO x 2 pi / 60, rad/s), or the measured one (NL_AMP_SOURCE).
# Tests with exactly the same input amplitude (or frequency) get the same colour (493 and 500 rpm: 2 colours). Markers only, no lines.
# A table of every number is saved next to the figures (csv). Uses the RAW_* spectrum settings of the PLOT 2 cell (run it, or at least its settings, first).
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
cp.apply_settings(globals())
NL_FIGS, NL_TABLES = cp.plot_nl_days(E, NL_DAYS)


# %% PLOT 4 - DELTA I = I - I_ref vs BLADE OMEGA, one figure per sine test ==========================================================
# I_ref = current of the reference test (DI_REF, e.g. empty motor) with the SAME input (amplitude, frequency, mean), found by the loader
# (e.ref_available). Raw currents (no torque / stress conversion), t = 0 at the first motor command for both tests.
# HOW THE REFERENCE IS SUBTRACTED (DI_METHOD, one of):
#   "fit_ref"       (default) a friction model is fitted on the reference,
#                       I_model = c0 + C tanh(Omega / Omega0) + b Omega + J dOmega/dt      (dry friction, viscous drag, inertia)
#                   and evaluated on the motion the blade REALLY had in the test: Delta I = I_test - I_model(Omega_test, dOmega_test/dt).
#                   dOmega/dt from a Savitzky-Golay derivative (DI_DERIV_SMOOTH_S); C, b, J >= 0 if DI_FIT_POSITIVE.
#                   DI_FIT_LAG: the measured current follows that model with a lag,  tau dI_ref/dt + I_ref = I_model  (tau fitted, printed).
#                   DI_BAND: grey band = the reference minus its OWN fit (cycle average, largest |value| at each |Omega|): Delta I inside
#                   the band is not resolved. It is added to the systematic errors of Delta I.
#   "time_aligned"  Delta I(t) = I_test(t) - I_ref(t + lag), lag = shift that best superposes Omega_ref on Omega_test (cross-correlation).
#   "lookup"        no model: the reference binned in Omega (DI_SPEED_BINS bins) separately when accelerating / decelerating (sign of the
#                   smoothed dOmega/dt), median per bin; Delta I = I_test - that table at the test's Omega and branch (NaN outside the
#                   reference's speed range or in a bin with < DI_SPEED_BIN_MIN reference points).
#   "none"          nothing subtracted: Delta I = I_test.
# + DI_PHASE_AVG (combines with ANY method): Delta I(t) and Omega(t) are averaged over all the cycles in DI_PHASE_BINS phase bins of the
#   commanded sine (error bars = standard error over the cycles). The subtraction removes the motor, the average removes the noise and the
#   cycle-to-cycle scatter. "time_aligned" + DI_PHASE_AVG = the former option 4 (average of the difference = difference of the averages).
# + DI_SYMMETRY: last panel, CENTRAL SYMMETRY (sines centred on 0 rpm only, |mean_rpm| <= DI_SYM_MAX_MEAN_RPM). Over one period of a
#   zero-mean sine the second half-cycle is the first one with the direction reversed: a response that does not care about the direction
#   of rotation gives Omega(phi + pi) = -Omega(phi) and Delta I(phi + pi) = -Delta I(phi), i.e. the loop is unchanged by
#   (Omega, Delta I) -> (-Omega, -Delta I). The cycle-averaged loop is drawn with its mirror (bin j against bin j + n/2):
#       symmetrised loop = (Delta I(phi) - Delta I(phi + pi)) / 2   odd part: the best estimate
#       even part        = (Delta I(phi) + Delta I(phi + pi)) / 2   what breaks the symmetry: error bar of the symmetrised loop
#   Panel + console: MEAN BLADE SPEED (mean even part of Omega: with a correct zero this is the real half-PWM-step drift of the sines
#   centred on 50 % duty, about -12.9 rpm motor, not a zero error), constant current offset (mean even part of Delta I), rms of the
#   rest of the even part (shape asymmetry). It sees OFFSET-type errors (zeros of Omega and of I, reference mismatch) AND any real
#   asymmetry of the sample; it is BLIND to scale errors (ADC reference gain, AO scaling, torque constant), which keep the symmetry.
# Before any method: ADC reference and speed zero from the cell ADC REFERENCE + OMEGA ZERO (USE_EFFECTIVE_ADC, ZERO_OMEGA), test AND
# reference; staircase sines (< DI_MIN_PWM_STEPS steps of the 8-bit PWM of amplitude) skipped or flagged.
# Panels: (a) the reference as the method uses it (fit / lookup table / time alignment; no panel for "none") | (b) Delta I vs Omega, every
# sample, coloured by time (+ the cycle average, black, if DI_PHASE_AVG) | (c) cycle average alone, coloured by phase (if DI_PHASE_AVG) |
# (d) central symmetry (if DI_SYMMETRY). (b) to (d) share the y range.
# UNCERTAINTIES (DI_UNC; each part printed separately in the console):
#   noise      current noise of the test at rest
#   ADC test   ADC reference of the test: it scales the CURRENT channel too, dI = |I + V0/k| dVref/Vref (AO2: V0/k = 1.5 A, so mostly an
#              offset of ~1.5 A x dVref/Vref)
#   ADC ref    the same for the reference current that is subtracted (its own effective reference)
#   fit        fit_ref: spread of the model over DI_FIT_BOOT bootstrap draws of the REFERENCE CYCLES (Omega0 fixed); the parameters are
#              shown as value +/- std in panel (a), with the +/- 1 sigma band of the model
#   Omega      ADC reference + speed zero of the test (omega_rad_s_unc) -> horizontal error bars
#   (b): all in quadrature per sample; (c): standard error over the cycles (+) the systematic parts (ADC test, ADC ref, fit), which do
#   not average out over the cycles; (d) uses the error of (c).
# ---- WHICH TESTS
DI_DAYS = ["2026-11-15"]
DI_TESTS = None                   # e.g. [("2026-11-15", "11-09-40")]
DI_STATIONS = None
DI_EXTRA = None                   # any E.filter criterion, e.g. dict(amp_rpm=50) | dict(freq_hz=[0.2, 0.5])
DI_PREDICATE = None
DI_APPLY_EXCEPTIONS = True
# ---- HOW
DI_METHOD = "fit_ref"             # "fit_ref" | "time_aligned" | "lookup" | "none" (see above)
DI_PHASE_AVG = True             # also average Delta I over the cycles (any method)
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
DI_FIT_LAG = True                 # fit_ref: lag of the current behind the model (time constant tau fitted); False = the old model (tau = 0)
DI_MAX_CURRENT_LAG_S = 0.06       # largest tau tried [s] (also used by PLOT 7)
DI_BAND = True                    # fit_ref: grey band = reference minus its own fit: Delta I inside it is not resolved; also in the error bars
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
cp.apply_settings(globals())
DI_SEL = cp.select_tests(E, days=DI_DAYS, tests=DI_TESTS, stations=DI_STATIONS, test_types=["sine"], extra=DI_EXTRA,
                         include_references=False, apply_exceptions=DI_APPLY_EXCEPTIONS, predicate=DI_PREDICATE)
print(f"[dI] {len(DI_SEL)} sine test(s), method {DI_METHOD}" + (" + cycle average" if DI_PHASE_AVG else "")
      + (" + symmetry" if DI_SYMMETRY else "") + f", reference {DI_REF}:")
DI_FIGS = cp.plot_delta_i(DI_SEL, method=DI_METHOD, phase_avg=DI_PHASE_AVG, symmetry=DI_SYMMETRY, ref_mode=DI_REF, t_start=DI_T_START,
                          max_lag=DI_MAX_LAG_S, deriv_smooth_s=DI_DERIV_SMOOTH_S, model_terms=DI_MODEL_TERMS, phase_bins=DI_PHASE_BINS,
                          speed_bins=DI_SPEED_BINS, speed_bin_min=DI_SPEED_BIN_MIN, sym_max_mean_rpm=DI_SYM_MAX_MEAN_RPM,
                          color_by_time=DI_COLOR_BY_TIME, cmap=DI_CMAP, unc=DI_UNC, fit_boot=DI_FIT_BOOT, noise_source=DI_NOISE_SOURCE,
                          vref=DI_VREF, zero_speed=DI_ZERO_SPEED_AT_REST, rest_margin_s=DI_REST_MARGIN_S, min_pwm_steps=DI_MIN_PWM_STEPS,
                          skip_staircase=DI_SKIP_STAIRCASE, fit_positive=DI_FIT_POSITIVE, save=DI_SAVE, save_pdf=DI_SAVE_PDF,
                          show=DI_SHOW, max_figures=DI_MAX_FIGURES, use_tex=DI_USE_TEX, fit_lag=DI_FIT_LAG, band=DI_BAND)


# %% PLOT 5 - CHECK OF THE EFFECTIVE ADC DECODING: I(t) and speed(t) decoded with the general and with the effective reference ========
# One figure per test, saved in FIGURES_FOLDER/debug (png directly in it): I(t) on top, speed below, each decoded TWICE from the same ADC
# counts: grey = general reference ADCDBG_GENERAL_VREF (4.85 V), red = the test's effective reference (loader ADC CHECK), drawn only when
# they differ; black dashed = the commanded speed (input log). Console + title, for both decodings: speed at rest (0 if right),
# gain = std(speed) / std(input) (1 if right), offset = mean(speed - input) (the real half-PWM-step drift of the sines, ~ -12.9 rpm
# motor) and rms(speed - input). ADCDBG_ZERO_OMEGA = False shows the raw
# decoding (a wrong reference shows as a speed offset at rest too); True zeroes both curves on the true 0 rpm.
# The effective reference also scales the current: compare the two current curves (an offset of ~1.5 A x dVref/Vref with the usual AO2).
ADCDBG_DAYS = ["2026-11-15"]     # None = every day (many figures)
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
cp.apply_settings(globals())
ADCDBG_SEL = cp.select_tests(E, days=ADCDBG_DAYS, tests=ADCDBG_TESTS, test_types=ADCDBG_TEST_TYPES, extra=ADCDBG_EXTRA,
                             include_references=ADCDBG_INCLUDE_REFERENCES, apply_exceptions=ADCDBG_APPLY_EXCEPTIONS)
print(f"[adc debug] {len(ADCDBG_SEL)} test(s)")
ADCDBG_FIGS, ADCDBG_TABLE = cp.plot_adc_debug(ADCDBG_SEL, general_vref=ADCDBG_GENERAL_VREF, speed_col=ADCDBG_SPEED_COL,
                                              zero_omega=ADCDBG_ZERO_OMEGA, show_input=ADCDBG_SHOW_INPUT, t_min=ADCDBG_T_MIN,
                                              post_s=ADCDBG_POST_S, tol_v=ADCDBG_TOL_V, save=ADCDBG_SAVE, save_pdf=ADCDBG_SAVE_PDF,
                                              show=ADCDBG_SHOW, max_figures=ADCDBG_MAX_FIGURES)


# %% PLOT 7 - SINES: G' AND G'' (first harmonic) vs STRAIN AMPLITUDE AND FREQUENCY ==================================================
# 1. Delta I(t) = I_test(t) - I_model(Omega_test, dOmega_test/dt): the reference (GM_REF, same input) fitted as in PLOT 4 "fit_ref",
#    I = c0 + C tanh(Omega / Omega0) + b Omega + J dOmega/dt, evaluated on the test's real motion. The J term removes the inertia of vane +
#    gearhead + motor (in antiphase with the strain: left in, it shows up as a NEGATIVE G'). GM_METHOD = "none": nothing subtracted.
# 2. Torque  Gamma = GEAR_EFFICIENCY x GEAR_RATIO x MOTOR_KM x Delta I ; stress tau = Gamma / A (uniform-stress vane:
#    A = 2 pi R^2 L_frazil + c_bottom (2/3) pi R^3, RHEO_BOTTOM_TERM). Rate gamma_dot = (R / delta) Omega ("shear_band", delta =
#    width of the sheared band, see SHEAR BAND below), strain gamma = gamma_dot / (i omega). All set in GM_MODEL (only for this plot).
# 3. Lock-in at exactly f_cmd (sin + cos + offset + drift, same samples for tau and gamma_dot) on whole periods after GM_T_START_PERIODS:
#        G* = i omega tau_hat / gamma_dot_hat,  G' = Re G*,  G'' = Im G*,  tan delta = G''/G',  gamma_0 = |gamma_dot_hat| / omega
# UNCERTAINTIES (all in the table and the console):
#    stat   scatter over the cycles (lock-in cycle by cycle), standard error
#    fit    bootstrap of the reference fit over its cycles (GM_FIT_BOOT draws)
#    scale  K_m + gearhead efficiency + vane area + strain factor R/delta (uncertainty of the delta of each test): moves G' and G''
#           TOGETHER, CANCELS in tan delta and in the phase: the ratio is far better known than the moduli.
#    ADC    the effective ADC reference scales I and Omega alike: cancels in G*, enters gamma_0 only
# SHEAR BAND (GM_SHEARBAND_OPTION): delta of EACH test, measured on its video by chipiron_piv_shearband (attached by the loader v8):
#    "threshold"  distance where 10 % of the edge speed is left | "exp" lambda of A exp(-d/lambda) | "gauss" w of exp(-(d/w)^2) |
#    "plateau"    d0 + lambda_p of the plateau + exponential fit ("plateau_d0" / "plateau_lambda": one of the two lengths) |
#    "best"       exp, gauss or plateau, whichever fits that test best | "fixed" RHEO_SHEAR_BAND_CM +/- GM_BAND_UNC_CM for every test.
#    exp, gauss, plateau and best = distance over which the fit falls to 1/e: comparable. "threshold" (10 % left) is 1.5 to 2.3 times larger.
#    No shear band for a test -> MEDIAN OF THE DAY (black square around the marker, value in the legend, listed in the console); its
#    uncertainty = scatter between the tests (+) typical uncertainty of one value. No PIV at all that day -> the fixed value (red diamond).
#    G', G'' are proportional to delta and gamma_0 to 1 / delta. 4th column of the figure: the delta used.
# CHECKS: A3/A1 of tau > GM_NL_THRESHOLD -> hollow marker (nonlinear: first-harmonic / LAOS modulus, not a linear one);
#    "inertia tau" = size of the inertia correction in Pa (compare with tau0); GM_CHECK_REF: same lock-in on the reference minus its
#    own fit, |G*_ref| / |G*| (should be << 1; if not, the subtraction or a lag between the ESCON current and speed outputs limits phase).
# Staircase sines (< GM_MIN_PWM_STEPS PWM steps of amplitude) skipped. Figure: G', G'', tan delta vs gamma_0 (colour f) and vs f (colour
# gamma_0), one figure per GM_FIGURE_BY; log axes: negative values drawn as |value| with a down triangle. Table GM_TABLE (+ csv).
# ---- WHICH TESTS
GM_DAYS = ["2026-11-15"]
GM_TESTS = None                   # e.g. [("2026-11-15", "11-09-40")]
GM_STATIONS = None
GM_EXTRA = None                   # any E.filter criterion, e.g. dict(mean_rpm=0) | dict(freq_hz=[0.2, 0.5])
GM_PREDICATE = None
GM_APPLY_EXCEPTIONS = True
# ---- HOW
GM_REF = "empty_ref"              # "empty_ref" | "ninja_ref" | "saltwater_ref"
GM_METHOD = "fit_ref"             # "fit_ref" | "none"
GM_MODEL_TERMS = ("offset", "dry", "viscous", "inertia")   # keep "inertia": it is what makes G' meaningful
GM_FIT_POSITIVE = True
GM_FIT_LAG = True                 # lag of the current in the fit of the reference (as DI_FIT_LAG)
GM_BAND_ERR = True                # leftover of that fit (grey band of PLOT 4) added to the errors of G', G'' and tan(delta)
GM_DERIV_SMOOTH_S = 0.2           # Savitzky-Golay window [s] for dOmega/dt (keep well below 1 / f)
GM_FIT_BOOT = 100                 # bootstrap draws of the reference fit (0 = no fit uncertainty)
GM_VREF = None                    # None = general logic (effective ADC reference of each test if USE_EFFECTIVE_ADC)
GM_MODEL = dict(GEAR_EFFICIENCY=0.75,                  # gearhead efficiency (max value; lower at small loads -> G overestimated)
                RHEO_SHEAR_RATE_MODEL="shear_band",    # "shear_band" (R / delta) | "couette" | "wide_gap"
                RHEO_SHEAR_BAND_CM=1.0,                # delta [cm] set by hand: option "fixed", and days without any PIV
                RHEO_BOTTOM_TERM="auto")               # bottom term of the vane area: "auto" | True | False
GM_BAND_UNC_CM = 0.5              # uncertainty on that delta set by hand [cm]
GM_SHEARBAND_OPTION = "gauss"     # "threshold" | "exp" | "gauss" | "plateau" | "plateau_d0" | "plateau_lambda" | "best" | "fixed"
GM_SHOW_DELTA = True              # 4th column of panels: delta used for each test
GM_T_START_PERIODS = 2.0          # analysis starts after this many periods (start-up transient)
GM_MIN_PWM_STEPS = 10
GM_SKIP_STAIRCASE = True
GM_MIN_SAMPLES_PER_CYCLE = 8      # cycles with fewer samples are left out of the cycle-by-cycle statistics
GM_NL_THRESHOLD = 0.1             # A3/A1 of tau above this -> hollow (nonlinear)
GM_MIN_SNR = 5.0                  # |phasor| / noise (tau or gamma_dot) below this -> flagged
GM_MIN_R2_GDOT = 0.95             # fraction of gamma_dot explained by the sine below this -> flagged
GM_MAX_PHASE_DRIFT_DEG = 10.0     # phase drift of the motion over the record above this = real f != commanded f ...
GM_REFIT_FREQ = True              # ... True: refitted at the measured f | False: only flagged
GM_DROP_FLAGGED = False           # True: flagged tests left out of the figure | False: drawn with a black x
GM_CHECK_REF = True
GM_FIGURE_BY = "date"             # one figure per value of this test field ("date", "station"...), None = one figure
GM_LOGX = dict(gamma=True, freq=True)
GM_LOGY = True
GM_CMAP_FREQ, GM_CMAP_GAMMA = "viridis", "plasma"
GM_SAVE, GM_SAVE_PDF, GM_SHOW, GM_SAVE_CSV = False,False, True, False
GM_USE_TEX = USE_TEX
cp.apply_settings(globals())
GM_SEL = cp.select_tests(E, days=GM_DAYS, tests=GM_TESTS, stations=GM_STATIONS, test_types=["sine"], extra=GM_EXTRA,
                         include_references=False, apply_exceptions=GM_APPLY_EXCEPTIONS, predicate=GM_PREDICATE)
GM_FIGS, GM_TABLE = cp.plot_moduli(GM_SEL, method=GM_METHOD, ref_mode=GM_REF, model_terms=GM_MODEL_TERMS, fit_positive=GM_FIT_POSITIVE,
                                   deriv_smooth_s=GM_DERIV_SMOOTH_S, fit_boot=GM_FIT_BOOT, vref=GM_VREF, model=GM_MODEL,
                                   band_unc_cm=GM_BAND_UNC_CM, shearband_option=GM_SHEARBAND_OPTION,
                                   show_delta=GM_SHOW_DELTA, t_start_periods=GM_T_START_PERIODS, min_pwm_steps=GM_MIN_PWM_STEPS,
                                   skip_staircase=GM_SKIP_STAIRCASE, min_samples_per_cycle=GM_MIN_SAMPLES_PER_CYCLE,
                                   nl_threshold=GM_NL_THRESHOLD, check_ref=GM_CHECK_REF, figure_by=GM_FIGURE_BY, logx=GM_LOGX,
                                   logy=GM_LOGY, cmap_freq=GM_CMAP_FREQ, cmap_gamma=GM_CMAP_GAMMA, save=GM_SAVE, save_pdf=GM_SAVE_PDF,
                                   show=GM_SHOW, save_csv=GM_SAVE_CSV, use_tex=GM_USE_TEX, fit_lag=GM_FIT_LAG, band_err=GM_BAND_ERR)


# %% PLOT 6 - RAMPS: DELTA I = I - I_ref vs BLADE OMEGA, up / down branches, lin + log-log + local slope n = d ln(Delta I) / d ln(Omega) ==
# I_ref = current of the reference ramp (RA_REF, e.g. empty motor) with the SAME input, found by the loader (e.ref_available), on the same
# time axis (t = 0 at the first motor command). Raw currents (no torque / stress conversion). ADC reference and speed zero as in the cell
# ADC REFERENCE + OMEGA ZERO (USE_EFFECTIVE_ADC, ZERO_OMEGA).
# UP / DOWN: read from the INPUT (as in the PLOT 1 sheets): up = commanded |speed| increasing (red), down = decreasing (blue). A ramp
# test going up then down is split at the top; a test making several cycles (ramp 90 s, then 60 s, then 30 s) gives one curve per cycle;
# an up test and the down test of the same protocol on the same sample are drawn together.
# Panels: (a) lin: Delta I vs |Omega|, every sample (light dots) + binned mean per branch | (b) log-log, binned; hollow = not significant
# (Delta I < RA_SIG x its error, or |Omega| < RA_SIG x its error), dashed = power-law fit over RA_FIT_RANGE | (c) local slope
# n = d ln(Delta I) / d ln(Omega) vs |Omega| (weighted line through RA_SLOPE_WINDOW neighbouring significant bins); n = 1 Newtonian-like,
# n = 0 rate independent (yield / friction plateau).
# Bins: RA_N_BINS log-spaced bins of |Omega| from RA_OMEGA_MIN to the largest speed of the figure (same bins for every branch).
# UNCERTAINTIES (RA_ADC_UNC): Delta I per bin = std / sqrt(n) (noise + scatter) (+) ADC reference of the test current (current_A_unc) AND
# of the reference current (current_adc_unc, its own effective reference): |I + V0/k| dVref / Vref with V0/k of AO2 read in the .edc,
# systematic (does not average out over a bin; zero if OMEGA_ADC_UNC is False). Omega per bin =
# std / sqrt(n) (+) omega_rad_s_unc (ADC reference + zero, OMEGA_ADC_UNC). sigma_n: statistical (weights = std / sqrt(n), x sqrt(chi2_red)
# when > 1) (+) systematic from the ADC offset, which is the SAME for every bin: all bins shifted by +/- it and n refitted (console + table).
# Sign: a branch turning backwards is flipped, (Omega, Delta I) -> (-Omega, -Delta I) (axes in |Omega|).
# A table of the binned values + local slopes is returned in RA_TABLES (and saved as csv in FIGURES_FOLDER/tables_csv if RA_SAVE_CSV).
# ---- WHICH TESTS (None = no restriction; one value or a list)
RA_DAYS = ["2026-11-15"]
RA_TESTS = None                   # e.g. [("2026-11-15", "10-23-16")]
RA_STATIONS = None
RA_MEDIA = None                   # e.g. ["frazil", "labgrown_frazil"]
RA_TEST_TYPES = ["ramp"]          # ["ramp", "steps"] to add the staircases
RA_EXTRA = None                   # any E.filter criterion, e.g. dict(speed_max_rpm=between(450, 550))
RA_PREDICATE = None
RA_APPLY_EXCEPTIONS = True
# ---- HOW
RA_GROUP_MODE = "cycle"           # "cycle": one figure per up / down pair or per cycle | "test": all cycles of a test | "all": one figure
RA_PAIR_MAX_GAP_H = None          # up / down tests paired only if they started within this many hours (None = same day, any gap)
RA_COLOR_BY = "ramp_time"         # "all" mode only: "ramp_time" (branch duration) | "branch" | any test field ("station", "date"...)
RA_CMAP = "viridis"               # "all" mode, numerical colour field
RA_REF = "empty_ref"              # "empty_ref" | "ninja_ref" | "saltwater_ref" | "no_ref"
RA_REQUIRE_REF = True             # True: ramps without that reference are skipped | False: drawn with Delta I = I
RA_VREF = None                    # None = general logic (effective ADC reference of each test if USE_EFFECTIVE_ADC)
RA_SPEED_COL = "omega_rad_s"      # "omega_rad_s" | "blade_rpm" | "motor_rpm" | "shear_rate_1_s" (RA_MODEL sets the shear-rate model)
RA_DROP_TOP_PLATEAU = False       # True: the top plateau is left out of both branches (else it ends the up one and starts the down one)
RA_THETA_MIN_DEG = 0.0            # up branches: drop the samples before the blade has turned this much (start-up transient, e.g. 50)
RA_N_BINS = 30                    # log bins of |Omega|
RA_OMEGA_MIN = 0.01               # lowest bin edge, in the units of RA_SPEED_COL (0.01 rad/s blade = 6.3 rpm motor); None = 1 % of max
RA_BIN_MIN = 5                    # bins with fewer samples are not used
RA_SIG = 2.0                      # significance threshold (hollow markers, local slope only from significant bins)
RA_SLOPE_WINDOW = 5               # bins in each local-slope fit (odd; at least 3 used)
RA_FIT_RANGE = None               # e.g. (0.1, 3.0): power-law fit Delta I = a |Omega|^n over this |Omega| range (None = no fit)
RA_ADC_UNC = True                 # ADC-reference uncertainty of the currents (test + reference) in the error bars
RA_SHOW_RAW = True                # panel (a): every sample as light dots
RA_RAW_EVERY = 5                  # ... one sample in this many
RA_MODEL = dict(GEAR_EFFICIENCY=0.75)   # conversion settings (only the shear-rate model matters here, if RA_SPEED_COL = shear_rate_1_s)
RA_SAVE, RA_SAVE_PDF, RA_SHOW, RA_SAVE_CSV = False, False, True, False
RA_MAX_FIGURES = 60
RA_USE_TEX = USE_TEX
cp.apply_settings(globals())
RA_SEL = cp.select_tests(E, days=RA_DAYS, tests=RA_TESTS, stations=RA_STATIONS, media=RA_MEDIA, test_types=RA_TEST_TYPES, extra=RA_EXTRA,
                         include_references=False, apply_exceptions=RA_APPLY_EXCEPTIONS, predicate=RA_PREDICATE)
print(f"[ramps dI] {len(RA_SEL)} test(s) of type {RA_TEST_TYPES}, reference {RA_REF}, mode {RA_GROUP_MODE}:")
RA_FIGS, RA_TABLES = cp.plot_ramps_delta_i(RA_SEL, group_mode=RA_GROUP_MODE, pair_max_gap_h=RA_PAIR_MAX_GAP_H, ref_mode=RA_REF,
                                           require_ref=RA_REQUIRE_REF, vref=RA_VREF, speed_col=RA_SPEED_COL,
                                           drop_top_plateau=RA_DROP_TOP_PLATEAU, theta_min_deg=RA_THETA_MIN_DEG, n_bins=RA_N_BINS,
                                           omega_min=RA_OMEGA_MIN, bin_min=RA_BIN_MIN, sig=RA_SIG, slope_window=RA_SLOPE_WINDOW,
                                           fit_range=RA_FIT_RANGE, adc_unc=RA_ADC_UNC,
                                           color_by=RA_COLOR_BY, cmap=RA_CMAP, show_raw=RA_SHOW_RAW, raw_every=RA_RAW_EVERY,
                                           model=RA_MODEL, save=RA_SAVE, save_pdf=RA_SAVE_PDF, save_csv=RA_SAVE_CSV, show=RA_SHOW,
                                           max_figures=RA_MAX_FIGURES, use_tex=RA_USE_TEX)

# ---- NEXT PLOT SECTIONS (to be added one by one, same structure):
#   (the former PLOT 1, cp.plot_time_fft / cp.plot_time_series, is still in the library and can be called by hand)
#   PLOT 2  Delta I vs omega (raw), up / down branches, lin and log-log, local slope n = d ln(Delta I) / d ln(omega)
#   PLOT 3  tau vs gamma_dot with n from the data (not fixed), Herschel-Bulkley fit -> tau_0, K, n ; eta_app at a fixed gamma_dot
#   PLOT 4  start-up transient: tau vs blade angle (peak / plateau stress, angle at the peak)
#   PLOT 5  oscillations: Lissajous (Delta I vs theta, Delta I vs theta_dot), G', G'' and |eta*| vs strain amplitude and frequency
#   PLOT 6  per-sample parameters (tau_0, peak stress, eta at fixed gamma_dot, G', G'') vs phi_s, Krieger-Dougherty / Maron-Pierce
#   PLOT 7  mu(I) (granular reading), repeatability / ageing vs time since sampling, temperature
#   PLOT 8  Newtonian calibration (torque constant x efficiency, geometry factor) if a reference fluid was run


# %% (COMMENTED OUT while testing PLOT 1) SPEED + TEMPERATURE vs time, every test with a matched temperature file ==============================
# Exelog times on the laptop clock (offset in the title). Tests whose usb cannot be decoded are not plotted.
# cp.plot_all_speed_temperature(E, statuses=TEMP_PLOT_STATUSES, vref=DBG_ADC_VREF_VALID, save=SAVE_TEMP_FIGS, show=SHOW_TEMP_FIGS)
# one test only:  cp.plot_speed_temperature(E.filter(date="2026-11-11", time="13-55-47")[0], show=True)


# %% (COMMENTED OUT while testing PLOT 1) RHEOLOGY PLOTS (free template) ==============================================================================
# Conversions: CONVERT_SPEED_TO_BLADE / CONVERT_OMEGA2SHEAR_RATE / CONVERT_I2TORQUE / CONVERT_I2STRESS (block 2); current of the
# reference RHEO_SUBTRACT_REF subtracted (friction); constants in blocks 3-4; saved if SAVE_RHEO_PLOTS in RHEO_FIG_FOLDER.
# Columns you can use as x / y:
#   series (rheo_series, one curve per test): t_s, motor_rpm, blade_rpm, omega_rad_s, shear_rate_1_s, current_A, current_ref_A,
#       current_net_A, torque_Nm, stress_Pa, mu, theta_deg, inertial_number, and the aliases  rate / load  = the quantities chosen by
#       the CONVERT_* booleans (uncertainties: torque_Nm_unc, stress_Pa_unc, mu_unc, load_unc -> drawn automatically)
#   table (rheo_table, one point per test): date, time, station, medium, test_type, freq_hz, amp_rpm, mean_rpm, phi_s (+ phi_s_unc),
#       geometry (blade_radius_cm, blade_in_frazil_cm, ...), T_mean_Channel2..4, rate_mean, rate_max, load_mean (+ _unc),
#       load_max (+ _unc), load_std, theta_max_deg, mu_mean, inertial_number_mean
# Grouping (colour + legend): any of these columns (table) or any test field of e.info() (series), e.g. "station", "medium", "freq_hz".
# Selection: any criteria of E.filter(...): medium, station, date, test_type, freq_hz=between(0.1, 1), is_reference, temp_status ...
# RHEO_SELECTION = dict(medium="frazil", test_type="ramp")   # which tests
# RHEO_LEVEL = "series"             # "series": one curve per test | "table": one point per test
# RHEO_X, RHEO_Y = "rate", "load"   # columns for x and y
# RHEO_GROUP = "station"            # colour / legend by this column or test field (None = one colour per test / no grouping)
# RHEO_KIND = "line"                # "line" (band = uncertainty) | "scatter" (error bars)
# RHEO_LOGX, RHEO_LOGY = False, False
# RHEO_PLOT_NAME = "flow_curves_frazil_ramps"   # file name of the saved png

# RHEO_SEL = E.filter(**RHEO_SELECTION).filter(lambda e: not cp.excluded_from_plots(e) and cp.usb_usable(e)[0])
# print(f"[rheo] {len(RHEO_SEL)} test(s) selected by {RHEO_SELECTION} (excluded / undecodable ones removed)")
# if RHEO_LEVEL == "series":
#     RHEO_DATA = [d for d in (cp.rheo_series(e, ref=cp.reference_for(e)) for e in RHEO_SEL) if d is not None]
# else:
#     RHEO_DATA = cp.rheo_table(RHEO_SEL)
# RHEO_N_REF = sum(d.attrs.get("ref") is not None for d in RHEO_DATA) if isinstance(RHEO_DATA, list) else int(RHEO_DATA["ref"].notna().sum()) if len(RHEO_DATA) else 0
# cp.plot_rheo(RHEO_DATA, x=RHEO_X, y=RHEO_Y, group=RHEO_GROUP, kind=RHEO_KIND, logx=RHEO_LOGX, logy=RHEO_LOGY, name=RHEO_PLOT_NAME,
#           title=f"{RHEO_SELECTION} | {RHEO_SUBTRACT_REF} current subtracted for {RHEO_N_REF} / {len(RHEO_DATA)} test(s)")

# ---- EXAMPLES (copy them above the line, or run them as they are)
# 1. stress and shear rate vs time for ONE test, empty-motor current subtracted:
#       e = E.filter(date="2026-11-15", time="10-23-16")[0]
#       s = cp.rheo_series(e, ref=cp.reference_for(e, "empty_ref"))
#       cp.plot_rheo([s], x="t_s", y="load", name="stress_vs_t_15-11_10-23-16")
#       cp.plot_rheo([s], x="t_s", y="rate", name="rate_vs_t_15-11_10-23-16")
# 2. flow curves (stress vs shear rate) of every 1 Hz sine of station 400, one colour per test date:
#       sel = E.filter(station="400", test_type="sine", freq_hz=1).filter(lambda e: cp.usb_usable(e)[0])
#       cp.plot_rheo([cp.rheo_series(e, ref=cp.reference_for(e)) for e in sel], x="rate", y="load", group="date", name="st400_sines_1Hz")
# 3. one point per test: peak stress vs solid fraction (error bars on both), coloured by station, ramps only:
#       T = cp.rheo_table(E.filter(medium="frazil", test_type="ramp"))
#       cp.plot_rheo(T, x="phi_s", y="load_max", group="station", kind="scatter", name="peak_stress_vs_phi_ramps")
# 4. the same in raw units (no conversion) to check the signals:
#       T = cp.rheo_table(E.filter(medium="frazil", test_type="ramp"), convert_rate=False, convert_blade=False, convert_stress=False,
#                      convert_torque=False)
#       cp.plot_rheo(T, x="rate_max", y="load_max", group="station", kind="scatter", name="raw_peak_current_vs_motor_rpm")
# 5. torque instead of stress for one plot only:  cp.rheo_series(e, ref=cp.reference_for(e), convert_stress=False)
# 6. granular reading (paper): friction coefficient vs blade angle for one ramp, to see the transient (peak ~10 deg, steady > 50 deg):
#       s = cp.rheo_series(e, ref=cp.reference_for(e), convert_friction=True)
#       cp.plot_rheo([s], x="theta_deg", y="load", name="mu_vs_theta")