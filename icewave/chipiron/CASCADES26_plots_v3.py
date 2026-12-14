"""
CASCADES26_plots_v3.py -- every plot of the CASCADES26 Chipiron tests, from the expedition SAVED by CASCADES26_load_v2.py
(no loading, no matching here: run the loader once, then plot as often as you like).

HOW IT WORKS
    1. CASCADES26_load_v2.py (LOAD -> PHI + PRINT -> SAVE cells) writes <chipiron folder>/expedition_cache/expedition_latest.pkl.
    2. Here, the cell LOAD SAVED EXPEDITION reads the definitions of the loader (down to its "RUN CELLS" line: nothing is loaded or
       matched again) and the saved file -> E, the same ExperimentSet as in the loader (reference pool, phi, temperature, issues).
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

DEPENDENCIES  CASCADES26_load_v2.py (+ what it needs: chipiron_helpers_v4.py, escon_edc_v3.py, chipiron_decode_v4.py) in
              LOADER_FILE's folder, numpy, pandas, matplotlib.
"""

#%% Imports, funcs and parameters
import argparse
import contextlib
import csv
import inspect
import io
import pickle
import re
import sys
import textwrap
import types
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

import matplotlib.pyplot as plt

# ##################################################################################################################################
#                                                USER CONFIGURATION (plots only)
# ##################################################################################################################################

# ======================= 0. LOADER AND SAVED EXPEDITION ============================================================================
LOADER_FILE = _HERE / "CASCADES26_load_v2.py"   # the loading / matching script (its definitions are read, its cells are not run)
CACHE_FILE = Path(r"C:\Users\Gulliver\Desktop\matilde\CASCADES26\git_clone_turbotice_icewave\icewave\icewave\chipiron\Phonefleet_data\expedition_latest.pkl")                                 # None = <CACHE_FOLDER of the loader>/expedition_latest.pkl, or a dated .pkl

# ======================= 1. PATHS (every file / folder read or written) ==========================================================
TEMP_FIG_FOLDER = None                               # speed + temperature figures (None = <chipiron folder>/figs_speed_temperature)
RHEO_FIG_FOLDER = None                               # rheology plots (None = <chipiron folder>/figs_rheology)
RAMP_OUT_FOLDER = None                               # debug ramp plot (None = <chipiron folder>/figs_ramp_debug)
FIGURES_FOLDER = Path(r"C:\Users\Gulliver\Desktop\matilde\CASCADES26\git_clone_turbotice_icewave\icewave\icewave\chipiron\figures")
                                                     # PLOT sections: figures_png/ and figures_pdf/ are created inside

# ======================= 2. RUN SWITCHES (booleans and what is loaded) ============================================================
SAVE_TEMP_FIGS = True             # SPEED + TEMPERATURE cell: save one png per test (never overwrites)
SHOW_TEMP_FIGS = True             # SPEED + TEMPERATURE cell: show the figures (False: saved and closed)
CONVERT_SPEED_TO_BLADE = True     # rheology plots: motor rpm -> blade speed (gearhead ratio)
CONVERT_OMEGA2SHEAR_RATE = False   # rheology plots: blade speed -> shear rate [1/s] (implies CONVERT_SPEED_TO_BLADE)
CONVERT_I2TORQUE = False          # rheology plots: motor current [A] -> torque on the blade shaft [N m]
CONVERT_I2STRESS = False           # rheology plots: torque -> shear stress [Pa], uniform-stress vane (implies CONVERT_I2TORQUE)
CONVERT_I2FRICTION = False        # rheology plots: torque -> effective friction coefficient mu (granular model, wins over stress)
RHEO_SUBTRACT_REF = "empty_ref"   # rheology: reference whose current is subtracted (friction): None | "empty_ref" | "ninja_ref" | "saltwater_ref"
SAVE_RHEO_PLOTS = True            # rheology plots: save the png (never overwrites) in RHEO_FIG_FOLDER
SHOW_RHEO_PLOTS = True            # rheology plots: show them
DBG_SAVE = False                  # debug ramp plot (commented out at the bottom): save the png
DBG_SHOW = False                  # debug ramp plot: show the figure

# ======================= 3. HARDWARE: ADC, wiring, motor, gearhead =================================================================
DBG_ADC_VREF_VALID = 4.85 #5.06 old         # ADC full scale [V] used by every plot (the "valid" ADC)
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


# ============================================================================ the loader: definitions only + the saved expedition
LOADER_MODULE_NAME = "cascades26_loader"          # same name as in the loader (classes of the pickled objects)
RUN_CELLS_MARKER = "# %% ===== RUN CELLS"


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


def load_saved_expedition(path=None, loader=None):
    """-> (E, payload) from the pickle written by save_expedition() of the loader (default: expedition_latest.pkl)."""
    loader = loader or sys.modules.get(LOADER_MODULE_NAME) or import_loader()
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


LOADER = import_loader()
# what the plots use from the loader (its settings, the Experiment objects, the usb reading, the selection helpers)
from cascades26_loader import (Experiment, between, ExperimentSet, GEOM_DERIVED, GEOM_FIELDS, ROOT_FOLDER, TEMP_CHANNEL_LABELS, excluded_from_plots,
    load_input_profile, load_run, test_onset_s, usb_usable)

# ---------------------------------------------------------------- DEBUG plot: the ~500 rpm ramp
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


# ---------------------------------------------------------------- rheology: current -> torque -> stress, motor speed -> shear rate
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
    if RHEO_BOTTOM_TERM == "auto":
        return 1.0 if e.blade_tip_in == "frazil" else 0.0
    return 1.0 if RHEO_BOTTOM_TERM else 0.0


_SHEAR_WARNED = set()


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
    """Time series of one test in rheology units (t = 0 at the first motor command, same axis as the reference). Columns:
        t_s, motor_rpm, blade_rpm, omega_rad_s, shear_rate_1_s, current_A, current_ref_A (if ref), current_net_A (= current - ref),
        torque_Nm, torque_Nm_unc, stress_Pa, stress_Pa_unc, mu, mu_unc (friction model), theta_deg (blade angle since t = 0),
        inertial_number (if a grain size is known), and the generic aliases
        rate (+ rate_unc) = shear rate | blade rpm | motor rpm,   load (+ load_unc) = friction | stress | torque | net current
    chosen by the CONVERT_* booleans (or the arguments). df.attrs: rate_label, load_label, label, info (test fields), ref.
    None if the usb cannot be decoded in physical units (no .edc: rpm / A unknown)."""
    vref = DBG_ADC_VREF_VALID if vref is None else vref
    cf = CONVERT_I2FRICTION if convert_friction is None else convert_friction
    cs = CONVERT_I2STRESS if convert_stress is None else convert_stress
    ct = (CONVERT_I2TORQUE if convert_torque is None else convert_torque) or cs or cf
    cr = CONVERT_OMEGA2SHEAR_RATE if convert_rate is None else convert_rate
    cbl = (CONVERT_SPEED_TO_BLADE if convert_blade is None else convert_blade) or cr
    a = load_run(e, vref=vref)
    if a is None or not len(a["t"]):
        return None
    if "rpm" not in a["ylab"]:
        print(f"  ! {e.date} {e.time}: no .edc -> speed / current not in physical units, no rheology conversion")
        return None
    df = pd.DataFrame({"t_s": a["t"], "motor_rpm": a["speed"], "current_A": a["current"]})
    net = df["current_A"].to_numpy(float)
    if ref is not None:
        b = load_run(ref, vref=vref)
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
        df["rate"], lab = df["shear_rate_1_s"], r"$\dot\gamma$ (s$^{-1}$)"
    elif cbl:
        df["rate"], lab = df["blade_rpm"], r"$\Omega_\mathrm{blade}$ (rpm)"
    else:
        df["rate"], lab = df["motor_rpm"], r"$\omega_\mathrm{motor}$ (rpm)"
    df["rate_unc"] = np.nan
    if cf:
        df["load"], df["load_unc"], llab = df["mu"], df["mu_unc"], r"$\mu$ (friction model)"
    elif cs:
        df["load"], df["load_unc"], llab = df["stress_Pa"], df["stress_Pa_unc"], r"$\tau$ (Pa)"
    elif ct:
        df["load"], df["load_unc"], llab = df["torque_Nm"], df["torque_Nm_unc"], r"$\Gamma$ (N m)"
    else:
        df["load"], df["load_unc"], llab = df["current_net_A"], np.nan, (r"$I - I_\mathrm{ref}$ (A)" if ref is not None else r"$I$ (A)")
    df.attrs.update(rate_label=lab, load_label=llab, label=f"{e.date[5:]} {e.time} st{e.station or '-'}",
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


# ---------------------------------------------------------------- speed + temperature vs time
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
#                     PLOTTING TOOLKIT (used by the "PLOT n" sections at the bottom; each section has its own settings)
# ##################################################################################################################################
# Columns of rheo_series() that can be plotted -> (axis label, uncertainty column or None, family, short name for the file name)
QUANTITIES = {
    "t_s":             (r"$t$ (s)", None, "time", "t"),
    "motor_rpm":       (r"$\omega_\mathrm{motor}$ (rpm)", None, "speed", "wmotor"),
    "blade_rpm":       (r"$\Omega$ (rpm)", None, "speed", "Omega-rpm"),
    "omega_rad_s":     (r"$\Omega$ (rad s$^{-1}$)", None, "speed", "Omega"),
    "shear_rate_1_s":  (r"$\dot{\gamma}$ (s$^{-1}$)", None, "speed", "gammadot"),
    "theta_deg":       (r"$\theta$ ($^\circ$)", None, "angle", "theta"),
    "current_A":       (r"$I$ (A)", None, "current", "I"),
    "current_net_A":   (r"$\Delta I = I - I_\mathrm{ref}$ (A)", None, "current", "dI"),
    "torque_Nm":       (r"$\Gamma$ (N m)", "torque_Nm_unc", "load", "torque"),
    "stress_Pa":       (r"$\tau$ (Pa)", "stress_Pa_unc", "load", "tau"),
    "mu":              (r"$\mu$", "mu_unc", "load", "mu"),
    "inertial_number": (r"$\mathcal{I}$", None, "other", "Iin"),
}
UPDOWN_STYLE = {1: ("tab:red", r"commanded $|\omega|$ increasing"), -1: ("tab:blue", r"commanded $|\omega|$ decreasing"),
                0: ("0.45", "at rest")}
AMP_UPDOWN_STYLE = {1: ("tab:red", "amplitude increasing"), -1: ("tab:blue", "amplitude decreasing"), 0: ("tab:red", None)}
#                   colour per phase of a sweep (0 = no change of amplitude found: drawn like "increasing", no legend entry)
LINESTYLES = ["-", "--", "-.", ":"]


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


def save_figure(fig, name, save=True, folder=None, dpi=None, pdf=None):
    """Save fig as <folder>/figures_png/<name>.png and, if pdf (default SAVE_PDF), <folder>/figures_pdf/<name>.pdf
    (folder = FIGURES_FOLDER). Never overwrites: _2, _3... is added (same suffix for the png and the pdf). Returns (png, pdf or None) or None."""
    if not save:
        return None
    pdf = SAVE_PDF if pdf is None else pdf
    root = Path(folder or FIGURES_FOLDER)
    dpng, dpdf = root / "figures_png", root / "figures_pdf"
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


def _as_list(v):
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
    lab = f"{e.date[5:]} {e.time.replace('-', ':')} st{e.station or '-'}"
    if e.is_reference:
        lab += f" {e.ref_type}"
    if with_phi and e.phi and e.phi.get("phi_s") is not None:
        lab += rf" $\phi_s = {e.phi['phi_s']:.2f}$"
    return lab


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


PAIR_STYLE = {"up": ("tab:red", "up"), "down": ("tab:blue", "down")}   # colours of the two tests of an up / down pair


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


def amplitude_spectrum(t, y, t0=None, t1=None, detrend="linear", window="hann", sigma=None, seg_s=None, noise="floor"):
    """One-sided amplitude spectrum of y(t) between t0 and t1, with scipy.signal.welch.
    y is resampled on a uniform grid (median dt, fs = 1 / dt), then
        f, Pxx = welch(y, fs, window, nperseg, noverlap = nperseg // 2, detrend, scaling="spectrum", average="mean")
    scaling="spectrum" gives a power spectrum (units^2) where a sine of amplitude a has a peak a^2 / 2, so A = sqrt(2 Pxx)
    has a peak of height a (minus up to ~15 % if f falls between two bins: Hann scalloping).
    seg_s:   segment length [s] (Welch averaging, 50 % overlap): noise scatter / sqrt(number of segments), resolution 1 / seg_s.
             None = one segment = the whole record (plain windowed periodogram: finest resolution, noise scattered by ~100 %).
    detrend: per segment, "linear" | "mean" (scipy "constant") | None.
    Noise level (dashed line) = RMS amplitude that white noise of std sigma gives in this spectrum: 2 sigma sqrt(sum w^2) / sum(w)
    (w = window of one segment).
      noise="floor": sigma deduced from the spectrum itself: median of A over all bins (the peaks are a few bins, the median ignores
                     them), corrected for the median / RMS ratio of averaged noise (chi^2 with 2 x segments dof) -> noise DURING the test;
      noise="rest":  sigma given (noise measured at rest), or the local estimate if None.
    -> dict(f, A, level, sigma, n_seg, df) or None."""
    try:
        from scipy.signal import welch, get_window
    except ImportError as exc:
        raise ImportError("amplitude_spectrum needs scipy (pip install scipy)") from exc
    t, y = np.asarray(t, float), np.asarray(y, float)
    m = np.isfinite(t) & np.isfinite(y)
    if t0 is not None:
        m &= t >= t0
    if t1 is not None:
        m &= t <= t1
    t, y = t[m], y[m]
    if len(t) < 16:
        return None
    o = np.argsort(t)
    t, y = t[o], y[o]
    dt = float(np.median(np.diff(t)))
    if not dt > 0:
        return None
    tg = np.arange(t[0], t[-1], dt)
    yg = np.interp(tg, t, y)
    n = len(yg)
    nperseg = n if not seg_s else int(min(n, max(16, round(seg_s / dt))))
    noverlap = nperseg // 2 if nperseg < n else 0
    win = window if window else "boxcar"
    det = {"linear": "linear", "mean": "constant", None: False}.get(detrend, "linear")
    f, Pxx = welch(yg, fs=1.0 / dt, window=win, nperseg=nperseg, noverlap=noverlap, detrend=det, scaling="spectrum",
                   average="mean", return_onesided=True)
    A = np.sqrt(2.0 * Pxx)
    f, A = f[1:], A[1:]                                       # f = 0 dropped (mean / trend removed)
    n_seg = 1 if nperseg >= n else 1 + (n - nperseg) // (nperseg - noverlap)
    w = get_window(win, nperseg)
    k = 2 * np.sqrt((w ** 2).sum()) / w.sum()                 # level = k sigma
    if noise == "floor":
        level = float(np.median(A)) / np.sqrt((1 - 1 / (9 * n_seg)) ** 3)   # median -> RMS of the noise amplitude
        sig = level / k
    else:
        sig = sigma if sigma is not None else np.nanmedian(noise_sigma(tg, yg, 1.0))
        level = k * sig if np.isfinite(sig) else np.nan
    return dict(f=f, A=A, level=level, sigma=sig, n_seg=n_seg, df=1.0 / (nperseg * dt))


OSCILLATORY_TYPES = ("sine", "sweep", "sweep_stepped")   # tests with a commanded frequency (Welch segments, f_command line)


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
#              TEST SHEETS (PLOT 1) and GRAIN SIZE vs STATION (PLOT 0): one figure per test or per up / down pair
# ##################################################################################################################################
UPDOWN_TYPES = ("sweep", "sweep_stepped", "ramp", "steps")   # tests whose input goes up and / or down: coloured by branch
BRANCH_STYLE = {"up": ("tab:red", "up (input increasing)"), "down": ("tab:blue", "down (input decreasing, time reversed)"),
                "all": ("tab:green", None)}
TEMP_LS = {"Channel 1": "-", "Channel 2": "--", "Channel 3": "-.", "Channel 4": ":"}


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
    t = np.asarray(t, float)
    if branch in ("up", "down") or (t0 is not None and t1 is not None):
        return (t >= t0) & (t <= t1)
    return (t >= t_min) & (t <= t_max)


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
    L.append(f"acquisition: usb {_pm(e.usb_duration_s, fmt='.1f', unit='s')} ({len(e.usb_files)} part(s)), input log "
             f"{_pm(e.log_duration_s, fmt='.1f', unit='s')}, edc {e.edc_name or '-'}, sampling {_pm(e.sampling_period_ms, fmt='g', unit='ms')} | "
             f"{len(e.issues)} issue(s)" + (": " + " / ".join(e.issues[:3]) if e.issues else ""))
    return L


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


def plot_test_sheet(group, ref_mode="empty_ref", vref=None, t_min=-5.0, post_s=5.0, fft_seg_periods=8, fft_detrend="linear",
                    fft_window="hann", fft_logy=True, fft_fmax=None, noise_source="rest", temp_unc_c=None, model=None,
                    save=True, prefix="sheet", wrap=170, use_tex=None, branches=None, cycle=None):
    """ONE figure for one test or one up / down pair of tests (updown_groups): saved, closed, returned.
      1  I(t)        measured current                     (band = noise at rest)
      2  Omega(t)    measured blade speed + INPUT dashed   (band = noise at rest)
      3  T(t)        Exelog channels (only if a temperature file is matched; line style = channel)
      4  I - I_ref vs Omega   (the ref_mode reference with the same input; I if none)
      5  amplitude spectra of I and Omega (Welch, segments of fft_seg_periods periods; sines and sweeps only)
      6  text: every metadata of the test(s)
    Up / down (sweeps, ramps, steps): a branch is 'up' when its INPUT increases (|speed|, or the amplitude of a sweep), 'down' when it
    decreases (branch_segments). Up = red, down = blue; a test going up then down is split; down branches are drawn against REVERSED
    time (t_end - t) so that they lie on the up branch (hysteresis). Other tests: one colour, ordinary time.
    branches = {id(test): [(branch, t0, t1), ...]} to draw only part of a test (one CYCLE, see branch_cycles), cycle = (k, n)."""
    set_plot_style(use_tex)
    vref = DBG_ADC_VREF_VALID if vref is None else vref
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
                            sp = amplitude_spectrum(s["t_s"], s[c], a0, a1, fft_detrend, fft_window, seg_s=seg, noise="floor")
                            if sp is None:
                                continue
                            f, A = sp["f"], sp["A"]
                            if fft_fmax:
                                f, A = f[f <= fft_fmax], A[f <= fft_fmax]
                            ax[key].plot(f, A, color=col, ls=ls_test, lw=0.9)
                            if np.isfinite(sp["level"]):
                                ax[key].axhline(sp["level"], color=col, ls=(0, (4, 2)), lw=0.7)
                            if e.freq_hz:
                                ax[key].axvline(e.freq_hz, color="0.3", ls=":", lw=1.0)
                        handles.setdefault(("nz",), plt.Line2D([], [], color="0.3", ls=(0, (4, 2)), lw=0.7, label="spectrum noise level"))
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


# ---------------------------------------------------------------- PLOT 0: grain size / sampling height of the matched samples vs station
ICE_COLS_LABEL = {"grain_flocs": "flocs analysis", "grain_crystals": "crystals analysis", "crystal_intercept": "crystal mean intercept",
                  "sampling_height": "frazil sampling height"}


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


# %% LOAD SAVED EXPEDITION (run first) ===========================================================================================
# E = the ExperimentSet saved by the loader (no reloading / matching). Re-run this cell after a new SAVE in the loader.
E, E_INFO = load_saved_expedition()


# %% PLOT 0 - GRAIN SIZE (and sampling height) OF THE SAMPLES MATCHED TO THE TESTS vs station =======================================
# Value attached to the tests by the loader (e.ice_char, filled stars, error bar = uncertainty of the summary csv), number of tests next
# to it; open grey circles = the other samples of the same station (not used), as in plot_ice_characterization, to compare.
GS_COLS = ("grain_flocs", "grain_crystals")          # panels: grain_flocs | grain_crystals | crystal_intercept | sampling_height
GS_SHOW_OTHER_SAMPLES = True                         # re-reads the summaries (ICE_CHAR_ROOT of the loader)
GS_PLOT_HEIGHT = True                                # second figure: sampling height vs station
GS_SAVE = True
GS_FIG = plot_ice_vs_station(E, cols=GS_COLS, show_other_samples=GS_SHOW_OTHER_SAMPLES, save=GS_SAVE)
if GS_PLOT_HEIGHT:
    GS_FIG_H = plot_ice_vs_station(E, cols=("sampling_height",), show_other_samples=GS_SHOW_OTHER_SAMPLES, save=GS_SAVE)
print(ice_matched_table(E).drop(columns="days").to_string(index=False))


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
SH_DAYS = ["2026-11-11"]                   # e.g. ["2026-11-15"]
SH_TESTS = None                   # e.g. [("2026-11-15", "10-23-16")]
SH_STATIONS = None
SH_MEDIA = None                   # e.g. ["frazil", "labgrown_frazil", "saltwater", "air-empty"]
SH_TEST_TYPES = None              # None = every type (unknown / rest too: sheet with the metadata only)
SH_EXTRA = {}                     # any other E.filter criterion
SH_INCLUDE_REFERENCES = True      # tests of the reference days too
SH_APPLY_EXCEPTIONS = False       # False = ALL tests (the excluded ones are marked EXCLUDED in the text)
SH_USABLE_ONLY = False            # False = undecodable usb too (sheet with the metadata, empty signal panels)
# ---- HOW
SH_PAIR_UPDOWN = True
SH_SPLIT_CYCLES = True            # a test whose input makes several up / down cycles -> one sheet per cycle
SH_PAIR_MAX_GAP_H = None          # pair only if the two tests started within this many hours (None = same day, any gap)
SH_REF = "empty_ref"              # current subtracted in row 4: "no_ref" | "empty_ref" | "ninja_ref" | "saltwater_ref"
SH_VREF = DBG_ADC_VREF_VALID
SH_T_MIN, SH_POST_S = -5.0, 5.0   # time window of the non-coloured tests: [T_MIN, end of the test + POST_S] s
SH_NOISE_SOURCE = "rest"          # bands of rows 1, 2, 4: noise with the motor at rest ("rest") | "local"
SH_TEMP_UNC_C = None              # temperature band [°C] (Exelog accuracy), None = no band
SH_FFT_SEG_PERIODS = 8            # Welch segments of this many periods of the commanded frequency (None = one segment)
SH_FFT_DETREND, SH_FFT_WINDOW = "linear", "hann"
SH_FFT_LOGY, SH_FFT_FMAX = True, None
SH_MODEL = dict(GEAR_EFFICIENCY=0.75)   # conversion settings (only used by converted quantities)
SH_MAX_FIGURES = 1000
SH_USE_TEX = USE_TEX

SH_SEL = select_tests(E, days=SH_DAYS, tests=SH_TESTS, stations=SH_STATIONS, media=SH_MEDIA, test_types=SH_TEST_TYPES, extra=SH_EXTRA,
                      include_references=SH_INCLUDE_REFERENCES, apply_exceptions=SH_APPLY_EXCEPTIONS, usable_only=SH_USABLE_ONLY)
SH_GROUPS = plot_all_test_sheets(SH_SEL, pair_updown=SH_PAIR_UPDOWN, pair_max_gap_h=SH_PAIR_MAX_GAP_H, split_cycles=SH_SPLIT_CYCLES,
                                 max_figures=SH_MAX_FIGURES,
                                 ref_mode=SH_REF, vref=SH_VREF, t_min=SH_T_MIN, post_s=SH_POST_S, fft_seg_periods=SH_FFT_SEG_PERIODS,
                                 fft_detrend=SH_FFT_DETREND, fft_window=SH_FFT_WINDOW, fft_logy=SH_FFT_LOGY, fft_fmax=SH_FFT_FMAX,
                                 noise_source=SH_NOISE_SOURCE, temp_unc_c=SH_TEMP_UNC_C, model=SH_MODEL, use_tex=SH_USE_TEX)

# ---- NEXT PLOT SECTIONS (to be added one by one, same structure):
#   (the former PLOT 1, plot_time_fft / plot_time_series, is still defined above and can be called by hand)
#   PLOT 2  Delta I vs omega (raw), up / down branches, lin and log-log, local slope n = d ln(Delta I) / d ln(omega)
#   PLOT 3  tau vs gamma_dot with n from the data (not fixed), Herschel-Bulkley fit -> tau_0, K, n ; eta_app at a fixed gamma_dot
#   PLOT 4  start-up transient: tau vs blade angle (peak / plateau stress, angle at the peak)
#   PLOT 5  oscillations: Lissajous (Delta I vs theta, Delta I vs theta_dot), G', G'' and |eta*| vs strain amplitude and frequency
#   PLOT 6  per-sample parameters (tau_0, peak stress, eta at fixed gamma_dot, G', G'') vs phi_s, Krieger-Dougherty / Maron-Pierce
#   PLOT 7  mu(I) (granular reading), repeatability / ageing vs time since sampling, temperature
#   PLOT 8  Newtonian calibration (torque constant x efficiency, geometry factor) if a reference fluid was run


# %% (COMMENTED OUT while testing PLOT 1) SPEED + TEMPERATURE vs time, every test with a matched temperature file ==============================
# Exelog times on the laptop clock (offset in the title). Tests whose usb cannot be decoded are not plotted.
# plot_all_speed_temperature(E, statuses=TEMP_PLOT_STATUSES, vref=DBG_ADC_VREF_VALID, save=SAVE_TEMP_FIGS, show=SHOW_TEMP_FIGS)
# one test only:  plot_speed_temperature(E.filter(date="2026-11-11", time="13-55-47")[0], show=True)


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

# RHEO_SEL = E.filter(**RHEO_SELECTION).filter(lambda e: not excluded_from_plots(e) and usb_usable(e)[0])
# print(f"[rheo] {len(RHEO_SEL)} test(s) selected by {RHEO_SELECTION} (excluded / undecodable ones removed)")
# if RHEO_LEVEL == "series":
#     RHEO_DATA = [d for d in (rheo_series(e, ref=reference_for(e)) for e in RHEO_SEL) if d is not None]
# else:
#     RHEO_DATA = rheo_table(RHEO_SEL)
# RHEO_N_REF = sum(d.attrs.get("ref") is not None for d in RHEO_DATA) if isinstance(RHEO_DATA, list) else int(RHEO_DATA["ref"].notna().sum()) if len(RHEO_DATA) else 0
# plot_rheo(RHEO_DATA, x=RHEO_X, y=RHEO_Y, group=RHEO_GROUP, kind=RHEO_KIND, logx=RHEO_LOGX, logy=RHEO_LOGY, name=RHEO_PLOT_NAME,
#           title=f"{RHEO_SELECTION} | {RHEO_SUBTRACT_REF} current subtracted for {RHEO_N_REF} / {len(RHEO_DATA)} test(s)")

# ---- EXAMPLES (copy them above the line, or run them as they are)
# 1. stress and shear rate vs time for ONE test, empty-motor current subtracted:
#       e = E.filter(date="2026-11-15", time="10-23-16")[0]
#       s = rheo_series(e, ref=reference_for(e, "empty_ref"))
#       plot_rheo([s], x="t_s", y="load", name="stress_vs_t_15-11_10-23-16")
#       plot_rheo([s], x="t_s", y="rate", name="rate_vs_t_15-11_10-23-16")
# 2. flow curves (stress vs shear rate) of every 1 Hz sine of station 400, one colour per test date:
#       sel = E.filter(station="400", test_type="sine", freq_hz=1).filter(lambda e: usb_usable(e)[0])
#       plot_rheo([rheo_series(e, ref=reference_for(e)) for e in sel], x="rate", y="load", group="date", name="st400_sines_1Hz")
# 3. one point per test: peak stress vs solid fraction (error bars on both), coloured by station, ramps only:
#       T = rheo_table(E.filter(medium="frazil", test_type="ramp"))
#       plot_rheo(T, x="phi_s", y="load_max", group="station", kind="scatter", name="peak_stress_vs_phi_ramps")
# 4. the same in raw units (no conversion) to check the signals:
#       T = rheo_table(E.filter(medium="frazil", test_type="ramp"), convert_rate=False, convert_blade=False, convert_stress=False,
#                      convert_torque=False)
#       plot_rheo(T, x="rate_max", y="load_max", group="station", kind="scatter", name="raw_peak_current_vs_motor_rpm")
# 5. torque instead of stress for one plot only:  rheo_series(e, ref=reference_for(e), convert_stress=False)
# 6. granular reading (paper): friction coefficient vs blade angle for one ramp, to see the transient (peak ~10 deg, steady > 50 deg):
#       s = rheo_series(e, ref=reference_for(e), convert_friction=True)
#       plot_rheo([s], x="theta_deg", y="load", name="mu_vs_theta")


# %% DEBUG: the ~500 rpm ramp, tests + references + input, one valid ADC scaling ===================================
# edc_ramp_check(E, vref=DBG_ADC_VREF_VALID)          # saved .edc vs planned mapping vs measured peak (all ramps, flagged)
# plot_ramp_debug(E, vref=DBG_ADC_VREF_VALID, quantity="speed", save=DBG_SAVE, show=DBG_SHOW)