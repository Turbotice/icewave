"""
ice_characterization_v1.py  -  grain size and frazil height from the CASCADES26 ice-characterisation photos

WHAT IT DOES
    1. PHOTOS: for every station listed in STATION_IMAGES (edit it!), takes the photos lying directly in the
       station folder (sub-folders are ignored):
             "all"            every photo of the folder (.jpg, .png, .tif, .heic, .rw2 ...)
             []               none
             ["a.jpg", ...]   only these files
       Kind of a photo: 'grain' in the file name -> grain size, 'vertical' -> frazil height. A photo with
       neither word (e.g. P1055792.RW2) is handled as UNKNOWN_KIND says ("ask" = asked once in the console, the
       answer is kept in its scale_<photo>.txt).
       With "all", a raw file (.RW2 ...) is skipped when a .jpg of the same name is also there (SKIP_RAW_IF_JPG).
    2. TEAMS / LOG: the team(s) that sampled a photo are read from its file name (TEAM_TOKENS, case-insensitive).
       LOG_Chipiron_full.xlsx (sheet 'samples', column 'Sampled by ...') - or LOG_UMA_Chipiron.xlsx if
       LOG_SOURCE = "uma" - says which team's frazil went into Chipiron; every photo is flagged:
             Used_in_Chipiron = yes      the photo's teams match the log
                              = no       station not in the log, or another team's frazil was used
                              = unknown  station in the log but no team written ("not in LOG_UMA")
       USED_OVERRIDES forces the flag, per (station, sample) or per (station, file name); traced in the
       Log_sampled_by column ("... | override"). PROCESS_UNUSED = False only processes the used photos.
    3. SCALE: zoom/pan freely with the toolbar, then (toolbar tool OFF) left-click the two ends of a known length,
       Enter, and type the real length in the console. Saved in <station>/scale_<photo name>.txt.
       ASK_SCALE = False reads it from the txt (asked only if missing and ASK_IF_SCALE_MISSING = True).
    4. ROI: same window, drag a rectangle (corners/edges can be dragged), Enter. Saved as 'roi_px = x0, y0, x1, y1'
       in the same txt. A saved ROI is drawn when the window opens: Enter keeps it. ASK_ROI = False reads it.
             grain photo:    rectangle or ellipse (GRAIN_ROI_SHAPE; key 't' toggles in the window) = area analysed;
                             keep it off the rulers and, with an ellipse, just inside the dish rim;
                             Enter with no shape = whole photo
             vertical photo: rectangle = the frazil column, from JUST ABOVE the top to below the bottom, as wide as
                             the tube without walls / rope. The profile runs down its vertical centre line,
                             averaged across its width.
       ROTATION: the ROI can be turned (tilted petri dish, tilted tube): 'angle' slider under the photo, or keys
       '[' / ']' = -1 / +1 deg, '{' / '}' = -5 / +5 deg (positive = clockwise on screen). The shape keeps its centre;
       move / resize it as usual. Saved as 'roi_angle_deg' next to roi_px (roi_px = the box before rotation).
       For a vertical photo, the profile runs along the rotated centre line of the rectangle.
       The SCALE and ROI windows open with SCALE_ROI_ENHANCE ('clahe_strong': strong local contrast, makes dark
       ruler graduations readable). In the SCALE and ROI windows, key 'e' cycles the contrast enhancement of the display (ENHANCE_MODES) to see
       the ruler / grains better.
    5. GRAIN SIZE: every grain photo is analysed TWICE (GRAIN_ANALYSES), i.e. its window opens twice:
             'flocs'     clusters of crystals (features texture / colour / lightness)
             'crystals'  individual crystals inside the flocs (feature crystals, full resolution)
         Both results go in the same csv files, told apart by the 'Analysis' column (flocs / crystals / height).
         Parameters, check pictures, processed images and object tables are saved per analysis.
       One window shows every processing step, updated live:
             big panel   final result on the photo (green = grains kept)
             1  enhanced input (radio buttons: none / stretch / equalize / clahe)
             2  'texture': edge strength |grad L*| ; 'colour' / 'lightness': smoothed background L*
             3  feature map (radio buttons 'grain feature'):
                  texture    crystal edges: |grad L*| averaged over TEXTURE_WINDOW_MM, minus its smooth
                             background -> textured grains stand out, smooth interference colours do not
                             (best under crossed polarisers, where the background colours vary a lot)
                  colour     distance in L*a*b* between each pixel and a smoothed background
                  lightness  same with L* only (ignores the polariser colours)
                  crystals   INDIVIDUAL CRYSTALS inside the flocs (texture / colour / lightness find flocs, i.e.
                             clusters): computed on the FULL-RESOLUTION ROI. Edges = |grad L*| > threshold; flocs =
                             edges closed + filled; crystals = cells between edges, split by a watershed seeded at
                             cell centres >= 'min radius' from any edge (slider). Also gives the mean intercept length
                             (floc length crossed by test lines / number of edges crossed), which does not depend on
                             the min-radius setting: a cross-check of the crystal size.
             4  histogram of the contrast in the ROI, Otsu threshold (dashed) and threshold used (red)
             5  binary mask: contrast > threshold
             6  after opening / closing / hole filling
             7  objects and why they are rejected (green kept, blue touching the ROI edge, orange too small,
                purple too large, magenta too elongated or too thin, red excluded by hand)
                'too thin' = area / width^2 > max elongation, width = 2 x largest inscribed radius: catches
                curved thin objects (dish rim, scratches) that the aspect ratio misses
         Sliders: threshold (x Otsu), min area, max area (grains are small), max elongation. Left click on an object (big panel): kept -> excluded by hand; rejected (too large /
         small / elongated / touching the ROI edge) -> INCLUDED by hand (cyan); hand-excluded or hand-included ->
         back to automatic. A click next to an object takes the nearest one within CLICK_SEARCH_MM.
         Zooming the big panel zooms every image panel. Enter = accept, Escape = reject (nothing saved).
    6. FRAZIL HEIGHT: one window shows the photo, the straightened band that is averaged, the standardised
       L*, a*, b*, texture profiles and the transition strength (ends of the ROI shaded: not searched).
       The two strongest transitions are proposed as top (orange) and bottom (magenta); left click = move top,
       right click = move bottom (on the photo or any profile panel). Radio buttons = contrast enhancement.
       Enter = accept, Escape = reject (nothing saved).
    SAVED PARAMETERS: on accept, the processing parameters are written in scale_<photo>.txt (grain: feature,
       enhancement, threshold factor, min / max area, max elongation, hand-excluded points; height: enhancement,
       top / bottom positions and how they were set). USE_SAVED_PARAMS = True opens the next run with them;
       AUTO_ACCEPT_SAVED = True re-processes photos that have saved parameters without opening the window
       (e.g. after changing the code), the check picture is still saved.
    PROCESSED IMAGES: with SAVE_PROCESSED_IMAGES = True, accepting a photo also writes
       <station>/processed_<grain|vertical>_<photo>.png, made with the final settings (settings printed on it):
         grain:  original | enhanced input | edge strength (panel 2) | feature > threshold | objects by reason |
                 final objects outlined on the edge strength | legend |
                 final grains outlined and numbered on the original (numbers = grain_id in the per-grain table)
         height: original | enhanced input with ROI | straightened band | profiles | transition strength |
                 final top / bottom and height on the original
       Files starting with 'processed_' are never taken as photos.
    7. On accept, results with uncertainties go to <station>/ice_characterization_results_<station>.csv (long
       format, one row per parameter) plus, in <station>/ice_charac_checks/, the check picture (all panels) and,
       for grains, the per-grain table. Re-processing a photo replaces its previous rows.
    8. SUMMARY PER SAMPLE: all photos of the same sample (same team(s)) and the same kind are combined in
       <station>/ice_characterization_summary_<station>.csv, rebuilt after every accepted photo:
         - photo-averaged rows (same Parameter names as the per-photo file): Value = mean over the N photos,
           Std_between_photos = standard deviation between photos (variability), Uncertainty =
           sqrt(Std_between_photos^2 / N + mean(per-photo uncertainty^2) / N)   (N = 1: the per-photo uncertainty)
         - grains only, 'pooled_...' rows: the statistics of all grains of the N photos put together (from the
           per-grain tables), scale uncertainty = rms of the photos' relative scale uncertainties.
       Photos without a team in their name all fall in the sample 'no-team'.

UNCERTAINTIES
    Scale: click uncertainty CLICK_UNC_PX on each end + the uncertainty you give on the known length -> relative
           uncertainty r_s on mm/px, propagated to every length (x1) and area (x2).
    Grain statistics: statistical uncertainty (sem for the mean, std/sqrt(2(N-1)) for the std, bootstrap for the
           median and percentiles) combined in quadrature with the scale part.
    Height: each edge = half width at half maximum of its transition peak in the 'transition strength' profile.
           Auto edge: the detected peak (half of the peak height). Hand-placed edge (MANUAL_UNC_FROM_PEAK): the peak
           nearest the click within +- MANUAL_PEAK_SEARCH_MM, half width at half prominence (so the background
           level does not widen it), widened to reach the click if you clicked off the peak.
           No peak found (or flag False): MANUAL_EDGE_UNC_MM.
           Combined in quadrature with the scale part.
    Not included: perspective (ruler and object not in the same plane), refraction through the dish/tube, touching
    grains merged into one, pixel resolution of small grains.

LOADING THE RESULTS FROM ANOTHER SCRIPT
    from ice_characterization_v15 import load_ice_characterization, load_ice_summary
    long_df = load_ice_characterization(wide=False)   # every row of every station csv (per photo)
    wide_df = load_ice_characterization()             # one row per (photo, analysis): value + _unc columns
    sample_df = load_ice_summary()                    # one row per (station, sample, kind, analysis): value, _unc,
                                                      # _std_photos   (Analysis = flocs / crystals / height)

REQUIREMENTS
    numpy, scipy, pandas, matplotlib, pillow, openpyxl
    pillow-heif for .HEIC (pip install pillow-heif), rawpy for .RW2 and other raw files (pip install rawpy),
    scikit-image for the 'clahe' enhancement (pip install scikit-image; without it a local normalisation is used)
    Needs an interactive matplotlib window: in Spyder run  %matplotlib qt  once before running the script.
"""

# %% Initialization
import re
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

if any(b in matplotlib.get_backend().lower() for b in ("inline", "agg")) and __name__ == "__main__":
    for _b in ("QtAgg", "TkAgg"):
        try:
            matplotlib.use(_b, force=True)
            break
        except Exception:
            pass
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.widgets import EllipseSelector, RadioButtons, RectangleSelector, Slider
from PIL import Image, ImageOps
from scipy import ndimage as ndi

# ======================= USER CONFIGURATION =======================
ICE_CHARAC_ROOT = Path(r"C:\Users\Gulliver\Desktop\matilde\CASCADES26\git_clone_turbotice_icewave\icewave\icewave"
                       r"\chipiron\Ice_characterization_TAKUVIK\ice_characterization_all")
CHIPIRON_ROOT = ICE_CHARAC_ROOT.parent.parent  # ...\chipiron
FULL_LOG = Path(r"C:\Users\Gulliver\Desktop\matilde\CASCADES26\git_clone_turbotice_icewave\icewave\icewave\chipiron\Phonefleet_data\LOG_Chipiron_full.xlsx")                 # None = first LOG_Chipiron_full.xlsx found under CHIPIRON_ROOT
UMA_LOG = Path(r"C:\Users\Gulliver\Desktop\matilde\CASCADES26\git_clone_turbotice_icewave\icewave\icewave\chipiron\LOGS\LOG_UMA_Chipiron.xlsx")                   # None = CHIPIRON_ROOT\Sorties_UMA\LOG_UMA_Chipiron.xlsx (else first one found)
LOG_SOURCE = "full"              # "full" (LOG_Chipiron_full, sheet samples) or "uma" (LOG_UMA_Chipiron)

# photos used per station: "all" = every photo directly in the station folder, [] = none,
# or a list of file names, e.g. ["type1_grain_dry_lab_uma_PFIS.jpg", "P1055792.RW2"]
STATION_IMAGES = {
    "101": "all",
    "102": "all",
    "103": "all",
    "200": "all",
    "201": "all",
    "202": "all",
    "203": "all",
    "301": "all",
    "302": "all",
    "303": "all",
    "400": "all",
    "401": "all",
}


UNKNOWN_KIND = "ask"             # photo with neither 'grain' nor 'vertical' in its name: "ask" | "grain" | "vertical" | "skip"
SKIP_RAW_IF_JPG = True           # with "all": skip a raw file (.RW2 ...) when a .jpg/.jpeg of the same name exists
RAW_HALF_SIZE = True             # raw files decoded at half resolution (faster; photos are shown <= DISPLAY_MAX_SIDE anyway)

ASK_SCALE = True              # False = read scale_<photo>.txt written by a previous run
ASK_IF_SCALE_MISSING = True      # with ASK_SCALE = False: ask anyway when the txt is missing (False = skip photo)
ASK_ROI = True                   # False = read roi_px from scale_<photo>.txt written by a previous run
ASK_IF_ROI_MISSING = True        # with ASK_ROI = False: ask anyway when no ROI is saved (False = skip photo)
PROCESS_UNUSED = True            # also process photos of frazil that was not used in Chipiron
SKIP_DONE = True                 # skip a photo that already has results in the station csv
DO_GRAIN = True
DO_HEIGHT = True

# force the Used_in_Chipiron flag: {(station, sample_label or file name): "yes" | "no" | "unknown"}
# (sample_label as printed in the summary table)
USED_OVERRIDES = {
    ("400", "labgrown-mizof"): "yes",   # labgrown frazil of station 400: analysed as used
}
MATCH_MODE = "exact"             # "exact": photo teams == log teams ; "subset": one included in the other
# canonical team name: regex searched in the lower-case file name / log text (order = order in sample labels)
TEAM_TOKENS = {
    "uma":       r"uma",
    "amundsen":  r"amundsen",
    "zodiac":    r"zodiac",
    "icework":   r"icework",
    "labgrown":  r"labgrown",
    "optics":    r"optic",
    "bio-om-tm": r"bio[-_ ]?om(ics)?[-_ ]?tm",
    "pfis":      r"pfis",
    "mizof":     r"mizof",
}
RAW_EXTENSIONS = (".rw2", ".dng", ".cr2", ".cr3", ".nef", ".arw", ".orf", ".raf")
IMAGE_EXTENSIONS = (".jpg", ".jpeg", ".png", ".tif", ".tiff", ".heic", ".heif") + RAW_EXTENSIONS

DISPLAY_MAX_SIDE = 2000          # photos are shown / processed at most this many px on their long side
CLICK_UNC_PX = 3.0               # uncertainty of one click, full-resolution pixels
DEFAULT_KNOWN_LENGTH_UNC_MM = 0.5

# contrast enhancement
ENHANCE_MODES = ("none", "stretch", "equalize", "clahe", "clahe_strong")
SCALE_ROI_ENHANCE = "clahe_strong"   # enhancement shown when the SCALE / ROI windows open ('e' cycles; "none" = off)
GRAIN_ENHANCE = "none"           # starting enhancement for the grain analysis (radio buttons in the window)
HEIGHT_ENHANCE = "none"          # starting enhancement for the height analysis
STRETCH_PERCENTILES = (1, 99)    # 'stretch': these percentiles (inside the ROI) -> 0 and 1, per channel
CLAHE_CLIP = 0.02                # 'clahe': clip limit of skimage.exposure.equalize_adapthist
CLAHE_TILE_FRACTION = 1 / 8      # 'clahe': tile size as a fraction of the image long side
CLAHE_STRONG_CLIP = 0.05         # 'clahe_strong': stronger local contrast (e.g. to read a dark ruler)
CLAHE_STRONG_TILE_FRACTION = 1 / 16

# grain segmentation (lengths in mm, converted with the scale)
BG_SIGMA_MM = 3.0                # background smoothing (larger than the grains)
SMOOTH_SIGMA_MM = 0.15           # noise smoothing of the contrast map
OPEN_RADIUS_MM = 0.2             # morphological opening / closing radius
THRESH_FACTOR = 1.0              # x Otsu threshold (slider in the window)
MIN_GRAIN_AREA_MM2 = 0.5         # (slider in the window)
MAX_GRAIN_AREA_MM2 = 30.0        # (slider in the window) objects larger than this are rejected
MAX_AREA_SLIDER_MM2 = 200.0      # upper end of the max-area slider
GRAIN_ANALYSES = ("flocs", "crystals")   # each grain photo is analysed once per entry (window opens per entry)
GRAIN_FEATURE = "texture"        # starting feature of the 'flocs' analysis: "texture" | "colour" | "lightness"
FEATURES = ("texture", "crystals", "colour", "lightness")
ANALYSIS_FEATURES = {"flocs": ("texture", "colour", "lightness"), "crystals": ("crystals",)}
# 'crystals': individual crystals inside the flocs, on the FULL-RESOLUTION ROI
CRYSTAL_EDGE_SIGMA_MM = 0.05     # scale of the crystal edges (gaussian gradient of L*)
CRYSTAL_MIN_RADIUS_MM = 0.12     # (slider) watershed seeds = cell centres at least this far from any edge
CRYSTAL_MIN_AREA_MM2 = 0.02      # area range set when switching to 'crystals' (sliders)
CRYSTAL_MAX_AREA_MM2 = 5.0
FLOC_CLOSE_MM = 0.5              # floc mask = edges closed over this radius + holes filled
FLOC_OPEN_MM = 0.3               # ... then opened over this radius (removes isolated edge bits)
CRYSTAL_MAX_MPIX = 12.0          # full-resolution ROI crops larger than this are downsampled
INTERCEPT_LINE_STEP_MM = 0.5     # spacing of the test lines for the mean intercept length
TEXTURE_EDGE_SIGMA_MM = 0.05     # 'texture': scale of the crystal edges (gaussian gradient of L*)
TEXTURE_WINDOW_MM = 0.3          # 'texture': edge strength averaged over this window -> fills the grains
MAX_ASPECT_RATIO = 6.0           # longer objects (ruler marks, scratches) are rejected
CLICK_SEARCH_MM = 1.5            # a click on the background takes the nearest object within this distance
MAX_ELONGATION = 8.0             # (slider) area / width^2 above this = too thin (dish rim, scratches); disc ~0.8
GRAIN_ROI_SHAPE = "rectangle"    # starting ROI shape of grain photos: "rectangle" or "ellipse" (key 't' toggles)
SAVE_PROCESSED_IMAGES = True     # on accept: <station>/processed_<kind>_<photo>.png (original, steps, final result)
PROCESSED_DPI = 200
USE_SAVED_PARAMS = True          # start each analysis window from the parameters saved at the last accept
AUTO_ACCEPT_SAVED = False       # True: photos with saved parameters are re-processed and saved without a window
L_WEIGHT = 1.0                   # weight of lightness vs colour (a*, b*) in the contrast
N_BOOTSTRAP = 2000

# frazil height
PROFILE_SMOOTH_MM = 2.0
MIN_EDGE_SEPARATION_MM = 5.0
MANUAL_EDGE_UNC_MM = 2.0         # uncertainty of a hand-placed edge when no transition peak is found near the click
MANUAL_UNC_FROM_PEAK = True      # hand-placed edge: uncertainty = half width of the transition peak you clicked on
MANUAL_PEAK_SEARCH_MM = 3.0      # look for that peak within +- this distance of the click
MANUAL_MIN_PROMINENCE = 0.2      # a peak counts if its prominence is >= this x the strongest one of the profile
# ==================================================================

RESULTS_NAME = "ice_characterization_results_{station}.csv"
ANGLE_KEYS = {"[": -1.0, "]": 1.0, "{": -5.0, "}": 5.0}   # ROI rotation keys (deg)
SUMMARY_NAME = "ice_characterization_summary_{station}.csv"
SUMMARY_COLUMNS = ["Station", "Sample", "Used_in_Chipiron", "Log_sampled_by", "Kind", "Analysis", "N_photos", "Images",
                   "Parameter", "Notation", "Value", "Uncertainty", "Std_between_photos", "Units", "Method",
                   "Updated_on"]
CHECK_DIR = "ice_charac_checks"
PROCESSED_PREFIX = "processed_"
RESULT_COLUMNS = ["Station", "Sample", "Used_in_Chipiron", "Log_sampled_by", "Kind", "Analysis", "Image", "Parameter",
                  "Notation", "Value", "Uncertainty", "Units", "Method", "Scale_file", "Processed_on"]
REASONS = ["kept", "touches ROI edge", "too small", "too large", "too elongated / thin", "excluded by hand",
           "included by hand"]
REASON_COLORS = ["lime", "tab:blue", "tab:orange", "tab:purple", "magenta", "red", "cyan"]
KEPT_CODES = (0, 6)   # automatic + hand-included


# %% Teams, logs, photo inventory
def natural_key(s):
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", str(s))]


def teams_from_text(text):
    s = str(text).lower()
    return frozenset(k for k, pat in TEAM_TOKENS.items() if re.search(pat, s))


def sample_label(teams):
    order = list(TEAM_TOKENS)
    return "-".join(sorted(teams, key=order.index)) if teams else "no-team"


def station_key(v):
    """101 / 101.0 / '101' -> '101' ; anything else -> stripped string."""
    try:
        f = float(v)
        return str(int(f)) if f == int(f) else str(v).strip()
    except (TypeError, ValueError):
        return str(v).strip()


def _find(name, default=None):
    if default is not None and Path(default).exists():
        return Path(default)
    hits = sorted(CHIPIRON_ROOT.rglob(name)) if CHIPIRON_ROOT.exists() else []
    hits = [h for h in hits if not h.name.startswith("~$")]
    return hits[0] if hits else None


def read_station_log():
    """{station: {"raw": 'Sampled by' text, "teams": [frozenset, ...]}} from the chosen log."""
    if LOG_SOURCE == "full":
        path = _find("LOG_Chipiron_full.xlsx", FULL_LOG)
        sheet = "samples"
    else:
        path = _find("LOG_UMA_Chipiron.xlsx", UMA_LOG or CHIPIRON_ROOT / "Sorties_UMA" / "LOG_UMA_Chipiron.xlsx")
        sheet = 0
    if path is None:
        raise FileNotFoundError(f"log for LOG_SOURCE='{LOG_SOURCE}' not found under {CHIPIRON_ROOT}")
    df = pd.read_excel(path, sheet_name=sheet)
    st_col = next(c for c in df.columns if str(c).strip().lower() == "station")
    by_col = next(c for c in df.columns if str(c).strip().lower().startswith("sampled by"))
    out = {}
    for st, raw in zip(df[st_col], df[by_col]):
        if pd.isna(st):
            continue
        st = station_key(st)
        entry = out.setdefault(st, {"raw": [], "teams": []})
        if pd.isna(raw):
            continue
        raw = str(raw).strip()
        if raw not in entry["raw"]:
            entry["raw"].append(raw)
        if re.search(r"not in|unknown|^-?$", raw, re.I):   # e.g. 'not in LOG_UMA': station used, team not logged
            continue
        for part in re.split(r"[,;/]", raw):
            t = teams_from_text(part)
            if t and t not in entry["teams"]:
                entry["teams"].append(t)
    for e in out.values():
        e["raw"] = "; ".join(e["raw"])
    print(f"log: {path}  ({len(out)} stations)")
    return out


def used_flag(teams, log_entry):
    if log_entry is None:
        return "no"
    if not log_entry["teams"]:
        return "unknown"
    for lt in log_entry["teams"]:
        if teams == lt or (MATCH_MODE == "subset" and teams and (teams <= lt or lt <= teams)):
            return "yes"
    return "no"


def photo_kind(photo):
    """'grain' / 'vertical' from the file name, else UNKNOWN_KIND (asked once and kept in the scale txt)."""
    name = photo.stem.lower()
    if "grain" in name:
        return "grain"
    if "vertical" in name:
        return "vertical"
    saved = read_meta(photo).get("kind")
    if saved:
        return saved[0]
    if UNKNOWN_KIND != "ask":
        return UNKNOWN_KIND
    while True:
        a = input(f"  kind of {photo.parent.name}/{photo.name}?  g = grain, v = vertical, s = skip: ").strip().lower()
        if a[:1] in ("g", "v", "s"):
            kind = {"g": "grain", "v": "vertical", "s": "skip"}[a[:1]]
            update_meta(photo, [("kind", kind)])
            return kind


def select_photos(sdir, selection):
    files = sorted((p for p in sdir.iterdir() if p.is_file() and p.suffix.lower() in IMAGE_EXTENSIONS
                    and not p.name.startswith(("~$", PROCESSED_PREFIX))), key=lambda p: natural_key(p.name))
    if isinstance(selection, str) and selection.lower() == "all":
        if SKIP_RAW_IF_JPG:
            jpg_stems = {p.stem.lower() for p in files if p.suffix.lower() in (".jpg", ".jpeg")}
            skipped = [p.name for p in files if p.suffix.lower() in RAW_EXTENSIONS and p.stem.lower() in jpg_stems]
            if skipped:
                print(f"  {sdir.name}: raw files skipped (same-name jpg present): {', '.join(skipped)}")
            files = [p for p in files if not (p.suffix.lower() in RAW_EXTENSIONS and p.stem.lower() in jpg_stems)]
        return files
    by_name = {p.name.lower(): p for p in files}
    out = []
    for name in selection or []:
        p = by_name.get(str(name).lower())
        if p is None:
            print(f"  ! {sdir.name}: '{name}' not found in the station folder")
        else:
            out.append(p)
    return out


def inventory(log):
    """List of dicts, one per photo to process: station, kind, teams, sample label, used flag."""
    rows = []
    for st, selection in STATION_IMAGES.items():
        st = str(st)
        sdir = ICE_CHARAC_ROOT / st
        if not sdir.is_dir():
            print(f"  ! station folder {sdir} not found")
            continue
        entry = log.get(st)
        for photo in select_photos(sdir, selection):
            kind = photo_kind(photo)
            if kind not in ("grain", "vertical"):
                continue
            t = teams_from_text(photo.stem)
            lab = sample_label(t)
            used, log_raw = used_flag(t, entry), entry["raw"] if entry else ""
            forced = USED_OVERRIDES.get((st, photo.name), USED_OVERRIDES.get((st, lab)))
            if forced is not None:
                used = forced
                log_raw = f"{log_raw} | override: {used}" if log_raw else f"override: {used}"
            rows.append(dict(station=st, sdir=sdir, photo=photo, kind=kind, teams=t, label=lab, used=used,
                             log_raw=log_raw))
    return rows


def print_inventory(rows, log):
    print("\nstation | kind     | sample               | used    | log 'sampled by'       | photo")
    keys = {(r["station"], r["label"]) for r in rows} | {(r["station"], r["photo"].name) for r in rows}
    for key in USED_OVERRIDES:
        if key not in keys:
            print(f"  ! USED_OVERRIDES {key}: no such station/sample or file among the selected photos")
    for r in rows:
        print(f"{r['station']:>7} | {r['kind']:<8} | {r['label']:<20} | {r['used']:<7} | {r['log_raw'][:22]:<22} | "
              f"{r['photo'].name}")
    for st, e in log.items():
        if any(r["station"] == st and r["used"] == "yes" for r in rows):
            continue
        if any(r["station"] == st for r in rows):
            print(f"  note: station {st}: no selected photo of the frazil used in Chipiron "
                  f"({e['raw'] or 'team not logged'})")
        else:
            print(f"  note: station {st} is in the log but has no selected photo")


# %% Images, contrast enhancement, scale / ROI files
def open_rgb(path):
    """Full-resolution RGB PIL image (raw files: camera orientation, half size if RAW_HALF_SIZE)."""
    suf = path.suffix.lower()
    if suf in RAW_EXTENSIONS:
        try:
            import rawpy
        except ImportError:
            raise ImportError("raw photo: install rawpy (pip install rawpy)")
        with rawpy.imread(str(path)) as raw:   # orientation of the camera applied by postprocess
            im = Image.fromarray(raw.postprocess(use_camera_wb=True, half_size=RAW_HALF_SIZE, output_bps=8))
    else:
        if suf in (".heic", ".heif"):
            try:
                import pillow_heif
                pillow_heif.register_heif_opener()
            except ImportError:
                raise ImportError("HEIC photo: install pillow-heif (pip install pillow-heif)")
        im = ImageOps.exif_transpose(Image.open(path)).convert("RGB")
    return im


def load_image(path):
    """-> small RGB float image (<= DISPLAY_MAX_SIDE), full width W, full height H, factor f = small/full."""
    im = open_rgb(path)
    W, H = im.size
    f = min(1.0, DISPLAY_MAX_SIDE / max(W, H))
    if f < 1:
        im = im.resize((max(1, round(W * f)), max(1, round(H * f))), Image.LANCZOS)
    return np.asarray(im, dtype=float) / 255.0, W, H, f


def enhance(img, mode, mask=None):
    """Contrast enhancement of an RGB [0, 1] image. mask: pixels used for the statistics (ROI)."""
    if mode == "none":
        return img
    ref = img[mask] if mask is not None and mask.any() else img.reshape(-1, 3)
    if mode == "stretch":
        lo, hi = np.percentile(ref, STRETCH_PERCENTILES, axis=0)
        return np.clip((img - lo) / np.maximum(hi - lo, 1e-6), 0, 1)
    wts = np.array([0.299, 0.587, 0.114])
    Y = img @ wts
    if mode == "equalize":   # histogram equalisation of the luminance, hue kept
        yr = np.sort(ref @ wts)
        Yn = np.searchsorted(yr, Y.ravel()).reshape(Y.shape) / max(len(yr), 1)
        return np.clip(img * (Yn / np.maximum(Y, 1e-4))[..., None], 0, 1)
    if mode in ("clahe", "clahe_strong"):
        frac, clip = ((CLAHE_TILE_FRACTION, CLAHE_CLIP) if mode == "clahe" else
                      (CLAHE_STRONG_TILE_FRACTION, CLAHE_STRONG_CLIP))
        k = max(8, int(max(img.shape[:2]) * frac))
        try:
            from skimage.exposure import equalize_adapthist
            return np.clip(equalize_adapthist(img, kernel_size=k, clip_limit=clip), 0, 1)
        except ImportError:  # local normalisation of the luminance (grey output)
            m = ndi.gaussian_filter(Y, k / 2)
            sd = np.sqrt(ndi.gaussian_filter((Y - m) ** 2, k / 2)) + 1e-4
            g = np.clip(0.5 + (Y - m) / sd / 6, 0, 1)
            return np.repeat(g[..., None], 3, -1)
    raise ValueError(f"unknown enhancement '{mode}' (use one of {ENHANCE_MODES})")


class Enhancer:
    """Cached enhanced versions of one image."""
    def __init__(self, img, mask=None):
        self.img, self.mask, self.cache = img, mask, {}

    def __call__(self, mode):
        if mode not in self.cache:
            self.cache[mode] = enhance(self.img, mode, self.mask)
        return self.cache[mode]


def rgb_to_lab(rgb):
    a = np.where(rgb > 0.04045, ((rgb + 0.055) / 1.055) ** 2.4, rgb / 12.92)
    M = np.array([[0.4124, 0.3576, 0.1805], [0.2126, 0.7152, 0.0722], [0.0193, 0.1192, 0.9505]])
    xyz = a @ M.T / np.array([0.95047, 1.0, 1.08883])
    fx = np.where(xyz > 0.008856, np.cbrt(xyz), 7.787 * xyz + 16 / 116)
    return np.stack([116 * fx[..., 1] - 16, 500 * (fx[..., 0] - fx[..., 1]), 200 * (fx[..., 1] - fx[..., 2])], -1)


def scale_path(photo):
    return photo.parent / f"scale_{photo.name}.txt"


def read_meta(photo):
    """{key: [value, unit, unc]} from scale_<photo>.txt ({} if missing)."""
    p = scale_path(photo)
    d = {}
    if p.exists():
        for line in p.read_text(encoding="utf-8").splitlines():
            if "=" in line and not line.startswith("#"):
                k, v = line.split("=", 1)
                d[k.strip()] = [x.strip() for x in v.split("|")]
    return d


def update_meta(photo, updates):
    """Write / replace the 'key = value' lines of scale_<photo>.txt, keeping every other line."""
    p = scale_path(photo)
    lines = p.read_text(encoding="utf-8").splitlines() if p.exists() else [
        f"# scale and ROI of {photo.name} (pixel coordinates of the full-resolution photo, after EXIF rotation)"]
    keys = [k for k, _ in updates]
    lines = [ln for ln in lines if not ("=" in ln and ln.split("=", 1)[0].strip() in keys)]
    lines += [f"{k} = {v}" for k, v in updates]
    p.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_scale(photo, kind, station, p1, p2, L_mm, sL_mm, W, H):
    Lpx = float(np.hypot(p2[0] - p1[0], p2[1] - p1[1]))
    sLpx = np.sqrt(2) * CLICK_UNC_PX
    mmpx = L_mm / Lpx
    rel = np.sqrt((sL_mm / L_mm) ** 2 + (sLpx / Lpx) ** 2)
    update_meta(photo, [("image", photo.name), ("station", station), ("kind", kind),
                        ("image_size_px", f"{W} x {H}" + (" (raw decoded at half size)"
                                                          if photo.suffix.lower() in RAW_EXTENSIONS and RAW_HALF_SIZE
                                                          else "")),
                        ("point1_px", f"{p1[0]:.2f}, {p1[1]:.2f}"), ("point2_px", f"{p2[0]:.2f}, {p2[1]:.2f}"),
                        ("length_px", f"{Lpx:.3f} | px | {sLpx:.3f}"),
                        ("known_length", f"{L_mm:.6g} | mm | {sL_mm:.6g}"),
                        ("mm_per_px", f"{mmpx:.8g} | mm/px | {mmpx * rel:.4g}"),
                        ("click_unc_px", f"{CLICK_UNC_PX:g}"),
                        ("scale_picked_on", f"{datetime.now():%Y-%m-%d %H:%M:%S}")])
    print(f"  scale saved: {scale_path(photo).name}  ->  {mmpx:.5g} +- {mmpx * rel:.2g} mm/px")
    return dict(mm_per_px=mmpx, unc=mmpx * rel, rel=rel, file=scale_path(photo).name)


def read_scale(photo):
    d = read_meta(photo)
    if "mm_per_px" not in d:
        return None
    mmpx, unc = float(d["mm_per_px"][0]), float(d["mm_per_px"][2])
    print(f"  scale read: {scale_path(photo).name}  ->  {mmpx:.5g} +- {unc:.2g} mm/px")
    return dict(mm_per_px=mmpx, unc=unc, rel=unc / mmpx, file=scale_path(photo).name)


def write_roi(photo, roi, scale, shape="rectangle", angle=0.0):
    x0, y0, x1, y1 = roi
    s = scale["mm_per_px"]
    update_meta(photo, [("roi_px", f"{x0:.1f}, {y0:.1f}, {x1:.1f}, {y1:.1f}"), ("roi_shape", shape),
                        ("roi_angle_deg", f"{angle:.2f}"),
                        ("roi_size", f"{(x1 - x0) * s:.4g} x {(y1 - y0) * s:.4g} | mm"),
                        ("roi_picked_on", f"{datetime.now():%Y-%m-%d %H:%M:%S}")])
    print(f"  ROI saved ({shape}, {angle:+.1f} deg): ({x0:.0f}, {y0:.0f}) -> ({x1:.0f}, {y1:.0f}) px = "
          f"{(x1 - x0) * s:.1f} x {(y1 - y0) * s:.1f} mm")


def read_roi(photo):
    """-> ((x0, y0, x1, y1) box before rotation, shape, angle in deg) or (None, None, 0)."""
    d = read_meta(photo)
    if "roi_px" not in d:
        return None, None, 0.0
    roi = tuple(float(v) for v in d["roi_px"][0].split(","))
    shape = d.get("roi_shape", ["rectangle"])[0]
    angle = float(d.get("roi_angle_deg", ["0"])[0])
    print(f"  ROI read ({shape}, {angle:+.1f} deg): ({roi[0]:.0f}, {roi[1]:.0f}) -> ({roi[2]:.0f}, {roi[3]:.0f}) px")
    return roi, shape, angle


def roi_geometry(roi_rect, angle=0.0):
    """-> centre (array), width, height, unit vector along the width, unit vector along the height ('down')."""
    x0, y0, x1, y1 = roi_rect
    t = np.deg2rad(angle)
    return (np.array([(x0 + x1) / 2, (y0 + y1) / 2]), x1 - x0, y1 - y0, np.array([np.cos(t), np.sin(t)]),
            np.array([-np.sin(t), np.cos(t)]))


def roi_mask(roi_rect, shape, f, h, w, angle=0.0):
    """Boolean ROI on the displayed (small) image (roi_rect in full-resolution px, rotated by angle)."""
    c, wd, ht, eu, ev = roi_geometry([v * f for v in roi_rect], angle)
    yy, xx = np.mgrid[0:h, 0:w] + 0.5
    dx, dy = xx - c[0], yy - c[1]
    u = (dx * eu[0] + dy * eu[1]) / max(wd / 2, 1e-9)   # coordinates in the ROI frame, -1..1 inside
    v = (dx * ev[0] + dy * ev[1]) / max(ht / 2, 1e-9)
    if shape == "ellipse":
        return u ** 2 + v ** 2 <= 1
    return (np.abs(u) <= 1) & (np.abs(v) <= 1)


def roi_outline(roi_rect, shape, angle=0.0):
    c, wd, ht, eu, ev = roi_geometry(roi_rect, angle)
    if shape == "ellipse":
        t = np.linspace(0, 2 * np.pi, 200)
        a, b = np.cos(t) * wd / 2, np.sin(t) * ht / 2
    else:
        a, b = np.array([-1, 1, 1, -1, -1]) * wd / 2, np.array([-1, -1, 1, 1, -1]) * ht / 2
    return c[0] + a * eu[0] + b * ev[0], c[1] + a * eu[1] + b * ev[1]


# %% Interactive helpers
def wait_for(fig):
    plt.show(block=False)
    while plt.fignum_exists(fig.number):
        plt.pause(0.05)


def _toolbar_busy(fig):
    tb = getattr(fig.canvas, "toolbar", None)
    return bool(tb is not None and getattr(tb, "mode", ""))


def show_photo(img, W, H, info):
    """Photo window; key 'e' cycles the contrast enhancement of the display."""
    fig, ax = plt.subplots(figsize=(11, 8))
    enh = Enhancer(img)
    state = {"mode": ENHANCE_MODES.index(SCALE_ROI_ENHANCE) if SCALE_ROI_ENHANCE in ENHANCE_MODES else 0}
    imh = ax.imshow(enh(ENHANCE_MODES[state["mode"]]), extent=(0, W, H, 0), interpolation="nearest")
    ax.set_xlim(0, W)
    ax.set_ylim(H, 0)
    txt = fig.text(0.01, 0.99, "", va="top", ha="left", fontsize=9, family="monospace",
                   bbox=dict(fc="w", ec="0.6", alpha=0.85))

    def set_text():
        txt.set_text(info + f"\ne = cycle contrast enhancement {'/'.join(ENHANCE_MODES)}   "
                            f"(now: {ENHANCE_MODES[state['mode']]})")

    def on_key(ev):
        if ev.key == "e":
            state["mode"] = (state["mode"] + 1) % len(ENHANCE_MODES)
            imh.set_data(enh(ENHANCE_MODES[state["mode"]]))
            set_text()
            fig.canvas.draw_idle()

    set_text()
    fig.canvas.mpl_connect("key_press_event", on_key)
    fig.subplots_adjust(left=0.04, right=0.99, bottom=0.04, top=0.88)
    return fig, ax


def pick_points(img, W, H, info, n_max=2, closed=False):
    """Left click = add point (toolbar zoom/pan must be OFF), right click = remove last, Enter = done,
    Escape = cancel (-> None). Returns list of (x, y) in full-resolution pixels."""
    fig, ax = show_photo(img, W, H, info)
    pts, art, state = [], [], {"ok": False}

    def redraw():
        for a in art:
            a.remove()
        art.clear()
        if pts:
            xs, ys = zip(*(pts + ([pts[0]] if closed and len(pts) > 2 else [])))
            art.extend(ax.plot(xs, ys, "-", color="cyan", lw=1))
            art.extend(ax.plot(*zip(*pts), "+", color="red", ms=18, mew=1.5))
        fig.canvas.draw_idle()

    def on_click(ev):
        if ev.inaxes is not ax or _toolbar_busy(fig):
            return
        if ev.button == 1:
            if n_max and len(pts) >= n_max:
                pts.clear()
            pts.append((ev.xdata, ev.ydata))
        elif ev.button == 3 and pts:
            pts.pop()
        redraw()

    def on_key(ev):
        if ev.key == "enter":
            state["ok"] = True
            plt.close(fig)
        elif ev.key == "escape":
            plt.close(fig)

    fig.canvas.mpl_connect("button_press_event", on_click)
    fig.canvas.mpl_connect("key_press_event", on_key)
    wait_for(fig)
    return pts if state["ok"] else None


def ask_float(prompt, default=None):
    while True:
        s = input(prompt).strip().replace(",", ".")
        if s == "" and default is not None:
            return default
        if s.lower() in ("s", "skip"):
            return None
        try:
            return float(s)
        except ValueError:
            print("  a number please (or 's' to skip)")


def get_scale(photo, kind, station, img, W, H):
    if not ASK_SCALE:
        sc = read_scale(photo)
        if sc is not None or not ASK_IF_SCALE_MISSING:
            if sc is None:
                print(f"  no scale in {scale_path(photo).name} -> photo skipped")
            return sc
        print(f"  no scale in {scale_path(photo).name} -> asking")
    info = (f"SCALE  station {station}  {photo.name}\n"
            "zoom/pan with the toolbar, then switch the tool OFF and left-click the 2 ends of a known length\n"
            "right click = remove last point   Enter = done   Escape = skip this photo")
    while True:
        pts = pick_points(img, W, H, info, n_max=2)
        if pts is None:
            print("  scale skipped -> photo skipped")
            return None
        if len(pts) == 2:
            break
        print("  2 points needed")
    L = ask_float("  real distance between the 2 points [mm] (s = skip): ")
    if L is None or L <= 0:
        return None
    sL = ask_float(f"  uncertainty on that distance [mm] (Enter = {DEFAULT_KNOWN_LENGTH_UNC_MM}): ",
                   DEFAULT_KNOWN_LENGTH_UNC_MM)
    return write_scale(photo, kind, station, pts[0], pts[1], L, sL if sL is not None else DEFAULT_KNOWN_LENGTH_UNC_MM, W, H)


def pick_rect(img, W, H, info, init=None, shape="rectangle", allow_toggle=False, init_angle=0.0):
    """Drag a rectangle (toolbar zoom/pan must be OFF), adjust it by its handles, Enter = done, Escape = cancel.
    -> (x0, y0, x1, y1) full-resolution pixels, "none" if Enter with no rectangle, None if cancelled."""
    fig, ax = show_photo(img, W, H, info)
    style = dict(edgecolor="cyan", facecolor="cyan", alpha=0.15, fill=True, lw=1.5)
    state = {"ok": False, "shape": shape, "sel": None, "angle": float(init_angle)}
    fig.subplots_adjust(bottom=0.09)
    s_ang = Slider(fig.add_axes([0.25, 0.02, 0.5, 0.025]), "angle [deg]", -90.0, 90.0, valinit=state["angle"])

    def set_angle(a):
        state["angle"] = float(np.clip(a, -90, 90))
        try:
            state["sel"].rotation = state["angle"]
        except AttributeError:   # matplotlib < 3.6: no rotation of selectors
            print("  ! rotation needs matplotlib >= 3.6")
            state["angle"] = 0.0
        fig.canvas.draw_idle()

    def make_selector(ext=None):
        if state["sel"] is not None:
            state["sel"].set_visible(False)
            state["sel"].set_active(False)
        Selector = EllipseSelector if state["shape"] == "ellipse" else RectangleSelector
        try:
            sel = Selector(ax, lambda *a: None, useblit=False, button=[1], minspanx=5, minspany=5,
                           spancoords="pixels", interactive=True, props=style,
                           state_modifier_keys=dict(clear=None, rotate="R"))   # Escape is ours; 'r' = home view
        except TypeError:  # matplotlib < 3.5
            sel = Selector(ax, lambda *a: None, useblit=False, button=[1], minspanx=5, minspany=5,
                           spancoords="pixels", interactive=True, rectprops=style)
        if ext is not None and abs(ext[1] - ext[0]) > 2 and abs(ext[3] - ext[2]) > 2:
            sel.extents = ext
            sel.set_visible(True)
        state["sel"] = sel
        set_angle(state["angle"])

    make_selector(None if init is None else (init[0], init[2], init[1], init[3]))

    def on_key(ev):
        if ev.key == "enter":
            state["ok"] = True
            state["ext"] = state["sel"].extents
            plt.close(fig)
        elif ev.key == "escape":
            plt.close(fig)
        elif ev.key == "t" and allow_toggle:
            state["shape"] = "ellipse" if state["shape"] == "rectangle" else "rectangle"
            print(f"  ROI shape -> {state['shape']}")
            make_selector(state["sel"].extents)
        elif ev.key in ANGLE_KEYS:
            s_ang.set_val(float(np.clip(state["angle"] + ANGLE_KEYS[ev.key], -90, 90)))

    s_ang.on_changed(set_angle)
    fig.canvas.mpl_connect("key_press_event", on_key)
    wait_for(fig)
    if not state["ok"]:
        return None
    x0, x1, y0, y1 = state["ext"]
    if abs(x1 - x0) < 2 or abs(y1 - y0) < 2:
        return "none", state["shape"], 0.0
    x0, x1 = sorted((float(x0), float(x1)))   # box before rotation (parts outside the photo are ignored later)
    y0, y1 = sorted((float(y0), float(y1)))
    return (x0, y0, x1, y1), state["shape"], state["angle"]


def get_roi(photo, kind, station, img, W, H, scale):
    """-> ((x0, y0, x1, y1) full-res px before rotation, shape, angle deg) or None."""
    saved, saved_shape, saved_angle = read_roi(photo)
    shape = GRAIN_ROI_SHAPE if kind == "grain" else "rectangle"
    if not ASK_ROI:
        if saved is not None or not ASK_IF_ROI_MISSING:
            if saved is None:
                print(f"  no ROI in {scale_path(photo).name} -> photo skipped")
                return None
            return saved, saved_shape, saved_angle
        print(f"  no ROI in {scale_path(photo).name} -> asking")
    if kind == "grain" and saved is not None:
        shape = saved_shape   # reopen with the shape saved last time
    init = saved if saved_shape == shape else None
    what = ("the area to analyse, off the rulers (ellipse: just inside the dish rim) - Enter with no shape = whole photo"
            if kind == "grain" else
            "a rectangle on the frazil column: from JUST ABOVE the top to below the bottom, tube width without "
            "walls / rope")
    info = (f"ROI  station {station}  {photo.name}\n"
            f"zoom/pan with the toolbar, then switch the tool OFF and drag {what}\n"
            "drag corners / edges to adjust" + ("   t = toggle rectangle / ellipse" if kind == "grain" else "") +
            "   angle: slider or [ ] (1 deg) { } (5 deg)" +
            ("   (saved ROI shown: Enter keeps it)" if init else "") +
            "   Enter = done   Escape = skip this photo")
    while True:
        picked = pick_rect(img, W, H, info, init=init, shape=shape, allow_toggle=(kind == "grain"),
                           init_angle=saved_angle if init else 0.0)
        if picked is None:
            print("  ROI skipped -> photo skipped")
            return None
        roi, shape, angle = picked
        if roi == "none":
            if kind == "grain":
                roi, shape, angle = (0.0, 0.0, float(W), float(H)), "rectangle", 0.0
            else:
                print("  a rectangle is needed for the height")
                continue
        write_roi(photo, roi, scale, shape, angle)
        return roi, shape, angle


def add_radio(fig, rect, start, title):
    ax_r = fig.add_axes(rect)
    ax_r.set_title(title, fontsize=8, loc="left")
    radio = RadioButtons(ax_r, ENHANCE_MODES, active=ENHANCE_MODES.index(start))
    return radio


# %% Saved processing parameters (in scale_<photo>.txt)
def save_grain_params(photo, st, f, analysis="flocs"):
    excl = "; ".join(f"{x / f:.1f} {y / f:.1f}" for x, y in st["excl"])
    incl = "; ".join(f"{x / f:.1f} {y / f:.1f}" for x, y in st["incl"])
    k = f"grain_{analysis}_"
    update_meta(photo, [(k + "feature", st["feature"]), (k + "enhance", st["mode"]),
                        (k + "thresh_factor", f"{st['factor']:.4g}"),
                        (k + "min_area", f"{st['min_area']:.4g} | mm2"),
                        (k + "max_area", f"{st['max_area']:.4g} | mm2"),
                        (k + "max_elongation", f"{st['max_elong']:.4g}"),
                        (k + "min_crystal_radius", f"{st['min_radius']:.4g} | mm"),
                        (k + "excluded_px", excl if excl else "-"),
                        (k + "included_px", incl if incl else "-"),
                        (k + "params_saved_on", f"{datetime.now():%Y-%m-%d %H:%M:%S}")])
    print(f"  processing parameters saved in {scale_path(photo).name}")


def load_grain_params(photo, f, analysis="flocs"):
    """Parameters saved for this analysis; files of v7-v11 (keys 'grain_...') are used for the analysis whose
    features include the saved feature."""
    d = read_meta(photo)
    allowed = ANALYSIS_FEATURES.get(analysis, FEATURES)
    k = f"grain_{analysis}_"
    if k + "feature" not in d:
        if "grain_feature" in d and d["grain_feature"][0] in allowed:
            k = "grain_"
        else:
            return None
    ex = d.get(k + "excluded_px", ["-"])[0]
    pts = [tuple(float(v) * f for v in p.split()) for p in ex.split(";") if p.strip() and p.strip() != "-"]
    inc = d.get(k + "included_px", ["-"])[0]
    ipts = [tuple(float(v) * f for v in p.split()) for p in inc.split(";") if p.strip() and p.strip() != "-"]
    feat, mode = d[k + "feature"][0], d.get(k + "enhance", [GRAIN_ENHANCE])[0]
    return dict(feature=feat if feat in allowed else allowed[0], mode=mode if mode in ENHANCE_MODES else "none",
                factor=float(d.get(k + "thresh_factor", [THRESH_FACTOR])[0]),
                min_area=float(d.get(k + "min_area", [MIN_GRAIN_AREA_MM2])[0]),
                max_area=float(d.get(k + "max_area", [MAX_GRAIN_AREA_MM2])[0]),
                max_elong=float(d.get(k + "max_elongation", [MAX_ELONGATION])[0]),
                min_radius=float(d.get(k + "min_crystal_radius", [CRYSTAL_MIN_RADIUS_MM])[0]), excl=pts, incl=ipts)


def save_height_params(photo, st, p1, mmpx):
    """Edges saved as distances along the profile line from the top of the ROI (full-res px)."""
    (sa, ua, ha), (sb, ub, hb) = st["edges"]
    update_meta(photo, [("height_enhance", st["mode"]),
                        ("height_top_s_px", f"{sa:.1f} | px | {ua:.2f} | {ha.replace('saved ', '')}"),
                        ("height_bottom_s_px", f"{sb:.1f} | px | {ub:.2f} | {hb.replace('saved ', '')}"),
                        ("height_params_saved_on", f"{datetime.now():%Y-%m-%d %H:%M:%S}")])
    print(f"  processing parameters saved in {scale_path(photo).name}")


def load_height_params(photo, p1):
    d = read_meta(photo)
    if "height_top_s_px" in d:
        keys, off = ("height_top_s_px", "height_bottom_s_px"), 0.0
    elif "height_top_y_px" in d:   # files written by v7-v9 (unrotated ROI): y position
        keys, off = ("height_top_y_px", "height_bottom_y_px"), p1[1]
    else:
        return None
    edges = []
    for key in keys:
        v = d[key]
        edges.append((float(v[0]) - off, float(v[2]), "saved " + (v[3] if len(v) > 3 else "")))
    mode = d.get("height_enhance", [HEIGHT_ENHANCE])[0]
    return dict(mode=mode if mode in ENHANCE_MODES else "none", edges=edges)


# %% Grain detection
def grain_contrast(img, roi, mm_small, feature="texture"):
    """-> feature map (high on grains), image for panel 2, title of panel 2."""
    lab = rgb_to_lab(img)
    w = roi.astype(float)
    s_bg = BG_SIGMA_MM / mm_small

    def smooth(a, sig):   # gaussian smoothing normalised inside the ROI (no bleeding from outside)
        return ndi.gaussian_filter(a * w, sig) / (ndi.gaussian_filter(w, sig) + 1e-9)

    if feature == "texture":
        gm = ndi.gaussian_gradient_magnitude(lab[..., 0], max(TEXTURE_EDGE_SIGMA_MM / mm_small, 0.7))
        t = smooth(gm, max(TEXTURE_WINDOW_MM / mm_small, 1.0))
        return np.clip(t - smooth(t, s_bg), 0, None) * roi, gm * roi, "2 edge strength $|\\nabla L^*|$"
    if feature == "lightness":
        lab = lab[..., :1]
    else:
        lab[..., 0] *= L_WEIGHT
    bg = np.stack([smooth(lab[..., c], s_bg) for c in range(lab.shape[-1])], -1)
    c = np.sqrt(((lab - bg) ** 2).sum(-1))
    bgL = bg[..., 0] / (L_WEIGHT if feature == "colour" else 1.0)
    return ndi.gaussian_filter(c, max(SMOOTH_SIGMA_MM / mm_small, 0.5)) * roi, bgL * roi, "2 background $L^*$"


def otsu(values, nbins=256):
    h, e = np.histogram(values, nbins)
    m = (e[:-1] + e[1:]) / 2
    w0 = np.cumsum(h)
    w1 = w0[-1] - w0
    mu0 = np.cumsum(h * m) / np.maximum(w0, 1)
    mu1 = (np.sum(h * m) - np.cumsum(h * m)) / np.maximum(w1, 1)
    return m[np.argmax(w0 * w1 * (mu0 - mu1) ** 2)]


def _disk(r):
    r = max(1, int(round(r)))
    return np.hypot(*np.mgrid[-r:r + 1, -r:r + 1]) <= r


def _measure(lab, roi, mm, min_area_mm2, max_area_mm2, max_elong, excluded_rc=(), separate=False, included_rc=()):
    """Properties of the labelled objects (mm), rejection reasons, kept mask, table of kept objects (grid px)."""
    n = int(lab.max())
    out = dict(lab=lab, reason=np.zeros(lab.shape, int), kept=np.zeros(lab.shape, bool),
               included=np.zeros(lab.shape, bool), auto_reason=np.zeros(lab.shape, int),
               table=pd.DataFrame(columns=["label", "x_px", "y_px", "area_mm2", "d_eq_mm", "major_mm", "minor_mm",
                                           "aspect", "width_mm", "elongation", "by_hand"]))
    if n == 0:
        return out
    edge = roi & ~ndi.binary_erosion(roi, iterations=2)
    edge[[0, -1], :] = edge[:, [0, -1]] = True
    touching = np.unique(lab[edge & (lab > 0)])
    idx = np.arange(1, n + 1)
    yy, xx = np.indices(lab.shape)
    lf = lab.ravel()
    area_px = np.bincount(lf, minlength=n + 1)[1:].astype(float)
    ok = area_px > 0
    area_px[~ok] = 1
    sx = np.bincount(lf, xx.ravel(), n + 1)[1:] / area_px
    sy = np.bincount(lf, yy.ravel(), n + 1)[1:] / area_px
    sxx = np.bincount(lf, xx.ravel() ** 2.0, n + 1)[1:] / area_px - sx ** 2
    syy = np.bincount(lf, yy.ravel() ** 2.0, n + 1)[1:] / area_px - sy ** 2
    sxy = np.bincount(lf, (xx * yy).ravel().astype(float), n + 1)[1:] / area_px - sx * sy
    tr, det = sxx + syy, sxx * syy - sxy ** 2
    disc = np.sqrt(np.maximum(tr ** 2 / 4 - det, 0))
    l1, l2 = tr / 2 + disc, np.maximum(tr / 2 - disc, 1e-12)
    major, minor = 4 * np.sqrt(l1) * mm, 4 * np.sqrt(l2) * mm
    area = area_px * mm ** 2
    d_eq = np.sqrt(4 * area / np.pi)
    aspect = major / np.maximum(minor, 1e-9)
    inner = lab > 0
    if separate:   # touching objects (crystals): measure the width inside each one
        inner &= (lab == ndi.grey_erosion(lab, size=3)) & (lab == ndi.grey_dilation(lab, size=3))
    dt = ndi.distance_transform_edt(inner)
    width = 2 * np.maximum(np.asarray(ndi.maximum(dt, lab, idx), float), 0.5) * mm   # 2 x largest inscribed radius
    elong = area / np.maximum(width, 1e-9) ** 2
    reason = np.zeros(n, int)                          # codes: index in REASONS
    reason[np.isin(idx, touching)] = 1
    reason[(reason == 0) & (area < min_area_mm2)] = 2
    reason[(reason == 0) & (area > max_area_mm2)] = 3
    reason[(reason == 0) & ((aspect > MAX_ASPECT_RATIO) | (elong > max_elong))] = 4
    reason[~ok] = 2
    for (c, r) in excluded_rc:
        j = lab[int(np.clip(r, 0, lab.shape[0] - 1)), int(np.clip(c, 0, lab.shape[1] - 1))]
        if j > 0:
            reason[j - 1] = 5
    auto = reason.copy()
    for (c, r) in included_rc:
        j = lab[int(np.clip(r, 0, lab.shape[0] - 1)), int(np.clip(c, 0, lab.shape[1] - 1))]
        if j > 0 and auto[j - 1] != 5:
            reason[j - 1] = 6
    keep = np.isin(reason, KEPT_CODES) & ok
    lut = np.concatenate([[0], reason + 1])
    out["reason"] = lut[lab]
    out["kept"] = np.isin(out["reason"], [c + 1 for c in KEPT_CODES])
    out["included"] = out["reason"] == 7
    out["auto_reason"] = np.concatenate([[0], auto + 1])[lab]   # decision before hand inclusion
    out["table"] = pd.DataFrame(dict(label=idx, x_px=sx, y_px=sy, area_mm2=area, d_eq_mm=d_eq, major_mm=major,
                                     minor_mm=minor, aspect=aspect, width_mm=width,
                                     elongation=elong, by_hand=(reason == 6)))[keep].reset_index(drop=True)
    return out


def segment_grains(contrast, roi, thr, mm_small, min_area_mm2, max_area_mm2=MAX_GRAIN_AREA_MM2,
                   max_elong=MAX_ELONGATION, excluded_pts=(), included_pts=()):
    """Objects = connected regions of feature > threshold (texture / colour / lightness: flocs or grains).
    -> dict: mask_thr, mask_morph, lab, reason (reason code + 1, 0 = background), kept, table."""
    disk = _disk(OPEN_RADIUS_MM / mm_small)
    m_thr = (contrast > thr) & roi
    m = ndi.binary_closing(ndi.binary_opening(m_thr, disk), disk)
    m = ndi.binary_fill_holes(m) & roi
    lab, _ = ndi.label(m)
    out = _measure(lab, roi, mm_small, min_area_mm2, max_area_mm2, max_elong, excluded_pts, included_rc=included_pts)
    out.update(mask_thr=m_thr, mask_morph=m)
    return out


def segment_crystals(gm, roi, thr, mm, min_radius_mm, min_area_mm2, max_area_mm2, max_elong, excluded_rc=(),
                     included_rc=()):
    """Crystals = cells enclosed by the crystal edges (|grad L*| > threshold), split by a watershed seeded at the
    centres of the cells (points at least min_radius_mm from any edge), inside the flocs (edges closed and filled).
    -> same dict as segment_grains (+ ridges, floc, dist, seeds, intercept)."""
    ridges = (gm > thr) & roi
    # border_value=1: the crop ends just outside the ROI, so the array border must not erode the flocs
    floc = ndi.binary_fill_holes(ndi.binary_closing(ridges, _disk(FLOC_CLOSE_MM / mm), border_value=1)) & roi
    floc = ndi.binary_opening(floc, _disk(FLOC_OPEN_MM / mm), border_value=1) & roi
    dist = ndi.distance_transform_edt(~ridges) * floc
    rmin = max(min_radius_mm / mm, 1.0)
    seeds = (dist == ndi.maximum_filter(dist, size=int(2 * rmin) + 1)) & (dist >= rmin)
    markers, nseeds = ndi.label(seeds)
    if nseeds == 0:
        lab = np.zeros(gm.shape, int)
    else:   # crystal seeds only (a background seed would flood the low-gradient parts of the flocs first)
        g16 = (np.clip(gm / max(np.percentile(gm[roi], 99.5), 1e-9), 0, 1) * 65000).astype(np.uint16)
        lab = ndi.watershed_ift(g16, markers.astype(np.int32)).astype(int)
        lab[~floc] = 0
    ids = np.unique(lab[lab > 0])                         # sequential labels
    lut = np.zeros(int(lab.max()) + 1, int)
    lut[ids] = np.arange(1, len(ids) + 1)
    lab = lut[lab]
    out = _measure(lab, roi, mm, min_area_mm2, max_area_mm2, max_elong, excluded_rc, separate=True,
                   included_rc=included_rc)
    out.update(mask_thr=ridges, mask_morph=floc, dist=dist, seeds=seeds,
               intercept=mean_intercept(ridges, floc, mm))
    return out


def mean_intercept(ridges, floc, mm):
    """Mean intercept length inside the flocs: test lines (rows and columns, every INTERCEPT_LINE_STEP_MM) ->
    length inside the flocs / number of crossed crystal edges. -> (value mm, bootstrap std over lines mm, n_lines)."""
    step = max(1, int(round(INTERCEPT_LINE_STEP_MM / mm)))
    L, nc = [], []
    for arr_r, arr_f in ((ridges, floc), (ridges.T, floc.T)):
        for i in range(0, arr_r.shape[0], step):
            f_line = arr_f[i]
            if f_line.sum() < 3:
                continue
            r_line = arr_r[i] & f_line
            crossings = np.count_nonzero(np.diff(r_line.astype(np.int8)) == 1) + int(r_line[0])
            L.append(f_line.sum() * mm)
            nc.append(crossings)
    L, nc = np.array(L), np.array(nc)
    if nc.sum() == 0:
        return np.nan, np.nan, len(L)
    val = L.sum() / nc.sum()
    rng = np.random.default_rng(0)
    b = []
    for _ in range(min(N_BOOTSTRAP, 500)):
        i = rng.integers(0, len(L), len(L))
        if nc[i].sum() > 0:
            b.append(L[i].sum() / nc[i].sum())
    return float(val), float(np.std(b, ddof=1)) if len(b) > 2 else np.nan, len(L)


def boundary_rgba(res):
    """Outlines of the objects: kept = lime, rejected = grey (RGBA image on the same grid)."""
    lab = res["lab"]
    b = (lab > 0) & ((lab != ndi.grey_erosion(lab, size=3)) | (lab != ndi.grey_dilation(lab, size=3)))
    rgba = np.zeros(lab.shape + (4,))
    rgba[b & res["kept"]] = (0.0, 1.0, 0.0, 1.0)
    rgba[b & res.get("included", np.zeros_like(b))] = (0.0, 1.0, 1.0, 1.0)
    rgba[b & ~res["kept"]] = (0.6, 0.6, 0.6, 0.7)
    return rgba


def boot_unc(x, fun, rng):
    if len(x) < 3:
        return np.nan
    b = [fun(rng.choice(x, len(x))) for _ in range(N_BOOTSTRAP)]
    return float(np.std(b, ddof=1))


def grain_statistics(table, roi_area_mm2, rel_scale):
    """-> list of (Parameter, Notation, value, unc, units)."""
    d, A = table["d_eq_mm"].to_numpy(float), table["area_mm2"].to_numpy(float)
    n = len(d)
    rng = np.random.default_rng(0)
    out = [("n_grains", "N", n, 0, "-")]
    if n == 0:
        return out

    def q(stat, s_stat, power=1):
        return float(np.hypot(np.nan_to_num(s_stat), stat * power * rel_scale))

    mean, std = d.mean(), d.std(ddof=1) if n > 1 else np.nan
    sem = std / np.sqrt(n) if n > 1 else np.nan
    med = np.median(d)
    p10, p90 = np.percentile(d, [10, 90])
    d_aw = np.sum(A * d) / np.sum(A)
    ma, mi, asp = (table[c].to_numpy(float) for c in ("major_mm", "minor_mm", "aspect"))
    se = (lambda v: v.std(ddof=1) / np.sqrt(n)) if n > 1 else (lambda v: np.nan)
    out += [
        ("grain_d_eq_mean", r"\bar{d}_{eq}", mean, q(mean, sem), "mm"),
        ("grain_d_eq_std", r"\sigma_{d_{eq}}", std, q(std, std / np.sqrt(2 * (n - 1)) if n > 1 else np.nan), "mm"),
        ("grain_d_eq_sem", r"\sigma_{\bar{d}}", sem, 0, "mm"),
        ("grain_d_eq_median", r"\tilde{d}_{eq}", med, q(med, boot_unc(d, np.median, rng)), "mm"),
        ("grain_d_eq_p10", r"d_{10}", p10, q(p10, boot_unc(d, lambda v: np.percentile(v, 10), rng)), "mm"),
        ("grain_d_eq_p90", r"d_{90}", p90, q(p90, boot_unc(d, lambda v: np.percentile(v, 90), rng)), "mm"),
        ("grain_d_eq_min", r"d_{min}", d.min(), q(d.min(), 0), "mm"),
        ("grain_d_eq_max", r"d_{max}", d.max(), q(d.max(), 0), "mm"),
        ("grain_d_eq_area_weighted_mean", r"\bar{d}_{A}", d_aw,
         q(d_aw, boot_unc(np.arange(n), lambda i: np.sum(A[i] * d[i]) / np.sum(A[i]), rng)), "mm"),
        ("grain_major_axis_mean", r"\bar{a}", ma.mean(), q(ma.mean(), se(ma)), "mm"),
        ("grain_minor_axis_mean", r"\bar{b}", mi.mean(), q(mi.mean(), se(mi)), "mm"),
        ("grain_aspect_ratio_mean", r"\overline{a/b}", asp.mean(), se(asp), "-"),
        ("grain_area_mean", r"\bar{A}", A.mean(), q(A.mean(), se(A), 2), "mm^2"),
        ("roi_area", r"A_{ROI}", roi_area_mm2, roi_area_mm2 * 2 * rel_scale, "mm^2"),
        ("grain_area_fraction_in_roi", r"\phi_{A}", A.sum() / roi_area_mm2, 0, "-"),
    ]
    return out


def crystal_grid(photo, roi_rect, roi_shape, roi_angle, f, outline_small):
    """Full-resolution crop around the ROI for the 'crystals' feature (downsampled if > CRYSTAL_MAX_MPIX).
    -> dict(img, roi, mm_factor (grid px per full px), x0, y0 (full px of the crop corner))."""
    im = open_rgb(photo)
    W, H = im.size
    xs, ys = np.asarray(outline_small[0]) / f, np.asarray(outline_small[1]) / f
    bx0, by0 = int(max(np.floor(xs.min()) - 2, 0)), int(max(np.floor(ys.min()) - 2, 0))
    bx1, by1 = int(min(np.ceil(xs.max()) + 2, W)), int(min(np.ceil(ys.max()) + 2, H))
    crop = im.crop((bx0, by0, bx1, by1))
    g = min(1.0, np.sqrt(CRYSTAL_MAX_MPIX * 1e6 / max(crop.size[0] * crop.size[1], 1)))
    if g < 1:
        print(f"  ROI crop {crop.size[0]} x {crop.size[1]} px downsampled x{g:.2f} (CRYSTAL_MAX_MPIX)")
        crop = crop.resize((max(1, round(crop.size[0] * g)), max(1, round(crop.size[1] * g))), Image.LANCZOS)
    arr = np.asarray(crop, dtype=float) / 255.0
    ch, cw = arr.shape[:2]
    shifted = (roi_rect[0] - bx0, roi_rect[1] - by0, roi_rect[2] - bx0, roi_rect[3] - by0)
    roi = roi_mask(shifted, roi_shape, g, ch, cw, roi_angle)
    return dict(img=arr, roi=roi, g=g, x0=bx0, y0=by0)


def run_grain(photo, img, W, H, f, scale, roi_rect, roi_shape, roi_angle, station, label, analysis="flocs"):
    mm_small = scale["mm_per_px"] / f
    h, w = img.shape[:2]
    outline = roi_outline([v * f for v in roi_rect], roi_shape, roi_angle)   # displayed (small) px
    x0, y0, x1, y1 = min(outline[0]), min(outline[1]), max(outline[0]), max(outline[1])   # bounding box
    roi_small = roi_mask(roi_rect, roi_shape, f, h, w, roi_angle)
    if roi_small.sum() < 100:
        print("  ROI too small -> photo skipped")
        return None
    feats = ANALYSIS_FEATURES.get(analysis, FEATURES)
    st = {"mode": GRAIN_ENHANCE, "feature": GRAIN_FEATURE if GRAIN_FEATURE in feats else feats[0],
          "factor": THRESH_FACTOR, "min_area": MIN_GRAIN_AREA_MM2,
          "max_area": MAX_GRAIN_AREA_MM2, "max_elong": MAX_ELONGATION, "min_radius": CRYSTAL_MIN_RADIUS_MM,
          "excl": [], "incl": [], "ok": False, "grids": {}}
    if st["feature"] == "crystals":   # crystal-sized area range
        st["min_area"], st["max_area"] = CRYSTAL_MIN_AREA_MM2, CRYSTAL_MAX_AREA_MM2
    saved = load_grain_params(photo, f, analysis) if USE_SAVED_PARAMS else None
    if saved:
        st.update(saved)
        print(f"  saved parameters loaded: {st['feature']}, {st['mode']}, threshold x{st['factor']:.2f}, "
              f"area {st['min_area']:.2g}-{st['max_area']:.3g} mm2, max elongation {st['max_elong']:.3g}, "
              f"min crystal radius {st['min_radius']:.3g} mm, {len(st['excl'])} excluded, {len(st['incl'])} included")

    def grid():
        """Working grid of the current feature: the displayed photo, or the full-resolution ROI crop (crystals)."""
        key = "crop" if st["feature"] == "crystals" else "small"
        if key not in st["grids"]:
            if key == "small":
                G = dict(img=img, roi=roi_small, mm=mm_small, ext=(0, w, h, 0),
                         to_grid=lambda x, y: (x, y), to_small=lambda c, r: (c, r))
            else:
                print("  loading the full-resolution ROI for 'crystals' ...")
                cg = crystal_grid(photo, roi_rect, roi_shape, roi_angle, f, outline)
                gch, gcw = cg["img"].shape[:2]
                gg, cx0, cy0 = cg["g"], cg["x0"], cg["y0"]
                G = dict(img=cg["img"], roi=cg["roi"], mm=scale["mm_per_px"] / gg,
                         ext=(cx0 * f, (cx0 + gcw / gg) * f, (cy0 + gch / gg) * f, cy0 * f),
                         to_grid=lambda x, y: ((x / f - cx0) * gg, (y / f - cy0) * gg),
                         to_small=lambda c, r: ((cx0 + c / gg) * f, (cy0 + r / gg) * f))
            G["enh"] = Enhancer(G["img"], G["roi"])
            st["grids"][key] = G
        return st["grids"][key]

    def compute_feature():
        G = grid()
        print(f"  feature map ({st['feature']}, enhancement: {st['mode']}) ...")
        if st["feature"] == "crystals":
            L = rgb_to_lab(G["enh"](st["mode"]))[..., 0]
            gm = ndi.gaussian_gradient_magnitude(L, max(CRYSTAL_EDGE_SIGMA_MM / G["mm"], 0.7)) * G["roi"]
            st["contrast"], st["panel2"], st["title2"] = gm, gm, "2 edge strength $|\\nabla L^*|$ (full res)"
        else:
            st["contrast"], st["panel2"], st["title2"] = grain_contrast(G["enh"](st["mode"]), G["roi"], G["mm"],
                                                                        st["feature"])
        st["thr0"] = otsu(st["contrast"][G["roi"]])

    def segment():
        G = grid()
        thr = st["thr0"] * st["factor"]
        excl = [G["to_grid"](x, y) for x, y in st["excl"]]
        incl = [G["to_grid"](x, y) for x, y in st["incl"]]
        if st["feature"] == "crystals":
            return segment_crystals(st["contrast"], G["roi"], thr, G["mm"], st["min_radius"], st["min_area"],
                                    st["max_area"], st["max_elong"], excl, incl)
        return segment_grains(st["contrast"], G["roi"], thr, G["mm"], st["min_area"], st["max_area"], st["max_elong"],
                              excl, incl)

    compute_feature()

    # layout: big result panel + 7 processing panels
    fig = plt.figure(figsize=(17, 9.5))
    gs = fig.add_gridspec(3, 5, left=0.03, right=0.99, bottom=0.16, top=0.88, wspace=0.08, hspace=0.25)
    ax = fig.add_subplot(gs[:, :2])
    steps = [fig.add_subplot(gs[r, c], sharex=ax, sharey=ax) for r, c in ((0, 2), (0, 3), (0, 4), (1, 2), (1, 3),
                                                                         (1, 4), (2, 2))]
    ax_hist = fig.add_subplot(gs[2, 3:])
    for a in [ax] + steps:
        a.set_xticks([])
        a.set_yticks([])
    G = grid()
    im_main = ax.imshow(img, extent=(0, w, h, 0), interpolation="nearest")
    im_ov = ax.imshow(np.zeros((2, 2, 4)), extent=G["ext"], interpolation="nearest", zorder=3)
    ax.plot(*outline, "-", color="cyan", lw=1, zorder=4)
    excl_art = ax.plot([], [], "x", color="red", ms=7, mew=1.5, zorder=5)[0]
    incl_art = ax.plot([], [], "+", color="cyan", ms=9, mew=1.8, zorder=5)[0]
    ext = dict(extent=G["ext"], interpolation="nearest")
    im_steps = [steps[0].imshow(G["enh"](st["mode"]), **ext),
                steps[1].imshow(st["panel2"], cmap="gray", **ext),
                steps[2].imshow(st["contrast"], cmap="magma", **ext),
                steps[3].imshow(np.zeros((2, 2)), cmap="gray", vmin=0, vmax=1, **ext),
                steps[4].imshow(np.zeros((2, 2)), cmap="gray", vmin=0, vmax=1, **ext),
                steps[5].imshow(np.zeros((2, 2), int), cmap=ListedColormap(["black"] + REASON_COLORS),
                                vmin=-0.5, vmax=len(REASONS) + 0.5, **ext)]
    for a in steps[:6]:
        a.set_facecolor("black")
    steps[6].set_axis_off()
    steps[6].legend(handles=[plt.Line2D([], [], marker="s", ls="", color=c, label=r_) for c, r_ in
                             zip(REASON_COLORS, REASONS)], loc="center", fontsize=8, title="7: colours",
                    title_fontsize=8, frameon=False)
    pad = 0.05 * max(x1 - x0, y1 - y0)
    ax.set_xlim(max(x0 - pad, 0), min(x1 + pad, w))   # open zoomed on the ROI (all image panels follow)
    ax.set_ylim(min(y1 + pad, h), max(y0 - pad, 0))
    sl = dict(valfmt="%.3g")
    s_thr = Slider(fig.add_axes([0.40, 0.118, 0.33, 0.016]), "threshold x Otsu", 0.2, 3.0, valinit=st["factor"], **sl)
    s_min = Slider(fig.add_axes([0.40, 0.094, 0.33, 0.016]), "min area [mm²]", 0.0,
                   max(5 * MIN_GRAIN_AREA_MM2, 10.0, st["min_area"]), valinit=st["min_area"], **sl)
    s_max = Slider(fig.add_axes([0.40, 0.070, 0.33, 0.016]), "max area [mm²]", 0.05, MAX_AREA_SLIDER_MM2,
                   valinit=min(st["max_area"], MAX_AREA_SLIDER_MM2), **sl)
    s_elo = Slider(fig.add_axes([0.40, 0.046, 0.33, 0.016]), "max elongation", 1.0, 30.0,
                   valinit=min(st["max_elong"], 30.0), **sl)
    s_rad = Slider(fig.add_axes([0.40, 0.022, 0.33, 0.016]), "crystals: min radius [mm]", 0.02, 1.0,
                   valinit=st["min_radius"], **sl)
    radio = add_radio(fig, [0.02, 0.01, 0.09, 0.12], st["mode"], "contrast enhancement")
    ax_f = fig.add_axes([0.12, 0.01, 0.08, 0.12])
    ax_f.set_title("grain feature", fontsize=8, loc="left")
    radio_f = RadioButtons(ax_f, feats, active=feats.index(st["feature"]))
    head = fig.text(0.01, 0.99, "", va="top", ha="left", fontsize=9, family="monospace",
                    bbox=dict(fc="w", ec="0.6", alpha=0.85))

    def set_titles():
        crys = st["feature"] == "crystals"
        for a, t in zip(steps[:6], ["1 enhanced input" + (" (full res)" if crys else ""), st["title2"],
                                    "3 distance to the nearest edge" if crys else "3 feature map",
                                    "5 edges > threshold" if crys else "5 feature > threshold",
                                    "6 flocs (edges closed + filled)" if crys else "6 opening / closing / fill holes",
                                    "7 crystals (watershed, colour = reason)" if crys else
                                    "7 objects (colour = reason)"]):
            a.set_title(t, fontsize=8)

    def draw_hist():
        ax_hist.clear()
        v = st["contrast"][grid()["roi"]]
        ax_hist.hist(v, bins=200, range=(0, np.percentile(v, 99.8)), color="0.4")
        ax_hist.set_yscale("log")
        ax_hist.axvline(st["thr0"], color="k", ls="--", lw=1, label="Otsu")
        st["thr_line"] = ax_hist.axvline(st["thr0"] * st["factor"], color="red", lw=1.5, label="threshold used")
        ax_hist.set_xlabel("edge strength" if st["feature"] == "crystals" else f"feature ({st['feature']})",
                           fontsize=8)
        ax_hist.set_ylabel("pixels in ROI", fontsize=8)
        ax_hist.set_title("4 histogram in the ROI", fontsize=8)
        ax_hist.tick_params(labelsize=7)
        ax_hist.grid(True, alpha=0.4)
        ax_hist.legend(fontsize=7)

    def update(_=None):
        st["factor"], st["min_area"], st["max_area"], st["max_elong"], st["min_radius"] = (
            s_thr.val, s_min.val, s_max.val, s_elo.val, s_rad.val)
        thr = st["thr0"] * st["factor"]
        st["res"] = res = segment()
        if st["feature"] == "crystals":
            im_steps[2].set_data(res["dist"])
            im_steps[2].set_clim(0, max(np.percentile(res["dist"][res["mask_morph"]], 99), 1)
                                 if res["mask_morph"].any() else 1)
        im_steps[3].set_data(res["mask_thr"].astype(float))
        im_steps[4].set_data(res["mask_morph"].astype(float))
        im_steps[5].set_data(res["reason"])
        im_ov.set_data(boundary_rgba(res))
        st["thr_line"].set_xdata([thr, thr])
        excl_art.set_data([p[0] for p in st["excl"]], [p[1] for p in st["excl"]])
        incl_art.set_data([p[0] for p in st["incl"]], [p[1] for p in st["incl"]])
        t = res["table"]
        d = t["d_eq_mm"].astype(float)
        extra = ""
        if st["feature"] == "crystals":
            li, lu, nl = res["intercept"]
            extra = f"   mean intercept = {li:.3f} +- {lu:.3f} mm ({nl} lines)"
        head.set_text(f"GRAINS - {analysis.upper()}  station {station}  sample {label}  {photo.name}\n"
                      f"N = {len(t)}   mean d_eq = {d.mean() if len(t) else np.nan:.3g} mm   median = "
                      f"{d.median() if len(t) else np.nan:.3g} mm{extra}   threshold = {thr:.3g} (Otsu {st['thr0']:.3g})"
                      f"   feature = {st['feature']}   enhancement = {st['mode']}\n"
                      "left click on an object (big panel): kept -> exclude, rejected -> INCLUDE (cyan), again = undo"
                      "   zoom the big panel: all panels "
                      "follow (zoom in to see crystals)\n"
                      "Enter = ACCEPT and save   Escape = REJECT (nothing saved)")
        fig.canvas.draw_idle()

    def refresh_images():
        G = grid()
        for im_ in im_steps + [im_ov]:
            im_.set_extent(G["ext"])
        im_steps[0].set_data(G["enh"](st["mode"]))
        im_steps[1].set_data(st["panel2"])
        im_steps[1].set_clim(np.percentile(st["panel2"][G["roi"]], [1, 99]))
        im_steps[2].set_data(st["contrast"])
        im_steps[2].set_clim(0, np.percentile(st["contrast"][G["roi"]], 99.5))
        im_main.set_data(enhance(img, st["mode"], roi_small) if st["mode"] != "none" else img)
        set_titles()
        draw_hist()

    def on_feature(feature):
        st["feature"] = feature
        if feature == "crystals" and s_min.val >= MIN_GRAIN_AREA_MM2 and s_max.val >= MAX_GRAIN_AREA_MM2:
            for s_, v_ in ((s_min, CRYSTAL_MIN_AREA_MM2), (s_max, CRYSTAL_MAX_AREA_MM2)):   # crystal-sized defaults
                s_.eventson = False
                s_.set_val(v_)
                s_.eventson = True
        on_mode(st["mode"])

    def on_mode(mode):
        st["mode"] = mode
        compute_feature()
        refresh_images()
        update()

    def on_click(ev):
        if ev.inaxes is not ax or ev.button != 1 or _toolbar_busy(fig):
            return
        G = grid()
        lab = st["res"]["lab"]

        def label_at(x, y):
            c, r = G["to_grid"](x, y)
            if not (0 <= int(r) < lab.shape[0] and 0 <= int(c) < lab.shape[1]):
                return 0
            return lab[int(r), int(c)]

        x, y = ev.xdata, ev.ydata
        j = label_at(x, y)
        if j == 0:   # background: nearest candidate object within CLICK_SEARCH_MM
            c, r = G["to_grid"](x, y)
            rad = int(np.ceil(CLICK_SEARCH_MM / G["mm"]))
            r0, r1 = max(int(r) - rad, 0), min(int(r) + rad + 1, lab.shape[0])
            c0, c1 = max(int(c) - rad, 0), min(int(c) + rad + 1, lab.shape[1])
            rr, cc = np.nonzero(lab[r0:r1, c0:c1])
            if rr.size == 0:
                print(f"  no object within {CLICK_SEARCH_MM:g} mm of the click")
                return
            d2 = (rr + r0 - r) ** 2 + (cc + c0 - c) ** 2
            i = int(np.argmin(d2))
            if d2[i] > rad ** 2:
                print(f"  no object within {CLICK_SEARCH_MM:g} mm of the click")
                return
            x, y = G["to_small"](cc[i] + c0 + 0.5, rr[i] + r0 + 0.5)   # a point inside that object
            j = label_at(x, y)
        in_excl = [p for p in st["excl"] if label_at(*p) == j]
        in_incl = [p for p in st["incl"] if label_at(*p) == j]
        if in_excl or in_incl:   # undo the hand decision
            for p in in_excl:
                st["excl"].remove(p)
            for p in in_incl:
                st["incl"].remove(p)
            print("  object back to the automatic decision")
        else:
            c, r = G["to_grid"](x, y)
            code = int(st["res"]["auto_reason"][int(r), int(c)]) - 1
            if code == 0:
                st["excl"].append((x, y))
                print("  object excluded by hand")
            else:
                st["incl"].append((x, y))
                print(f"  object INCLUDED by hand (was: {REASONS[code]})")
        update()

    def on_key(ev):
        if ev.key == "enter":
            st["ok"] = True
            fig.savefig(check_path(photo, f"grain_{analysis}"), dpi=130)
            plt.close(fig)
        elif ev.key == "escape":
            plt.close(fig)

    refresh_images()
    for s_ in (s_thr, s_min, s_max, s_elo, s_rad):
        s_.on_changed(update)
    radio.on_clicked(on_mode)
    radio_f.on_clicked(on_feature)
    fig.canvas.mpl_connect("button_press_event", on_click)
    fig.canvas.mpl_connect("key_press_event", on_key)
    update()
    if AUTO_ACCEPT_SAVED and saved:
        print("  AUTO_ACCEPT_SAVED: accepted with the saved parameters")
        on_key(type("E", (), {"key": "enter"})())
    else:
        wait_for(fig)
    if not st["ok"]:
        print("  rejected -> nothing saved")
        return None
    save_grain_params(photo, st, f, analysis)
    G = grid()
    table = st["res"]["table"].copy()
    xs_, ys_ = G["to_small"](table["x_px"].astype(float).to_numpy(), table["y_px"].astype(float).to_numpy())
    table["x_px"], table["y_px"] = np.asarray(xs_) / f, np.asarray(ys_) / f   # full-resolution pixel coordinates
    table.insert(0, "grain_id", np.arange(1, len(table) + 1))
    table.insert(0, "image", photo.name)
    table.to_csv(grains_path(photo.parent, photo.name, analysis), index=False)
    roi_area = G["roi"].sum() * G["mm"] ** 2
    stats = grain_statistics(table, roi_area, scale["rel"])
    if st["feature"] == "crystals":
        li, lu, nl = st["res"]["intercept"]
        stats.append(("crystal_mean_intercept", r"\bar{\ell}", li, float(np.hypot(np.nan_to_num(lu),
                                                                                    li * scale["rel"])), "mm"))
        stats.append(("floc_area_fraction_in_roi", r"\phi_{floc}",
                      st["res"]["mask_morph"].sum() / max(G["roi"].sum(), 1), 0, "-"))
        feat_txt = (f"crystals: |grad L*| (sigma {CRYSTAL_EDGE_SIGMA_MM:g} mm, full resolution) > threshold = edges, "
                    f"flocs = edges closed {FLOC_CLOSE_MM:g} mm + filled, watershed seeded {st['min_radius']:.3g} mm "
                    f"from edges; mean intercept on lines every {INTERCEPT_LINE_STEP_MM:g} mm")
    else:
        feat_txt = ((f"texture (|grad L*| sigma {TEXTURE_EDGE_SIGMA_MM:g} mm, window {TEXTURE_WINDOW_MM:g} mm)"
                     if st["feature"] == "texture" else f"{st['feature']} contrast") +
                    f" minus gaussian background (sigma {BG_SIGMA_MM:g} mm)")
    method = (f"enhancement {st['mode']}; {feat_txt}; Otsu {st['thr0']:.3g} x {st['factor']:.2f}, area "
              f"{st['min_area']:.2g}-{st['max_area']:.3g} mm2, max aspect {MAX_ASPECT_RATIO:g}, max elongation "
              f"{st['max_elong']:.3g}, {len(st['excl'])} hand-excluded, {len(st['incl'])} hand-included (rejected objects kept on purpose), "
              f"objects touching ROI edge removed, ROI "
              f"{roi_shape} {roi_angle:+.1f} deg {roi_rect[0]:.0f},{roi_rect[1]:.0f},{roi_rect[2]:.0f},"
              f"{roi_rect[3]:.0f} px")
    if SAVE_PROCESSED_IMAGES:
        save_processed_grain(photo, img, G, st, outline, station, label, method, analysis)
    return stats, method


# %% Frazil height
def line_profile(img, p1, p2, f, half_width_px, mm_per_px_full):
    """Along p1->p2 (full-res px), across +- half_width_px: standardisable features (mean L*, a*, b*, std L*)
    smoothed along the line, the straightened RGB band, and the distance along the line (full-res px)."""
    a, b = np.array(p1) * f, np.array(p2) * f
    L = np.hypot(*(b - a))
    n = max(int(L), 2)
    t = np.linspace(0, 1, n)
    u = (b - a) / L
    v = np.array([-u[1], u[0]])
    hw = max(1, int(round(half_width_px * f)))
    offs = np.arange(-hw, hw + 1)
    xs = a[0] + t[:, None] * (b - a)[0] + offs[None, :] * v[0]
    ys = a[1] + t[:, None] * (b - a)[1] + offs[None, :] * v[1]
    coords = [ys.ravel() - 0.5, xs.ravel() - 0.5]
    lab = rgb_to_lab(img)
    chans = [ndi.map_coordinates(lab[..., c], coords, order=1, mode="nearest").reshape(xs.shape) for c in range(3)]
    band = np.stack([ndi.map_coordinates(img[..., c], coords, order=1, mode="nearest").reshape(xs.shape)
                     for c in range(3)], -1)
    feat = np.stack([c.mean(1) for c in chans] + [chans[0].std(1)], -1)
    sm = max(PROFILE_SMOOTH_MM / mm_per_px_full * f, 1.0)  # in displayed (small) pixels
    feat = ndi.gaussian_filter1d(feat, sm, axis=0)
    s_full = t * L / f  # distance along the line, full-res px
    return s_full, feat, np.clip(band, 0, 1)


def find_edges(s, feat, mm_per_px):
    """Two strongest transitions (gradient of the standardised features), at least MIN_EDGE_SEPARATION apart,
    not within 2 x PROFILE_SMOOTH_MM of the ends. -> edges [(s, unc, 'auto')], gradient g, margin (samples)."""
    z = (feat - feat.mean(0)) / (feat.std(0) + 1e-9)
    g = np.sqrt((np.gradient(z, axis=0) ** 2).sum(1))
    ds_mm = max(s[1] - s[0], 1e-9) * mm_per_px
    sep = MIN_EDGE_SEPARATION_MM / ds_mm
    margin = int(np.ceil(2 * PROFILE_SMOOTH_MM / ds_mm))   # smoothing artefacts at both ends of the ROI
    gm = g.copy()
    gm[:margin] = gm[len(gm) - margin:] = 0
    order = np.argsort(gm)[::-1]
    i1 = order[0]
    i2 = next((i for i in order if abs(i - i1) >= sep), order[-1])
    edges = []
    for i in sorted([i1, i2]):
        half = g[i] / 2
        lo, hi = i, i
        while lo > 0 and g[lo] > half:
            lo -= 1
        while hi < len(g) - 1 and g[hi] > half:
            hi += 1
        edges.append((s[i], max((s[hi] - s[lo]) / 2, CLICK_UNC_PX), "auto"))
    return edges, g, margin


def manual_edge_unc(sv, s, g, margin, mm_per_px):
    """Uncertainty (px along the profile) of an edge placed by hand at sv: half width at half prominence of the
    transition peak nearest the click (scipy find_peaks / peak_widths, so the background level and neighbouring
    peaks are not counted), widened to reach the click if you clicked off the peak."""
    fallback = MANUAL_EDGE_UNC_MM / mm_per_px
    if not MANUAL_UNC_FROM_PEAK or g is None:
        return fallback
    from scipy.signal import find_peaks, peak_widths
    ds = max(s[1] - s[0], 1e-9)
    gm = np.asarray(g, float).copy()
    gm[:margin] = gm[len(gm) - margin:] = 0            # same excluded ends as the automatic search
    pk, pr = find_peaks(gm, prominence=0)
    if len(pk) == 0:
        return fallback
    real = pr["prominences"] >= MANUAL_MIN_PROMINENCE * pr["prominences"].max()   # noise wiggles are not edges
    pk, pr = pk[real], {"prominences": pr["prominences"][real]}
    w = MANUAL_PEAK_SEARCH_MM / mm_per_px
    near = np.abs(s[pk] - sv) <= w
    if not near.any():
        return fallback
    pk, prom = pk[near], pr["prominences"][near]
    pk = pk[prom >= 0.3 * prom.max()]                  # ignore small wiggles next to the real transition
    i = pk[np.argmin(np.abs(s[pk] - sv))]
    hwhm = peak_widths(gm, [i], rel_height=0.5)[0][0] * ds / 2
    return float(max(hwhm, abs(sv - s[i]), CLICK_UNC_PX))


def run_height(photo, img, W, H, f, scale, roi_rect, roi_shape, roi_angle, station, label):
    c, wd, ht, across, u = roi_geometry(roi_rect, roi_angle)   # u = unit vector down the ROI
    p1, p2 = c - u * ht / 2, c + u * ht / 2                    # along the (rotated) centre line of the ROI
    outline = roi_outline(roi_rect, "rectangle", roi_angle)
    x0, y0, x1, y1 = min(outline[0]), min(outline[1]), max(outline[0]), max(outline[1])   # bounding box
    xc = c[0]
    mmpx = scale["mm_per_px"]
    hw_mm = wd / 2 * mmpx
    enh = Enhancer(img)
    st = {"mode": HEIGHT_ENHANCE, "ok": False, "art": [], "edges": None}
    saved = load_height_params(photo, p1) if USE_SAVED_PARAMS else None
    if saved:
        st.update(saved)
        print(f"  saved parameters loaded: {st['mode']}, top / bottom at "
              f"{', '.join(f'{e[0] * mmpx:.1f} mm ({e[2]})' for e in st['edges'])} from the top of the ROI")

    fig = plt.figure(figsize=(16, 9))
    gs = fig.add_gridspec(1, 4, width_ratios=[2.0, 0.6, 1.0, 1.0], left=0.03, right=0.98, bottom=0.14, top=0.86,
                          wspace=0.12)
    ax = fig.add_subplot(gs[0])
    ax_band = fig.add_subplot(gs[1])
    ax_feat = fig.add_subplot(gs[2], sharey=ax_band)
    ax_grad = fig.add_subplot(gs[3], sharey=ax_band)
    im_main = ax.imshow(enh(st["mode"]), extent=(0, W, H, 0), interpolation="nearest")
    ax.plot(*outline, "-", color="cyan", lw=1)
    ax.plot(*np.c_[p1, p2], ":", color="cyan", lw=1)
    m = 0.6 * max(x1 - x0, y1 - y0)
    ax.set_xlim(max(xc - m, 0), min(xc + m, W))   # open zoomed on the ROI
    ax.set_ylim(min((y0 + y1) / 2 + m, H), max((y0 + y1) / 2 - m, 0))
    ax.set_xticks([])
    ax.set_yticks([])
    radio = add_radio(fig, [0.03, 0.005, 0.09, 0.085], st["mode"], "contrast enhancement")
    head = fig.text(0.01, 0.99, "", va="top", ha="left", fontsize=9, family="monospace",
                    bbox=dict(fc="w", ec="0.6", alpha=0.85))

    def compute():
        s, feat, band = line_profile(enh(st["mode"]), p1, p2, f, wd / 2, mmpx)
        edges, g, margin = find_edges(s, feat, mmpx)
        st.update(s=s, feat=feat, band=band, g=g, margin=margin)
        if st["edges"] is None:
            st["edges"] = edges
        else:   # keep hand-placed edges, refresh the automatic ones
            st["edges"] = [e_new if e_old[2] == "auto" else e_old for e_old, e_new in zip(st["edges"], edges)]
        st["edges"] = [(sv, manual_edge_unc(sv, s, g, margin, mmpx), how) if "manual" in how else (sv, uv, how)
                       for sv, uv, how in st["edges"]]   # hand-placed: width of the peak under the click
        s_mm = s * mmpx
        for a in (ax_band, ax_feat, ax_grad):
            a.clear()
        ax_band.imshow(band, extent=(-hw_mm, hw_mm, s_mm[-1], s_mm[0]), aspect="auto", interpolation="nearest")
        ax_band.set_title("band averaged\n(straightened)", fontsize=8)
        ax_band.set_xlabel("across [mm]", fontsize=8)
        ax_band.set_ylabel("distance down the ROI [mm]", fontsize=8)
        zf = (feat - feat.mean(0)) / (feat.std(0) + 1e-9)
        for c, (nm, col) in enumerate(zip(["$L^*$", "$a^*$", "$b^*$", "texture (std $L^*$)"],
                                          ["k", "tab:red", "tab:blue", "0.6"])):
            ax_feat.plot(zf[:, c], s_mm, color=col, lw=0.9, label=nm)
        ax_feat.set_title("standardised profiles", fontsize=8)
        ax_feat.set_xlabel("(value - mean) / std", fontsize=8)
        ax_feat.legend(fontsize=7, loc="lower right")
        ax_grad.plot(g, s_mm, color="tab:green", lw=1.2)
        mg = st["margin"]
        if mg > 0:
            ax_grad.axhspan(s_mm[0], s_mm[min(mg, len(s_mm) - 1)], color="0.85", zorder=0)
            ax_grad.axhspan(s_mm[max(len(s_mm) - mg - 1, 0)], s_mm[-1], color="0.85", zorder=0,
                            label="ends not searched")
            ax_grad.legend(fontsize=7, loc="lower right")
        ax_grad.set_title("transition strength |d(profiles)/ds|", fontsize=8)
        ax_grad.set_xlabel("gradient [1/sample]", fontsize=8)
        for a in (ax_band, ax_feat, ax_grad):
            a.tick_params(labelsize=7)
            a.grid(True, alpha=0.4)
        ax_band.set_ylim(s_mm[-1], s_mm[0])
        im_main.set_data(enh(st["mode"]))
        st["art"] = []

    def height():
        (sa, ua, _), (sb, ub, _) = st["edges"]
        hpx = abs(sb - sa)
        return hpx * mmpx, float(np.hypot(np.hypot(ua, ub) * mmpx, hpx * mmpx * scale["rel"]))

    def update():
        for a in st["art"]:
            try:
                a.remove()
            except (ValueError, AttributeError):
                pass
        st["art"] = []
        for (sv, uv, how), col in zip(st["edges"], ["orange", "magenta"]):
            q = p1 + u * sv
            ends = np.c_[q - across * wd / 2, q + across * wd / 2]   # across the ROI, perpendicular to the profile
            st["art"].extend(ax.plot(ends[0], ends[1], "-", color=col, lw=2))
            for a in (ax_band, ax_feat, ax_grad):
                st["art"].append(a.axhline(sv * mmpx, color=col, lw=1.5))
                st["art"].append(a.axhspan((sv - uv) * mmpx, (sv + uv) * mmpx, color=col, alpha=0.15))
        hv, hu = height()
        head.set_text(f"HEIGHT  station {station}  sample {label}  {photo.name}\n"
                      f"frazil height = {hv:.1f} +- {hu:.1f} mm   (orange = top: {st['edges'][0][2]}, "
                      f"magenta = bottom: {st['edges'][1][2]})   enhancement = {st['mode']}\n"
                      "left click = move TOP here, right click = move BOTTOM here (photo or any profile panel)\n"
                      "Enter = ACCEPT and save   Escape = REJECT (nothing saved)")
        fig.canvas.draw_idle()

    def on_mode(mode):
        st["mode"] = mode
        compute()
        update()

    def on_click(ev):
        if ev.inaxes not in (ax, ax_band, ax_feat, ax_grad) or _toolbar_busy(fig) or ev.button not in (1, 3):
            return
        if ev.inaxes is ax:
            sv = float(np.dot(np.array([ev.xdata, ev.ydata]) - p1, u))
        else:
            sv = ev.ydata / mmpx
        sv = float(np.clip(sv, st["s"][0], st["s"][-1]))
        e = list(st["edges"])
        e[0 if ev.button == 1 else 1] = (sv, manual_edge_unc(sv, st["s"], st["g"], st["margin"], mmpx), "manual")
        st["edges"] = e
        update()

    def on_key(ev):
        if ev.key == "enter":
            st["ok"] = True
            fig.savefig(check_path(photo, "vertical"), dpi=130)
            plt.close(fig)
        elif ev.key == "escape":
            plt.close(fig)

    compute()
    radio.on_clicked(on_mode)
    fig.canvas.mpl_connect("button_press_event", on_click)
    fig.canvas.mpl_connect("key_press_event", on_key)
    update()
    if AUTO_ACCEPT_SAVED and saved:
        print("  AUTO_ACCEPT_SAVED: accepted with the saved parameters")
        on_key(type("E", (), {"key": "enter"})())
    else:
        wait_for(fig)
    if not st["ok"]:
        print("  rejected -> nothing saved")
        return None
    save_height_params(photo, st, p1, mmpx)
    hv, hu = height()
    (sa, ua, ha), (sb, ub, hb) = st["edges"]
    qa, qb = p1 + u * sa, p1 + u * sb
    stats = [("frazil_height", "h_f", hv, hu, "mm"),
             ("frazil_top_edge_unc", r"\sigma_{top}", ua * mmpx, 0, "mm"),
             ("frazil_bottom_edge_unc", r"\sigma_{bottom}", ub * mmpx, 0, "mm")]
    method = (f"enhancement {st['mode']}; profile down the ROI centre line ({p1[0]:.0f},{p1[1]:.0f})->"
              f"({p2[0]:.0f},{p2[1]:.0f}) px (ROI angle {roi_angle:+.1f} deg), averaged over the ROI width "
              f"{wd * mmpx:.1f} mm; "
              f"top ({qa[0]:.0f},{qa[1]:.0f}) px {ha.replace('saved ', '')}, bottom ({qb[0]:.0f},{qb[1]:.0f}) px "
              f"{hb.replace('saved ', '')}")
    if SAVE_PROCESSED_IMAGES:
        save_processed_height(photo, img, enh(st["mode"]), st, roi_rect, roi_angle, p1, p2, f, mmpx, hv, hu, station,
                              label,
                              method)
    return stats, method


# %% Processed images (final settings)
def _crop_limits(ax, xs, ys, w, h, pad=0.05):
    x0, x1, y0, y1 = min(xs), max(xs), min(ys), max(ys)
    p = pad * max(x1 - x0, y1 - y0)
    ax.set_xlim(max(x0 - p, 0), min(x1 + p, w))
    ax.set_ylim(min(y1 + p, h), max(y0 - p, 0))


def _wrap(text, n=170):
    out, line = [], ""
    for word in text.split(" "):
        if line and len(line) + len(word) + 1 > n:
            out.append(line)
            line = word
        else:
            line = f"{line} {word}".strip()
    return "\n".join(out + [line])


def save_processed_grain(photo, img, G, st, outline, station, label, method, analysis="flocs"):
    """<station>/processed_grain_<photo>.png: original, every step and the final objects, with the final settings.
    G = working grid (displayed photo, or full-resolution ROI crop for 'crystals')."""
    h, w = img.shape[:2]
    res = st["res"]
    t = res["table"]
    d = t["d_eq_mm"].astype(float)
    crys = st["feature"] == "crystals"
    fig, axs = plt.subplots(2, 4, figsize=(23, 11.5))
    axs = axs.ravel()
    leg_ax = axs[7]
    axs = axs[:7]
    ext = dict(extent=G["ext"], interpolation="nearest")
    axs[0].imshow(img, extent=(0, w, h, 0), interpolation="nearest")
    axs[1].imshow(G["enh"](st["mode"]), **ext)
    p2 = st["panel2"]
    im = axs[2].imshow(p2, cmap="gray", vmin=np.percentile(p2[G["roi"]], 1), vmax=np.percentile(p2[G["roi"]], 99),
                       **ext)
    fig.colorbar(im, ax=axs[2], fraction=0.046, pad=0.02)
    axs[3].imshow(res["mask_thr"], cmap="gray", **ext)
    axs[4].imshow(res["reason"], cmap=ListedColormap(["black"] + REASON_COLORS), vmin=-0.5,
                  vmax=len(REASONS) + 0.5, **ext)
    leg_ax.set_axis_off()
    leg_ax.legend(handles=[plt.Line2D([], [], marker="s", ls="", color=c, label=r_) for c, r_ in
                           zip(REASON_COLORS, REASONS)] +
                  [plt.Line2D([], [], color="lime", label="outline: kept"),
                   plt.Line2D([], [], color="cyan", label="outline: included by hand"),
                   plt.Line2D([], [], color="0.6", label="outline: rejected")],
                  loc="center", fontsize=9, title="object colours / outlines", title_fontsize=9, frameon=False)
    axs[5].imshow(img, extent=(0, w, h, 0), interpolation="nearest")
    rgba = boundary_rgba(res)
    axs[5].imshow(rgba, **ext)
    axs[6].imshow(p2, cmap="gray", vmin=np.percentile(p2[G["roi"]], 1), vmax=np.percentile(p2[G["roi"]], 99), **ext)
    axs[6].imshow(rgba, **ext)   # final objects on the edge strength
    if not crys or len(t) <= 150:   # numbers only when readable
        xs_, ys_ = G["to_small"](t["x_px"].astype(float).to_numpy(), t["y_px"].astype(float).to_numpy())
        for i, (x, y) in enumerate(zip(np.atleast_1d(xs_), np.atleast_1d(ys_)), start=1):
            axs[5].text(x, y, str(i), color="yellow", fontsize=6, ha="center", va="center", fontweight="bold")
    for a in axs:
        a.plot(*outline, "-", color="cyan", lw=0.8)
        _crop_limits(a, *outline, w, h)
        a.set_xticks([])
        a.set_yticks([])
        a.set_facecolor("black")
    extra = ""
    if crys:
        li, lu, _ = res["intercept"]
        extra = f", mean intercept = {li:.3f} $\\pm$ {lu:.3f} mm"
    titles = ["original", f"enhanced input ({st['mode']})" + (" - full resolution" if crys else ""),
              st["title2"].lstrip("2 "),
              ("edges" if crys else "feature") + f" > threshold (Otsu x {st['factor']:.2f} = "
                                                f"{st['thr0'] * st['factor']:.3g})",
              ("crystals (watershed)" if crys else "objects after opening / closing") + " - colour = reason",
              f"{'crystals' if crys else 'grains'} kept: N = {len(t)}, mean d_eq = "
              f"{d.mean() if len(t) else np.nan:.3g} mm, median = {d.median() if len(t) else np.nan:.3g} mm{extra}",
              f"{'crystals' if crys else 'objects'} kept, on the " + st["title2"].lstrip("2 ")]
    for a, tt in zip(axs, titles):
        a.set_title(tt, fontsize=9)
    fig.suptitle(f"{analysis.upper()}   station {station}   sample {label}   {photo.name}\n" + _wrap(method),
                 fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    out = photo.parent / f"{PROCESSED_PREFIX}grain_{analysis}_{photo.stem}{photo.suffix.replace('.', '_')}.png"
    fig.savefig(out, dpi=PROCESSED_DPI)
    plt.close(fig)
    print(f"  processed image -> {out.name}")


def save_processed_height(photo, img, img_enh, st, roi_rect, roi_angle, p1, p2, f, mmpx, hv, hu, station, label,
                          method):
    """<station>/processed_vertical_<photo>.png: original, every step and the final top / bottom, final settings."""
    H, W = img.shape[0] / f, img.shape[1] / f
    c, wd, ht, across, u = roi_geometry(roi_rect, roi_angle)
    outline = roi_outline(roi_rect, "rectangle", roi_angle)
    x0, y0, x1, y1 = min(outline[0]), min(outline[1]), max(outline[0]), max(outline[1])
    s_mm = st["s"] * mmpx
    hw_mm = wd / 2 * mmpx
    fig = plt.figure(figsize=(18, 10))
    gs = fig.add_gridspec(1, 6, width_ratios=[1.2, 1.2, 0.6, 1, 1, 1.2])
    axs = [fig.add_subplot(gs[i]) for i in range(6)]
    ext = dict(extent=(0, W, H, 0), interpolation="nearest")
    axs[0].imshow(img, **ext)
    axs[1].imshow(img_enh, **ext)
    axs[1].plot(*outline, "-", color="cyan", lw=0.8)
    axs[1].plot(*np.c_[p1, p2], ":", color="cyan", lw=0.8)
    axs[2].imshow(st["band"], extent=(-hw_mm, hw_mm, s_mm[-1], s_mm[0]), aspect="auto", interpolation="nearest")
    zf = (st["feat"] - st["feat"].mean(0)) / (st["feat"].std(0) + 1e-9)
    for c, (nm, col) in enumerate(zip(["$L^*$", "$a^*$", "$b^*$", "texture"], ["k", "tab:red", "tab:blue", "0.6"])):
        axs[3].plot(zf[:, c], s_mm, color=col, lw=0.9, label=nm)
    axs[3].legend(fontsize=7, loc="lower right")
    axs[4].plot(st["g"], s_mm, color="tab:green", lw=1.2)
    axs[5].imshow(img, **ext)
    for (sv, uv, how), col, nm in zip(st["edges"], ["orange", "magenta"], ["top", "bottom"]):
        q = p1 + u * sv
        ends = np.c_[q - across * wd / 2, q + across * wd / 2]
        for a in (axs[0], axs[5]):
            a.plot(ends[0], ends[1], "-", color=col, lw=1.5)
        axs[5].text(ends[0, 1], ends[1, 1], f" {nm} ({how.replace('saved ', '')})", color=col, fontsize=8,
                    va="center")
        for a in (axs[2], axs[3], axs[4]):
            a.axhline(sv * mmpx, color=col, lw=1.2)
            a.axhspan((sv - uv) * mmpx, (sv + uv) * mmpx, color=col, alpha=0.15)
    m = 0.6 * max(x1 - x0, y1 - y0)
    xc, yc = (x0 + x1) / 2, (y0 + y1) / 2
    for a in (axs[0], axs[1], axs[5]):
        a.set_xlim(max(xc - m, 0), min(xc + m, W))
        a.set_ylim(min(yc + m, H), max(yc - m, 0))
        a.set_xticks([])
        a.set_yticks([])
    for a in (axs[2], axs[3], axs[4]):
        a.set_ylim(s_mm[-1], s_mm[0])
        a.grid(True, alpha=0.4)
        a.tick_params(labelsize=7)
    axs[2].set_ylabel("distance down the ROI [mm]", fontsize=8)
    axs[2].set_xlabel("across [mm]", fontsize=8)
    axs[3].set_xlabel("(value - mean) / std", fontsize=8)
    axs[4].set_xlabel("|d(profiles)/ds|", fontsize=8)
    titles = ["original (final top / bottom)", f"enhanced input ({st['mode']}) and ROI", "band averaged",
              "standardised profiles", "transition strength", f"final: $h_f$ = {hv:.1f} $\\pm$ {hu:.1f} mm"]
    for a, tt in zip(axs, titles):
        a.set_title(tt, fontsize=9)
    fig.suptitle(f"station {station}   sample {label}   {photo.name}\n" + _wrap(method), fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    out = photo.parent / f"{PROCESSED_PREFIX}vertical_{photo.stem}{photo.suffix.replace('.', '_')}.png"
    fig.savefig(out, dpi=PROCESSED_DPI)
    plt.close(fig)
    print(f"  processed image -> {out.name}")


# %% Results files
def check_path(photo, kind):
    d = photo.parent / CHECK_DIR
    d.mkdir(exist_ok=True)
    return d / f"check_{kind}_{photo.stem}{photo.suffix.replace('.', '_')}.png"


def results_path(sdir):
    return sdir / RESULTS_NAME.format(station=sdir.name)


def read_results(p):
    """Station results csv; rows of v4-v11 files (no 'Analysis' column) get flocs / crystals / height."""
    df = pd.read_csv(p, dtype={"Station": str})
    if "Analysis" not in df.columns:
        df.insert(df.columns.get_loc("Kind") + 1, "Analysis", "")
    miss = df["Analysis"].isna() | (df["Analysis"].astype(str).str.strip() == "")
    crys = df["Method"].astype(str).str.contains("crystals:", regex=False)
    df.loc[miss, "Analysis"] = np.where(df.loc[miss, "Kind"] == "vertical", "height",
                                        np.where(crys[miss], "crystals", "flocs"))
    return df


def already_done(sdir, photo, kind, analysis):
    p = results_path(sdir)
    if not p.exists():
        return False
    df = read_results(p)
    return bool(((df["Image"] == photo.name) & (df["Kind"] == kind) & (df["Analysis"] == analysis)).any())


def save_results(row, kind, photo, stats, method, scale, analysis):
    now = f"{datetime.now():%Y-%m-%d %H:%M:%S}"
    new = pd.DataFrame([dict(Station=row["station"], Sample=row["label"], Used_in_Chipiron=row["used"],
                             Log_sampled_by=row["log_raw"], Kind=kind, Analysis=analysis, Image=photo.name,
                             Parameter=p, Notation=nt,
                             Value=v, Uncertainty=u, Units=un, Method=method, Scale_file=scale["file"],
                             Processed_on=now) for (p, nt, v, u, un) in stats], columns=RESULT_COLUMNS)
    new = pd.concat([new, pd.DataFrame([dict(Station=row["station"], Sample=row["label"],
                                             Used_in_Chipiron=row["used"], Log_sampled_by=row["log_raw"], Kind=kind,
                                             Analysis=analysis, Image=photo.name, Parameter="scale", Notation="s", Value=scale["mm_per_px"],
                                             Uncertainty=scale["unc"], Units="mm/px", Method="hand-picked known length",
                                             Scale_file=scale["file"], Processed_on=now)])], ignore_index=True)
    p = results_path(row["sdir"])
    if p.exists():
        old = read_results(p)
        old = old[~((old["Image"] == photo.name) & (old["Kind"] == kind) & (old["Analysis"] == analysis))]
        new = pd.concat([old, new], ignore_index=True)[RESULT_COLUMNS]
    new.to_csv(p, index=False)
    print(f"  saved -> {p.name}")
    summarize_station(row["sdir"])


def grains_path(photo_parent, image_name, analysis="flocs"):
    q = Path(image_name)
    new = photo_parent / CHECK_DIR / f"grains_{analysis}_{q.stem}{q.suffix.replace('.', '_')}.csv"
    old = photo_parent / CHECK_DIR / f"grains_{q.stem}{q.suffix.replace('.', '_')}.csv"   # v5-v11 name
    return old if (analysis == "flocs" and old.exists() and not new.exists()) else new


def summarize_station(sdir):
    """Combine the photos of each (sample, kind) of a station -> <station>/ice_characterization_summary_<station>.csv"""
    p = results_path(sdir)
    if not p.exists():
        return None
    df = read_results(p)
    now = f"{datetime.now():%Y-%m-%d %H:%M:%S}"
    out = []
    for (sample, kind, analysis), g in df.groupby(["Sample", "Kind", "Analysis"], sort=False):
        imgs = sorted(g["Image"].unique(), key=natural_key)
        n = len(imgs)
        base = dict(Station=str(g["Station"].iloc[0]), Sample=sample,
                    Used_in_Chipiron="; ".join(sorted(g["Used_in_Chipiron"].astype(str).unique())),
                    Log_sampled_by=g["Log_sampled_by"].iloc[0], Kind=kind, Analysis=analysis, N_photos=n,
                    Images="; ".join(imgs),
                    Updated_on=now)
        # 1) mean over photos, spread between photos
        for param, gp in g[g["Parameter"] != "scale"].groupby("Parameter", sort=False):
            v = gp["Value"].astype(float).to_numpy()
            u = gp["Uncertainty"].astype(float).fillna(0).to_numpy()
            k = len(v)
            sd = v.std(ddof=1) if k > 1 else np.nan
            unc = np.sqrt((sd ** 2 / k if k > 1 else 0) + np.mean(u ** 2) / k)
            out.append(dict(base, Parameter=param, Notation=gp["Notation"].iloc[0], Value=v.mean(), Uncertainty=unc,
                            Std_between_photos=sd, Units=gp["Units"].iloc[0],
                            Method=f"mean over {k} photo(s)"))
        # 2) grains: statistics of all grains of the photos put together
        if kind == "grain":
            tables, rels, missing = [], [], []
            for img in imgs:
                gfile = grains_path(sdir, img, analysis)
                if gfile.exists():
                    tables.append(pd.read_csv(gfile))
                    sc = g[(g["Image"] == img) & (g["Parameter"] == "scale")]
                    if len(sc):
                        rels.append(float(sc["Uncertainty"].iloc[0]) / float(sc["Value"].iloc[0]))
                else:
                    missing.append(img)
            if tables:
                all_grains = pd.concat(tables, ignore_index=True)
                roi_sum = g[g["Parameter"] == "roi_area"]["Value"].astype(float).sum()
                rel = float(np.sqrt(np.mean(np.square(rels)))) if rels else 0.0
                note = f"pooled {analysis} of {len(tables)} photo(s)" + (f"; no grain table for {', '.join(missing)}"
                                                                    if missing else "")
                for (param, nt, v, u, un) in grain_statistics(all_grains, roi_sum if roi_sum > 0 else np.nan, rel):
                    out.append(dict(base, Parameter=f"pooled_{param}", Notation=nt, Value=v, Uncertainty=u,
                                    Std_between_photos=np.nan, Units=un, Method=note))
    summary = pd.DataFrame(out, columns=SUMMARY_COLUMNS)
    sp = sdir / SUMMARY_NAME.format(station=sdir.name)
    summary.to_csv(sp, index=False)
    print(f"  summary per sample -> {sp.name}")
    return summary


def load_ice_summary(root=None, wide=True):
    """All station summary csv files. wide=True: one row per (Station, Sample, Kind) with <Parameter>,
    <Parameter>_unc and <Parameter>_std_photos columns."""
    root = Path(root) if root else ICE_CHARAC_ROOT
    files = sorted(root.glob("*/" + SUMMARY_NAME.format(station="*")), key=lambda p: natural_key(p.name))
    if not files:
        return pd.DataFrame(columns=SUMMARY_COLUMNS)
    df = pd.concat([pd.read_csv(p, dtype={"Station": str}) for p in files], ignore_index=True)
    if not wide:
        return df
    df["col"] = df["Parameter"] + "_" + df["Units"].str.replace("^2", "2", regex=False).str.replace("/", "_per_")
    df["col"] = df["col"].str.replace("_-", "", regex=False)
    keys = ["Station", "Sample", "Used_in_Chipiron", "Log_sampled_by", "Kind", "Analysis", "N_photos", "Images"]
    val = df.pivot_table(index=keys, columns="col", values="Value", aggfunc="first")
    unc = df.pivot_table(index=keys, columns="col", values="Uncertainty", aggfunc="first").add_suffix("_unc")
    std = df.pivot_table(index=keys, columns="col", values="Std_between_photos", aggfunc="first")
    out = pd.concat([val, unc, std.add_suffix("_std_photos")], axis=1)
    out = out[sorted(out.columns, key=lambda c: (c.replace("_unc", "").replace("_std_photos", ""),
                                                 c.endswith("_unc"), c.endswith("_std_photos")))]
    return out.reset_index().sort_values(["Station", "Sample", "Kind", "Analysis"], key=lambda c: c.map(
        lambda v: re.sub(r"\d+", lambda m: m.group().zfill(8), str(v)))).reset_index(drop=True)


def load_ice_characterization(root=None, wide=True):
    """All station result csv files. wide=True: one row per photo with <Parameter> and <Parameter>_unc columns."""
    root = Path(root) if root else ICE_CHARAC_ROOT
    files = sorted(root.glob(RESULTS_NAME.format(station="*")), key=lambda p: natural_key(p.name))
    files += sorted(root.glob("*/" + RESULTS_NAME.format(station="*")), key=lambda p: natural_key(p.name))
    if not files:
        return pd.DataFrame(columns=RESULT_COLUMNS)
    df = pd.concat([read_results(p) for p in files], ignore_index=True)
    if not wide:
        return df
    df = df[df["Parameter"] != "scale"].copy()
    df["col"] = df["Parameter"] + "_" + df["Units"].str.replace("^2", "2", regex=False).str.replace("/", "_per_")
    df["col"] = df["col"].str.replace("_-", "", regex=False)
    keys = ["Station", "Sample", "Used_in_Chipiron", "Log_sampled_by", "Kind", "Analysis", "Image"]
    val = df.pivot_table(index=keys, columns="col", values="Value", aggfunc="first")
    unc = df.pivot_table(index=keys, columns="col", values="Uncertainty", aggfunc="first").add_suffix("_unc")
    out = pd.concat([val, unc], axis=1)
    out = out[sorted(out.columns, key=lambda c: (c.replace("_unc", ""), c.endswith("_unc")))]
    return out.reset_index().sort_values(["Station", "Sample", "Image", "Analysis"], key=lambda c: c.map(
        lambda v: re.sub(r"\d+", lambda m: m.group().zfill(8), str(v)))).reset_index(drop=True)


# %% Main
def main():
    log = read_station_log()
    rows = inventory(log)
    print_inventory(rows, log)
    for row in rows:
        if not PROCESS_UNUSED and row["used"] != "yes":
            continue
        kind, photo = row["kind"], row["photo"]
        if (kind == "grain" and not DO_GRAIN) or (kind == "vertical" and not DO_HEIGHT):
            continue
        print(f"\n=== station {row['station']}  sample {row['label']}  (used in Chipiron: {row['used']})  "
              f"{kind}: {photo.name}")
        analyses = [a for a in (GRAIN_ANALYSES if kind == "grain" else ("height",))
                    if not (SKIP_DONE and already_done(row["sdir"], photo, kind, a))]
        if not analyses:
            print("  already in the results csv -> skipped (SKIP_DONE = True)")
            continue
        try:
            img, W, H, f = load_image(photo)
        except Exception as e:
            print(f"  ! cannot open: {e}")
            continue
        scale = get_scale(photo, kind, row["station"], img, W, H)
        if scale is None:
            continue
        roi = get_roi(photo, kind, row["station"], img, W, H, scale)
        if roi is None:
            continue
        for analysis in analyses:
            if kind == "grain":
                print(f"  --- analysis: {analysis}")
                res = run_grain(photo, img, W, H, f, scale, *roi, row["station"], row["label"], analysis)
            else:
                res = run_height(photo, img, W, H, f, scale, *roi, row["station"], row["label"])
            if res is None:
                continue
            save_results(row, kind, photo, *res, scale, analysis)
    for st in STATION_IMAGES:   # summaries up to date even if nothing new was accepted
        if (ICE_CHARAC_ROOT / str(st)).is_dir():
            summarize_station(ICE_CHARAC_ROOT / str(st))
    print("\ndone.")
    return load_ice_summary()


if __name__ == "__main__":
    summary = main()