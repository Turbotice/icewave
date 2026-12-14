"""
videos_match_v1 -- find every video of the CASCADES26 Chipiron tests, check it, match it to its rheology test and
COMPLETE LOG_videos.xlsx (your guesses are checked, never overwritten).

====================================================================================================================================
WHAT IT DOES
====================================================================================================================================
    1. SCAN    every folder whose name contains "video" (any depth under ROOT/YYYY-MM-DD/, test folders included) for
               - video files (.mp4 .mov .avi .mkv .3gp .m4v)
               - image sequences (.tif .tiff .png .bmp .jpg) = files of one folder sharing a prefix + a frame number
                 (Basler: Basler_a2A1920-160umBAS__40575305__20261111_153544028_0000.tiff). Fewer than MIN_SEQ_FRAMES
                 images (single photos) -> skipped ("pictures only").
    2. PROBE   duration, number of frames, fps (Basler sequences: fps from the .pfs camera file, else BASLER_DEFAULT).
               Shorter than MIN_DURATION_S -> spurious and rejected, EXCEPT the calibration videos (ruler) of the log:
               rows whose time is 'REF DISTANCE' or whose calibration column is 'yes'.
    3. DEDUPE  exact copies (same frames / same bytes, e.g. a sequence copied in two folders) are kept once.
    4. CLOCK   start time = time in the file name (camera clock) + CAMERA_CLOCK_OFFSETS_S[(day, camera)]
               (14/11 Xiaomi: -6 h, it was on Paris time). For a (day, camera) with no override, a whole-hour offset is
               searched (AUTO_HOUR_OFFSET) and applied only if it matches more videos than 0 h (printed loudly).
    5. MATCH   a video goes to the test (folder HH-MM-SS) whose start is closest to the video start, if
               |video start - test folder time| <= VIDEO_MATCH_TOL_S. Videos inside a test folder are checked against it.
    6. CHECK   (ANALYSE_MOTION) the video is read at low resolution and its motion compared with the input of the test:
               - sine / sweep / stepped sweep: main frequency of the blade motion vs freq_hz (aliasing by the camera fps
                 taken into account)
               - hold: frequency vs rotation frequency (x HOLD_HARMONICS: a symmetric blade repeats 2 or 4 times per turn)
               - sweep / ramp / steps: the motion amplitude must increase (direction 'up') or decrease ('down') along the
                 video; 'updown': maximum in the middle
               - any test with an input log (needs the loader's load_input_profile): the motion envelope is
                 cross-correlated with the commanded |speed| -> r and the video time of the first motor command
                 (= camera clock check; good candidates for "use for drift estimation")
               - fixed camera or hand-held: jitter of the whole image (phase correlation), "fixed cam (script)"
               consistency = ok | MISMATCH | inconclusive | not checked (+ details)
    7. LOG     LOG_videos.xlsx is backed up (LOG_videos_backup_<date-time>.xlsx) then completed:
               - your rows: empty cells filled (YELLOW = filled by the script), every disagreement written in
                 'script check' and the row coloured ORANGE; the day cells read by Excel as month/day swapped
                 (2026-03-11 for 03/11) are corrected
               - one new row per video found that is not in the log (YELLOW)
               - script columns on the right (duration, fps, gap to the test, consistency...), rewritten at each run
               - sheet 'rejected_by_script': spurious, pictures only, duplicates (rewritten at each run)
               Yellow cells are treated as the script's at the next run (rewritten); clear the fill of a cell to make
               it yours.
    The loader (CASCADES26_load_v3.py, attach_videos) then reads this completed log and attaches the videos to every test.

USE
    In the loader, cell VIDEOS (after LOAD): uses E in memory.  Standalone: run the cell at the bottom (reads
    expedition_latest.pkl through the loader, like CASCADES26_plots_v1.py). Without the pkl it still matches by time
    from the test folder names, but cannot check the motion against the inputs.
DEPENDENCIES  numpy, pandas, openpyxl, opencv-python (cv2). Motion results are cached in VIDEO_CACHE_FOLDER (re-runs are fast).
"""
import hashlib
import re
import shutil
import sys
from datetime import datetime, time as dtime, timedelta
from pathlib import Path

import numpy as np
import pandas as pd

try:
    _HERE = Path(__file__).resolve().parent
except NameError:
    _HERE = Path.cwd()

# ##################################################################################################################################
#                                                      USER CONFIGURATION
# ##################################################################################################################################
# ---- paths
ROOT_FOLDER = Path(r"C:\Users\Gulliver\Desktop\matilde\CASCADES26\git_clone_turbotice_icewave\icewave\icewave\chipiron\Phonefleet_data")
VIDEO_LOG = Path(r"C:\Users\Gulliver\Desktop\matilde\CASCADES26\git_clone_turbotice_icewave\icewave\icewave\chipiron\LOGS\LOG_videos.xlsx")
LOADER_FILE = _HERE / "CASCADES26_load_v2.py"          # standalone use only: rebuilds the Experiment classes for the pkl
EXPEDITION_PKL = ROOT_FOLDER / "expedition_latest.pkl"  # standalone use only (CACHE_FOLDER of the loader)
VIDEO_CACHE_FOLDER = ROOT_FOLDER.parent / "video_cache" # motion signals (npz) + video_matching_<date-time>.csv
BASLER_PFS_FILE = Path(r"C:\Users\Gulliver\Desktop\matilde\CASCADES26\git_clone_turbotice_icewave\icewave\icewave\chipiron\basler_param\param_basler_chipiron_laboAmundsen03112026.pfs")                                # None = *.pfs searched next to the sequence, its parents, ROOT, LOGS
BASLER_DEFAULT = dict(fps=60.0, exposure_us=5000.0, width=1400, height=1216, model="a2A1920-160umBAS", lens="16 mm")

# ---- what is a video
VIDEO_DIR_KEY = "video"                                 # folders whose name contains this (case ignored) are scanned
VIDEO_EXTS = {".mp4", ".mov", ".avi", ".mkv", ".3gp", ".m4v"}
FRAME_EXTS = {".tif", ".tiff", ".png", ".bmp", ".jpg", ".jpeg"}
MIN_SEQ_FRAMES = 10                                     # fewer numbered images = pictures, skipped
MIN_DURATION_S = 5.0                                    # shorter = spurious (except calibration videos of the log)
SEQ_DEFAULT_FPS = None                                  # fps of a NON-Basler image sequence (None = unknown: duration unknown)

# ---- clocks and matching
VIDEO_MATCH_TOL_S = 150.0                               # |video start - test folder time| above this = not that test [s]
CAMERA_CLOCK_OFFSETS_S = {("2026-11-14", "xiaomi"): -6 * 3600.0}   # added to the file-name time -> test (phone) clock [s]
AUTO_HOUR_OFFSET = True                                 # search a whole-hour offset for the (day, camera) not listed above
CAMERA_FROM_PATH = (("basler", r"basler"), ("fairphone", r"fairphone"), ("redmi", r"redmi"),
                    ("xiaomi", r"xiaomi"), ("samsung", r"samsung"))      # first match in the folder path / file name
CAMERA_FROM_NAME = ((r"^VID_\d{8}_\d{6}", "xiaomi"), (r"^\d{8}_\d{6}", "samsung"))   # else from the file name pattern

# ---- motion analysis (consistency with the test input)
ANALYSE_MOTION = True
MOTION_WIDTH_PX = 80                                    # frames downscaled to this width for the motion signal
FIXED_WIDTH_PX = 256                                    # ... and to this width for the fixed-camera test
MOTION_MAX_FPS = 60.0                                   # faster videos are decimated
N_TOP_PIXELS = 400                                      # most variable pixels used for the motion signal (PCA)
FREQ_MIN_HZ = 0.05
FREQ_TOL_REL, FREQ_TOL_ABS = 0.08, 0.03                 # frequency agrees within max(rel * f, abs, 1.5 / segment) [Hz]
PEAK_SNR_MIN = 8.0                                      # spectral peak / median of the spectrum to call it a clear peak
SECONDARY_PEAK_FRAC = 0.3                               # expected f not the main peak: needs this fraction of its power
HOLD_HARMONICS = (1, 2, 4)                              # a hold at f_rot shows f_rot x these (blade symmetry)
TREND_RHO_MIN = 0.3                                     # |Spearman| of the amplitude vs time to call a trend
PROFILE_SMOOTH_S = 0.2                                  # motion energy and |speed| smoothed over this for the correlation [s]
                                                        # (short: |speed| of a sine oscillates at 2 f and must survive)
TREND_SMOOTH_S = 2.0                                    # amplitude smoothed over this for the up / down trend [s]
PROFILE_LAG_SEARCH_S = 120.0                            # lags searched around the clock prediction [s]
PROFILE_R_MIN = 0.5                                     # correlation motion / commanded |speed| to call it consistent
PROFILE_MIN_OVERLAP_S = 10.0                            # a lag is scored only if the test and the video overlap this long...
PROFILE_MIN_OVERLAP_FRAC = 0.5                          # ... and this fraction of the shorter of the two
DRIFT_R_MIN = 0.7                                       # ... and to suggest "use for drift estimation" (with a fixed cam)
FIXED_SAMPLE_S = 0.5                                    # one frame every this for the fixed-camera test [s]
FIXED_JITTER_PX = 1.0                                   # p95 image shift above this (at FIXED_WIDTH_PX) = hand-held
FIXED_MASK_PCT = 15.0                                   # % most variable pixels (the blade) ignored for the image shift

# ---- excel
FILL_SCRIPT = "FFF2CC"                                  # yellow: written by the script
FILL_DISAGREE = "F8CBAD"                                # orange: the script does not agree with the row
# ##################################################################################################################################

RUN_CELLS_MARKER = "# %% ===== RUN CELLS"
NAME_TIME_RE = re.compile(r"(?<!\d)(20\d{2})(\d{2})(\d{2})[_-](\d{2})(\d{2})(\d{2})(\d{3})?(?!\d)")
DATE_RE = re.compile(r"^\d{4}-\d{2}-\d{2}$")
TIME_DIR_RE = re.compile(r"^\d{2}-\d{2}-\d{2}$")
SEQ_RE = re.compile(r"^(.*?)(\d+)$")
USER_COLS = ("day", "time", "camera", "fixed cam", "use for drift estimation", "calibration", "cam file or folder")
SCRIPT_COLS = ("script check", "video kind", "duration s", "n frames", "fps", "camera time (file name)", "camera clock offset s",
               "gap to test s", "test type", "test input", "expected f Hz", "measured f Hz", "consistency",
               "consistency details", "fixed cam (script)", "image jitter px", "first command in video s", "profile r",
               "duplicates dropped", "script run")


def _cv2():
    try:
        import cv2
        return cv2
    except ImportError as exc:
        raise ImportError("opencv-python is needed (pip install opencv-python)") from exc


def _cam_key(s):
    return str(s or "").strip().lower()


# ============================================================================ tests (from the loader, or from the folder names)
def tests_from_expedition(E):
    pool = E.ref_pool if getattr(E, "ref_pool", None) is not None else E
    out = []
    for e in sorted({id(x): x for x in pool}.values(), key=lambda x: (x.date, x.time)):
        dur = next((d for d in (e.usb_duration_s, getattr(e, "log_duration_s", None), e.duration_s) if d), 60.0)
        out.append(dict(date=e.date, time=e.time, start=pd.Timestamp(e.start), end=pd.Timestamp(e.start) + pd.Timedelta(seconds=dur), e=e))
    return out


def tests_from_folders(root):
    out = []
    for d in sorted(p for p in Path(root).iterdir() if p.is_dir() and DATE_RE.match(p.name)):
        for t in sorted(p for p in d.iterdir() if p.is_dir() and TIME_DIR_RE.match(p.name)):
            s = pd.Timestamp(f"{d.name} {t.name.replace('-', ':')}")
            out.append(dict(date=d.name, time=t.name, start=s, end=s + pd.Timedelta(seconds=60), e=None))
    return out


# ============================================================================ 1. scan
def _camera_of(path):
    low = str(path).lower()
    for cam, rx in CAMERA_FROM_PATH:
        if re.search(rx, low):
            return cam
    for rx, cam in CAMERA_FROM_NAME:
        if re.search(rx, Path(path).name, re.I):
            return cam
    return "unknown"


def _name_time(name):
    m = NAME_TIME_RE.search(name)
    if not m:
        return None
    y, mo, d, h, mi, s, ms = m.groups()
    try:
        return pd.Timestamp(datetime(int(y), int(mo), int(d), int(h), int(mi), int(s), int(ms or 0) * 1000))
    except ValueError:
        return None


def scan_videos(root=ROOT_FOLDER, verbose=True):
    """-> (records, skipped). One record per video file / image sequence found under a *video* folder of a day."""
    root = Path(root)
    recs, skipped, seen_dirs = [], [], set()
    for day_dir in sorted(p for p in root.iterdir() if p.is_dir() and DATE_RE.match(p.name)):
        vdirs = [p for p in day_dir.rglob("*") if p.is_dir() and VIDEO_DIR_KEY in p.name.lower()]
        for vd in sorted(vdirs):
            for folder in [vd] + sorted(p for p in vd.rglob("*") if p.is_dir()):
                if folder in seen_dirs:
                    continue
                seen_dirs.add(folder)
                files = sorted(f for f in folder.iterdir() if f.is_file())
                test_dir = next((p for p in folder.relative_to(day_dir).parts if TIME_DIR_RE.match(p)), None)
                base = dict(day=day_dir.name, folder=folder, in_test_folder=test_dir)
                for f in files:
                    if f.suffix.lower() in VIDEO_EXTS:
                        recs.append(dict(base, kind="video file", path=f, files=[f]))
                groups = {}
                for f in files:
                    if f.suffix.lower() in FRAME_EXTS:
                        m = SEQ_RE.match(f.stem)
                        key = (m[1].rstrip("_- "), f.suffix.lower()) if m else (f.stem, f.suffix.lower())
                        groups.setdefault(key, []).append((int(m[2]) if m else -1, f))
                for (prefix, ext), lst in groups.items():
                    lst = [f for _, f in sorted(lst, key=lambda x: (x[0], x[1].name))]
                    if len(lst) < MIN_SEQ_FRAMES:
                        for f in lst:
                            skipped.append(dict(day=day_dir.name, path=f, reason=f"picture(s) only ({len(lst)} image(s) '{prefix}*{ext}')"))
                        continue
                    recs.append(dict(base, kind="image sequence", path=folder / f"{prefix}*{ext}", files=lst, prefix=prefix))
    for i, r in enumerate(recs):
        r["id"] = i
        r["camera"] = _camera_of(r["files"][0])
        r["name_time"] = _name_time(r["files"][0].name)
        r["time_source"] = "file name"
        if r["name_time"] is None:
            r["name_time"] = pd.Timestamp(datetime.fromtimestamp(r["files"][0].stat().st_mtime))
            r["time_source"] = "file modification time (unreliable)"
        r["notes"] = []
    if verbose:
        print(f"[videos] {len(recs)} video(s) / image sequence(s) found under {root} "
              f"({sum(r['kind'] == 'image sequence' for r in recs)} sequences), {len(skipped)} picture(s) skipped")
    return recs, skipped


# ============================================================================ 2. probe (duration, fps) + signature
def read_pfs(path):
    """Basler pylon .pfs -> dict(fps, exposure_us, width, height)."""
    vals = {}
    for ln in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        p = ln.split("\t")
        if len(p) == 2:
            vals[p[0].strip()] = p[1].strip()
    f = lambda k: float(vals[k]) if k in vals else None
    out = dict(BASLER_DEFAULT)
    out.update({k: v for k, v in dict(fps=f("AcquisitionFrameRate") if vals.get("AcquisitionFrameRateEnable") == "1" else None,
                                     exposure_us=f("ExposureTime"), width=f("Width"), height=f("Height")).items() if v})
    out["pfs"] = Path(path).name
    return out


def _basler_params(folder, root):
    if BASLER_PFS_FILE and Path(BASLER_PFS_FILE).is_file():
        return read_pfs(BASLER_PFS_FILE)
    for d in [folder, *folder.parents]:
        c = sorted(d.glob("*.pfs"))
        if c:
            return read_pfs(c[0])
        if d == Path(root).parent:
            break
    logs = Path(VIDEO_LOG).parent
    c = sorted(logs.glob("*.pfs")) if logs.is_dir() else []
    return read_pfs(c[0]) if c else dict(BASLER_DEFAULT, pfs=None)


def _md5_file_ends(p, n=1 << 20):
    h = hashlib.md5()
    size = p.stat().st_size
    with open(p, "rb") as fh:
        h.update(fh.read(n))
        if size > n:
            fh.seek(max(n, size - n))
            h.update(fh.read(n))
    return h.hexdigest(), size


def probe(r, root=ROOT_FOLDER):
    cv2 = _cv2()
    if r["kind"] == "video file":
        cap = cv2.VideoCapture(str(r["path"]))
        fps, n = cap.get(cv2.CAP_PROP_FPS), cap.get(cv2.CAP_PROP_FRAME_COUNT)
        r["width"], r["height"] = int(cap.get(cv2.CAP_PROP_FRAME_WIDTH)), int(cap.get(cv2.CAP_PROP_FRAME_HEIGHT))
        cap.release()
        r["fps"] = float(fps) if fps and fps > 0 else None
        r["n_frames"] = int(n) if n and n > 0 else None
        r["duration_s"] = r["n_frames"] / r["fps"] if r["fps"] and r["n_frames"] else None
        if r["duration_s"] is None:
            r["notes"].append("duration unreadable by OpenCV")
        md5, size = _md5_file_ends(r["path"])
        r["sig"] = ("video", size, md5)
    else:
        files = r["files"]
        r["n_frames"] = len(files)
        if r["camera"] == "basler":
            bp = _basler_params(r["folder"], root)
            r["basler"] = bp
            r["fps"] = bp["fps"]
            if bp.get("pfs") is None:
                r["notes"].append(f"no .pfs found: fps {bp['fps']:g} Hz assumed (BASLER_DEFAULT)")
        else:
            r["fps"] = SEQ_DEFAULT_FPS
        r["duration_s"] = r["n_frames"] / r["fps"] if r["fps"] else None
        im = cv2.imread(str(files[0]), cv2.IMREAD_UNCHANGED)
        r["height"], r["width"] = (im.shape[:2] if im is not None else (None, None))
        bp = r.get("basler")
        if bp and im is not None and bp.get("width") and (int(bp["width"]), int(bp["height"])) != (r["width"], r["height"]):
            r["notes"].append(f"image {r['width']}x{r['height']} px but the .pfs says {bp['width']:g}x{bp['height']:g}")
        h = hashlib.md5()
        for f in (files[0], files[len(files) // 2], files[-1]):
            h.update(f.read_bytes())
        r["sig"] = ("sequence", len(files), h.hexdigest())
    return r


# ============================================================================ 3-5. dedupe, clock, match
def dedupe(recs, prefer=()):
    """Exact copies kept once: the copy named in the log (prefer = set of resolved paths) wins, else the shortest path."""
    groups = {}
    for r in recs:
        groups.setdefault(r["sig"], []).append(r)
    dropped = []
    for g in groups.values():
        if len(g) < 2:
            continue
        g.sort(key=lambda r: (str(r["path"]).lower() not in prefer and str(r["folder"]).lower() not in prefer,
                              len(str(r["path"])), str(r["path"])))
        keep = g[0]
        keep["duplicates"] = [str(x["path"]) for x in g[1:]]
        for x in g[1:]:
            x["duplicate_of"] = keep
            dropped.append(x)
    return [r for r in recs if "duplicate_of" not in r], dropped


def _nearest(t, tests, date=None):
    best = None
    for T in tests:
        if date is not None and abs((T["start"].normalize() - pd.Timestamp(date)).days) > 1:
            continue
        g = (t - T["start"]).total_seconds()
        if best is None or abs(g) < abs(best[1]):
            best = (T, g)
    return best


def camera_offsets(recs, tests, verbose=True):
    """{(day, camera): offset s}: CAMERA_CLOCK_OFFSETS_S, else the whole hour matching the most videos (AUTO_HOUR_OFFSET)."""
    out = {}
    for key in sorted({(r["day"], r["camera"]) for r in recs}):
        if key in CAMERA_CLOCK_OFFSETS_S:
            out[key] = (float(CAMERA_CLOCK_OFFSETS_S[key]), "CAMERA_CLOCK_OFFSETS_S")
            continue
        sub = [r for r in recs if (r["day"], r["camera"]) == key and r["time_source"] == "file name"]
        if not AUTO_HOUR_OFFSET or not sub:
            out[key] = (0.0, "none")
            continue

        def score(h):
            n = 0
            for r in sub:
                nb = _nearest(r["name_time"] + pd.Timedelta(hours=h), tests, r["day"])
                n += nb is not None and abs(nb[1]) <= VIDEO_MATCH_TOL_S
            return n
        sc = {h: score(h) for h in range(-12, 13)}
        best = max(sc, key=lambda h: (sc[h], -abs(h)))
        if best != 0 and sc[best] > sc[0]:
            out[key] = (best * 3600.0, f"auto ({sc[best]} video(s) matched at {best:+d} h, {sc[0]} at 0 h)")
            if verbose:
                print(f"!!! [videos] {key[0]} {key[1]}: camera clock looks {best:+d} h off ({sc[best]} matches vs {sc[0]} at 0 h): "
                      "APPLIED. Put it in CAMERA_CLOCK_OFFSETS_S to make it explicit (or {..: 0} to refuse it)")
        else:
            out[key] = (0.0, "none")
    return out


def match(recs, tests, offsets):
    by_key = {(T["date"], T["time"]): T for T in tests}
    for r in recs:
        off, src = offsets.get((r["day"], r["camera"]), (0.0, "none"))
        r["clock_offset_s"], r["clock_offset_source"] = off, src
        r["start"] = r["name_time"] + pd.Timedelta(seconds=off)
        nb = _nearest(r["start"], tests, r["day"])
        r["test"], r["gap_s"] = None, None
        if nb is not None:
            r["nearest_test"], r["gap_s"] = f"{nb[0]['date']} {nb[0]['time']}", round(nb[1], 1)
            if abs(nb[1]) <= VIDEO_MATCH_TOL_S:
                r["test"] = nb[0]
        if r["in_test_folder"]:
            T = by_key.get((r["day"], r["in_test_folder"]))
            if T is not None and r["test"] is not T:
                g = (r["start"] - T["start"]).total_seconds()
                r["notes"].append(f"stored in the test folder {r['in_test_folder']} but its time says "
                                  f"{r.get('nearest_test')} ({r['gap_s']:+.0f} s): test folder kept (gap {g:+.0f} s)")
                r["test"], r["gap_s"] = T, round(g, 1)
    return recs


# ============================================================================ 6. motion analysis and consistency checks
def _to_gray8(im):
    cv2 = _cv2()
    if im is None:
        return None
    if im.ndim == 3:
        im = cv2.cvtColor(im, cv2.COLOR_BGR2GRAY if im.shape[2] == 3 else cv2.COLOR_BGRA2GRAY)
    if im.dtype != np.uint8:
        im = cv2.convertScaleAbs(im, alpha=255.0 / max(1.0, float(im.max())))
    return im


def _frames(r):
    """Generator of gray uint8 full frames + the analysis sampling rate."""
    cv2 = _cv2()
    if r["kind"] == "video file":
        cap = cv2.VideoCapture(str(r["path"]))
        fps = r["fps"] or 30.0
        step = max(1, int(round(fps / MOTION_MAX_FPS)))

        def gen():
            i = 0
            while cap.grab():
                if i % step == 0:
                    ok, fr = cap.retrieve()
                    if ok:
                        yield _to_gray8(fr)
                i += 1
            cap.release()
        return gen(), fps / step
    fps = r["fps"] or 30.0
    return (_to_gray8(cv2.imread(str(f), cv2.IMREAD_UNCHANGED)) for f in r["files"]), fps


def motion_signals(r):
    """dict(fs, pc1, energy, jitter_px) of one video, cached in VIDEO_CACHE_FOLDER."""
    cv2 = _cv2()
    cache = Path(VIDEO_CACHE_FOLDER) / f"motion_{hashlib.md5(repr(r['sig']).encode()).hexdigest()}.npz"
    if cache.is_file():
        z = np.load(cache)
        return dict(fs=float(z["fs"]), pc1=z["pc1"], energy=z["energy"], jitter_px=float(z["jitter_px"]))
    gen, fs = _frames(r)
    small, energy, fix = [], [], []
    k_fix = max(1, int(round(fs * FIXED_SAMPLE_S)))
    prev = None
    for i, fr in enumerate(gen):
        if fr is None:
            continue
        h, w = fr.shape
        s = cv2.resize(fr, (MOTION_WIDTH_PX, max(2, int(round(h * MOTION_WIDTH_PX / w)))), interpolation=cv2.INTER_AREA)
        small.append(s.ravel())
        energy.append(0.0 if prev is None else float(cv2.absdiff(s, prev).mean()))
        prev = s
        if i % k_fix == 0:
            fix.append(cv2.resize(fr, (FIXED_WIDTH_PX, max(2, int(round(h * FIXED_WIDTH_PX / w)))),
                                  interpolation=cv2.INTER_AREA).astype(np.float32))
    if len(small) < 8:
        raise ValueError(f"only {len(small)} frame(s) could be read")
    X = np.asarray(small, np.uint8)
    std = np.concatenate([X[:, j:j + 2000].astype(np.float32).std(0) for j in range(0, X.shape[1], 2000)])
    idx = np.argsort(std)[-min(N_TOP_PIXELS, X.shape[1]):]
    Y = X[:, idx].astype(np.float64)
    Y -= Y.mean(0)
    tt = np.arange(len(Y))[:, None]
    Y -= tt * (np.sum((tt - tt.mean()) * Y, 0) / np.sum((tt - tt.mean()) ** 2))   # remove slow linear drifts
    u, sv, _ = np.linalg.svd(Y, full_matrices=False)
    pc1 = u[:, 0] * sv[0]
    jit = np.nan
    if len(fix) >= 3:                                   # image shift of the STATIC part (blade = most variable pixels, masked)
        F = np.asarray(fix, np.uint8)
        sd = F.astype(np.float32).std(0)
        moving = cv2.dilate((sd > np.percentile(sd, 100 - FIXED_MASK_PCT)).astype(np.uint8), np.ones((9, 9), np.uint8))
        pts = cv2.goodFeaturesToTrack(F[0], 300, 0.01, 5, mask=((1 - moving) * 255).astype(np.uint8))
        if pts is not None and len(pts) >= 10:       # median displacement of static feature points vs the first frame
            sh = []
            for f in F[1:]:
                nxt, st, _ = cv2.calcOpticalFlowPyrLK(F[0], f, pts, None, winSize=(21, 21), maxLevel=3)
                ok = st.ravel() == 1
                if ok.sum() >= 5:
                    sh.append(np.median((nxt - pts).reshape(-1, 2)[ok], 0))
            if len(sh) >= 2:
                sh = np.asarray(sh)
                jit = float(np.percentile(np.hypot(*(sh - np.median(sh, 0)).T), 95))
    out = dict(fs=fs, pc1=pc1.astype(np.float32), energy=np.asarray(energy, np.float32), jitter_px=jit)
    cache.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(cache, **out)
    return out


def _psd(x, fs, seg_s=20.0):
    """Welch PSD with numpy (Hann, 50 % overlap) -> (f, P)."""
    x = np.asarray(x, float) - np.mean(x)
    n = int(min(len(x), max(16, seg_s * fs)))
    w = np.hanning(n)
    segs = [x[i:i + n] for i in range(0, len(x) - n + 1, max(1, n // 2))] or [x[:n]]
    P = np.mean([np.abs(np.fft.rfft((s - s.mean()) * w)) ** 2 for s in segs], 0)
    return np.fft.rfftfreq(n, 1 / fs), P, n / fs


def _alias(f, fs):
    return abs(f - fs * round(f / fs))


def _smooth(x, n):
    n = max(1, int(n))
    return np.convolve(x, np.ones(n) / n, mode="same") if n > 1 else np.asarray(x, float)


def _spearman(x, y):
    rx, ry = np.argsort(np.argsort(x)), np.argsort(np.argsort(y))
    return float(np.corrcoef(rx, ry)[0, 1]) if np.std(rx) and np.std(ry) else 0.0


def check_frequency(sig, cands, key="pc1"):
    """cands = [(label, f_expected)] -> (verdict, measured f, text), on the signal sig[key] (pc1 or energy)."""
    fs = sig["fs"]
    f, P, seg = _psd(sig[key], fs, seg_s=max(20.0, 4.0 / max(FREQ_MIN_HZ, min(c for _, c in cands))))
    band = (f >= FREQ_MIN_HZ) & (f < 0.98 * fs / 2)
    if band.sum() < 3:
        return "inconclusive", None, "video too short for a spectrum"
    med = float(np.median(P[band])) or 1e-30
    ipk = np.flatnonzero(band)[np.argmax(P[band])]
    fpk, snr_pk = float(f[ipk]), float(P[ipk] / med)
    best = None
    for lab, fe in cands:
        fa = _alias(fe, fs)
        tol = max(FREQ_TOL_REL * fe, FREQ_TOL_ABS, 1.5 / seg)
        win = band & (np.abs(f - fa) <= tol)
        snr = float(P[win].max() / med) if win.any() else 0.0
        hit = abs(fpk - fa) <= tol
        if best is None or (hit, snr) > (best[0], best[1]):
            best = (hit, snr, lab, fe, fa)
    hit, snr, lab, fe, fa = best
    al = "" if abs(fa - fe) < 1e-6 else f" (aliased to {fa:.3g} Hz by {fs:g} fps)"
    if snr_pk < PEAK_SNR_MIN:
        return "inconclusive", fpk, f"no clear periodic motion (best peak {fpk:.3g} Hz, snr {snr_pk:.0f})"
    if hit:
        return "ok", fpk, f"main peak {fpk:.3g} Hz = {lab} {fe:.3g} Hz{al}"
    for k in (2, 3):                                   # image intensity is not linear in the blade angle: harmonics
        if abs(fpk - _alias(k * fe, fs)) <= max(FREQ_TOL_REL * k * fe, FREQ_TOL_ABS, 1.5 / seg):
            return "ok", fpk, f"main peak {fpk:.3g} Hz = {k} x {lab} {fe:.3g} Hz (harmonic){al}"
    if snr >= SECONDARY_PEAK_FRAC * snr_pk:
        return "ok", fpk, f"{lab} {fe:.3g} Hz{al} present ({100 * snr / snr_pk:.0f} % of the main peak at {fpk:.3g} Hz)"
    return "MISMATCH", fpk, f"main peak {fpk:.3g} Hz (snr {snr_pk:.0f}), expected {lab} {fe:.3g} Hz{al} not seen"


def check_trend(x, fs, direction, what):
    """Amplitude x(t) must increase ('up'), decrease ('down') or peak in the middle ('updown')."""
    if direction not in ("up", "down", "updown") or len(x) < 10:
        return None
    xs = _smooth(x, fs * TREND_SMOOTH_S)
    if direction == "updown":
        k = int(np.argmax(xs)) / len(xs)
        ok = 0.2 <= k <= 0.8
        return ("ok" if ok else "MISMATCH"), f"{what}: maximum at {100 * k:.0f} % of the video (direction updown)"
    rho = _spearman(np.arange(len(xs)), xs)
    want = 1 if direction == "up" else -1
    if abs(rho) < TREND_RHO_MIN:
        return "inconclusive", f"{what}: no clear trend (rho {rho:+.2f}, expected {direction})"
    return ("ok" if np.sign(rho) == want else "MISMATCH"), f"{what} vs time rho {rho:+.2f} (expected {direction})"


def check_profile(sig, r, T, profile_fn, onset_fn):
    """Cross-correlate the motion energy with the commanded |speed| -> (r, video time of the first command, prior) or None."""
    e = T["e"]
    if e is None or profile_fn is None:
        return None
    try:
        prof = profile_fn(e, t_min=-1e7)
    except TypeError:
        prof = profile_fn(e)
    except Exception:
        return None
    if prof is None or len(prof[0]) < 2:
        return None
    on = (onset_fn(e) if onset_fn else None) or 0.0
    t0 = pd.Timestamp(e.log_start) if getattr(e, "log_start", None) is not None and pd.notna(e.log_start) else T["start"]
    L0 = (t0 - r["start"]).total_seconds() + on                    # predicted video time of the first command
    fs = sig["fs"]
    tv = np.arange(len(sig["energy"])) / fs
    ev = _smooth(sig["energy"], fs * PROFILE_SMOOTH_S)
    tp, yp = np.asarray(prof[0], float), np.abs(np.asarray(prof[1], float))
    o = np.argsort(tp, kind="stable")
    tp, yp = tp[o], yp[o]
    g = np.arange(tp[0], tp[-1], 1 / fs)
    pg = _smooth(np.interp(g, tp, yp), fs * PROFILE_SMOOTH_S)
    best = None
    need = max(PROFILE_MIN_OVERLAP_S, PROFILE_MIN_OVERLAP_FRAC * min(tv[-1], g[-1] - g[0]))
    for L in np.arange(L0 - PROFILE_LAG_SEARCH_S, L0 + PROFILE_LAG_SEARCH_S + 1e-9, 0.2):
        m = (tv - L >= g[0]) & (tv - L <= g[-1])       # video samples where the test is running at this lag
        if m.sum() < need * fs:                         # too little overlap: a few seconds at an edge correlate by chance
            continue
        p = np.interp(tv[m] - L, g, pg)
        if np.std(p) == 0 or np.std(ev[m]) == 0:
            continue
        c = float(np.corrcoef(ev[m], p)[0, 1])
        if best is None or c > best[0]:
            best = (c, float(L))
    return None if best is None else dict(r=best[0], lag_s=best[1], prior_s=L0)


def analyse(r, profile_fn=None, onset_fn=None):
    """Consistency of one matched video with its test. Fills r['consistency'], r['details'], r['expected_f'], ..."""
    r.update(consistency="not checked", details=[], expected_f=None, measured_f=None, fixed_est=None, jitter_px=None,
             profile=None)
    try:
        sig = motion_signals(r)
    except Exception as exc:
        r["details"].append(f"video not readable for the motion check ({type(exc).__name__}: {exc})")
        return r
    j = sig["jitter_px"]
    if np.isfinite(j):
        r["jitter_px"] = round(j, 2)
        r["fixed_est"] = "yes" if j <= FIXED_JITTER_PX else "no"
    T = r.get("test")
    e = T["e"] if T else None
    if e is None:
        r["details"].append("no test (or no input description) to compare with")
        return r
    verdicts = []
    tt = e.test_type
    cands = []
    if tt in ("sine", "sweep", "sweep_stepped") and e.freq_hz:
        cands = [("forcing f", float(e.freq_hz))]
    elif tt == "hold" and e.hold_rpm:
        fr = abs(float(e.hold_rpm)) / 60.0
        cands = [(f"{k} x rotation f", k * fr) for k in HOLD_HARMONICS]
    if cands:
        tries = [("blade motion", "pc1", cands)]
        if tt in ("sine", "sweep", "sweep_stepped"):      # large amplitude: the image follows |speed|, which oscillates at 2 f
            tries.append(("motion energy", "energy", [("2 x forcing f", 2 * c) for _, c in cands]))
        rank = {"ok": 0, "inconclusive": 1, "MISMATCH": 2}
        res = sorted(((check_frequency(sig, cs, key), lab) for lab, key, cs in tries), key=lambda x: rank[x[0][0]])
        (v, fm, txt), lab = res[0]
        r["expected_f"] = "; ".join(f"{c:.3g}" for _, c in cands)
        r["measured_f"] = None if fm is None else round(fm, 3)
        verdicts.append(v)
        r["details"].append(f"{lab}: {txt}" + ("" if v != "ok" or len(res) < 2 else f" (other signal: {res[1][0][0]})"))
    if tt in ("sweep", "sweep_stepped"):
        fs, f0 = sig["fs"], float(e.freq_hz or 1.0)
        n = max(2, int(fs * max(2.0 / f0, 1.0)))
        env = np.sqrt(_smooth(sig["pc1"].astype(float) ** 2, n))
        res = check_trend(env, fs, e.direction, "oscillation amplitude")
        if res:
            verdicts.append(res[0])
            r["details"].append(res[1])
    elif tt in ("ramp", "steps"):
        res = check_trend(sig["energy"], sig["fs"], e.direction, "motion energy")
        if res:
            verdicts.append(res[0])
            r["details"].append(res[1])
    if r["fixed_est"] == "no" and "MISMATCH" in verdicts:   # camera motion dominates the image: not a reliable verdict
        verdicts = ["inconclusive" if v == "MISMATCH" else v for v in verdicts]
        r["details"].append(f"hand-held camera (image jitter {r['jitter_px']} px): frequency / trend mismatch NOT trusted")
    pr = check_profile(sig, r, T, profile_fn, onset_fn)
    if pr is not None:
        edge = abs(pr["lag_s"] - pr["prior_s"]) >= PROFILE_LAG_SEARCH_S - 1.0
        if edge:                                          # best lag at the end of the search range: no real alignment
            r["details"].append(f"motion vs commanded |speed|: no alignment found (best lag at the edge of the search, "
                                f"r = {pr['r']:.2f}): not used")
        else:
            r["profile"] = pr
            verdicts.append("ok" if pr["r"] >= PROFILE_R_MIN else "inconclusive")
            r["details"].append(f"motion vs commanded |speed|: r = {pr['r']:.2f}, first command at {pr['lag_s']:.1f} s in the video "
                                f"(clocks predict {pr['prior_s']:.1f} s)")
    if not verdicts:
        r["details"].append(f"test type '{tt}': nothing to compare")
        return r
    r["consistency"] = "MISMATCH" if "MISMATCH" in verdicts else "ok" if "ok" in verdicts else "inconclusive"
    return r


# ============================================================================ 7. the excel log
def _norm_rel(p):
    """Path written in the log -> path under ROOT_FOLDER (the part after 'Phonefleet_data'), or the path itself."""
    s = str(p).strip().strip('"')
    parts = re.split(r"[\\/]+", s)
    low = [x.lower() for x in parts]
    key = Path(ROOT_FOLDER).name.lower()
    if key in low:
        return Path(ROOT_FOLDER).joinpath(*parts[low.index(key) + 1:])
    return Path(s)


def _day_of(v, valid_days):
    """Cell of the 'day' column -> ('YYYY-MM-DD', corrected?) ; Excel often read 03/11 as March 11 -> swapped back."""
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return None, False
    if isinstance(v, datetime):
        d = v.strftime("%Y-%m-%d")
        sw = f"{v.year:04d}-{v.day:02d}-{v.month:02d}" if v.day <= 12 else None
        months = {x[:7] for x in valid_days}
        if sw and d not in valid_days and (sw in valid_days or (d[:7] not in months and sw[:7] in months)):
            return sw, True
        return d, False
    s = str(v).strip()
    for fmt in ("%d/%m/%Y", "%d-%m-%Y", "%Y-%m-%d", "%d/%m/%y", "%d.%m.%Y"):
        try:
            return datetime.strptime(s, fmt).strftime("%Y-%m-%d"), False
        except ValueError:
            continue
    return None, False


def _time_of(v):
    """Cell of the 'time' column -> 'HH-MM-SS' (test folder name), 'REF DISTANCE'-like text, or None."""
    if v is None:
        return None
    if isinstance(v, datetime):
        v = v.time()
    if isinstance(v, dtime):
        return v.strftime("%H-%M-%S")
    if isinstance(v, (int, float)) and 0 <= v < 1:
        s = int(round(v * 86400))
        return f"{s // 3600:02d}-{s % 3600 // 60:02d}-{s % 60:02d}"
    m = re.match(r"^\s*(\d{1,2})[:h-](\d{2})[:-](\d{2})\s*$", str(v))
    return f"{int(m[1]):02d}-{m[2]}-{m[3]}" if m else str(v).strip()


def _yes(v):
    return str(v or "").strip().lower() in ("yes", "y", "oui", "1", "true")


def read_log_rows(ws, valid_days):
    hdr = {str(c.value).strip().lower(): c.column for c in ws[1] if c.value is not None}
    missing = [c for c in USER_COLS if c not in hdr]
    if missing:
        raise ValueError(f"{VIDEO_LOG.name}: columns {missing} not found in the first row (found {list(hdr)})")
    rows = []
    for i in range(2, ws.max_row + 1):
        vals = {c: ws.cell(i, hdr[c]).value for c in USER_COLS}
        if all(v is None for v in vals.values()):
            continue
        day, fixed_day = _day_of(vals["day"], valid_days)
        t = _time_of(vals["time"])
        calib = (t is not None and not TIME_DIR_RE.match(t)) or _yes(vals["calibration"])
        rows.append(dict(row=i, vals=vals, day=day, day_corrected=fixed_day, time=t,
                         is_test_time=bool(t and TIME_DIR_RE.match(t)), calib=calib,
                         ref_distance=bool(t and "ref" in t.lower() and "dist" in t.lower()),
                         camera=_cam_key(vals["camera"]) or None,
                         path=_norm_rel(vals["cam file or folder"]) if vals["cam file or folder"] else None))
    return hdr, rows


def _recs_at(path, recs):
    """Records whose file is `path`, or lying in the folder `path` (any depth)."""
    p = str(path).lower().rstrip("\\/")
    out = []
    for r in recs:
        f = [str(x).lower() for x in r["files"]]
        if p in f or str(r["path"]).lower() == p or str(r["folder"]).lower().startswith(p):
            out.append(r)
    return out


def assign_rows(rows, recs_all, dropped):
    """Link each log row to a video record and write the disagreements in row['checks']."""
    for i, rw in enumerate(rows):
        rw["checks"], rw["rec"] = [], None
        if rw["day_corrected"]:
            rw["checks"].append(f"day cell read by Excel as {rw['vals']['day']:%Y-%m-%d} (day/month swapped): corrected to {rw['day']}")
        if rw["day"] is None:
            rw["checks"].append(f"day '{rw['vals']['day']}' not readable")
        for j in range(i):
            if (rows[j]["day"], rows[j]["time"], str(rows[j]["path"])) == (rw["day"], rw["time"], str(rw["path"])):
                rw["checks"].append(f"DUPLICATE of row {rows[j]['row']} (same day, time and file)")
                rw["duplicate_row"] = True
    dup_paths = {str(x["path"]).lower(): x for x in dropped}
    claimed = set()
    for rw in rows:
        if rw.get("duplicate_row"):
            continue
        cand = []
        if rw["path"] is not None:
            cand = _recs_at(rw["path"], recs_all)
            if not cand:
                d = dup_paths.get(str(rw["path"]).lower())
                if d is not None:
                    cand = [d["duplicate_of"]]
                    rw["checks"].append(f"this file is an exact copy of {d['duplicate_of']['path']}: that copy is used")
                elif not rw["path"].exists():
                    rw["checks"].append(f"NOT FOUND: {rw['path']} does not exist")
                else:
                    rw["checks"].append(f"no video / image sequence found at {rw['path']}")
        else:
            cand = [r for r in recs_all if r.get("test") is not None and (r["test"]["date"], r["test"]["time"]) == (rw["day"], rw["time"])]
            if rw["camera"]:
                cand = [r for r in cand if r["camera"] == rw["camera"]] or cand
        cand = [r for r in cand if r["id"] not in claimed] or cand
        if rw["is_test_time"] and len(cand) > 1:
            same = [r for r in cand if r.get("test") is not None and (r["test"]["date"], r["test"]["time"]) == (rw["day"], rw["time"])]
            cand = same or sorted(cand, key=lambda r: abs((r["start"] - pd.Timestamp(f"{rw['day']} {rw['time'].replace('-', ':')}")).total_seconds()))
        if not cand:
            if rw["path"] is None:
                rw["checks"].append(f"no video of camera '{rw['camera'] or '?'}' within {VIDEO_MATCH_TOL_S:g} s of this test")
            continue
        r = cand[0]
        rw["rec"] = r
        claimed.add(r["id"])
        # ---- agreement checks
        if rw["is_test_time"]:
            T = r.get("test")
            if T is None:
                rw["checks"].append(f"DISAGREE: video starts {r['start']:%H:%M:%S} (corrected), nearest test {r.get('nearest_test')} "
                                    f"at {r['gap_s']:+.0f} s, beyond VIDEO_MATCH_TOL_S = {VIDEO_MATCH_TOL_S:g} s")
            elif (T["date"], T["time"]) != (rw["day"], rw["time"]):
                rw["checks"].append(f"DISAGREE: the script matches this video to the test {T['date']} {T['time']} "
                                    f"(gap {r['gap_s']:+.0f} s), not {rw['day']} {rw['time']}")
        if rw["camera"] and r["camera"] not in ("unknown", rw["camera"]):
            rw["checks"].append(f"camera: log says {rw['camera']}, file path / name suggests {r['camera']}")
        if r.get("spurious") and not rw["calib"]:
            rw["checks"].append(f"video only {r['duration_s']:.1f} s long (< {MIN_DURATION_S:g} s): spurious? "
                                "(write REF DISTANCE / calibration yes if it is a ruler video)")
        if len(cand) > 1 and rw["path"] is not None:
            rw["checks"].append(f"{len(cand)} videos in this folder: {Path(r['path']).name} used, others get their own row")
    return claimed


def _fmt_test(e):
    if e is None:
        return None
    try:
        return f"{e.test_type}: {e.params_str()}"
    except Exception:
        return e.test_type


def _script_values(r):
    if r is None:
        return {}
    T = r.get("test")
    e = T["e"] if T else None
    pr = r.get("profile") or {}
    return {"video kind": r["kind"], "duration s": None if r.get("duration_s") is None else round(r["duration_s"], 2),
            "n frames": r.get("n_frames"), "fps": r.get("fps"),
            "camera time (file name)": r["name_time"].strftime("%Y-%m-%d %H:%M:%S") + ("" if r["time_source"] == "file name" else " (mtime)"),
            "camera clock offset s": r["clock_offset_s"], "gap to test s": r.get("gap_s"),
            "test type": e.test_type if e is not None else None, "test input": _fmt_test(e),
            "expected f Hz": r.get("expected_f"), "measured f Hz": r.get("measured_f"), "consistency": r.get("consistency"),
            "consistency details": " | ".join(r.get("details", []) + r.get("notes", [])) or None,
            "fixed cam (script)": r.get("fixed_est"), "image jitter px": r.get("jitter_px"),
            "first command in video s": None if not pr else round(pr["lag_s"], 1),
            "profile r": None if not pr else round(pr["r"], 2),
            "duplicates dropped": "; ".join(r.get("duplicates", [])) or None}


def _drift_suggestion(r):
    pr = (r or {}).get("profile") or {}
    return "yes" if (pr.get("r", 0) >= DRIFT_R_MIN and r.get("fixed_est") == "yes") else "no"


def update_log(path, rows_fn, recs, dropped, skipped, stamp):
    """Back up and complete LOG_videos.xlsx (see the docstring). rows_fn(ws) -> (hdr, rows) after assign_rows."""
    from openpyxl import load_workbook
    from openpyxl.styles import PatternFill
    path = Path(path)
    wb = load_workbook(path)
    ws = wb.worksheets[0]
    hdr, rows, claimed = rows_fn(ws)
    yellow, orange = PatternFill("solid", fgColor=FILL_SCRIPT), PatternFill("solid", fgColor=FILL_DISAGREE)
    is_script = lambda c: c.fill is not None and c.fill.fgColor is not None and str(c.fill.fgColor.rgb or "")[-6:].upper() == FILL_SCRIPT
    col = dict(hdr)
    for name in SCRIPT_COLS:
        if name not in col:
            col[name] = max(col.values()) + 1
            ws.cell(1, col[name], name)
    for i in range(2, ws.max_row + 1):                                    # script columns rewritten at each run
        for name in SCRIPT_COLS:
            ws.cell(i, col[name]).value = None
            ws.cell(i, col[name]).fill = PatternFill()

    def put(i, name, value, script=True, force=False):
        c = ws.cell(i, col[name])
        if c.value in (None, "") or is_script(c) or force:
            c.value = value
            if script:
                c.fill = yellow
            return True
        return False

    for rw in rows:
        i, r = rw["row"], rw["rec"]
        if rw["day_corrected"]:
            c = ws.cell(i, col["day"])
            c.value, c.number_format = datetime.strptime(rw["day"], "%Y-%m-%d"), "dd/mm/yyyy"
        if r is not None:
            if rw["time"] is None and r.get("test"):
                put(i, "time", dtime(*map(int, r["test"]["time"].split("-"))))
                ws.cell(i, col["time"]).number_format = "hh:mm:ss"
            put(i, "camera", r["camera"])
            put(i, "cam file or folder", str(r["files"][0] if r["kind"] == "video file" else r["folder"]))
            if r.get("fixed_est"):
                put(i, "fixed cam", r["fixed_est"])
                fx = str(ws.cell(i, col["fixed cam"]).value or "").strip().lower()
                if fx in ("yes", "no") and fx != r["fixed_est"] and not is_script(ws.cell(i, col["fixed cam"])):
                    rw["checks"].append(f"fixed cam: log says {fx}, image jitter {r['jitter_px']} px suggests {r['fixed_est']}")
            put(i, "calibration", "yes" if rw["ref_distance"] else "no")
            put(i, "use for drift estimation", _drift_suggestion(r))
            for k, v in _script_values(r).items():
                ws.cell(i, col[k]).value = v
            if r.get("consistency") == "MISMATCH":
                rw["checks"].append("motion of the video does NOT match the test input (see consistency details)")
        else:
            put(i, "calibration", "yes" if rw["ref_distance"] else ws.cell(i, col["calibration"]).value or "no")
            put(i, "use for drift estimation", "no")
        ws.cell(i, col["script check"]).value = " | ".join(rw["checks"]) or "OK"
        ws.cell(i, col["script run"]).value = stamp
        bad = any(k in " ".join(rw["checks"]) for k in ("DISAGREE", "NOT FOUND", "DUPLICATE", "does NOT match", "no video",
                                                       "camera:", "fixed cam:", "spurious"))
        ws.cell(i, col["script check"]).fill = orange if bad else PatternFill()
    # ---- new rows: videos not in the log
    new = [r for r in recs if r["id"] not in claimed and not r.get("spurious")]
    new.sort(key=lambda r: (r["day"], r["start"]))
    nxt = max([rw["row"] for rw in rows] + [1]) + 1
    for r in new:
        T = r.get("test")
        day = T["date"] if T else r["day"]
        c = ws.cell(nxt, col["day"], datetime.strptime(day, "%Y-%m-%d"))
        c.number_format, c.fill = "dd/mm/yyyy", yellow
        if T:
            c = ws.cell(nxt, col["time"], dtime(*map(int, T["time"].split("-"))))
            c.number_format, c.fill = "hh:mm:ss", yellow
        for name, v in (("camera", r["camera"]), ("fixed cam", r.get("fixed_est")), ("calibration", "no"),
                        ("use for drift estimation", _drift_suggestion(r)),
                        ("cam file or folder", str(r["files"][0] if r["kind"] == "video file" else r["folder"]))):
            c = ws.cell(nxt, col[name], v)
            c.fill = yellow
        for k, v in _script_values(r).items():
            ws.cell(nxt, col[k]).value = v
        chk = ["NEW: video not in the log"]
        if T is None:
            chk.append(f"UNMATCHED: nearest test {r.get('nearest_test')} at {r.get('gap_s')} s (> {VIDEO_MATCH_TOL_S:g} s): "
                       "is it a test? calibration? (fill time by hand)")
        if r.get("consistency") == "MISMATCH":
            chk.append("motion of the video does NOT match the test input")
        ws.cell(nxt, col["script check"], " | ".join(chk)).fill = orange if T is None or "does NOT" in chk[-1] else yellow
        ws.cell(nxt, col["script run"], stamp)
        nxt += 1
    # ---- rejected sheet
    if "rejected_by_script" in wb.sheetnames:
        del wb["rejected_by_script"]
    wr = wb.create_sheet("rejected_by_script")
    wr.append(["day", "reason", "file or folder", "duration s", "n frames", "camera time (file name)", "nearest test", "gap s", "script run"])
    for r in [x for x in recs if x.get("spurious") and x["id"] not in claimed]:
        wr.append([r["day"], f"spurious: {r['duration_s']:.2f} s < {MIN_DURATION_S:g} s", str(r["path"]), round(r["duration_s"], 2),
                   r["n_frames"], f"{r['name_time']:%Y-%m-%d %H:%M:%S}", r.get("nearest_test"), r.get("gap_s"), stamp])
    for r in dropped:
        wr.append([r["day"], f"exact copy of {r['duplicate_of']['path']}", str(r["path"]), r.get("duration_s"), r.get("n_frames"),
                   f"{r['name_time']:%Y-%m-%d %H:%M:%S}", None, None, stamp])
    for s in skipped:
        wr.append([s["day"], s["reason"], str(s["path"]), None, None, None, None, None, stamp])
    for c, w in zip("ABCDEFGHI", (12, 45, 110, 10, 9, 20, 22, 8, 16)):
        wr.column_dimensions[c].width = w
    # ---- save (backup first; if the file is open in Excel, save next to it)
    bak = path.with_name(f"{path.stem}_backup_{stamp}{path.suffix}")
    shutil.copyfile(path, bak)
    try:
        wb.save(path)
        out = path
    except PermissionError:
        out = path.with_name(f"{path.stem}_{stamp}{path.suffix}")
        wb.save(out)
        print(f"!!! {path.name} is open (in Excel?): saved as {out.name} instead")
    print(f"[videos] log completed: {out}  (backup of the previous version: {bak.name}); "
          f"{len(rows)} row(s) checked, {len(new)} new row(s), "
          f"{sum(1 for rw in rows if any('DISAGREE' in c or 'NOT FOUND' in c for c in rw['checks']))} disagreement(s)")
    return out, rows, new


# ============================================================================ main
def run(E=None, profile_fn=None, onset_fn=None, root=None, log_path=None, write=True, verbose=True):
    """Scan, probe, dedupe, match, check and complete the log. E = the loader's ExperimentSet (None: test folder names only).
    profile_fn / onset_fn = the loader's load_input_profile / test_onset_s (commanded speed, for the profile correlation).
    Returns a DataFrame (one row per video found) and saves it as video_matching_<date-time>.csv in VIDEO_CACHE_FOLDER."""
    from openpyxl import load_workbook
    root = Path(root or ROOT_FOLDER)
    log_path = Path(log_path or VIDEO_LOG)
    stamp = f"{datetime.now():%Y%m%d-%H%M%S}"
    tests = tests_from_expedition(E) if E is not None else tests_from_folders(root)
    if E is None and verbose:
        print("[videos] no expedition loaded: matching by time from the test folder names only, no motion check vs the inputs")
    valid_days = {p.name for p in root.iterdir() if p.is_dir() and DATE_RE.match(p.name)}
    recs, skipped = scan_videos(root, verbose)
    for r in recs:
        try:
            probe(r, root)
        except Exception as exc:
            r.update(fps=None, n_frames=None, duration_s=None, sig=("unreadable", str(r["path"])))
            r["notes"].append(f"probe failed ({type(exc).__name__}: {exc})")
    # calibration rows of the log: their short videos are kept
    log_rows = []
    if log_path.is_file():
        _, log_rows = read_log_rows(load_workbook(log_path).worksheets[0], valid_days)
    elif verbose:
        print(f"!!! {log_path} not found: nothing to check against, a new log is not written")
    calib_paths = [rw["path"] for rw in log_rows if rw["calib"] and rw["path"] is not None]
    prefer = {str(rw["path"]).lower() for rw in log_rows if rw["path"] is not None}
    recs, dropped = dedupe(recs, prefer)
    for r in recs:
        r["calibration"] = any(r in _recs_at(p, recs) for p in calib_paths)
        r["spurious"] = bool(r.get("duration_s") is not None and r["duration_s"] < MIN_DURATION_S and not r["calibration"])
    offsets = camera_offsets(recs, tests, verbose)
    match(recs, tests, offsets)
    if ANALYSE_MOTION:
        todo = [r for r in recs if not r["spurious"] and not r["calibration"]]
        for k, r in enumerate(todo, 1):
            if verbose:
                print(f"  [videos] motion {k}/{len(todo)}: {r['day']} {Path(r['path']).name} "
                      f"({r.get('duration_s') or 0:.0f} s) -> test {r['test']['time'] if r.get('test') else '-'}", flush=True)
            analyse(r, profile_fn, onset_fn)
    df = pd.DataFrame([dict(day=r["day"], camera=r["camera"], kind=r["kind"], path=str(r["path"]),
                            test=None if not r.get("test") else f"{r['test']['date']} {r['test']['time']}",
                            nearest_test=r.get("nearest_test"), spurious=r.get("spurious"), calibration=r.get("calibration"),
                            clock_offset_source=r.get("clock_offset_source"), **_script_values(r)) for r in recs])
    Path(VIDEO_CACHE_FOLDER).mkdir(parents=True, exist_ok=True)
    csv_path = Path(VIDEO_CACHE_FOLDER) / f"video_matching_{stamp}.csv"
    df.to_csv(csv_path, index=False, encoding="utf-8-sig")
    if verbose:
        print(f"[videos] {len(recs)} video(s) kept ({sum(bool(r.get('test')) for r in recs)} matched to a test, "
              f"{sum(bool(r.get('spurious')) for r in recs)} spurious < {MIN_DURATION_S:g} s), {len(dropped)} duplicate(s) dropped; "
              f"consistency: " + ", ".join(f"{k} {v}" for k, v in df["consistency"].value_counts(dropna=False).items()))
        print(f"[videos] table: {csv_path}")
        for key, (off, src) in offsets.items():
            if off:
                print(f"  camera clock offset {key[0]} {key[1]}: {off / 3600:+.2f} h [{src}]")
    if write and log_path.is_file():
        def rows_fn(ws):
            hdr, rows = read_log_rows(ws, valid_days)
            claimed = assign_rows(rows, recs, dropped)
            return hdr, rows, claimed
        update_log(log_path, rows_fn, recs, dropped, skipped, stamp)
    return df


def load_expedition_pickle(pkl=None, loader_file=None):
    """Standalone: rebuild the loader classes (file read down to the RUN CELLS marker) and load the saved expedition.
    -> (E, loader module)."""
    import pickle
    import types
    loader_file = Path(loader_file or LOADER_FILE)
    src = loader_file.read_text(encoding="utf-8")
    mod = types.ModuleType("cascades26_loader")
    mod.__file__ = str(loader_file)
    sys.modules["cascades26_loader"] = mod
    sys.path.insert(0, str(loader_file.parent))
    head = re.split(r"(?m)^" + re.escape(RUN_CELLS_MARKER), src)[0]   # the line STARTING with the marker
    exec(compile(head, str(loader_file), "exec"), mod.__dict__)
    with open(pkl or EXPEDITION_PKL, "rb") as fh:
        payload = pickle.load(fh)
    return payload["E"], mod


# %% ===== RUN (standalone): reads expedition_latest.pkl, matches the videos, completes LOG_videos.xlsx =====
if __name__ == "__main__":
    try:
        E, L = load_expedition_pickle()
        VIDEO_TABLE = run(E, profile_fn=L.load_input_profile, onset_fn=L.test_onset_s)
    except FileNotFoundError as exc:
        print(f"!!! {exc}: matching from the folder names only")
        VIDEO_TABLE = run(None)