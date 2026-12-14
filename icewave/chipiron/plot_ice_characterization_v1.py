"""
plot_ice_characterization_v1.py  -  grain size and frazil sampling height vs station, from the per-station
summaries written by ice_characterization_v1.py (ice_characterization_summary_<station>.csv).

Figure 1: grain size vs station, two subplots (flocs analysis | crystals analysis).
Figure 2: frazil sampling height vs station.

One point per sample (= team) and station, exactly above its station tick (samples of one station are
vertically aligned).
Colour = sample (team). Marker = used by Chipiron (filled star) / not used (open circle) / unknown (open triangle).
Error bars = the 'Uncertainty' column of the summary (photo scatter + measurement uncertainty, see
ice_characterization_v15.py). Photos averaged per sample: the number is written next to the point if > 1.

Run in Spyder (any backend). Figures are saved in FIG_DIR, in every format of FIG_FORMATS, if SAVE_FIGS.
"""
from pathlib import Path
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# ============================ settings ============================
ICE_CHARAC_ROOT = Path(r"C:\Users\Gulliver\Desktop\matilde\CASCADES26\git_clone_turbotice_icewave\icewave\icewave"
                       r"\chipiron\Ice_characterization_TAKUVIK\ice_characterization_all")
STATIONS = None                  # None = every station folder with a summary; or e.g. ["101", "102", "400"]

# parameter plotted for each grain analysis (any 'Parameter' of the summary csv)
#   grain_d_eq_median, grain_d_eq_mean, grain_d_eq_area_weighted_mean, grain_major_axis_mean, ...
#   crystals only: crystal_mean_intercept (less sensitive to the min-radius setting, see v15 notes)
GRAIN_PARAMS = {"flocs": "grain_d_eq_median", "crystals": "grain_d_eq_median"}
POOLED = False                   # True: use the pooled_ rows (all objects of all photos together)
                                 # False: photo-averaged rows (error bar includes the photo-to-photo scatter)
HEIGHT_PARAM = "frazil_height"
SHOW_N_PHOTOS = True
LOG_Y_GRAIN = False

SAVE_FIGS = True              # False: only show the figures
FIG_DIR = ICE_CHARAC_ROOT / "figures"   # any folder, e.g. Path(r"C:\Users\Gulliver\Desktop\matilde\figures_png")
FIG_FORMATS = ("png", "pdf")
FIG_DPI = 200                    # png resolution (pdf is vector)
# ==================================================================

USED_STYLE = {"yes": dict(marker="*", ms=13, filled=True, label="used by Chipiron"),
              "no": dict(marker="o", ms=7, filled=False, label="not used"),
              "unknown": dict(marker="^", ms=7, filled=False, label="unknown (not in log)")}


def station_key(s):
    m = re.match(r"(\d+)", str(s))
    return (0, int(m.group(1)), str(s)) if m else (1, 0, str(s))


def load_summaries(root=ICE_CHARAC_ROOT, stations=STATIONS):
    frames = []
    for p in sorted(root.glob("*/ice_characterization_summary_*.csv")):
        if stations is not None and p.parent.name not in [str(s) for s in stations]:
            continue
        d = pd.read_csv(p, dtype={"Station": str})
        frames.append(d)
    if not frames:
        raise FileNotFoundError(f"no ice_characterization_summary_*.csv under {root}")
    d = pd.concat(frames, ignore_index=True)
    d["Station"] = d["Station"].astype(str)
    d["Used_in_Chipiron"] = d["Used_in_Chipiron"].fillna("unknown").astype(str).str.lower()
    d.loc[~d["Used_in_Chipiron"].isin(USED_STYLE), "Used_in_Chipiron"] = "unknown"
    if "Analysis" not in d:   # summaries written before v12
        d["Analysis"] = np.where(d["Kind"] == "vertical", "height", "flocs")
    return d


def select(d, kind, analysis, param, pooled=False):
    name = ("pooled_" + param) if pooled else param
    s = d[(d["Kind"] == kind) & (d["Analysis"] == analysis) & (d["Parameter"] == name)].copy()
    if pooled and s.empty:   # one photo only -> no pooled rows written
        s = d[(d["Kind"] == kind) & (d["Analysis"] == analysis) & (d["Parameter"] == param)].copy()
    return s


def sample_colours(samples):
    cmap = plt.get_cmap("tab10" if len(samples) <= 10 else "tab20")
    return {s: cmap(i % cmap.N) for i, s in enumerate(sorted(samples))}


def plot_vs_station(ax, s, stations, colours, ylabel, title):
    xpos = {st: i for i, st in enumerate(stations)}
    for st, g in s.groupby("Station"):
        for _, r in g.sort_values("Sample").iterrows():
            sty = USED_STYLE[r["Used_in_Chipiron"]]
            c = colours[r["Sample"]]
            x = xpos[st]
            ax.errorbar(x, r["Value"], yerr=r["Uncertainty"] if np.isfinite(r["Uncertainty"]) else None,
                        fmt="none", ecolor=c, elinewidth=1, capsize=3, zorder=2)
            ax.plot(x, r["Value"], linestyle="none", marker=sty["marker"], ms=sty["ms"], mec=c, mew=1.5,
                    mfc=c if sty["filled"] else "white", zorder=3)
            if SHOW_N_PHOTOS and r.get("N_photos", 1) > 1:
                ax.annotate(f"{int(r['N_photos'])}", (x, r["Value"]), xytext=(5, 4), textcoords="offset points",
                            fontsize=7, color=c)
    ax.set_xticks(range(len(stations)))
    ax.set_xticklabels(stations)
    ax.set_xlim(-0.6, len(stations) - 0.4)
    ax.set_xlabel("station")
    ax.set_ylabel(ylabel)
    ax.set_title(title, fontsize=10)
    ax.grid(True, axis="y", alpha=0.4)
    if s.empty:
        ax.text(0.5, 0.5, "no data", transform=ax.transAxes, ha="center", va="center", color="0.5")


def add_legend(fig, samples, colours, used_present, x=0.86):
    h = [plt.Line2D([], [], linestyle="none", marker="s", ms=8, mfc=colours[s], mec=colours[s], label=s)
         for s in sorted(samples)]
    h += [plt.Line2D([], [], linestyle="none", marker=USED_STYLE[u]["marker"], ms=USED_STYLE[u]["ms"] * 0.8,
                     mec="k", mfc="k" if USED_STYLE[u]["filled"] else "white", label=USED_STYLE[u]["label"])
          for u in ("yes", "no", "unknown") if u in used_present]
    fig.legend(handles=h, loc="center left", bbox_to_anchor=(x, 0.5), fontsize=8, frameon=False,
               title="sample (colour) / use (marker)", title_fontsize=8)


def label_of(s, param):
    if s.empty:
        return param
    r = s.iloc[0]
    return f"{param.replace('_', ' ')}  ${r['Notation']}$ [{r['Units']}]"


def main():
    d = load_summaries()
    note = ("pooled objects of all photos" if POOLED else
            "mean over photos; error bar = photo scatter + measurement unc.")

    grain = {a: select(d, "grain", a, p, POOLED) for a, p in GRAIN_PARAMS.items()}
    height = select(d, "vertical", "height", HEIGHT_PARAM)
    used = pd.concat([*grain.values(), height])
    stations = sorted(used["Station"].unique(), key=station_key) if not used.empty else []
    colours = sample_colours(used["Sample"].unique())
    figs = {}

    # figure 1: grain size, flocs | crystals
    fig, axs = plt.subplots(1, 2, figsize=(14, 5.5), sharex=True)
    for ax, (a, s) in zip(axs, grain.items()):
        plot_vs_station(ax, s, stations, colours, label_of(s, GRAIN_PARAMS[a]), f"{a} analysis")
        if LOG_Y_GRAIN:
            ax.set_yscale("log")
    g_all = pd.concat(grain.values())
    add_legend(fig, g_all["Sample"].unique(), colours, set(g_all["Used_in_Chipiron"]))
    fig.suptitle(f"grain size vs station ({note})", fontsize=11)
    fig.subplots_adjust(left=0.06, right=0.85, wspace=0.25, top=0.88)
    figs["grain_size_vs_station"] = fig

    # figure 2: sampling height
    fig, ax = plt.subplots(figsize=(9, 5.5))
    plot_vs_station(ax, height, stations, colours, label_of(height, HEIGHT_PARAM), "frazil sampling height")
    add_legend(fig, height["Sample"].unique(), colours, set(height["Used_in_Chipiron"]), x=0.76)
    fig.subplots_adjust(left=0.09, right=0.74, top=0.9)
    figs["frazil_height_vs_station"] = fig

    if SAVE_FIGS:
        FIG_DIR.mkdir(parents=True, exist_ok=True)
        for name, f in figs.items():
            for fmt in FIG_FORMATS:
                out = FIG_DIR / f"{name}.{fmt}"
                f.savefig(out, dpi=FIG_DPI)
                print(f"saved -> {out}")
    plt.show()
    return d


if __name__ == "__main__":
    summaries = main()