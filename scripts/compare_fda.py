"""Compare axiflow with the FDA nozzle PIV data (throat Re = 500) and plot. Run after cases/fda_nozzle."""
import csv, pathlib, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = pathlib.Path(__file__).resolve().parents[1]
DATA, RES, DOCS = ROOT / "data/fda_nozzle_re500", ROOT / "results", ROOT / "docs"
U_THROAT = 5.20624e-6 / (np.pi * 0.002**2)          # mean throat velocity, m/s
FILES = {"sudden": "PIV_Sudden_Expansion_500_*.txt", "conical": "PIV_conical_diffuser_500_*.txt"}
# File 468 of the conical set lists the stations of the *sudden* orientation (z = -88 ... 60 mm,
# u = 0.19 m/s at z = -48 mm, where this geometry is still the 12 mm inlet pipe). Mislabelled: left out.
SKIP = {("conical", "468")}


def read_lab(path):
    """Blocks of a data file: {header line: array(n, 2)}."""
    lines, out, i = path.read_text(errors="replace").splitlines(), {}, 0
    while i < len(lines):
        if lines[i].startswith("plot-") and i + 1 < len(lines) and lines[i + 1].strip().isdigit():
            n = int(lines[i + 1])
            rows = [l.split()[:2] for l in lines[i + 2:i + 2 + n]]
            out[lines[i].strip()] = np.array(rows, float)
            i += 2 + n
        else:
            i += 1
    return out


def labs(case):
    found = {}
    for f in sorted(DATA.glob(FILES[case])):
        code = f.stem[-3:]
        if (case, code) not in SKIP:
            found[code] = read_lab(f)
    return found


def table(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}


def folded(profile, r):
    """Average the two halves of a measured diameter onto radius r."""
    p = profile[np.argsort(profile[:, 0])]
    halves = [np.interp(r, p[:, 0], p[:, 1], left=np.nan, right=np.nan),
              np.interp(-r[::-1], p[:, 0], p[:, 1], left=np.nan, right=np.nan)[::-1]]
    with np.errstate(all="ignore"):
        return np.nanmean(halves, axis=0) if not np.isnan(halves).all() else halves[0]


def flow_ratio(profile, wall):
    """Flow integrated from a measured profile (inside the wall) over the nominal flow."""
    p = profile[np.argsort(profile[:, 0])]
    r = np.linspace(-wall, wall, 801)
    u = np.interp(r, p[:, 0], p[:, 1], left=0, right=0)
    return np.trapezoid(np.pi * abs(r) * u, r) / 5.20624e-6


def main():
    import warnings; warnings.simplefilter("ignore", RuntimeWarning)
    fig, axes = plt.subplots(2, 1, figsize=(9, 8), constrained_layout=True)
    out = []
    for ax, case in zip(axes, FILES):
        data = labs(case)
        grids = sorted(int(re.search(r"_(\d+)_axis", f.name)[1]) for f in RES.glob(f"{case}_*_axis.csv"))
        axis = {n: table(RES / f"{case}_{n}_axis.csv") for n in grids}
        best = axis[grids[-1]]
        out.append(f"\n## {case}: PIV data sets {', '.join(data)}; grids ny = {grids}\n")
        out.append("Centreline velocity, m/s\n\n| z (mm) | " + " | ".join(f"ny={n}" for n in grids)
                   + " | sets min-max | set mean | in range |\n|" + "---|" * (len(grids) + 4))
        curves = {k: v["plot-z-distribution-axial-velocity"] for k, v in data.items()
                  if "plot-z-distribution-axial-velocity" in v}
        stations = sorted({round(z, 4) for c in curves.values() for z in c[:, 0]})
        hits = total = 0
        for z in stations:
            m = [c[np.argmin(abs(c[:, 0] - z)), 1] for c in curves.values() if min(abs(c[:, 0] - z)) < 1e-4]
            if len(m) < 3:
                continue
            sim = [float(np.interp(z, axis[n]["z"], axis[n]["u"])) for n in grids]
            inside = min(m) <= sim[-1] <= max(m)
            hits += inside; total += 1
            out.append(f"| {z*1e3:.0f} | " + " | ".join(f"{s:.4f}" for s in sim)
                       + f" | {min(m):.3f}-{max(m):.3f} | {np.mean(m):.3f} | {'yes' if inside else 'no'} |")
        out.append(f"\nCentreline inside the range of the data sets at {hits} of {total} stations.\n")

        prof = {n: table(RES / f"{case}_{n}_profiles.csv") for n in grids}
        out.append("Profile RMS difference, % of mean throat velocity (0.414 m/s)\n\n"
                   "| z (mm) | axiflow vs set mean | same, each set divided by its own flow ratio | sets vs set mean (range) "
                   "| measured / nominal flow, per set |\n|---|---|---|---|---|")
        for z in stations:
            r = np.linspace(0, 0.0058, 59)
            per, flows = [], []
            wall = float(np.interp(z, best['z'], best['wall']))
            if abs(z) < 1e-6:
                wall = 0.002
            for v in data.values():
                for h, arr in v.items():
                    if h.startswith("plot-profile-axial-velocity-at-z") and abs(float(h.split()[1]) - z) < 1e-4:
                        per.append(folded(arr, r)); flows.append(flow_ratio(arr, wall))
            if len(per) < 3:
                continue
            per = np.array(per)
            ok = ~np.isnan(per).any(axis=0)
            mean = per[:, ok].mean(axis=0)
            p = prof[grids[-1]]
            sel = abs(p["z"] - z) < 1e-6
            sim = np.interp(r[ok], p["r"][sel], p["u"][sel])
            rms = lambda d: 100 * np.sqrt(np.mean(d**2)) / U_THROAT
            spread = [rms(q[ok] - mean) for q in per]
            scaled = (per[:, ok] / np.array(flows)[:, None]).mean(axis=0)
            out.append(f"| {z*1e3:.0f} | {rms(sim - mean):.1f} | {rms(sim - scaled):.1f} | {min(spread):.1f}-{max(spread):.1f} | "
                       + ", ".join(f"{q:.2f}" for q in flows) + " |")
        dp = {n: float(np.interp(-0.08 if case == "sudden" else -0.02, a["z"], a["p"])) for n, a in axis.items()}
        out.append("\nPressure drop to z = 200 mm, Pa: " + ", ".join(f"ny={n}: {v:.1f}" for n, v in dp.items()))

        for (code, c), mk in zip(curves.items(), "osD^v"):
            ax.plot(c[:, 0] * 1e3, c[:, 1], mk, ms=5, mfc="none", color="#666", label=f"PIV set {code}")
        ax.plot(best["z"] * 1e3, best["u"], color="#0b62a4", lw=2, label=f"axiflow, ny={grids[-1]}")
        ax.fill_between(best["z"] * 1e3, -best["wall"] * 1e3 / 40 - 0.02, -0.17, color="#d9d9d9", lw=0)
        ax.set(xlim=(-100, 160), ylim=(-0.17, 1), ylabel="centreline velocity (m/s)", xlabel="z (mm)",
               title={"sudden": "Cone, throat, sudden expansion", "conical": "Sudden contraction, throat, conical diffuser"}[case])
        ax.legend(frameon=False, fontsize=8, ncol=2); ax.spines[["top", "right"]].set_visible(False)
    DOCS.mkdir(exist_ok=True)
    fig.savefig(DOCS / "fda_nozzle_re500.png", dpi=150)
    text = "# FDA nozzle, throat Re = 500\n\nGenerated by scripts/compare_fda.py.\n" + "\n".join(out) + "\n"
    (DOCS / "fda_nozzle_re500.md").write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
