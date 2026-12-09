"""Figure 1, Panel B: 100-vertebrate per-residue conservation across TESK1 C-terminus."""
import json
import numpy as np
from style import PAL, RES_DIR


def draw(fig):
    d2 = json.loads((RES_DIR / "02_evolution_and_sdrs.json").read_text())
    ax = fig.add_subplot(111)

    def _smooth(rows, rmin, rmax, key):
        by_r = {r["res"]: r[key] for r in rows if r.get(key) is not None}
        xs, ys = [], []
        for pos in range(rmin, rmax + 1):
            vals = [by_r[k] for k in range(pos - 2, pos + 3) if k in by_r]
            if vals:
                xs.append(pos)
                ys.append(float(np.mean(vals)))
        return np.array(xs), np.array(ys)

    rows = d2["per_res_cons"]["TESK1"]
    x1, y_nm = _smooth(rows, 315, 465, "nm_id")
    xf, y_fish = _smooth(rows, 315, 465, "fish_id")
    xd, y_4d = _smooth(rows, 315, 465, "d4_nm")

    ax.axvspan(378, 396, color=PAL["red_lt"], zorder=0)
    ax.axvspan(433, 443, color=PAL["green_lt"], zorder=0)
    ax.axvline(378, color=PAL["red"], lw=0.5, ls=":", zorder=1)
    ax.axvline(396, color=PAL["red"], lw=0.5, ls=":", zorder=1)

    ax.plot(xd, y_4d, color=PAL["gray"], lw=0.85, ls=":", label="4D baseline", zorder=2)
    ax.plot(xf, y_fish, color=PAL["orange"], lw=1.15, ls="--", label="Fish AA", zorder=3)
    ax.plot(x1, y_nm, color=PAL["blue"], lw=1.35, label="Non-mamm. AA", zorder=4)

    ax.text(387, 1.03, "Plug", ha="center", va="bottom", fontsize=6.8, fontweight="bold", color=PAL["ink"])
    ax.text(438, 1.03, "14-3-3", ha="center", va="bottom", fontsize=6.8, fontweight="bold", color=PAL["ink"])

    ax.set_xlim(315, 465)
    ax.set_ylim(0.0, 1.24)
    ax.set_xlabel("Human TESK1 residue (315–465)", fontsize=7.5)
    ax.set_ylabel("5-aa smoothed identity", fontsize=7.5)
    ax.set_title("100-vertebrate conservation island", fontsize=8.0, fontweight="bold", pad=5)
    ax.legend(loc="upper center", frameon=False, ncol=3, fontsize=6.4, handlelength=1.2, columnspacing=0.9)
