# Figure for Xara.rst: node-order dependence of the corotational methods
# (Bathe & Bolourchi 45-degree bend, results of BatheXaraMethods.tcl)
import sys, math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

out = sys.argv[1]

ref = (-23.7823, 53.6463, -13.6962)
# method: (tip as given, its as given, tip reversed, its reversed)
data = {
    "Souza":     ((-23.8196, 53.6778, -13.7170), (8, 8, 8),  (-23.8195, 53.6777, -13.7171), (8, 8, 8)),
    "Rankin":    ((-23.7777, 53.6431, -13.6951), (8, 8, 8),  (-23.7768, 53.6413, -13.6925), (8, 8, 8)),
    "Battini":   ((-23.7823, 53.6463, -13.6962), (8, 8, 8),  (-23.7823, 53.6463, -13.6962), (8, 8, 8)),
    "Crisfield": ((-23.7821, 53.6460, -13.6961), (9, 9, 9),  (-23.7888, 53.6200, -13.6753), (10, 12, 13)),
}
methods = list(data)

nref = math.sqrt(sum(r*r for r in ref))
def err(u):   # % difference of the tip displacement vector from the reference
    return 100.0*math.sqrt(sum((a-b)**2 for a, b in zip(u, ref)))/nref

# palette: one hue, two shades (reference blue ramp); text and grid inks
GIVEN, REVERSED = "#6aabf1", "#1757ac"
TEXT1, TEXT2, GRID, LINK = "#191919", "#666666", "#e6e6e6", "#b3b3b3"

def lum(h):
    c = [int(h[i:i+2], 16)/255 for i in (1, 3, 5)]
    c = [x/12.92 if x <= 0.04045 else ((x+0.055)/1.055)**2.4 for x in c]
    return 0.2126*c[0] + 0.7152*c[1] + 0.0722*c[2]
for name, h in (("given", GIVEN), ("reversed", REVERSED)):
    print(f"contrast vs white {name} {h}: {(1.05)/(lum(h)+0.05):.2f}")

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                     "text.color": TEXT1, "axes.labelcolor": TEXT2,
                     "xtick.color": TEXT2, "ytick.color": TEXT1})

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.0, 3.6), sharey=True,
                               gridspec_kw={"width_ratios": [1.35, 1.0], "wspace": 0.08})
y = list(range(len(methods)))[::-1]

def dumbbell(ax, vals_g, vals_r, fmt):
    for yi, g, r in zip(y, vals_g, vals_r):
        ax.plot([g, r], [yi, yi], color=LINK, lw=2, zorder=1, solid_capstyle="round")
        ax.scatter([g], [yi], s=170, marker="o", color=GIVEN, edgecolor="white", linewidth=1.5, zorder=3)
        ax.scatter([r], [yi], s=50, marker="D", color=REVERSED, edgecolor="white", linewidth=1.2, zorder=4)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(GRID)
    ax.tick_params(axis="y", length=0)
    ax.tick_params(axis="x", color=GRID)
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.set_axisbelow(True)

# left: difference from the reference solution
eg = [err(data[m][0]) for m in methods]
er = [err(data[m][2]) for m in methods]
dumbbell(ax1, eg, er, "{:.3f}")
ax1.set_xlim(-0.004, 0.105)
ax1.set_xlabel("tip displacement: difference from reference (%)")
ax1.set_yticks(y, methods)
for yi, m, g, r in zip(y, methods, eg, er):
    if m == "Battini":
        ax1.annotate("identical in both orders (= reference)", (max(g, r), yi), xytext=(12, 0),
                     textcoords="offset points", va="center", fontsize=9, color=TEXT1)
    elif abs(g - r) > 0.005:
        ax1.annotate(f"{g:.3f}", (g, yi), xytext=(0, 9), textcoords="offset points",
                     ha="center", fontsize=8.5, color=TEXT2)
        ax1.annotate(f"{r:.3f}", (r, yi), xytext=(0, 9), textcoords="offset points",
                     ha="center", fontsize=8.5, color=TEXT2)
    elif abs(g - r) < 1e-3:
        ax1.annotate(f"{g:.3f} (both orders)", (min(g, r), yi), xytext=(-12, 0),
                     textcoords="offset points", ha="right", va="center", fontsize=8.5, color=TEXT2)
    else:
        ax1.annotate(f"{g:.3f} / {r:.3f}", (max(g, r), yi), xytext=(10, 0),
                     textcoords="offset points", va="center", fontsize=8.5, color=TEXT2)

# right: Newton iterations, total over the 3 load steps
ig = [sum(data[m][1]) for m in methods]
ir = [sum(data[m][3]) for m in methods]
dumbbell(ax2, ig, ir, "{:d}")
ax2.set_xlim(20, 38)
ax2.set_xlabel("Newton iterations (total, 3 load steps)")
for yi, m, g, r in zip(y, methods, ig, ir):
    lab = f"{g} (both orders)" if g == r else f"{g} / {r}"
    ax2.annotate(lab, (max(g, r), yi), xytext=(10, 0), textcoords="offset points",
                 va="center", fontsize=8.5, color=TEXT2)

handles = [Line2D([], [], marker="o", ls="", ms=11, color=GIVEN, mec="white", label="element nodes as given (i at support end)"),
           Line2D([], [], marker="D", ls="", ms=6, color=REVERSED, mec="white", label="element nodes reversed (i at tip end)")]
fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.115, 0.93), ncol=2,
           frameon=False, fontsize=9, handletextpad=0.4, columnspacing=1.6)
fig.suptitle("Bathe & Bolourchi 45° bend: effect of element node order, geomTransf Xara",
             x=0.115, ha="left", y=0.995, fontsize=11.5, color=TEXT1)
fig.text(0.115, 0.015,
         "Reference (Euler-Bernoulli): tip = (-23.7823, 53.6463, -13.6962).  Linear and PDelta give the linear solution;\n"
         "LinearIsometric, CrisfieldNonOrth, Spherical and Identity do not converge for this problem (also in xara).",
         fontsize=8, color=TEXT2, va="bottom")
fig.subplots_adjust(left=0.115, right=0.975, top=0.80, bottom=0.27)
for ext in ("png", "svg"):
    fig.savefig(f"{out}.{ext}", dpi=200, facecolor="white")
print("saved", out)
