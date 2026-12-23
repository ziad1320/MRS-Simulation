"""MEMBER 5: compare real brain regions, then show disease patterns and a bad magnetic field."""
import csv
from common import *

rows = [r for r in csv.DictReader(open("results.csv")) if r["passed"] == "1"]
groups = [("L", "F"), ("R", "F"), ("L", "T"), ("R", "T")]
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
for a, key in zip(ax, ("NAA_Cr", "Cho_Cr")):
    vals = [[float(r[key]) for r in rows if (r["side"], r["lobe"]) == g] for g in groups]
    a.boxplot(vals, showfliers=False); a.set_title("REAL data: " + key.replace("_", "/"))
    a.set_xticks(range(1, 5), [f"{s} {l}\nn={len(v)}" for (s, l), v in zip(groups, vals)])
    for g, v in zip(groups, vals):
        print(key, g, "median", round(float(np.median(v)), 2), "n", len(v))
save(fig, "5a_real_regions.png")

_, fid = read_rda("data/001_L_F.rda")
base = remove_water(fid); r = fit(base); p = r["params"]
scale = np.abs(spectrum(base)[WIN]).max()
lw, gw = p[9], p[10]
comp = {n: p[i] * scale * np.exp(1j * p[8]) * peak_fid(c + p[4 + i], lw, gw) for i, (n, c) in enumerate(PEAKS.items())}


def diseased(naa, cho, lac):
    """Edit a REAL recording: rescale NAA and choline and add a lactate doublet (7 Hz apart, TE 40 ms)."""
    s = base + (naa - 1) * comp["NAA"] + (cho - 1) * comp["Cho"]
    for d in (-3.5, 3.5):
        s = s + (lac * p[2] * scale * np.cos(np.pi * 7 * .04) / 2) * np.exp(1j * p[8]) * peak_fid(1.31 + d / F0, lw, gw)
    return s


ph = np.exp(-1j * p[8])
fig, ax = plt.subplots(3, 1, figsize=(9, 8), sharex=True, sharey=True)
for a, (n, args) in zip(ax, (("real recording (unchanged)", (1, 1, 0)), ("SIMULATED stroke pattern", (.5, 1, 1.5)),
                             ("SIMULATED tumor pattern", (.35, 2.2, .8)))):
    a.plot(PPM, (spectrum(diseased(*args)) * ph).real, lw=.8); a.set_title(n); a.set_xlim(4.0, 0.8)
ax[2].set_xlabel("ppm (lactate 1.3, NAA 2.0, creatine 3.0, choline 3.2)")
save(fig, "5b_disease_patterns.png")

fig, ax = plt.subplots(figsize=(9, 4))
for extra in (0, 5, 12):
    s = base * np.exp(-np.pi * extra * T)
    ax.plot(PPM, (spectrum(s) * ph).real, label=f"+{extra} Hz broader")
ax.set_xlim(3.5, 1.7); ax.legend(); ax.set_title("REAL data, artificially worsened field: peaks get wider and lower")
save(fig, "5c_bad_shimming.png")

yy, xx = np.mgrid[0:6, 0:6]
tumor = np.exp(-((xx - 3) ** 2 + (yy - 2) ** 2) / 2.0)
ratio = np.zeros((6, 6))
rng = np.random.default_rng(0)
for i in range(6):
    for j in range(6):
        w = tumor[i, j]
        s = diseased(1 - .65 * w, 1 + 1.2 * w, .8 * w)
        s = s + rng.normal(0, scale * 2e-4, N) + 1j * rng.normal(0, scale * 2e-4, N)
        q = fit(s)["areas"]; ratio[i, j] = q["Cho"] / q["NAA"]
fig, ax = plt.subplots(figsize=(5.5, 4.5))
im = ax.imshow(ratio, cmap="jet", interpolation="nearest"); fig.colorbar(im, label="choline / NAA")
ax.set_title("SIMULATED multivoxel map: tumor = high ratio")
save(fig, "5d_multivoxel_map.png")
