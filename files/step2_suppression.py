"""MEMBER 2: removing water and fat (CHESS, STIR, saturation bands) + real leftover water removal."""
from common import *

ppm = np.linspace(0, 6, 601)


def chess(flip_deg):
    """Longitudinal magnetization left after one narrow Gaussian pulse centred on water."""
    dur, n = 25e-3, 400
    t = (np.arange(n) + .5) / n * dur - dur / 2
    rf = np.exp(-0.5 * (t / (dur / 6)) ** 2); rf *= np.deg2rad(flip_deg) / (rf.sum() * dur / n)
    M = np.tile([0., 0., 1.], (ppm.size, 1)); wz = 2 * np.pi * (ppm - 4.7) * F0
    for b in rf:
        M = rotate(M, b, 0, wz, dur / n)
    return M[:, 2]                      # the spoiler then destroys everything transverse


def line(c, a, w=.04):
    return a * w ** 2 / ((ppm - c) ** 2 + w ** 2)


PEAK_LIST = [(4.7, 100, .04), (1.3, 12, .12), (2.01, 1.6, .04), (3.03, 1.1, .04), (3.21, .9, .04)]  # ppm, height, width
alive = chess(90)


def simulated(suppress):
    """Each molecule's signal is scaled by the magnetization left at ITS frequency."""
    return sum(line(c, a * (abs(np.interp(c, ppm, alive)) if suppress else 1), w) for c, a, w in PEAK_LIST)


fig, ax = plt.subplots(3, 1, figsize=(9, 8))
ax[0].plot(ppm, chess(90), label="90 degrees (perfect)"); ax[0].plot(ppm, chess(80), label="80 degrees (imperfect)")
ax[0].set_title("CHESS: how much magnetization survives, by frequency"); ax[0].legend()
ax[1].plot(ppm, simulated(False)); ax[1].set_title("SIMULATED spectrum, no suppression: water hides everything")
ax[2].plot(ppm, simulated(True)); ax[2].set_title("SIMULATED, after CHESS (fat at 1.3 ppm remains)")
for a in ax:
    a.set_xlim(6, 0); a.set_xlabel("ppm")
save(fig, "2a_chess.png")

t1 = {"fat": .37, "metabolites": 1.35}                     # seconds, approximate 3 T values
ti = t1["fat"] * np.log(2)
fig, ax = plt.subplots(figsize=(8, 4)); tt = np.linspace(0, 2, 400)
for k, v in t1.items():
    ax.plot(tt, 1 - 2 * np.exp(-tt / v), label=k)
ax.axvline(ti, ls="--", c="k"); ax.axhline(0, c="gray", lw=.5)
ax.set(title=f"STIR (simulated): wait TI = {ti * 1000:.0f} ms, fat is at zero", xlabel="time after 180 (s)", ylabel="Mz")
ax.legend(); save(fig, "2b_stir.png")
print(f"STIR keeps only {100 * abs(1 - 2 * np.exp(-ti / t1['metabolites'])):.0f}% of the metabolite signal")

g = np.linspace(-1, 1, 400); X, Y = np.meshgrid(g, g)
r = np.hypot(X / .85, Y / .95)
head = np.where(r < .86, .4, 0) + np.where((r >= .86) & (r < 1), 1.0, 0)     # brain + scalp fat ring
bands = (np.abs(X) > .62) | (np.abs(Y) > .7) | (np.abs(X) + np.abs(Y) > 1.05)
fig, ax = plt.subplots(1, 2, figsize=(8, 4.2))
ax[0].imshow(head, cmap="gray", vmin=0, vmax=1); ax[0].set_title("SIMULATED head: bright ring = scalp fat")
ax[1].imshow(np.where(bands, 0, head), cmap="gray", vmin=0, vmax=1); ax[1].set_title("with saturation bands")
for a in ax:
    a.add_patch(plt.Rectangle((250, 230), 35, 35, fill=False, ec="red", lw=2)); a.axis("off")
save(fig, "2c_sat_bands.png")

_, fid = read_rda("data/001_L_F.rda")                      # REAL recording
fig, ax = plt.subplots(2, 1, figsize=(9, 6))
for a, f, name in zip(ax, (fid, remove_water(fid)), ("as recorded (leftover water at 4.7)", "after digital water removal")):
    a.plot(PPM, np.abs(spectrum(f))); a.set_xlim(6, 0.5); a.set_title("REAL data " + name); a.set_xlabel("ppm")
save(fig, "2d_real_water_removal.png")
