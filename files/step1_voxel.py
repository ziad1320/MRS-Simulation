"""MEMBER 1: how PRESS picks one 15 mm box. Real Bloch simulation of the slice-selective pulses."""
from common import *

THICK = 0.015                                  # m, same as VOIThickness in the real data
DUR, TBW, STEPS = 3e-3, 6, 300                 # pulse length (s), time x bandwidth, time steps
BW = TBW / DUR                                 # 2000 Hz
G = BW / (GAMMA * THICK)                       # gradient strength (T/m)
z = np.linspace(-0.04, 0.04, 801)


def profile(flip_deg, rephase):
    t = (np.arange(STEPS) + .5) / STEPS * DUR - DUR / 2
    rf = np.sinc(t * BW) * (0.54 + 0.46 * np.cos(2 * np.pi * t / DUR))
    rf *= np.deg2rad(flip_deg) / (rf.sum() * DUR / STEPS)       # rad/s giving the wanted flip angle
    M = np.tile([0., 0., 1.], (z.size, 1))
    wz = 2 * np.pi * GAMMA * G * z
    for b in rf:
        M = rotate(M, b, 0, wz, DUR / STEPS)
    if rephase:
        M = rotate(M, 0, 0, -wz, DUR / 2)
    return M


M90, M180 = profile(90, True), profile(180, False)
p90 = np.hypot(M90[:, 0], M90[:, 1])           # part of the signal tipped by the 90
p180 = (1 - M180[:, 2]) / 2                    # part refocused by a 180 surrounded by crusher gradients

fig, ax = plt.subplots(1, 2, figsize=(10, 3.5))
for a, y, name in zip(ax, (p90, p180), ("90 degree pulse (excite)", "180 degree pulse (refocus)")):
    a.plot(z * 1000, y); a.axvspan(-7.5, 7.5, alpha=.15)
    a.set(title=name, xlabel="position (mm)", ylabel="fraction of signal")
save(fig, "1a_slice_profiles.png")

X, Y = np.meshgrid(z, z)
px, py = np.interp(X, z, p180), np.interp(Y, z, p90)
brain = ((X / .034) ** 2 + (Y / .038) ** 2 < 1).astype(float)
pz = np.interp(0, z, p180)
fig, ax = plt.subplots(1, 3, figsize=(12, 4.2))
for a, img, name in zip(ax, (py, py * px, py * px * pz),
                        ("after 90 + Gz: one slab", "after 180 + Gy: a column", "after 180 + Gx: one voxel")):
    a.imshow(brain * .25 + img * brain, cmap="magma", extent=[-40, 40, -40, 40], origin="lower"); a.set_title(name)
ax[2].set_title("after 180 + Gx: the column is cut\nalong the third direction (into the page)")
save(fig, "1b_voxel_selection.png")
inside = np.abs(z) <= .0075
for n, p in (("90", p90), ("180", p180)):
    print(f"{n}: {100 * p[inside].sum() / p.sum():.0f}% of its signal comes from inside the 15 mm target")
