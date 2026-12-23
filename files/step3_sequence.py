"""MEMBER 3: PRESS and STEAM sequence diagrams and a simulation of the echoes."""
from common import *

TE, TR, TM = 40.0, 2000, 10.0                   # ms. TE and TR are from the real data; TE1 = TE2 and TM are our choice


def diagram(kind):
    if kind == "PRESS":
        pulses, echo, end = [(0, "90", "Gz"), (10, "180", "Gy"), (30, "180", "Gx")], TE, 50
    else:
        pulses, echo, end = [(0, "90", "Gz"), (TE / 2, "90", "Gy"), (TE / 2 + TM, "90", "Gx")], TE + TM, 60
    rows = {"RF": 4, "Gz": 3, "Gy": 2, "Gx": 1, "Signal": 0}
    fig, ax = plt.subplots(figsize=(12, 5.5))
    for y in rows.values():
        ax.plot([-20, end], [y, y], c="k", lw=.8)

    def box(x, y, w, h, c, text=""):
        ax.add_patch(plt.Rectangle((x - w / 2, y), w, h, fc=c, ec="k"))
        ax.text(x, y + h + .04, text, ha="center", fontsize=9)

    box(-16, 4, 2.4, .5, "m", "CHESS 90\n(water)")
    for r in ("Gz", "Gy", "Gx"):
        box(-11, rows[r], 3, .35, "gray")
    ax.text(-11, 3.45, "spoiler", ha="center", fontsize=9)
    for x, flip, grad in pulses:
        box(x, 4, 2, .8 if flip == "180" else .55, "tab:blue", flip)
        box(x, rows[grad], 2.4, .4, "tab:orange", "slice\nselect" if kind == "STEAM" else "select")
        if kind == "PRESS" and flip == "180":                  # crushers on both sides of each 180
            for dx in (-2.4, 2.4):
                box(x + dx, rows[grad], 1.4, .6, "gray")
    if kind == "PRESS":
        ax.add_patch(plt.Rectangle((1.2, 3), 2.4, -.3, fc="tab:orange", ec="k"))  # Gz rephaser
        ax.text(13, .35, "grey boxes around each 180 = crusher gradients", fontsize=9)
    else:
        box((pulses[1][0] + pulses[2][0]) / 2, 3, 3, .5, "gray", "TM spoiler")
    t = np.linspace(-6, 6, 300)
    ax.plot(echo + t, .6 * np.cos(2.6 * t) * np.exp(-(t / 2.5) ** 2), c="tab:red")
    ax.annotate(f"echo at {echo:g} ms\n(record from here)", (echo, .65), (echo + 2, 1.3), arrowprops=dict(arrowstyle="->"))
    for n, y in rows.items():
        ax.text(-22, y, n, ha="right", va="center", weight="bold")
    ticks = [0, 10, 30, 40] if kind == "PRESS" else [0, 20, 30, 50]
    ax.set_xticks(ticks); ax.set_xlabel(f"time (ms), not to scale in height. Repeats every TR = {TR} ms")
    ax.set_xlim(-28, end); ax.set_ylim(-.8, 5.2); ax.set_yticks([])
    for s in ("top", "left", "right"):
        ax.spines[s].set_visible(False)
    ax.set_title(f"{kind} single-voxel sequence with water suppression")
    save(fig, f"3a_{kind}_sequence_diagram.png")


diagram("PRESS"); diagram("STEAM")

# ---- echo simulation: many spins with different frequencies (field not uniform) and positions (for gradients)
rng = np.random.default_rng(0)
df = np.repeat(rng.normal(0, 60, 300), 64)                  # Hz
zz = np.tile(np.arange(64) / 64, 300)                       # position across the voxel
DT = 0.1e-3


def run(events, total_ms):
    M = np.tile([0., 0., 1.], (df.size, 1)); trace = []
    for i in range(int(round(total_ms / .1))):
        ev = events.get(i)
        if ev:
            kind, val = ev
            if kind == "rf":                                 # instantaneous pulse
                flip, axis = val
                a = np.deg2rad(flip) / DT
                M = rotate(M, a * (axis == "x"), a * (axis == "y"), 0, DT)
            elif kind == "grad":
                M = rotate(M, 0, 0, 2 * np.pi * val * zz / DT, DT)
            else:                                            # spoil: destroy transverse magnetization
                M[:, :2] = 0
        M = rotate(M, 0, 0, 2 * np.pi * df, DT)
        trace.append(abs((M[:, 0] + 1j * M[:, 1]).mean()))
    return np.arange(len(trace)) * .1, np.array(trace)


k = lambda ms: int(round(ms * 10))
press = {0: ("rf", (90, "x")), k(8): ("grad", 3), k(10): ("rf", (180, "y")), k(12): ("grad", 3),
         k(28): ("grad", 7), k(30): ("rf", (180, "y")), k(32): ("grad", 7)}
steam = {0: ("rf", (90, "x")), k(5): ("grad", 5), k(20): ("rf", (90, "x")), k(22): ("spoil", 0),
         k(30): ("rf", (90, "x")), k(35): ("grad", 5)}
fig, ax = plt.subplots(2, 1, figsize=(10, 6))
for a, (name, ev, total, echo) in zip(ax, (("PRESS", press, 50, 40), ("STEAM", steam, 60, 50))):
    t, s = run(ev, total); a.plot(t, s); a.axvline(echo, ls="--", c="r")
    peak = s[k(echo) - 5:k(echo) + 5].max()
    a.set(title=f"SIMULATED {name}: echo height {peak:.2f} (relaxation not included)", xlabel="time (ms)", ylabel="signal")
    print(name, "echo height", round(float(peak), 2))
save(fig, "3b_echo_simulation.png")
