"""Shared tools: plotting setup, Bloch rotation, data reading, spectrum, water removal, peak fitting."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import least_squares

GAMMA = 42.577e6                      # hydrogen: Hz per tesla
F0 = 123.254817                       # scanner frequency in MHz (from the data header)
DWELL = 833e-6                        # seconds between samples (from the data header)
N = 1024                              # samples per recording
T = np.arange(N) * DWELL
NFFT = 8192
PPM = 4.7 + np.fft.fftshift(np.fft.fftfreq(NFFT, DWELL)) / F0
OUT = Path("figures"); OUT.mkdir(exist_ok=True)


def save(fig, name):
    fig.tight_layout(); fig.savefig(OUT / name, dpi=150); plt.close(fig); print("saved", OUT / name)


def rotate(M, wx, wy, wz, dt):
    """Rotate magnetization vectors M (n,3) about field (wx,wy,wz) in rad/s for dt seconds (Bloch, no relaxation)."""
    w = np.stack(np.broadcast_arrays(wx, wy, wz), axis=-1) * np.ones_like(M)
    rate = np.linalg.norm(w, axis=1, keepdims=True)
    axis = np.divide(w, rate, out=np.zeros_like(w), where=rate > 0)
    ang = -rate * dt                                   # dM/dt = M x w
    return (M * np.cos(ang) + np.cross(axis, M) * np.sin(ang)
            + axis * (axis * M).sum(1, keepdims=True) * (1 - np.cos(ang)))


def read_rda(path):
    """Return (header dict, complex signal) from a Siemens .rda file."""
    raw = Path(path).read_bytes()
    end = raw.find(b">>> End of header <<<")
    head = dict(l.split(": ", 1) for l in raw[:end].decode("latin1").splitlines() if ": " in l)
    x = np.frombuffer(raw[raw.find(b"\n", end) + 1:], "<f8")
    return head, np.conj(x[0::2] + 1j * x[1::2])       # conjugate so that ppm runs the right way


def spectrum(fid, smooth_hz=1.0):
    f = fid * np.exp(-np.pi * smooth_hz * T); f[0] *= 0.5
    return np.fft.fftshift(np.fft.fft(f, NFFT))


def remove_water(fid, rank=30, cut_ppm=4.2):
    """HSVD: split the signal into decaying oscillations and subtract those above cut_ppm (water)."""
    L = N // 2
    H = np.lib.stride_tricks.sliding_window_view(fid, N - L + 1)
    U = np.linalg.svd(H, full_matrices=False)[0][:, :rank]
    poles = np.linalg.eigvals(np.linalg.lstsq(U[:-1], U[1:], rcond=None)[0])
    poles = poles / np.maximum(np.abs(poles), 1.0)      # no growing components
    basis = poles[None, :] ** np.arange(N)[:, None]
    amp = np.linalg.lstsq(basis, fid, rcond=None)[0]
    water = 4.7 + np.angle(poles) / (2 * np.pi * DWELL) / F0 > cut_ppm
    return fid - basis[:, water] @ amp[water]


PEAKS = {"NAA": 2.01, "Glx": 2.35, "Cr": 3.03, "Cho": 3.21}
WIN = (PPM > 1.8) & (PPM < 3.45)


def peak_fid(ppm, lorentz_hz, gauss_hz):
    """Time signal of one peak with area 1 (exponential x Gaussian decay)."""
    return np.exp(2j * np.pi * (ppm - 4.7) * F0 * T - np.pi * lorentz_hz * T - (np.pi * gauss_hz * T) ** 2)


def fit(fid):
    """Fit NAA, Glx, Cr, Cho plus a smooth baseline to the complex spectrum between 1.8 and 3.45 ppm."""
    data = spectrum(fid)[WIN]
    scale = np.abs(data).max(); data = data / scale
    x = (PPM[WIN] - 2.6)
    B = np.stack([x ** 0, x, x ** 2, x ** 3], 1)

    def model(p):
        amp, shift, phase, lw, gw = p[:4], p[4:8], p[8], p[9], p[10]
        peaks = [a * spectrum(peak_fid(c + s, lw, gw))[WIN] for a, c, s in zip(amp, PEAKS.values(), shift)]
        m = np.exp(1j * phase) * np.array(peaks)
        base = B @ np.linalg.lstsq(B, data - m.sum(0), rcond=None)[0]
        return m, base

    def resid(p):
        m, base = model(p)
        r = data - m.sum(0) - base
        return np.r_[r.real, r.imag]

    best = None
    for ph in (0, np.pi / 2, np.pi, -np.pi / 2):          # several starting phases avoid a wrong solution
        p0 = [.03, .01, .02, .02, 0, 0, 0, 0, ph, 4, 4]
        lo = [0] * 4 + [-.06] * 4 + [-2 * np.pi, .5, 0]
        hi = [np.inf] * 4 + [.06] * 4 + [2 * np.pi, 20, 15]
        r = least_squares(resid, p0, bounds=(lo, hi), max_nfev=60)
        if best is None or r.cost < best.cost:
            best = r
        if best.cost < 0.15:
            break
    p = best.x
    m, base = model(p)
    noise_reg = (PPM > -2) & (PPM < 0)
    noise = spectrum(fid)[noise_reg].real.std() / scale
    areas = {k: p[i] * scale for i, k in enumerate(PEAKS)}
    r = data - m.sum(0) - base
    return dict(areas=areas, snr=np.abs(m[0]).max() / noise,
                width_hz=p[9] / 2 + np.sqrt((p[9] / 2) ** 2 + (2 * 0.8326 * p[10]) ** 2),
                misfit=np.std(r) / np.abs(m.sum(0)).max(), phase=p[8], params=p,
                ppm=PPM[WIN], data=data * scale, model=(m.sum(0) + base) * scale, baseline=base * scale,
                parts={k: m[i] * scale for i, k in enumerate(PEAKS)})
