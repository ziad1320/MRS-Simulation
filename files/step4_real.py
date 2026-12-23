"""MEMBER 4: REAL data. FID -> water removal -> Fourier transform -> peak fitting -> quality check, all files."""
import csv, os, time
from common import *

# already measured files are reused; delete results.csv to measure everything again (about 5 minutes)
rows = list(csv.DictReader(open("results.csv"))) if Path("results.csv").exists() else []
done, start = {x["file"] for x in rows}, time.time()
files = sorted(Path("data").glob("*.rda"))
for i, f in enumerate(files):
    if f.stem in done or time.time() - start > float(os.environ.get("BUDGET", 1e9)):
        continue
    _, fid = read_rda(f)
    r = fit(remove_water(fid))
    a = r["areas"]
    ok = r["snr"] > 8 and r["width_hz"] < 15 and r["misfit"] < .08 and a["Cr"] > 0 and a["NAA"] > 0
    person, side, lobe = f.stem.split("_")
    rows.append(dict(file=f.stem, person=person, side=side, lobe=lobe, passed=int(ok),
                     NAA_Cr=round(float(a["NAA"] / max(a["Cr"], 1e-9)), 3),
                     Cho_Cr=round(float(a["Cho"] / max(a["Cr"], 1e-9)), 3),
                     SNR=round(float(r["snr"]), 1), width_Hz=round(float(r["width_hz"]), 1)))
    if i % 50 == 0:
        print(i, "/", len(files), flush=True)
with open("results.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, rows[0].keys()); w.writeheader(); w.writerows(rows)

_, fid = read_rda("data/001_L_F.rda")
clean = remove_water(fid); r = fit(clean)
ph = np.exp(-1j * r["phase"])
fig, ax = plt.subplots(3, 1, figsize=(9, 9))
ax[0].plot(T * 1000, fid.real, lw=.7); ax[0].set(title="1) REAL raw signal (FID)", xlabel="ms")
ax[1].plot(PPM, (spectrum(clean) * ph).real, lw=.8); ax[1].set_xlim(4.2, 0.5)
ax[1].set_title("2) Fourier transform after water removal, phase corrected")
ax[2].plot(r["ppm"], (r["data"] * ph).real, "k", label="data"); ax[2].plot(r["ppm"], (r["model"] * ph).real, "r", label="fit")
ax[2].plot(r["ppm"], (r["baseline"] * ph).real, "--", label="baseline")
for n, part in r["parts"].items():
    ax[2].fill_between(r["ppm"], (part * ph).real, alpha=.3, label=n)
ax[2].set_xlim(3.45, 1.8); ax[2].legend(fontsize=8); ax[2].set_title("3) fitted peaks: the area of each is measured")
save(fig, "4a_real_pipeline.png")

good = [x for x in rows if int(x["passed"])]
print(f"{len(good)} of {len(rows)} recordings passed the quality check")
