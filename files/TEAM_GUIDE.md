# Team guide: MRS from voxel to diagnosis

Story (same order as the video): pick a voxel -> remove water and fat -> PRESS -> signal to spectrum -> interpret.

**Run:** `pip install -r requirements.txt` then `python run_all.py`. Figures appear in `figures/`.
`common.py` is shared by everyone: `rotate` (turns the magnetization, the physics engine), `read_rda` (opens a real file),
`spectrum` (Fourier transform), `remove_water`, `fit` (measures peaks).

**Say this honestly:** steps 1 to 3 are simulations. Step 4 is real data. Step 5 mixes real data with clearly labelled simulations.
The real recordings come from a tinnitus study (25 healthy people and 52 with tinnitus, together). Do not call them all healthy.
Data: Zenodo 10.5281/zenodo.8379543, licence CC BY-NC-SA 4.0. Credit it on a slide.

## Member 1: choosing the voxel (`step1_voxel.py`, figures 1a, 1b)
- A gradient makes frequency depend on position, so a pulse with a chosen band of frequencies affects only one slab.
- 90 selects a slab (z), first 180 a column (y), second 180 a cube (x): 15 x 15 x 15 mm, as in the real data.
- `profile()` simulates one pulse step by step. 90% (the 90) and 99% (the 180) of the signal is from inside the target.
- Q: Why are the edges not sharp? A: the pulse has a limited length, so its frequency band has soft edges.
- Q: Do NAA and choline come from exactly the same box? A: no. Their frequencies differ by about 148 Hz, so their boxes are shifted by about 7% of the width (1.1 mm).

## Member 2: removing water and fat (`step2_suppression.py`, figures 2a to 2d)
- CHESS: a narrow pulse tips only water, then a spoiler gradient destroys that signal.
- STIR: flip everything, wait until fat passes zero (256 ms). Cost: only 65% of the metabolite signal is left.
- Saturation bands: erase signal from chosen places, such as scalp fat (the figure is a simple geometric sketch).
- 2d is real: the scanner left some water, and we remove it in software (HSVD: split the signal into waves, subtract the water ones).
- Q: Why is water left over? A: suppression pulses are never perfect. See the 80 degree curve in 2a.

## Member 3: sequences (`step3_sequence.py`, figures 3a, 3b)
- PRESS: 90, 180, 180. A first echo forms at 20 ms, the one we record at 40 ms.
- STEAM: 90, 90, 90. Echo height is half of PRESS. It allows shorter echo times on a real scanner.
- Slice gradients choose the voxel. Spoilers and crushers destroy unwanted signal. There are no frequency or phase encoding gradients.
- TE 40 ms and TR 2000 ms are from the data. Splitting TE into 10 / 30 ms pulse times, and TM = 10 ms, are OUR choices for the drawing.
- Q: What does your simulation leave out? A: relaxation, and the pulses are instant here (member 1 simulates real pulse shapes).

## Member 4: real data (`step4_real.py`, figure 4a, `results.csv`)
- 77 people x 4 brain places = 308 recordings. Each is 1024 complex points, 128 repeats averaged by the scanner.
- Raw signal -> water removal -> Fourier transform -> fit 4 peaks (NAA, Glx, creatine, choline) and a baseline -> area of each.
- Quality check (signal-to-noise, peak width, fit error): 303 of 308 passed.
- Q: Why the area and not the height? A: a bad magnetic field makes a peak wider and lower, but the area roughly stays.
- Q: Why divide by creatine? A: the areas have no units, and creatine is fairly stable. It can change in disease.

## Member 5: interpretation (`step5_compare.py`, figures 5a to 5d)
- 5a real: median NAA/Cr 1.38 to 1.54, median Cho/Cr 0.79 to 0.97 across the four places. L/R = left/right, F/T = the file labels for frontal/temporal.
- These ratios are not concentrations (no correction for relaxation). We did not run a statistical test, so claim no significant difference.
- 5b: a real recording that we EDITED to look like stroke (NAA down, lactate up) or tumor (choline up, NAA down). Not patients.
- 5c: real data made artificially broader, as with poor shimming (an uneven magnetic field).
- 5d: simulated grid of voxels. It is not a simulation of phase encoding.
- Q: Could this diagnose a patient? A: no. It is a teaching project.
