# km-ipd-reconstruction

Reconstruct individual patient data (IPD) from published Kaplan-Meier curves, using the method of Guyot et al. (2012) and the [`IPDfromKM`](https://cran.r-project.org/package=IPDfromKM) R package.

## What this does

Takes digitized survival curves from a published trial plus the number-at-risk table, and produces pseudo time-to-event records you can re-analyze, pool across studies, or use in IPD meta-analysis. The script also fits a combined KM model, plots it, and runs a log-rank + Cox test.

## Pipeline

1. **Digitize the curve** in [WebPlotDigitizer](https://automeris.io/wpd):
   - Load the figure → *2D (X-Y) Plot* → calibrate 2 X points and 2 Y points using the axes.
   - Use **Automatic Extraction** → pick the curve colour (the Color Picker tool helps) → Run.
   - Check that every step/drop is captured; add points manually where the automatic tool missed them.
   - *View Data → Download CSV*. Do this once per arm.
2. **Transcribe the risk table** from the paper (time points + numbers at risk per arm, plus total sample size and total events per arm).
3. **Run the script** — edit the paths and the risk-table block near the top, then source `reconstruct_km_ipd.R`.

## Repository layout

```
.
├── reconstruct_km_ipd.R   # main script
├── data/
│   ├── BVS.csv            # digitized curve, arm 1
│   └── DES.csv            # digitized curve, arm 2
├── output/                # reconstructed IPD + figures (git-ignored)
├── README.md
├── LICENSE
└── .gitignore
```

## Input format

Each digitized CSV should be two columns, one row per point sampled from the curve:

| time | surv |
|------|------|
| 0.0  | 100  |
| 0.3  | 99.8 |
| 0.7  | 99.6 |
| …    | …    |

If your y-axis is on a 0–1 scale instead of 0–100, set `maxy = 1` in the script.

## How to use

```bash
git clone https://github.com/YOUR-USERNAME/km-ipd-reconstruction.git
cd km-ipd-reconstruction
```

1. Place your digitized CSVs in `data/`.
2. Open `reconstruct_km_ipd.R`.
3. Edit the paths in section 1, and the `trisk`, `nrisk_*`, `total_*`, and `events_*` values in section 3.
4. Run the script. Reconstructed IPD and figures land in `output/`.

## Citation

If you use this workflow, please cite:

> Guyot P, Ades AE, Ouwens MJNM, Welton NJ. Enhanced secondary analysis of survival data: reconstructing the data from published Kaplan-Meier survival curves. *BMC Med Res Methodol.* 2012;12:9.

And the package:

> Liu N, Zhou Y, Lee JJ. IPDfromKM: reconstruct individual patient data from published Kaplan-Meier survival curves. *BMC Med Res Methodol.* 2021;21:111.

## License

MIT — see `LICENSE`.
