# Flexible cortical probes alter neuronal nuclear shape and leave a persistent glial signature

Plotting code for the data plots of the manuscript.

The source data (`SourceData.xlsx`: the values behind every data plot, one sheet per panel) are provided with the published article. Save that file as `source_data/SourceData.xlsx` and the code in `plots/` redraws each plot from it as its own PDF and PNG.

This repository ships `source_data/SourceData_toy.xlsx` instead: **synthetic random values** with the same sheets and columns, so that the code can be run and inspected before publication. Plots made from the toy file do not show the study's results. The code uses `SourceData.xlsx` when it is present and the toy file otherwise. Figure layout, micrographs and illustrations are not reproduced here: Fig. 1a and 2a are images, and Fig. 4a (timeline), 6a–c and the Fig. 3/4 row labels are drawings. The processed data objects are on Zenodo; see the manuscript's Data availability statement.

## Run

```bash
pip install -r requirements.txt
python make_plots.py              # all plots → output/
python plots/fig2.py              # one figure's plots
```

Each figure module has one function per panel (`fig2d()` draws Fig. 2d from sheet `Fig2d`), so a single plot can be regenerated or restyled on its own.

## Layout

```
source_data/SourceData_toy.xlsx   synthetic stand-in with the structure of the source data
plots/common.py               reads a sheet; palettes and style shared by all plots
plots/fig1.py … fig6.py       main-figure plots
plots/supp.py                 supplementary-figure plots
make_plots.py                 runs everything
```

## Sheets

Sheet structure of the source data (the toy file has the same sheets and columns):

| sheet | contents |
|---|---|
| Fig1b | NeuN against distance from the track, 11 µm probes, mean of animals per time point (far field = 1) |
| Fig1c | GFAP against distance from the track, 11 µm probes, mean of animals per time point (far field = 1) |
| Fig1d | Iba1 against distance from the track, 11 µm probes, mean of animals per time point (far field = 1) |
| Fig1e | Radius within which NeuN density is below 0.8 of the far field, per animal; the plot shows the median per thickness and time point |
| Fig1f | NeuN density in the 62–123 µm bin per animal (far field = 1) |
| Fig1g | Equivalent cavity radius per animal (µm) |
| Fig2b | Long- and short-axis change of NeuN-defined nuclei within 300 µm of the wall, per animal, relative to the animal's nuclei beyond 800 µm |
| Fig2c | Short-axis change within 300 µm per animal; bar = mean |
| Fig2d | Short-axis change against distance from the wall per animal (11–50 µm: mean of each animal's 11, 16 and 50 µm probes); the plot shows mean ± s.e. of animals |
| Fig2e | Short-axis change at 100–300 µm, 6 µm against the mean of the 11–50 µm probes of the same animal |
| Fig2f | Orientation of long axes relative to the animal's own 600–800 µm level (negative = parallel to the wall); chance band = ±2 chance_sd |
| Fig2g | Short-axis change against distance around 11–50 µm probes, mean of animals per time point |
| Fig2h | Nucleus area next to high minus low GFAP, per animal; chance band = ±chance_band_pct |
| Fig2i | Long-axis change observed against that predicted if only a constant rim of NeuN were lost, 100–300 µm, per animal |
| Fig3a | All 59 arrays on the first two principal axes of the 2,000 most variable genes (no group labels used) |
| Fig3b | Each array projected on the 1-week implant–craniotomy direction relative to same-week craniotomy, as % of the 1-week implant mean; craniotomy rows (each against the other craniotomy arrays of its week) give the grey band |
| Fig3c | log2 fold change against same-week craniotomy at 1 and 18 weeks |
| Fig3d | UMAP of all 52,474 nuclei with Gfap transcripts per 10,000 counts; the plot shows the hexagon mean per group (hexagons with ≥ 12 nuclei) |
| Fig3d_fold | Per-animal Gfap (log2 against the unoperated mean); the label per group is 2^(mean of animals) |
| Fig3e | Clock-gene scores of each animal's neurons (mean z of Dbp, Nr1d2, Tef, Per3, Ciart; and of Bmal1, Npas2, Clock) against the hour of death; the plot fits a 24-h cosine |
| Fig3f | Share of excitatory neurons expressing activity-dependent genes against the hour of death; the plot fits a 24-h cosine to the log share |
| Fig3g | Excitatory nuclei on the UMAP, animals killed before 11:30 and after 13:30; active = expresses activity-dependent genes; the plot shows the hexagon mean |
| Fig4a | UMAP of neuronal nuclei by type |
| Fig4b | Share of each of 76 fine neuronal states in unoperated (median of animals) and operated animals |
| Fig4c | Neuronal composition per animal: excitatory types as % of excitatory neurons, interneuron types as % of interneurons |
| Fig4d | UMAP of 17,319 sorted NeuN-negative nuclei by population (also used for Fig. 4e, 4g and Supplementary Fig. 4a) |
| Fig4e | Newly formed oligodendrocytes as % of the oligodendrocyte lineage per animal; nuclei for the maps are in sheet Fig4d |
| Fig4g | Microglial nuclei with Cd74 and core identity (P2ry12+Cx3cr1+Csf1r+Tmem119) counts; label per animal = 100 × sum(Cd74) / sum(core) |
| Fig4f | Arrays: mean log2 signal of Gpr17, Bcas1, Enpp6, Tcf7l2, Tns3, Itpr2, Bmp4, Neu4, Fyn, relative to the mean of the craniotomy arrays of the same week |
| Fig4h | Arrays: mean log2 signal of Cd74, RT1-Da, RT1-Db1, relative to the mean of the craniotomy arrays of the same week |
| Fig4i | Per animal, the share of nuclei carrying both neuronal and glial transcripts that were set aside |
| Fig5a | One draw of the recording model around a central contact (±170 µm shown), by state of each neuron |
| Fig5b | Measured NeuN density beside the track and the model's isolated units, multi-unit crossings and background power on a central contact, % of healthy |
| Fig5c | Median amplitude of the units still detected under five ways of losing units (healthy = 1) |
| Fig5d | Change in isolated units when amplitude scales with the measured nucleus-area ratio (γ = 1), no neuron removed; range = measured shift ± 1 animal SD |
| Fig5e | Unit yield per contact relative to week 1 (recorded, two rats pooled as published) and the model relative to 5 days (mean ± seed SD) |
| Fig5f | Neuropixels in rat cortex: units per electrode and their amplitude relative to each implant's own days 3–7 (plotted on log2 axis) |
| Fig5g | Decoding accuracy of the lesioned circuit against a healthy circuit thinned to the same number of neurons, every seed-run and time point |
| Fig6d | Four measured courses on a common time axis (programme values from Fig. 3b) |
| SuppFig1 | NeuN and GFAP against distance at 6, 16 and 50 µm, mean of animals per time point |
| SuppFig2 | Near minus far median log2 NeuN intensity per animal; grey band = floor_mean ± 2 floor_sd |
| SuppFig3a | Same values as Fig. 3a; the plot colours the arrays by arm |
| SuppFig3b | Share of between-animal variance in neuronal expression explained by each recorded covariate, against the 95th percentile with shuffled labels |
| SuppFig4a | Glial nuclei by condition |
| SuppFig4b | Share of nuclei set aside against glial transcripts on the animal's nuclei |
| SuppFig4c | Operated minus unoperated log2 for three gene sets in retained and set-aside nuclei |
| SuppFig5 | Retrained accuracy of the electrode set minus the measured-lesion run with the same seed, per seed |

Units and normalisations are in the column names. Time points are `4h`, `5d`, `2wk`, `8wk`, `18wk` and `stab_1wk`. Animals are identified by the codes used in the study.

## Licence

The code in `plots/` and `make_plots.py` is released under the MIT licence (`LICENSE`). The source data published with the article are released under the Creative Commons Attribution 4.0 International licence (CC BY 4.0, https://creativecommons.org/licenses/by/4.0/): you may reuse them for any purpose with attribution to the manuscript.
