# Neuronal density and nuclear shape diverge at the cortex–implant interface

Companion repository to the manuscript by Töykkälä, Mohammed, Ravi, Scholten, Meng, Hofmann and Joseph (2026).

Intracortical probes are usually judged by how many neurons they remove. In rat cortex around untethered flexible probes, we find that probes with similar chronic NeuN-density deficits differ in how far they change the shape of the neurons that remain: nuclear short axes are shortened farther from the track around 12–50 µm probes than around 6 µm probes. Penetration and implantation add a glial transcriptional response that largely subsides, with class II transcripts still raised at 18 weeks, and in a recording model built from the measured tissue, stable spike amplitude cannot reveal why units are lost.

This repository contains the code that draws every data plot in the paper from its source data.

## Quick start

```bash
git clone https://github.com/3DBMandNE-Lab/Flexible_Probe_Nuclear_Shape.git
cd Flexible_Probe_Nuclear_Shape
pip install -r requirements.txt
python make_plots.py          # every plot → output/
python plots/fig2.py          # the plots of one figure
```

Each plot is written as its own PDF and PNG, named after its panel (`output/Fig2d.pdf`). Every figure module has one function per panel, so a single plot can be redrawn or restyled on its own.

## Data

**Source data.** The values behind every plot are published with the article as `SourceData.xlsx`, one sheet per panel. Save that file as `source_data/SourceData.xlsx` and the code uses it.

**Toy data.** Until then, the code runs on `source_data/SourceData_toy.xlsx`, which has the same sheets and columns filled with **synthetic random values**. It is there so the code can be run and read; plots drawn from it do not show the study's results.

**Processed data objects.** The single-nucleus objects analysed in the study are on Zenodo at https://doi.org/10.5281/zenodo.24891107, together with the tables measured from the histology image series (per-nucleus and per-section measurements of NeuN, GFAP and Iba1 with the section records). The adult rat cortex reference atlas used to annotate them is at https://doi.org/10.5281/zenodo.24889351, and the code that builds it is at [3DBMandNE-Lab/Rat_Cortex_snRNA_Atlas](https://github.com/3DBMandNE-Lab/Rat_Cortex_snRNA_Atlas).

## What is reproduced

All data plots of Figures 1–6 and Supplementary Figures 1–6. Micrographs (Fig. 1a, 2a) and illustrations (the timeline in Fig. 4b, the cross-sections in Fig. 6a–c) are not data plots and are not included. Supplementary Fig. 3c–e are drawn by functions in `plots/fig3.py`, called from `plots/supp.py`; Supplementary Fig. 4a is drawn from the sheet of Fig. 4a.

| Panel | Code | What is plotted |
|---|---|---|
| Fig1b | `plots/fig1.py` | NeuN against distance from the track, 12 µm probes, mean of animals per time point (far field = 1) |
| Fig1c | `plots/fig1.py` | Radius within which NeuN density is below 0.8 of the far field, per animal; one dot per animal and time point, bar = mean |
| Fig1d | `plots/fig1.py` | GFAP against distance from the track, 12 µm probes, mean of animals per time point (far field = 1) |
| Fig1e | `plots/fig1.py` | Iba1 against distance from the track, 12 µm probes, mean of animals per time point (far field = 1) |
| Fig1f | `plots/fig1.py` | NeuN density in the 62–123 µm bin per animal (far field = 1) |
| Fig1g | `plots/fig1.py` | Equivalent cavity radius per animal (µm) |
| Fig2b | `plots/fig2.py` | Long- and short-axis change of NeuN-defined nuclei within 300 µm of the wall, per animal, relative to the animal's nuclei beyond 800 µm |
| Fig2c | `plots/fig2.py` | Short-axis change within 300 µm per animal; bar = mean |
| Fig2d | `plots/fig2.py` | Short-axis change against distance from the wall per animal (12–50 µm: mean of each animal's 12, 16 and 50 µm probes); the plot shows mean ± s.e. of animals |
| Fig2e | `plots/fig2.py` | Short-axis change against distance around 12–50 µm probes, mean of animals per time point |
| Fig2f | `plots/fig2.py` | Orientation of long axes relative to the animal's own 600–800 µm level (negative = parallel to the wall); chance band = ±2 chance_sd |
| Fig2g | `plots/fig2.py` | Short-axis change at 100–300 µm, 6 µm against the mean of the 12–50 µm probes of the same animal |
| Fig2h | `plots/fig2.py` | Nucleus area next to high minus low GFAP, per animal; chance band = ±chance_band_pct |
| Fig2i | `plots/fig2.py` | Long-axis change observed against that predicted if only a constant rim of NeuN were lost, 100–300 µm, per animal |
| Fig3a | `plots/fig3.py` | All 59 arrays on the first two principal axes of the 2,000 most variable genes (no group labels used) |
| Fig3b | `plots/fig3.py` | Each array projected on the 1-week implant–craniotomy direction relative to same-week craniotomy, as % of the 1-week implant mean; craniotomy rows (each against the other craniotomy arrays of its week) give the grey band |
| Fig3c | `plots/fig3.py` | log2 fold change against same-week craniotomy at 1 and 18 weeks |
| Fig3d | `plots/fig3.py` | UMAP of the 51,896 nuclei of the 21 animals with Gfap transcripts per 10,000 counts; the plot smooths the value over neighbouring nuclei per group |
| Fig3d_fold | `plots/fig3.py` | Per-animal Gfap (log2 against the unoperated mean); the label per group is 2^(mean of animals) |
| Fig4a | `plots/fig4.py` | The rat cortex reference: UMAP of 145,128 nuclei with subclass and source study (the study column is used for Supplementary Fig. 4a) |
| Fig4b | `plots/fig4.py` | UMAP of neuronal nuclei by type |
| Fig4c | `plots/fig4.py` | Share of each of 76 fine neuronal states in unoperated (median of animals) and operated animals |
| Fig4d | `plots/fig4.py` | Neuronal composition per animal: excitatory types as % of excitatory neurons, interneuron types as % of interneurons |
| Fig4e | `plots/fig4.py` | UMAP of 17,319 sorted NeuN-negative nuclei by population (also used for Fig. 4f, 4h and Supplementary Fig. 5c) |
| Fig4f | `plots/fig4.py` | Newly formed oligodendrocytes as % of the oligodendrocyte lineage per animal; nuclei for the maps are in sheet Fig4e |
| Fig4g | `plots/fig4.py` | Arrays: mean log2 signal of Gpr17, Bcas1, Enpp6, Tcf7l2, Tns3, Itpr2, Bmp4, Neu4, Fyn, relative to the mean of the craniotomy arrays of the same week |
| Fig4h | `plots/fig4.py` | Microglial nuclei with Cd74 and core identity (P2ry12+Cx3cr1+Csf1r+Tmem119) counts; label per animal = 100 × sum(Cd74) / sum(core) |
| Fig4i | `plots/fig4.py` | Arrays: mean log2 signal of Cd74, RT1-Da, RT1-Db1, relative to the mean of the craniotomy arrays of the same week |
| Fig5a | `plots/fig5.py` | One draw of the recording model around a central contact (±170 µm shown), by state of each neuron |
| Fig5b | `plots/fig5.py` | Measured NeuN density beside the track and the model's isolated units, multi-unit crossings and background power on a central contact, % of healthy |
| Fig5c | `plots/fig5.py` | Median amplitude of the units still detected under five ways of losing units (healthy = 1) |
| Fig5d | `plots/fig5.py` | Change in isolated units when amplitude scales with the measured nucleus-area ratio (γ = 1), no neuron removed; range = measured shift ± 1 animal SD |
| Fig5e | `plots/fig5.py` | Decoding accuracy of the lesioned circuit against a healthy circuit thinned to the same number of neurons, every seed-run and time point |
| Fig5f | `plots/fig5.py` | Unit yield per contact relative to week 1 (recorded, two rats pooled as published) and the model relative to 5 days (mean ± seed SD) |
| Fig5g | `plots/fig5.py` | Neuropixels in rat cortex: units per electrode and their amplitude relative to each implant's own days 3–7 (plotted on log2 axis) |
| Fig6d | `plots/fig6.py` | Four measured courses on a common time axis (programme values from Fig. 3b) |
| SuppFig1 | `plots/supp.py` | NeuN and GFAP against distance at 6, 16 and 50 µm, mean of animals per time point |
| SuppFig2a | `plots/supp.py` | Near minus far median log2 NeuN intensity per animal; grey band = floor_mean ± 2 floor_sd |
| SuppFig2b_c | `plots/supp.py` | GFAP intensity and Iba1-positive cell density against distance, per animal, around the 6 µm probe and the 12–50 µm probes; 5 days to 18 weeks |
| SuppFig2d | `plots/supp.py` | Mean over the rings 123–308 µm relative to the far field, per animal, and log2 of thick over 6 µm |
| SuppFig3a | `plots/supp.py` | Same values as Fig. 3a; the plot colours the arrays by arm |
| SuppFig3b | `plots/supp.py` | Share of between-animal variance in neuronal expression explained by each recorded covariate, against the 95th percentile with shuffled labels |
| SuppFig3c | `plots/supp.py` | Clock-gene scores of each animal's neurons (mean z of Dbp, Nr1d2, Tef, Per3, Ciart; and of Bmal1, Npas2, Clock) against the hour of death; the plot fits a 24-h cosine |
| SuppFig3d | `plots/supp.py` | Share of excitatory neurons expressing activity-dependent genes against the hour of death; the plot fits a 24-h cosine to the log share |
| SuppFig3e | `plots/supp.py` | Excitatory nuclei on the UMAP, animals killed before 11:30 and after 13:30; active = at least 14 activity-gene counts at 800 counts per nucleus (as Supplementary Fig. 3d); the plot smooths the share over neighbouring nuclei |
| SuppFig4b | `plots/supp.py` | Per library not in the reference: share of nuclei given the same subclass by the deposited model and by the model refitted without the study |
| SuppFig4c | `plots/supp.py` | Source-study annotation against transferred subclass (deposited model), nuclei per pair |
| SuppFig4d | `plots/supp.py` | Agreement with the source annotation per author type and library, for both models |
| SuppFig5a | `plots/supp.py` | Share of nuclei set aside against glial transcripts on the animal's nuclei |
| SuppFig5b | `plots/supp.py` | Operated minus unoperated log2 for three gene sets in retained and set-aside nuclei |
| SuppFig5c | `plots/supp.py` | Glial nuclei by condition |
| SuppFig6 | `plots/supp.py` | Retrained accuracy of the electrode set minus the measured-lesion run with the same seed, per seed |

Time points are `4h`, `5d`, `2wk`, `8wk`, `18wk` after implantation and `stab_1wk` (stab without a retained device, 1 week). Units and normalisations are in the column names.

## Repository layout

```
make_plots.py                     runs every plot
plots/common.py                   reads the source data; shared palettes and style
plots/fig1.py … plots/fig6.py     main-figure plots
plots/supp.py                     supplementary-figure plots
source_data/SourceData_toy.xlsx   synthetic stand-in for the published source data
```

Requirements: Python ≥ 3.9 with numpy, pandas, matplotlib, scipy and openpyxl (`requirements.txt`).

## Citation

If you use this code or the source data, please cite the article (reference to be added on publication).

## Licence

Code: MIT licence (`LICENSE`). Source data published with the article: Creative Commons Attribution 4.0 International (CC BY 4.0).

## Contact

Kevin Joseph, Laboratory for NeuroEngineering, Department of Neurosurgery, Medical Center – University of Freiburg. For questions about the code, please open an issue.
