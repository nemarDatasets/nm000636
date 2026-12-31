[![DOI](https://img.shields.io/badge/DOI-10.82901%2Fnemar.nm000636-blue)](https://doi.org/10.82901/nemar.nm000636)

# Causal Cortical and Thalamic Connections in the Human Brain

This BIDS iEEG derivative contains **trial-averaged CCEPs** from single-pulse electrical stimulation in all 27 participants. It includes the time-domain responses from Zenodo v4. Continuous raw recordings, individual trials, time-frequency matrices, UMAP inputs and results, brain surfaces, cohort tables, figures, figure source data and the authors’ analysis scripts are outside this conversion.

## Source

Dian Lyu, *Causal Cortical and Thalamic Connections in the Human Brain*, Zenodo version 4, https://zenodo.org/records/16939708 (DOI 10.5281/zenodo.16939708). The data are licensed under CC-BY-4.0. See LICENSE for the terms.

The accompanying paper is Lyu et al., *Mapping human thalamocortical connectivity with electrical stimulation and recording*, Nature Neuroscience (2025), https://doi.org/10.1038/s41593-025-02009-x.

## Recordings and events

The study acquired intracranial signals at 1000 Hz with a Nihon Kohden system. The authors describe notch filtering at 60, 120 and 180 Hz, artifact exclusion and bipolar re-referencing. The deposited averages are baseline z-scores sampled at 1000 Hz. Their values are dimensionless, with units recorded as `n/a`.

The conversion used `zccep_clean` in `DATA/CCEP/time_domain/CCEP_all_flat_meanTr_cleaned.mat` and the corresponding rows of `DATA/metaTable.csv` from DATA.zip. The 275336 traces are grouped by participant, stimulation block and stimulated bipolar pair into 1852 BrainVision recordings (27 subjects, 0 session directories). Each run contains one averaged epoch. The 1.1323 hours total represents the duration of these averages.

The source overview describes a window ending at +1000 ms. The converted matrix has 2201 samples per trace. At 1000 Hz with stimulation at zero-based sample 200, the samples span −200 through +2000 ms (2.201 seconds of data). For `task-ccep`, the event `single_pulse_stimulation_average` marks this alignment point at 0.2 seconds. The `stim_contact` column identifies the stimulated pair.

The electrode tables give bipolar midpoint coordinates in millimetres from the MNI fields of the source metadata. The study methods identify MNI305 as the MNI space used for electrode localization.

Each SEEG channel represents a response trace for a bipolar recording pair. Repeated names within a run receive numeric suffixes. The per-run channel counts are 75, 82, 88, 89, 99, 101, 103, 111, 112, 119, 122, 125, 131, 138, 140, 141, 142, 143, 148, 149, 153, 154, 155, 156, 157, 171, 181, 195, 205, 1143 and 1152. Traces flagged in `badChan` or lacking finite samples have status `bad`.

The grouping and export logic is in `code/conv_lyu.py`. It requires the source data and a separate BrainVision writer module (`bv`). The conversion checks in `code/conversion_report.json` compare exported values with the source after float32 conversion. The QC summary is in `derivatives/neuralreport/report.html`.

## Ethics

Lyu et al., [Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12664536/), state

> Before their involvement, all participants provided written informed consent, and the study protocol was approved by the institutional review board for human experimentation.

## Directory layout

- `dataset_description.json`, `participants.tsv` and `participants.json` describe the dataset and per-participant run counts.
- `sub-*/ieeg/` contains the BrainVision header (.vhdr), markers (.vmrk), samples (.eeg), iEEG JSON sidecar, channels and events tables for each run. Each participant also has an electrode table and coordinate-system JSON file.
- `space-Other_electrodes.json` and `task-ccep_events.json` provide shared metadata for electrodes and events.
- `code/` contains the converter and conversion reports. `derivatives/neuralreport/` contains the quality control report and summary.

## Ethics

The associated paper reports generic IRB approval without naming a specific institutional review board or protocol number.
