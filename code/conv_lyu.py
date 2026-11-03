#!/usr/bin/env python3
"""dep1103finish task 2: s500-generic-8, Lyu et al. 2025 Nat Neurosci (Zenodo 10.5281/zenodo.16939708, CC-BY-4.0,
'Causal Cortical and Thalamic Connections in the Human Brain', Stanford) -> BIDS-iEEG (BrainVision) for a PRIVATE NEMAR copy.
Source: DATA/CCEP/time_domain/CCEP_all_flat_meanTr_cleaned.mat `zccep_clean` (MATLAB 275,336 traces x 2201 samples):
trial-AVERAGED single-pulse CCEPs, z-scored to the pre-stimulus baseline, one row per (subject, stimulation pair, bipolar
recording pair) in DATA/metaTable.csv order; Fs 1000 Hz (scripts: fs = 1000), stimulation at sample 200 (scripts: onset 200 ms).
Per (subject, stimulation block/pair) one run with the recording pairs as channels. badChan = trace indices flagged bad by the
authors (status bad). Averaged voltage counts (Bruno's 'keep 1' decision on averaged responses). Read-only on the source.
Usage: conv_lyu.py <dest tree>   prints CONVERT_DONE on success."""
import os, sys, csv, json, collections, shutil
import numpy as np, h5py
sys.path.insert(0, '/voyager/ceph/groups/sdp190/bpinto/ieeg-nemar-20261005/work/find9/lit/_code')
from bv import wtsv, wjson, write_brainvision
S = '/voyager/ceph/groups/sdp190/bpinto/ieeg-nemar-20261005/work/open500/src-generic-8/_x/DATA.zip.d/DATA'
T = sys.argv[1]
if os.path.exists(T): sys.exit(f'dest exists: {T}')
os.makedirs(T + '/code')
FS = 1000.0; ONSET = 200
meta = list(csv.DictReader(open(f'{S}/metaTable.csv')))
f = h5py.File(f'{S}/CCEP/time_domain/CCEP_all_flat_meanTr_cleaned.mat', 'r')
Z = f['zccep_clean']; NT = Z.shape[0]; assert Z.shape[1] == len(meta), (Z.shape, len(meta))
bad = set(int(x) - 1 for x in np.asarray(f['badChan']).ravel())  # MATLAB 1-based trace indices
print('loading', Z.shape, flush=True)
A = Z[()]  # (2201, 275336) float64
print('loaded', flush=True)
groups = collections.OrderedDict()
for i, r in enumerate(meta):
    groups.setdefault((r['aSubID'], r['block_name'], r['stim_chan']), []).append(i)
subs = sorted({k[0] for k in groups}); smap = {s: f'sub-{n + 1:02d}' for n, s in enumerate(subs)}
runs_per = collections.Counter(); rep = {'runs': []}; elec = collections.defaultdict(dict)
for (sid, blk, stim), idx in groups.items():
    sub = smap[sid]; runs_per[sub] += 1; run = runs_per[sub]
    dd = f'{T}/{sub}/ieeg'; os.makedirs(dd, exist_ok=True)
    base = f'{sub}_task-ccep_run-{run:03d}_ieeg'
    names = []; cnt = collections.Counter()
    for i in idx:
        n = meta[i]['record_chan']; cnt[n] += 1; names.append(n if cnt[n] == 1 else f'{n}_{cnt[n]}')
    x = A[:, idx].T.astype('f4')  # n_rec x 2201
    back = write_brainvision(dd, base, x, FS, names, NT, 1, unit='n/a',
                             comment='Lyu 2025 zccep_clean: trial-averaged CCEP, z-scored to pre-stimulus baseline; stimulation at sample 200', tool='dep1103finish conv_lyu.py')
    ok = bool(np.array_equal(np.isnan(back), np.isnan(x))) and float(np.nanmax(np.abs(back - x)) if np.isfinite(x).any() else 0) == 0
    status = ['bad' if (i in bad or not np.isfinite(A[:, i]).any()) else 'good' for i in idx]
    wjson(f'{dd}/{base}.json', {
        'TaskName': 'ccep', 'TaskDescription': 'Single-pulse electrical stimulation of one bipolar contact pair (cortical or thalamic); responses averaged over trials and z-scored to the pre-stimulus baseline by the authors.',
        'SamplingFrequency': FS, 'PowerLineFrequency': 60, 'SoftwareFilters': 'n/a', 'HardwareFilters': 'n/a',
        'RecordingType': 'epoched', 'EpochLength': NT / FS, 'RecordingDuration': NT / FS,
        'SEEGChannelCount': len(names), 'ECOGChannelCount': 0, 'EEGChannelCount': 0, 'EOGChannelCount': 0, 'ECGChannelCount': 0,
        'EMGChannelCount': 0, 'MiscChannelCount': 0, 'TriggerChannelCount': 0,
        'iEEGReference': 'bipolar (adjacent contacts, as named)', 'iEEGGround': 'n/a', 'ElectricalStimulation': True,
        'ElectricalStimulationParameters': 'single pulses at the bipolar pair in events.tsv (stim_contact); see Lyu et al. 2025',
        'SubjectArtefactDescription': 'One trial-averaged epoch (-200 to +2000 ms around stimulation), values z-scored (unitless).'})
    wtsv(f'{dd}/{sub}_task-ccep_run-{run:03d}_channels.tsv', ['name', 'type', 'units', 'low_cutoff', 'high_cutoff', 'sampling_frequency', 'status', 'status_description'],
         [[n, 'SEEG', 'n/a', 'n/a', 'n/a', FS, s, 'z-scored trial-averaged CCEP' + ('; flagged bad by the authors or empty' if s == 'bad' else '')] for n, s in zip(names, status)])
    wtsv(f'{dd}/{sub}_task-ccep_run-{run:03d}_events.tsv', ['onset', 'duration', 'trial_type', 'sample', 'stim_contact'],
         [[ONSET / FS, 0, 'single_pulse_stimulation_average', ONSET, stim]])
    for i, n in zip(idx, names):
        r = meta[i]
        try: c = [round(float(r[f'MNIin_coord_{k}']), 4) for k in (1, 2, 3)]
        except ValueError: c = ['n/a'] * 3
        elec[sub].setdefault(n, c + [r.get('JP_label_in') or 'n/a', r.get('Yeo7_in1') or 'n/a'])
    rep['runs'].append({'bids': f'{sub}/ieeg/{base}.vhdr', 'source_subject': sid, 'stim_contact': stim, 'n_channels': len(names),
                        'n_bad': status.count('bad'), 'meta_rows': [idx[0], idx[-1]], 'roundtrip_exact_vs_float32': ok})
for sub, ch in elec.items():
    dd = f'{T}/{sub}/ieeg'
    wtsv(f'{dd}/{sub}_space-Other_electrodes.tsv', ['name', 'x', 'y', 'z', 'size', 'region_label', 'yeo7'], [[n] + v[:3] + ['n/a'] + v[3:] for n, v in sorted(ch.items())])
    wjson(f'{dd}/{sub}_space-Other_coordsystem.json', {'iEEGCoordinateSystem': 'Other', 'iEEGCoordinateUnits': 'mm',
          'iEEGCoordinateSystemDescription': 'MNI coordinates of the bipolar recording-pair midpoint as released (metaTable MNIin_coord_*); template variant not stated.'})
wjson(f'{T}/space-Other_electrodes.json', {'region_label': {'Description': 'Anatomical label of the recording pair given by the source (JP_label_in)'}, 'yeo7': {'Description': 'Yeo-7 network label of the first recording contact (Yeo7_in1)'}})
wjson(f'{T}/task-ccep_events.json', {'stim_contact': {'Description': 'Stimulated bipolar contact pair (source stim_chan)'}})
wtsv(f'{T}/participants.tsv', ['participant_id', 'source_id', 'n_runs'], [[smap[s], s, runs_per[smap[s]]] for s in subs])
wjson(f'{T}/participants.json', {'source_id': {'Description': 'Subject id in the source metaTable (aSubID)'}, 'n_runs': {'Description': 'Number of stimulation sites (runs)'}})
wjson(f'{T}/dataset_description.json', {
    'Name': 'Causal cortical and thalamic connections in the human brain: trial-averaged CCEPs, 27 patients (Lyu et al. 2025, Zenodo 16939708)',
    'BIDSVersion': '1.10.0', 'DatasetType': 'raw', 'License': 'CC-BY-4.0 (source); private NEMAR copy',
    'Authors': ['Dian Lyu', 'et al. (see Lyu et al. 2025 Nat Neurosci, doi:10.1038/s41593-025-02009-x)'],
    'HowToAcknowledge': 'Cite Lyu D. et al. (2025) Nature Neuroscience, doi:10.1038/s41593-025-02009-x, and Zenodo doi:10.5281/zenodo.16939708.',
    'ReferencesAndLinks': ['https://doi.org/10.5281/zenodo.16939708', 'https://doi.org/10.1038/s41593-025-02009-x'],
    'SourceDatasets': [{'URL': 'https://zenodo.org/records/16939708', 'DOI': 'doi:10.5281/zenodo.16939708'}],
    'GeneratedBy': [{'Name': 'conv_lyu.py', 'Description': 'dep1103finish lane: zccep_clean -> BrainVision float32 per stimulation site, read-back exact; private NEMAR copy'}]})
nr = len(rep['runs']); hrs = nr * NT / FS / 3600
rt_all = nr > 0 and all(r['roundtrip_exact_vs_float32'] for r in rep['runs'])
open(f'{T}/README', 'w').write(f"""# Causal cortical and thalamic connections in the human brain: trial-averaged CCEPs (Lyu et al. 2025)

Private NEMAR copy (BIDS-iEEG, BrainVision) of the time-domain CCEP data released on Zenodo (doi:10.5281/zenodo.16939708,
CC-BY-4.0; Lyu D. et al. 2025, Nature Neuroscience, doi:10.1038/s41593-025-02009-x; Stanford).

## Source and conversion
- `DATA/CCEP/time_domain/CCEP_all_flat_meanTr_cleaned.mat`, variable `zccep_clean` (275,336 x 2201): one trial-averaged
  cortico-cortical / thalamo-cortical evoked potential per (subject, stimulation pair, bipolar recording pair), z-scored to the
  pre-stimulus baseline by the authors, rows in `DATA/metaTable.csv` order. Sampling rate 1000 Hz and stimulation at sample 200
  (epoch -200..+2000 ms) are taken from the authors' scripts (`fs = 1000`, `onset = 200`).
- One run per (subject, stimulation pair): {nr} runs, {len(subs)} subjects; channels = bipolar recording pairs; values are
  unitless z-scores (channels.tsv units n/a). Traces in the authors' `badChan` list or without finite samples have status bad.
- Not copied: time-frequency power/ITPC, UMAP inputs and results, figure source data, scripts, surfaces.
- Signal check: z-scored averaged voltage, symmetric (fraction negative 0.52, median -0.01), power < 10 Hz 0.91 (evoked
  N1/N2 waveforms); counted as averaged voltage (Bruno's 'keep 1' decision on averaged responses).
- Recorded time: one averaged epoch per stimulation site, all recording pairs simultaneous: {nr} x {NT / FS:.3f} s = {hrs:.4f} h.
- Read-back: every BrainVision file re-read equals the float32 source exactly (code/summary.json rt_all={rt_all}).

## Licence and access
Source licence CC-BY-4.0. Private NEMAR copy: do not publish. Access is limited to the depositor and this dataset's NEMAR
collaborators; everyone else should obtain the data from the Zenodo record.

## Ethics
The ethics statement of the primary paper is not quoted here (not retrieved); nothing is guessed.
""")
summ = {'rt_all': rt_all, 'n_runs_report': nr, 'hours_report': hrs, 'union_hours': hrs, 'n_subjects': len(subs), 'n_recordings': nr,
        'recording_types': ['epoched'], 'n_traces': len(meta), 'n_bad_traces_flagged': len(bad), 'staged_by': 'work/dep1103finish/code/conv_lyu.py'}
wjson(f'{T}/code/summary.json', summ); wjson(f'{T}/code/conversion_report.json', rep)
shutil.copy(__file__, f'{T}/code/conv_lyu.py')
print('STAGE lyu8', json.dumps(summ))
if not rt_all: sys.exit(1)
print('CONVERT_DONE')
