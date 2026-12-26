#!/usr/bin/env python3
"""BIDS-iEEG (BrainVision) conversion script for Lyu et al. 2025 Nat Neurosci (Zenodo 10.5281/zenodo.16939708, CC-BY-4.0,
'Causal Cortical and Thalamic Connections in the Human Brain', Stanford).
Source: DATA/CCEP/time_domain/CCEP_all_flat_meanTr_cleaned.mat `zccep_clean` (MATLAB 275,336 traces x 2201 samples):
trial-AVERAGED single-pulse CCEPs, z-scored to the pre-stimulus baseline, one row per (subject, stimulation pair, bipolar
recording pair) in DATA/metaTable.csv order; Fs 1000 Hz (scripts: fs = 1000), stimulation at sample 200 (scripts: onset 200 ms).
Per (subject, stimulation block/pair) one run with the recording pairs as channels. badChan = trace indices flagged bad by the
authors (status bad). Averaged voltage responses kept as released. Read-only on the source.
Usage: conv_lyu.py <dest tree>   prints CONVERT_DONE on success."""
import os, sys, csv, json, collections, shutil
import numpy as np, h5py
sys.path.insert(0, '<PATH_TO_DATA>')
from bv import wtsv, wjson, write_brainvision
S = '<PATH_TO_DATA>'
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
                             comment='Lyu 2025 zccep_clean: trial-averaged CCEP, z-scored to pre-stimulus baseline; stimulation at sample 200', tool='conv_lyu.py')
    ok = bool(np.array_equal(np.isnan(back), np.isnan(x))) and float(np.nanmax(np.abs(back - x)) if np.isfinite(x).any() else 0) == 0
    status = ['bad' if (i in bad or not np.isfinite(A[:, i]).any()) else 'good' for i in idx]
    wjson(f'{dd}/{base}.json', {
        'TaskName': 'ccep', 'Manufacturer': 'Nihon Kohden', 'TaskDescription': 'Single-pulse electrical stimulation of one bipolar contact pair (cortical or thalamic); responses averaged over trials and z-scored to the pre-stimulus baseline by the authors.',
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
    rep['runs'].append({'bids': f'{sub}/ieeg/{base}.vhdr', 'stim_contact': stim, 'n_channels': len(names),
                        'n_bad': status.count('bad'), 'roundtrip_exact_vs_float32': ok})
for sub, ch in elec.items():
    dd = f'{T}/{sub}/ieeg'
    wtsv(f'{dd}/{sub}_space-Other_electrodes.tsv', ['name', 'x', 'y', 'z', 'size', 'region_label', 'yeo7'], [[n] + v[:3] + ['n/a'] + v[3:] for n, v in sorted(ch.items())])
    wjson(f'{dd}/{sub}_space-Other_coordsystem.json', {'iEEGCoordinateSystem': 'Other', 'iEEGCoordinateUnits': 'mm',
          'iEEGCoordinateSystemDescription': 'MNI coordinates of the bipolar recording-pair midpoint as released (metaTable MNIin_coord_*); template variant not stated.'})
wjson(f'{T}/space-Other_electrodes.json', {'region_label': {'Description': 'Anatomical label of the recording pair given by the source (JP_label_in)'}, 'yeo7': {'Description': 'Yeo-7 network label of the first recording contact (Yeo7_in1)'}})
wjson(f'{T}/task-ccep_events.json', {'stim_contact': {'Description': 'Stimulated bipolar contact pair (source stim_chan)'}})
wtsv(f'{T}/participants.tsv', ['participant_id', 'n_runs'], [[smap[s], runs_per[smap[s]]] for s in subs])
for filename in ('participants.json', 'dataset_description.json', 'README.md'):
    shutil.copy(os.path.join(os.path.dirname(__file__), '..', filename), T)
nr = len(rep['runs']); hrs = nr * NT / FS / 3600
rt_all = nr > 0 and all(r['roundtrip_exact_vs_float32'] for r in rep['runs'])
summ = {'rt_all': rt_all, 'n_runs_report': nr, 'hours_report': hrs, 'union_hours': hrs, 'n_subjects': len(subs), 'n_recordings': nr,
        'recording_types': ['epoched'], 'n_traces': len(meta), 'n_bad_traces_flagged': len(bad), 'staged_by': 'code/conv_lyu.py'}
wjson(f'{T}/code/summary.json', summ); wjson(f'{T}/code/conversion_report.json', rep)
shutil.copy(__file__, f'{T}/code/conv_lyu.py')
print('Conversion summary', json.dumps(summ))
if not rt_all: sys.exit(1)
print('CONVERT_DONE')
