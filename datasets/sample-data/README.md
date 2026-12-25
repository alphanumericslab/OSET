# Sample records

Real recordings used by the MATLAB and Python examples, notebooks and tests of OSET. The same
files are used, in the same way, by both languages. Synthetic signals are not stored here.

## Format

Every record is a MATLAB v4 MAT-file, readable by MATLAB, Octave, SciPy (`scipy.io.loadmat`) and
most other tools. It holds at least these variables:

| Variable | Content |
| --- | --- |
| `data` | samples, channels x samples (one row per channel) |
| `fs` | sampling frequency in Hz |
| `description` | what the record is: source database, content, channels, units |

Some records have more variables, listed in the table below:

- `channel_names`: comma-separated channel names, in the row order of `data`.
- `units`: comma-separated physical unit of each channel (e.g. `mV`), in the row order of `data`,
  when the source states it.
- `adc_gain`, `adc_zero`: for records kept as integer ADC samples (`int16`, or `int32` when the
  legacy values need more than 16 bits): physical value = (data - adc_zero) ./ adc_gain, per
  channel. MATLAB `load` returns double; SciPy returns the integer type (cast with
  `.astype(float)`). A few records keep float32 samples when that is lossless for the legacy data.
- `ann_*`: annotations, as 1-based sample indices (MATLAB convention; subtract 1 in Python).
- other record-specific signals, explained in the description.

`fs` is NaN when the sampling rate is not documented; the description then says so.

## Names

A record is named `<modality>_<NNNN>.mat`. Names are unique across the repository; the leading digit
of the four is the collection:

| Leading digit | Collection | Names |
| --- | --- | --- |
| 0 | this folder (`datasets/sample-data`) | `ecg_0001`, `fetal_ecg_0001`, ... numbered 0001, 0002, ... within each modality |
| 1 | the Tokarev noninvasive fetal ECG dataset ([`../tokarev-fetal-ecg-dataset/`](../tokarev-fetal-ecg-dataset/), same record format, its own README) | `fetal_ecg_1001` to `fetal_ecg_1026`, and `fetal_ecg_10KK_processed` |

The modalities and the order of the numbers in this folder:

| Prefix | Modality | Order of the numbers |
| --- | --- | --- |
| `ecg_` | adult ECG (single and multichannel, PTB, QTDB, PTB-XL, maternal reference ECG, filtered ECG) | single-lead records, then 2-lead, 12-lead, 15-lead (PTB), body-surface, maternal ECG |
| `fetal_ecg_` | fetal ECG: abdominal maternal/fetal mixtures and extracted fetal ECGs | multichannel mixtures, single-channel mixtures, recording A (abdominal channel, extracted fetal ECGs, five short segments), recording B (five short segments), other extracted fetal ECGs, NIFECGDB extraction, denoised fetal ECG |
| `eeg_` | EEG (with an EOG reference channel at most), ERP | single channel, Bonn, 31-channel, ERP and its templates |
| `eeg_ecg_` | multimodal EEG/EOG with ECG | EEG + ECG, EEG + EOG + ECG, I-CARE EEG + ECG (10000 samples) |
| `ehg_` | electrohysterogram | TPEHGT records, then Icelandic EHG records |
| `scg_` | seismocardiogram | |
| `speech_` | speech | |
| `noise_` | noise recordings | NSTDB baseline wander, electrode motion and muscle artifact, two 60 Hz dominated recordings |

Related records (the same recording or subject) are numbered next to each other and their
descriptions name each other. Names carry no subject initials, dates or database record
numbers. The records of OSET v4 and earlier were renamed in v5.0.0 (the v4 files are kept on the
branch `v4-archived` of the repository).

The noise records `noise_0001` to `noise_0003` are also shipped inside the toolboxes
(`python/src/oset/data`, `matlab/tools/generic/noise/data`, under their earlier names
`nstdb_*.mat`), because the functions that use them must work from an installed package; those copies are byte-identical to the records here.
Filter coefficients are in
[`../predesigned/`](../predesigned/).

## Loading

MATLAB (after `setup_oset`, which puts this folder on the path):

```matlab
rec = load('fetal_ecg_0001.mat');   % rec.data (8 x 2500), rec.fs (250), rec.description
```

Python (`python/examples/oset_examples.py`):

```python
from oset_examples import load_sample
rec = load_sample("fetal_ecg_0001")  # rec["data"] (8 x 2500, float), rec["fs"], rec["description"]
```

or, with SciPy only: `scipy.io.loadmat("fetal_ecg_0001.mat")`.

Records in other formats are converted to this one. WFDB records of PhysioNet, for example, are
read with [WFDB-x](https://wfdb-x.org) (see `matlab/examples/io/example_read_wfdb_record.m` and its Python twin) and saved
with their integer samples, `adc_gain`, `adc_zero`, `units` and `channel_names`.

## Adding a record

1. Save the record in this folder under the next free number of its modality, in MATLAB v4
   format, with the variables above (variable names of at most 19 characters, the v4 limit):
   `save('ecg_0014.mat', 'data', 'fs', 'description', '-v4')` in MATLAB, or
   `scipy.io.savemat("ecg_0014.mat", {...}, format="4")` in Python. The description states the
   source, the content, the channels and the units, without subject identifiers or dates.
2. Run `python devtools/sample_data_inventory.py` (from the repository root) to update this list.

Recordings recovered from the authors' machines for some research scripts of `under-development/`,
in their original format, are kept outside the public folder until they are verified and converted
to the format above. They are not part of this release.

The records converted from the legacy OSET sample files keep the data of OSET v4 (branch
`v4-archived`).

## Records


| Record | Modality | Channels x samples | fs (Hz) | Duration | Units | Source | Extra variables |
| --- | --- | --- | --- | --- | --- | --- | --- |
| [`ecg_0001`](#ecg_0001) | ECG | 1 x 20000 | 1000 | 20.0 s | not documented | not documented |  |
| [`ecg_0002`](#ecg_0002) | ECG | 1 x 20000 | 1000 | 20.0 s | not documented | not documented |  |
| [`ecg_0003`](#ecg_0003) | ECG | 1 x 20000 | - | - | not documented | not documented |  |
| [`ecg_0004`](#ecg_0004) | ECG | 2 x 1108 | 128 | 8.7 s | not documented | not documented |  |
| [`ecg_0005`](#ecg_0005) | ECG | 2 x 224993 | 250 | 15.0 min | mV | QTDB (PhysioNet) | `ann_p_on`, `ann_p`, `ann_p_off`, `ann_qrs_on`, `ann_r`, `ann_qrs_off`, `ann_t_on`, `ann_t`, `ann_t_off` |
| [`ecg_0006`](#ecg_0006) | ECG | 12 x 5000 | 500 | 10.0 s | mV | PTB-XL (PhysioNet/CinC Challenge 2021) | `channel_names`, `units`, `adc_gain`, `adc_zero` (int16 data) |
| [`ecg_0007`](#ecg_0007) | ECG | 15 x 38399 | 1000 | 38.4 s | mV | PTB (PhysioNet) | `channel_names` |
| [`ecg_0008`](#ecg_0008) | ECG | 15 x 115200 | 1000 | 115.2 s | mV | PTB (PhysioNet) | `channel_names`, `adc_gain`, `adc_zero` (int16 data) |
| [`ecg_0009`](#ecg_0009) | ECG | 15 x 60000 | 1000 | 60.0 s | mV | PTB (PhysioNet) | `channel_names` |
| [`ecg_0010`](#ecg_0010) | ECG | 15 x 115200 | 1000 | 115.2 s | mV | PTB (PhysioNet) | `channel_names`, `adc_gain`, `adc_zero` (int16 data) |
| [`ecg_0011`](#ecg_0011) | ECG | 15 x 60000 | 1000 | 60.0 s | mV | PTB (PhysioNet) | `channel_names` |
| [`ecg_0012`](#ecg_0012) | ECG | 71 x 40000 | 1000 | 40.0 s | not documented | not documented |  |
| [`ecg_0013`](#ecg_0013) | ECG | 1 x 3701031 | 1600 | 38.6 min | not documented | not documented |  |
| [`eeg_0001`](#eeg_0001) | EEG | 1 x 50000 | 250 | 3.3 min | not documented | not documented |  |
| [`eeg_0002`](#eeg_0002) | EEG | 3 x 4097 | 173.61 | 23.6 s | uV | Bonn EEG | `channel_names`, `phase_legacy` |
| [`eeg_0003`](#eeg_0003) | EEG | 31 x 10000 | 250 | 40.0 s | not documented | not documented |  |
| [`eeg_0004`](#eeg_0004) | EEG | 17 x 134144 | 512 | 4.4 min | not documented | sample ERP data of M. Congedo |  |
| [`eeg_0005`](#eeg_0005) | EEG | 16 x 128 | 512 | 0.2 s | not documented | sample ERP data of M. Congedo |  |
| [`eeg_ecg_0001`](#eeg_ecg_0001) | EEG + ECG | 3 x 75001 | 250 | 5.0 min | not documented | not documented | `channel_names` |
| [`eeg_ecg_0002`](#eeg_ecg_0002) | EEG + ECG | 26 x 15000 | 250 | 60.0 s | not documented | not documented | `channel_names` |
| [`eeg_ecg_0003`](#eeg_ecg_0003) | EEG + ECG | 22 x 10000 | 256 | 39.1 s | physical (unit not documented) | I-CARE (PhysioNet/CinC Challenge 2023) | `channel_names` (float32 data) |
| [`ehg_0001`](#ehg_0001) | EHG | 8 x 35300 | 20 | 29.4 min | mV | TPEHGT (PhysioNet) | `channel_names`, `adc_gain`, `adc_zero` (int16 data) |
| [`ehg_0002`](#ehg_0002) | EHG | 8 x 35280 | 20 | 29.4 min | mV | TPEHGT (PhysioNet) | `channel_names`, `adc_gain`, `adc_zero` (int16 data) |
| [`ehg_0003`](#ehg_0003) | EHG | 8 x 36000 | 20 | 30.0 min | mV | TPEHGT (PhysioNet) | `channel_names`, `adc_gain`, `adc_zero` (int16 data) |
| [`ehg_0004`](#ehg_0004) | EHG | 8 x 36000 | 20 | 30.0 min | mV | TPEHGT (PhysioNet) | `channel_names`, `adc_gain`, `adc_zero` (int16 data) |
| [`ehg_0005`](#ehg_0005) | EHG | 16 x 100000 | 200 | 8.3 min | mV | Icelandic EHG (PhysioNet ehgdb) | `channel_names`, `adc_gain`, `adc_zero` (int16 data) |
| [`ehg_0006`](#ehg_0006) | EHG | 16 x 817000 | 200 | 68.1 min | mV | Icelandic EHG (PhysioNet ehgdb) | `channel_names`, `adc_gain`, `adc_zero` (int16 data) |
| [`fetal_ecg_0001`](#fetal_ecg_0001) | fetal ECG | 8 x 2500 | 250 | 10.0 s | not documented | DaISy |  |
| [`fetal_ecg_0002`](#fetal_ecg_0002) | fetal ECG | 5 x 300000 | 1000 | 5.0 min | not documented | not documented | `fetal_ecg_source` |
| [`fetal_ecg_0003`](#fetal_ecg_0003) | fetal ECG | 1 x 20000 | 1000 | 20.0 s | not documented | not documented |  |
| [`fetal_ecg_0004`](#fetal_ecg_0004) | fetal ECG | 1 x 40000 | 1000 | 40.0 s | not documented | not documented |  |
| [`fetal_ecg_0005`](#fetal_ecg_0005) | fetal ECG | 1 x 15000 | 1000 | 15.0 s | not documented | not documented |  |
| [`fetal_ecg_0006`](#fetal_ecg_0006) | fetal ECG | 1 x 3701031 | 1600 | 38.6 min | not documented | not documented |  |
| [`fetal_ecg_0007`](#fetal_ecg_0007) | fetal ECG | 1 x 100000 | 1600 | 62.5 s | not documented | not documented |  |
| [`fetal_ecg_0008`](#fetal_ecg_0008) | fetal ECG | 1 x 160000 | 1600 | 100.0 s | not documented | not documented |  |
| [`fetal_ecg_0009`](#fetal_ecg_0009) | fetal ECG | 1 x 16000 | 1600 | 10.0 s | not documented | not documented |  |
| [`fetal_ecg_0010`](#fetal_ecg_0010) | fetal ECG | 1 x 16000 | 1600 | 10.0 s | not documented | not documented |  |
| [`fetal_ecg_0011`](#fetal_ecg_0011) | fetal ECG | 1 x 16000 | 1600 | 10.0 s | not documented | not documented |  |
| [`fetal_ecg_0012`](#fetal_ecg_0012) | fetal ECG | 1 x 16000 | 1600 | 10.0 s | not documented | not documented |  |
| [`fetal_ecg_0013`](#fetal_ecg_0013) | fetal ECG | 1 x 16000 | 1600 | 10.0 s | not documented | not documented |  |
| [`fetal_ecg_0014`](#fetal_ecg_0014) | fetal ECG | 1 x 16000 | 1600 | 10.0 s | not documented | not documented |  |
| [`fetal_ecg_0015`](#fetal_ecg_0015) | fetal ECG | 1 x 16000 | 1600 | 10.0 s | not documented | not documented |  |
| [`fetal_ecg_0016`](#fetal_ecg_0016) | fetal ECG | 1 x 16000 | 1600 | 10.0 s | not documented | not documented |  |
| [`fetal_ecg_0017`](#fetal_ecg_0017) | fetal ECG | 1 x 16000 | 1600 | 10.0 s | not documented | not documented |  |
| [`fetal_ecg_0018`](#fetal_ecg_0018) | fetal ECG | 1 x 16000 | 1600 | 10.0 s | not documented | not documented |  |
| [`fetal_ecg_0019`](#fetal_ecg_0019) | fetal ECG | 1 x 74020 | 1600 | 46.3 s | not documented | not documented |  |
| [`fetal_ecg_0020`](#fetal_ecg_0020) | fetal ECG | 1 x 74020 | 1600 | 46.3 s | not documented | not documented |  |
| [`fetal_ecg_0021`](#fetal_ecg_0021) | fetal ECG | 1 x 74020 | 1600 | 46.3 s | not documented | not documented |  |
| [`fetal_ecg_0022`](#fetal_ecg_0022) | fetal ECG | 1 x 74020 | 1600 | 46.3 s | not documented | not documented |  |
| [`fetal_ecg_0023`](#fetal_ecg_0023) | fetal ECG | 1 x 74020 | 1600 | 46.3 s | not documented | not documented |  |
| [`fetal_ecg_0024`](#fetal_ecg_0024) | fetal ECG | 4 x 100000 | 1000 | 100.0 s | not documented | NIFECGDB (PhysioNet) |  |
| [`fetal_ecg_0025`](#fetal_ecg_0025) | fetal ECG | 1 x 2500 | 250 | 10.0 s | not documented | not documented |  |
| [`noise_0001`](#noise_0001) | noise | 2 x 10800 | 360 | 30.0 s | ADC units | NSTDB (PhysioNet) |  |
| [`noise_0002`](#noise_0002) | noise | 2 x 10800 | 360 | 30.0 s | ADC units | NSTDB (PhysioNet) |  |
| [`noise_0003`](#noise_0003) | noise | 2 x 10800 | 360 | 30.0 s | ADC units | NSTDB (PhysioNet) |  |
| [`noise_0004`](#noise_0004) | noise | 2 x 5001 | 2500 | 2.0 s | not documented | not documented | `channel_names` |
| [`noise_0005`](#noise_0005) | noise | 2 x 5001 | 2500 | 2.0 s | not documented | not documented | `channel_names` |
| [`scg_0001`](#scg_0001) | SCG | 1 x 10000 | 100 | 100.0 s | not documented | not documented |  |
| [`speech_0001`](#speech_0001) | speech | 2 x 19512 | 10000 | 2.0 s | not documented | not documented |  |

### ecg_0001

Single-lead adult ECG, 20 s at 1000 Hz (source and units not documented). Legacy OSET sample ECG; three duplicate legacy copies (one a text file with 6 decimals) were merged into this record.

### ecg_0002

Single-lead adult ECG, 20 s (source and units not documented; fs = 1000 Hz inferred from its companion legacy file, now ecg_0001).

### ecg_0003

Lowpass-filtered single-channel ECG, 20000 samples (FilteredECG.mat of the zero-phase lowpass filter notebook of OSET v4). fs is NaN: the sampling rate is not documented. Units not documented.

### ecg_0004

Two-channel ECG, 8.7 s at 128 Hz (source and units not documented). The time column of the legacy file was dropped.

### ecg_0005

QT Database (Laguna et al., 1997; PhysioNet), one record: 2-lead Holter ECG, 15 min at 250 Hz, in mV. ann_* are the manual annotations of 30 beats (P onset, peak and offset; QRS onset, R peak and QRS offset; T onset, peak and offset) as 1-based sample indices. Converted from a legacy OSET MAT-file (variables ecg, fs, t_second and the struct true_position).

### ecg_0006

PTB-XL database (Wagner et al., 2020; PhysioNet), one record as distributed in the PhysioNet/CinC Challenge 2021: standard 12-lead ECG (I, II, III, aVR, aVL, aVF, V1-V6), 10 s at 500 Hz. 16-bit ADC samples (int16); physical value in mV = (data - adc_zero) ./ adc_gain (gain 1000 per mV, zero 0 for every lead; units gives the physical unit of each channel). Converted from a WFDB record (header and MATLAB v4 signal file); the recording date and time of the header were dropped.

### ecg_0007

PTB Diagnostic ECG Database (Bousseljot et al., 1995; PhysioNet), one record: 12 standard leads and the 3 Frank leads, 38.4 s at 1000 Hz, in mV. The time column of the legacy text file was dropped.

### ecg_0008

PTB Diagnostic ECG Database (Bousseljot et al., 1995; PhysioNet), one record: 12 standard leads and the 3 Frank leads (vx, vy, vz), 115.2 s at 1000 Hz. 16-bit ADC samples (int16); physical value in mV = (data - adc_zero) ./ adc_gain. ecg_0009 is another record of the same subject. Converted from a legacy OSET MAT-file (variable val).

### ecg_0009

PTB Diagnostic ECG Database (PhysioNet), one record: 12 standard leads and the 3 Frank leads, 60 s at 1000 Hz, in mV; another record of the same subject as ecg_0008. The time column of the legacy file was dropped.

### ecg_0010

PTB Diagnostic ECG Database (Bousseljot et al., 1995; PhysioNet), one record: 12 standard leads and the 3 Frank leads (vx, vy, vz), the whole 115.2 s record at 1000 Hz (identified 2026-12-22: sample-for-sample equal to the PhysioNet record). 16-bit ADC samples (int16); physical value in mV = (data - adc_zero) ./ adc_gain. From the Gaussian-fit QT demos of the legacy repository (matlab/tools/ecg/qt-interval; 115200 x 15 samples in mV).

### ecg_0011

PTB Diagnostic ECG Database (Bousseljot et al., 1995; PhysioNet), one record: 12 standard leads and the 3 Frank leads (vx, vy, vz), the first 60 s (from 0 s) of a 115.2 s record at 1000 Hz, in mV rounded to 0.001 mV (source confirmed by the maintainer 2026-12-22; record identified the same day: every sample equals the PhysioNet ADC value / 2000 printed to 3 decimals). Two duplicate legacy copies were merged; the time column was dropped.

### ecg_0012

71-channel body-surface ECG recording, 40 s (source and units not documented; fs = 1000 Hz inferred from the 40 s duration). The legacy file was a MAT-file despite its .txt extension.

### ecg_0013

Maternal reference ECG channel of a recording of a pregnant subject (recording A), 38.6 min at 1600 Hz (units not documented). fetal_ecg_0006 is an abdominal channel of the same recording.

### eeg_0001

Single-channel EEG, 200 s (source and units not documented; fs = 250 Hz from the legacy example testKalmanSmoothingPriorsFilter).

### eeg_0002

Bonn University EEG database (Andrzejak et al., Phys. Rev. E 64, 061907, 2001), set Z (surface EEG of healthy volunteers, eyes open), three segments (one per row): 23.6 s each at 173.61 Hz, in microvolts. phase_legacy: the instantaneous phases of the three segments shipped with the EEG phase analysis toolbox demos of the legacy repository (matlab/tools/eeg).

### eeg_0003

31-channel EEG with an EOG channel in the last row, 40 s (source and units not documented; fs = 250 Hz from the legacy example test_eog_removal).

### eeg_0004

P300 ERP recording, 16 EEG channels (rows 1-16) and the trigger channel (row 17: 33285 = target, 33286 = non-target stimulus), 262 s at 512 Hz (units not documented). Sample ERP data provided by Dr. Marco Congedo.

### eeg_0005

Reference ERP templates of eeg_0004 (16 channels x 128 samples, 512 Hz) computed by the reference method. Sample ERP data provided by Dr. Marco Congedo. Transposed from the legacy text file (128 x 16).

### eeg_ecg_0001

EEG (Cz, AF8) with an ECG channel, 300 s (source and units not documented; fs = 250 Hz from the legacy example testECGRemovalFromEEG). Converted from a legacy OSET MAT-file (variables dat and l_name).

### eeg_ecg_0002

EEG (22 channels), EOG (3 channels) and ECG, 60 s (source and units not documented; fs = 250 Hz from the legacy example test_eog_removal). Converted from a legacy OSET MAT-file (variables data, 15000 x 26, colheaders and textdata).

### eeg_ecg_0003

I-CARE database (International Cardiac Arrest REsearch consortium; PhysioNet/CinC Challenge 2023), one recording: EEG (20 channels, 10-20 montage) and 2 ECG channels, 256 Hz, in physical units, float32 (lossless). The first 10000 samples of a 65.1-min segment of the same recording (made by prepare_sample_record.m of the WFDB read/write tests of the legacy repository; variables signal, sampling_rate, channel_names). The segment and the other I-CARE records were removed from the sample data on 2026-12-22.

### ehg_0001

Term-Preterm EHG DataSet with Tocogram (TPEHGT DS; Jager et al., 2018; PhysioNet tpehgt), one record, a recording of a non-pregnant woman (record type: non-pregnant): 8 channels (EHG1-EHG3 and TOCO, each raw and filtered; see channel_names), 29.4 min at 20 Hz. 16-bit ADC samples (int16); physical value in mV = (data - adc_zero) ./ adc_gain. Converted from a wfdb2mat export (under-development/fetal-monitoring-parameters).

### ehg_0002

Term-Preterm EHG DataSet with Tocogram (TPEHGT DS; Jager et al., 2018; PhysioNet tpehgt), one record, a recording of a non-pregnant woman (record type: non-pregnant): 8 channels (EHG1-EHG3 and TOCO, each raw and filtered; see channel_names), 29.4 min at 20 Hz. 16-bit ADC samples (int16); physical value in mV = (data - adc_zero) ./ adc_gain. Converted from a wfdb2mat export (under-development/fetal-monitoring-parameters).

### ehg_0003

Term-Preterm EHG DataSet with Tocogram (TPEHGT DS; Jager et al., 2018; PhysioNet tpehgt), one record, a recording during a pregnancy that ended in a preterm delivery (record type: preterm; the pregnancy records of this database were made at about the 31st week of pregnancy): 8 channels (EHG1-EHG3 and TOCO, each raw and filtered; see channel_names), 30.0 min at 20 Hz. 16-bit ADC samples (int16); physical value in mV = (data - adc_zero) ./ adc_gain. Converted from a wfdb2mat export (under-development/fetal-monitoring-parameters).

### ehg_0004

Term-Preterm EHG DataSet with Tocogram (TPEHGT DS; Jager et al., 2018; PhysioNet tpehgt), one record, a recording during a pregnancy that ended in a term delivery (record type: term; the pregnancy records of this database were made at about the 31st week of pregnancy): 8 channels (EHG1-EHG3 and TOCO, each raw and filtered; see channel_names), 30.0 min at 20 Hz. 16-bit ADC samples (int16); physical value in mV = (data - adc_zero) ./ adc_gain. Converted from a wfdb2mat export (under-development/fetal-monitoring-parameters).

### ehg_0005

Icelandic 16-electrode Electrohysterogram Database (Alexandersson et al., 2015; PhysioNet ehgdb), one record, a labour recording (record type: labour; suspected to be in labour, delivered within 24 hours), the only recording of its participant: 16 channels, 8.3 min at 200 Hz. 16-bit ADC samples (int16); physical value in mV = (data - adc_zero) ./ adc_gain. Converted from a wfdb2mat export (under-development/fetal-monitoring-parameters).

### ehg_0006

Icelandic 16-electrode Electrohysterogram Database (Alexandersson et al., 2015; PhysioNet ehgdb), one record, a pregnancy recording (record type: pregnancy; third trimester, at an antenatal care clinic, not suspected to be in labour), recording 1 of the 3 recordings of its participant: 16 channels, 68.1 min at 200 Hz. 16-bit ADC samples (int16); physical value in mV = (data - adc_zero) ./ adc_gain. Converted from a wfdb2mat export (under-development/fetal-monitoring-parameters); no .info file came with this export, so fs, channel names and gains were taken from the export of ehg_0005 (same database).

### fetal_ecg_0001

DaISy database (De Moor, KU Leuven; https://homes.esat.kuleuven.be/~smc/daisy/): cutaneous potential recording of a pregnant woman, 10 s at 250 Hz; channels 1-5 are abdominal and channels 6-8 thoracic leads (maternal and fetal ECG). Units not documented. The time column of the legacy text file was dropped; a duplicate legacy copy was merged.

### fetal_ecg_0002

Five-channel mixture of maternal and fetal ECG, 300 s at 1000 Hz; fetal_ecg_source is the fetal ECG source signal (source and units not documented). Converted from a legacy OSET MAT-file (variables ECGdata, fs, sourcefECG).

### fetal_ecg_0003

Single-channel abdominal ECG (maternal and fetal), 20 s (fs = 1000 Hz from the legacy example testMECGFECGPlot; units not documented). A duplicate legacy copy was merged.

### fetal_ecg_0004

Single-channel abdominal ECG (maternal and fetal), 40 s (fs = 1000 Hz, as for fetal_ecg_0003; units not documented). A duplicate legacy copy was merged.

### fetal_ecg_0005

Single-channel abdominal ECG (maternal and fetal), 15 s (fs = 1000 Hz, as for fetal_ecg_0003; units not documented). A duplicate legacy copy was merged.

### fetal_ecg_0006

Abdominal ECG channel 1 (maternal and fetal ECG) of a recording of a pregnant subject (recording A), 38.6 min at 1600 Hz (units not documented). ecg_0013 is the maternal reference ECG of the same recording; fetal_ecg_0007 is a fetal ECG extracted from this channel.

### fetal_ecg_0007

Fetal ECG extracted from abdominal channel 1 of recording A (fetal_ecg_0006), 62.5 s at 1600 Hz (units not documented).

### fetal_ecg_0008

Extracted fetal ECG, 100 s at 1600 Hz, of recording A (same legacy recording label as fetal_ecg_0006; fs from the legacy example testFetalHRSeries; units not documented).

### fetal_ecg_0009

Short extracted fetal ECG #1 of recording A (same legacy recording label as fetal_ecg_0006), 10 s (source not documented; fs = 1600 Hz inferred from the 50 Hz mains interference and from the recording-A records; units not documented).

### fetal_ecg_0010

Short extracted fetal ECG #2 of recording A (same legacy recording label as fetal_ecg_0006), 10 s (source not documented; fs = 1600 Hz inferred from the 50 Hz mains interference and from the recording-A records; units not documented).

### fetal_ecg_0011

Short extracted fetal ECG #3 of recording A (same legacy recording label as fetal_ecg_0006), 10 s (source not documented; fs = 1600 Hz inferred from the 50 Hz mains interference and from the recording-A records; units not documented).

### fetal_ecg_0012

Short extracted fetal ECG #4 of recording A (same legacy recording label as fetal_ecg_0006), 10 s (source not documented; fs = 1600 Hz inferred from the 50 Hz mains interference and from the recording-A records; units not documented).

### fetal_ecg_0013

Short extracted fetal ECG #5 of recording A (same legacy recording label as fetal_ecg_0006), 10 s (source not documented; fs = 1600 Hz inferred from the 50 Hz mains interference and from the recording-A records; units not documented).

### fetal_ecg_0014

Short extracted fetal ECG #1 of recording B, 10 s (source not documented; fs = 1600 Hz inferred from the 50 Hz mains interference and from the recording-A records; units not documented).

### fetal_ecg_0015

Short extracted fetal ECG #2 of recording B, 10 s (source not documented; fs = 1600 Hz inferred from the 50 Hz mains interference and from the recording-A records; units not documented).

### fetal_ecg_0016

Short extracted fetal ECG #3 of recording B, 10 s (source not documented; fs = 1600 Hz inferred from the 50 Hz mains interference and from the recording-A records; units not documented).

### fetal_ecg_0017

Short extracted fetal ECG #4 of recording B, 10 s (source not documented; fs = 1600 Hz inferred from the 50 Hz mains interference and from the recording-A records; units not documented).

### fetal_ecg_0018

Short extracted fetal ECG #5 of recording B, 10 s (source not documented; fs = 1600 Hz inferred from the 50 Hz mains interference and from the recording-A records; units not documented).

### fetal_ecg_0019

Extracted fetal ECG #1, 46.3 s (source not documented; fs = 1600 Hz inferred from the 50 Hz mains interference and from the recording-A records; units not documented).

### fetal_ecg_0020

Extracted fetal ECG #2, 46.3 s (source not documented; fs = 1600 Hz inferred from the 50 Hz mains interference and from the recording-A records; units not documented).

### fetal_ecg_0021

Extracted fetal ECG #3, 46.3 s (source not documented; fs = 1600 Hz inferred from the 50 Hz mains interference and from the recording-A records; units not documented).

### fetal_ecg_0022

Extracted fetal ECG #4, 46.3 s (source not documented; fs = 1600 Hz inferred from the 50 Hz mains interference and from the recording-A records; units not documented).

### fetal_ecg_0023

Extracted fetal ECG #5, 46.3 s (source not documented; fs = 1600 Hz inferred from the 50 Hz mains interference and from the recording-A records; units not documented).

### fetal_ecg_0024

Four fetal ECG channels extracted from one record of the Non-Invasive Fetal ECG Database (PhysioNet nifecgdb) at an SNR of 10 dB, 100 s (fs = 1000 Hz from the legacy example testSQIs; units not documented). Converted from a legacy OSET MAT-file (variable fECGdata).

### fetal_ecg_0025

Denoised single-channel fetal ECG, 10 s (source not documented; fs = 250 Hz from the legacy example testFECGKalmanFilter2; units not documented).

### noise_0001

MIT-BIH Noise Stress Test Database (Moody, Muldrow and Mark, 1984; PhysioNet, https://physionet.org/content/nstdb/1.0.0/), record bw: 30 s excerpt of the baseline wander noise, 2 channels, in the integer ADC units of the original record. Legacy file: BW.mat (10800 x 3; the first column, a sample index, was dropped).

### noise_0002

MIT-BIH Noise Stress Test Database (Moody, Muldrow and Mark, 1984; PhysioNet, https://physionet.org/content/nstdb/1.0.0/), record em: 30 s excerpt of the electrode motion noise, 2 channels, in the integer ADC units of the original record. Legacy file: EM.mat (10800 x 3; the first column, a sample index, was dropped).

### noise_0003

MIT-BIH Noise Stress Test Database (Moody, Muldrow and Mark, 1984; PhysioNet, https://physionet.org/content/nstdb/1.0.0/), record ma: 30 s excerpt of the muscle artifact noise, 2 channels, in the integer ADC units of the original record. Legacy file: MA.mat (10800 x 3; the first column, a sample index, was dropped).

### noise_0004

Synthetic signals for testing the notch filters (used by their unit tests): two channels SW1a and scp1, 2 s at 2500 Hz; arbitrary units (not physical values). Measured content: channel 1 is dominated by a 60 Hz component (about 84 % of its power within 5 Hz of 60 Hz); channel 2 is about 1 with small fluctuations (between 0.96 and 1.03). fs is from the time column of the legacy file, which was dropped. Converted from a legacy OSET MAT-file (variables SW1a and scp1).

### noise_0005

Synthetic signals for testing the notch filters (used by their unit tests): two channels scp1 and scp2, 2 s at 2500 Hz; arbitrary units (not physical values). Measured content: channel 1 is dominated by a 60 Hz component (about 98 % of its power within 5 Hz of 60 Hz); channel 2 is about 1 with small fluctuations (between 0.97 and 1.04). Its scp1 differs from the scp1 of noise_0004. fs is from the time column of the legacy file, which was dropped. Converted from a legacy OSET MAT-file (variables scp1 and scp2).

### scg_0001

Seismocardiogram (SCG), 100 s at 100 Hz (source and units not documented). Converted from a legacy OSET MAT-file (variables samples and fs).

### speech_0001

Two speech signals, about 2 s at 10 kHz (used in the legacy adaptive noise cancellation example testANC; units not documented). Converted from a legacy OSET MAT-file (variables s1, s2).
