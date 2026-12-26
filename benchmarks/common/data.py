"""Data access of the OSET benchmarks: the data root, the databases, the WFDB records and annotations.

The databases are read in place, never copied. The data root is ``$OSET_DATA_ROOT`` or, when the variable is not
set, ``datasets/test-data`` of the repository; under it every database keeps its PhysioNet folder name
(``physionet.org/files/<folder>``), so a symbolic link of a PhysioNet mirror works as it is. A database that is not
found is skipped with a message (``require``).

Signals and headers are read with WFDB-x (``wfdbx.read_record(..., physical=True)`` and ``wfdbx.read_header`` of
the ``wfdb-x`` package), which converts the samples to physical units itself. A signal whose header gives an ADC gain
of 0 is uncalibrated and WFDB-x refuses its physical units; such a record (10 QTDB records in QTDB 1.0.0) is read as
digital samples and converted with WFDB's default gain (DEFGAIN, 200 ADC units per mV) and the header baseline, as
WFDB's own tools do: its amplitudes are nominal, its timings unaffected (``physical_samples``,
``nominal_gain_records``). WFDB-x is an optional dependency of
OSET that the benchmarks need: ``pip install -e "python[wfdb-x]"`` (loaded through ``oset._optional.require_wfdbx``,
which raises an ImportError with this command when it is missing).
Annotations are read by ``read_annotations``, a reader of the WFDB "MIT" annotation format (the standard of
PhysioNet's annotation files), since oset.io has none.

Revision History:
    2026: Ported from ecg-diagnosis (tools/physionet_check.py: DBS, LEAD_MAP, the readers)
    2026: Signals read with WFDB-x (read_signals) instead of OSET's archived read_samp; same values
    2026: Physical units and headers left to WFDB-x (read_record(physical=True), read_header): the hand-written
        ADC conversion (gain 0 -> 200, invalid samples -> NaN) and header parser removed
    2026: read_signals names the signals as header() and read_record() do (an unnamed signal is ECG1, ECG2, ...,
        not WFDB's default "record <name>, signal <i>")
    2026: WFDB-x loaded through oset._optional.require_wfdbx (optional dependency, actionable ImportError)
    2026: the database descriptors (DATABASES) read from config/databases.json
    2026: an uncalibrated signal (ADC gain 0; WFDB-x refuses physical=True for it) is read as digital samples and
        converted with WFDB's default gain, 200 ADC units per mV (DEFGAIN), and the header baseline
        (``physical_samples``; the records are counted by ``nominal_gain_records``); a PTB-XL id has a record path

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import hashlib
import json
import os
from pathlib import Path

import numpy as np

from benchmarks.common import archive
from oset._optional import require_wfdbx

#: the repository root (benchmarks/common/data.py -> ../..)
NEW = Path(__file__).resolve().parents[2]
#: database key -> (folder under the data root, version, terms of use, PhysioNet page), read from
#: config/databases.json (the dataset sources recorded in the reports and metadata)
DATABASES = {k: (v["folder"], v["version"], v["licence"], v["page"])
             for k, v in json.loads((NEW / "benchmarks" / "config" / "databases.json").read_text()).items()}
#: the folder of the LUDB records within its database folder
LUDB_DATA = "data"
#: two-lead record names mapped to the nearest standard lead (physionet_check.LEAD_MAP)
LEAD_MAP = {"MLII": "II", "ML2": "II", "MLIII": "III", "D3": "III", "mod.V1": "V1", "CM5": "V5", "CC5": "V5",
            "ML5": "V5", "CM2": "V2", "CM4": "V4"}
UV_PER_MV = 1000.0              # uV per mV
#: WFDB annotation codes (ecgcodes.h) -> mnemonics
ANN_CODES = {1: "N", 2: "L", 3: "R", 4: "a", 5: "V", 6: "F", 7: "J", 8: "A", 9: "S", 10: "E", 11: "j", 12: "/",
             13: "Q", 14: "~", 16: "|", 18: "s", 19: "T", 20: "*", 21: "D", 22: '"', 23: "=", 24: "p", 25: "B",
             26: "^", 27: "t", 28: "+", 29: "u", 30: "?", 31: "!", 32: "[", 33: "]", 34: "e", 35: "n", 36: "@",
             37: "x", 38: "f", 39: "(", 40: ")", 41: "r"}
ANN_SKIP, ANN_NUM, ANN_SUB, ANN_CHN, ANN_AUX = 59, 60, 61, 62, 63   # WFDB pseudo-annotation codes
ANN_TYPE_SHIFT = 10             # bits: the annotation type is the top 6 bits of a 16-bit word
ANN_TIME_MASK = 0x3FF           # the time difference is the low 10 bits
INT32_SPAN = 2 ** 32            # the range of a 32-bit integer (signed SKIP intervals)
INT32_MAX = 2 ** 31 - 1
# MIT-BIH noise stress test (nstdb): noise in alternate two-minute segments from the fifth minute
#: WFDB beat labels (every other label is a non-beat annotation)
BEAT_CODES = frozenset("NLRBAaJSVrFejnE/fQ?")
#: ANSI/AAMI EC57 beat classes of the WFDB beat labels (N: N L R e j; S: A a J S; V: V E; F: F; Q: / f Q); a beat
#: label outside the table (B, r, n, ?) is class 'other'
AAMI = {**dict.fromkeys("NLRej", "N"), **dict.fromkeys("AaJS", "S"), **dict.fromkeys("VE", "V"), "F": "F",
        **dict.fromkeys("/fQ", "Q")}
AAMI_CLASSES = ("N", "S", "V", "F", "Q", "other")
SMALL_FILE_BYTES = 1 << 20      # bytes: files up to this size are fingerprinted by content, larger by size and mtime
NST_CLEAN_CHARS = 3             # characters: a noisy record's name starts with its clean record ("118e06")
NST_NOISE = {"e": "electrode motion (em)"}      # the noise type letter of the record names
NOISE_FIRST_MIN = 5.0           # min: the start of the first noisy segment
NOISE_PERIOD_MIN = 4.0          # min: from one noisy segment to the next
NOISE_SEGMENT_MIN = 2.0         # min: the length of a noisy segment
S_PER_MIN = 60.0                # s per min


def data_root():
    """The data root: $OSET_DATA_ROOT, or datasets/test-data of the repository."""
    return Path(os.environ.get("OSET_DATA_ROOT", NEW / "datasets" / "test-data"))


def db_dir(db):
    """The folder of database `db` under the data root."""
    return data_root() / DATABASES[db][0]


@archive.taped("data.available")
def available(db):
    """True when the folder of database `db` exists under the data root."""
    return db_dir(db).is_dir()


def require(*dbs):
    """None when every database is found, else the skip message naming the missing folders. Every benchmark calls it
    first: it starts (or joins) the run's archive (archive.begin)."""
    archive.begin()
    missing = [d for d in dbs if not available(d)]
    if not missing:
        return None
    return ("skipped: database(s) not found under the data root " + str(data_root()) + ": "
            + ", ".join(f"{d} ({DATABASES[d][0]})" for d in missing)
            + ". Set OSET_DATA_ROOT or link the PhysioNet folders into datasets/test-data "
              "(see datasets/test-data/README.md, 'Delineation benchmark databases').")


def record_path(db, rec):
    """The record path (without extension) of record `rec` of `db` (PTB-XL: the 500 Hz record of ecg_id `rec`)."""
    if db == "ptbxl":
        return db_dir(db) / "records500" / f"{int(rec) // 1000 * 1000:05d}" / f"{int(rec):05d}_hr"
    base = db_dir(db) / LUDB_DATA if db == "ludb" else db_dir(db)
    return base / rec


@archive.taped("data.records")
def records(db):
    """The record names of `db` from its RECORDS file (BUT PDB's 1, 2 ... are stored as 01, 02 ...)."""
    names = [r.strip().split("/")[-1] for r in (db_dir(db) / "RECORDS").read_text().splitlines() if r.strip()]
    return [n if (record_path(db, n).with_suffix(".hea")).exists() else n.zfill(2) for n in names]


def _names_units(rec):
    """(names, units) of the signals of a WFDB-x header or record `rec`: a signal the header leaves unnamed (WFDB's
    default name "record <name>, signal <i>") is ECG1, ECG2, ...; a signal without units is in mV."""
    names = [s.desc if s.desc != f"record {rec.name}, signal {i}" else f"ECG{i + 1}"
             for i, s in enumerate(rec.siginfo)]
    return names, [s.units or "mV" for s in rec.siginfo]


@archive.taped("data.header")
def header(path):
    """(fs, names, units) of the WFDB record `path` (without extension), from its header read with WFDB-x
    (``wfdbx.read_header``): fs in Hz, the signal names (unnamed signals are ECG1, ECG2, ...) and the unit of each
    signal ('mV' when not given)."""
    hdr = require_wfdbx("benchmarks (header)").read_header(str(path))
    return (float(hdr.fs), *_names_units(hdr))


#: ADC units per mV given to an uncalibrated signal (gain 0 in its header): WFDB's DEFGAIN (wfdb.h)
NOMINAL_GAIN_ADC_PER_MV = 200.0
#: the record paths read at the nominal gain in this process (``physical_samples``)
NOMINAL_GAIN_READS = set()


def _uncalibrated(siginfo):
    return [i for i, s in enumerate(siginfo) if not s.gain]


def physical_samples(path):
    """(WFDB-x record, samples x channels in physical units, indices of the signals read at the nominal gain) of the
    WFDB record `path` (without extension).

    ``wfdbx.read_record(path, physical=True)`` gives (adc - baseline) / gain with invalid samples NaN. A signal with
    ADC gain 0 is uncalibrated and WFDB-x refuses physical=True for the record (ValueError "uncalibrated"); then the
    digital samples are read (physical=False) and every signal is converted as (adc - baseline) / gain with the
    gain of its header, or WFDB's default gain NOMINAL_GAIN_ADC_PER_MV (200 ADC units per mV, DEFGAIN) when the
    header gives 0, invalid samples (WFDB_INVALID_SAMPLE) NaN. Such a signal's amplitudes are nominal; its timings
    are unaffected. The path is added to NOMINAL_GAIN_READS."""
    wfdbx = require_wfdbx("benchmarks (read_signals)")
    try:
        r = wfdbx.read_record(str(path), physical=True, checksum_warning=False)
        return r, np.asarray(r.signals, float), []
    except ValueError as e:
        if "uncalibrated" not in str(e):
            raise
    r = wfdbx.read_record(str(path), physical=False, checksum_warning=False)
    nominal = _uncalibrated(r.siginfo)
    d = np.asarray(r.signals)
    x = np.empty(d.shape, float)
    for i, s in enumerate(r.siginfo):
        col = d[:, i].astype(float)
        bad = d[:, i] == wfdbx.WFDB_INVALID_SAMPLE
        col = (col - s.baseline) / (s.gain or NOMINAL_GAIN_ADC_PER_MV)
        col[bad] = np.nan
        x[:, i] = col
    NOMINAL_GAIN_READS.add(str(path))
    return r, x, nominal


@archive.taped("data.nominal_gain")
def nominal_gain(db, rec):
    """True when record `rec` of `db` has an uncalibrated signal (ADC gain 0 in its header), i.e. is read at the
    nominal gain (``physical_samples``); from the header alone, so it holds for cached outputs too."""
    hdr = require_wfdbx("benchmarks (nominal_gain)").read_header(str(record_path(db, rec)))
    return bool(_uncalibrated(hdr.siginfo))


def nominal_gain_records(db, recs):
    """The records of `recs` of `db` read at the nominal gain (``nominal_gain``), in the order given."""
    return [str(r) for r in recs if nominal_gain(db, str(r))]


def nominal_gain_note(db, recs, label=None):
    """The Data-section sentence on the records of `recs` read at the nominal gain ('' when none)."""
    n = len(nominal_gain_records(db, recs))
    if not n:
        return ""
    return (f"**Nominal gain**: {n} of the {len(list(recs))} scored {label or db} records have uncalibrated signals "
            f"(ADC gain 0 in the header), which WFDB-x does not convert to physical units; they are read as digital "
            f"samples and converted with WFDB's default gain, {NOMINAL_GAIN_ADC_PER_MV:g} ADC units per mV (DEFGAIN), "
            f"and the header baseline (common/data.physical_samples). Their amplitudes are nominal; their timings, "
            f"and so every fiducial point and interval scored here, are unaffected.")


def read_signals(path):
    """(x in physical units, channels x samples; fs in Hz; signal names, unnamed signals ECG1, ECG2, ...) of the
    WFDB record `path` (without extension), read with WFDB-x in physical units (``physical_samples``: (adc -
    baseline) / gain, invalid samples NaN; an uncalibrated signal at WFDB's nominal gain, 200 ADC units per mV).
    Checksum mismatches are not reported (as before)."""
    rec, x, _ = physical_samples(path)
    return x.T, float(rec.fs), _names_units(rec)[0]


def read_record(db, rec, with_info=False):
    """(x in uV, leads x samples; fs in Hz; lead names) of record `rec` of `db`, read with WFDB-x in physical units
    (``physical_samples``); with `with_info`, a fourth item {'nominal_gain_signals': [signal indices read at the
    nominal gain]}."""
    r, sig, nominal = physical_samples(record_path(db, rec))
    raw_names, units = _names_units(r)
    names = [LEAD_MAP.get(n, n) for n in raw_names]
    if len(set(names)) < len(names):
        names = list(raw_names)
    if db == "butpdb":
        # the BUT PDB headers name the unit '\muV', but the values equal their MIT-BIH sources in mV (record 01
        # against MIT-BIH 231: amplitude ratio 1.000)
        units = ["mV"] * len(units)
    if set(units) != {"mV"}:
        raise ValueError(f"{db} {rec}: signal units {set(units)}, expected mV")
    out = (sig.T * UV_PER_MV, float(r.fs), names)
    return (*out, {"nominal_gain_signals": nominal}) if with_info else out


def read_annotations(path, annotator, with_aux=False):
    """(samples, symbols) of the WFDB annotation file `<path>.<annotator>` (MIT format; 0-based samples); with
    `with_aux`, (samples, symbols, aux) where aux[i] is the auxiliary text of annotation i ('' when none)."""
    w = np.fromfile(f"{path}.{annotator}", dtype="<u2").astype(np.int64)
    samples, symbols, aux = [], [], []
    t, i, n = 0, 0, w.size
    while i < n:
        typ, d = int(w[i]) >> ANN_TYPE_SHIFT, int(w[i]) & ANN_TIME_MASK
        i += 1
        if typ == 0 and d == 0:
            break
        if typ == ANN_SKIP:          # a 32-bit interval follows (high word first)
            v = (int(w[i]) << 16) | int(w[i + 1])
            t += v - INT32_SPAN if v > INT32_MAX else v
            i += 2
            continue
        if typ in (ANN_NUM, ANN_SUB, ANN_CHN):
            continue
        if typ == ANN_AUX:           # d bytes of text, padded to an even count; it belongs to the previous annotation
            raw = w[i:i + (d + 1) // 2].astype("<u2").tobytes()[:d]
            if aux:
                aux[-1] = raw.split(b"\0")[0].decode("latin-1")
            i += (d + 1) // 2
            continue
        t += d
        samples.append(t)
        symbols.append(ANN_CODES.get(typ, "?"))
        aux.append("")
    if with_aux:
        return np.asarray(samples, int), symbols, aux
    return np.asarray(samples, int), symbols


@archive.taped("data.record_shape")
def record_shape(db, rec):
    """(fs in Hz, samples) of record `rec` of `db`, from its header (WFDB-x read_header)."""
    hdr = require_wfdbx("benchmarks (record_shape)").read_header(str(record_path(db, rec)))
    return float(hdr.fs), int(hdr.nsamples)


@archive.taped("data.ann")
def ann(db, rec, annotator, with_aux=False):
    """(samples, symbols[, aux]) of annotator `annotator` of record `rec` of `db`."""
    return read_annotations(record_path(db, rec), annotator, with_aux)


def record_files(db, rec):
    """The files of record `rec` of `db` (header, signals, annotations); an NSTDB stage item that names a clean
    MIT-BIH record ('118') is looked up in mitdb, a PTB-XL id in records500."""
    if db == "ptbxl":
        stem = db_dir(db) / "records500" / f"{int(rec) // 1000 * 1000:05d}" / f"{int(rec):05d}_hr"
    elif db == "nstdb" and len(str(rec)) <= NST_CLEAN_CHARS:
        stem = record_path("mitdb", str(rec))
    else:
        stem = record_path(db, str(rec))
    return sorted(stem.parent.glob(stem.name + ".*")) if stem.parent.exists() else []


def fingerprint(db, rec):
    """sha256 (16 characters) of the files of a record: small files (headers, annotations) by content, large ones
    (signals) by size and modification time, so a changed header or annotation file invalidates a cached output."""
    h = hashlib.sha256()
    for f in record_files(db, rec):
        st = f.stat()
        h.update(f.name.encode())
        h.update(f.read_bytes() if st.st_size <= SMALL_FILE_BYTES else f"{st.st_size}:{st.st_mtime_ns}".encode())
    return h.hexdigest()[:16]


@archive.taped("data.has_ann")
def has_ann(db, rec, annotator):
    """True when record `rec` of `db` has the annotation file of `annotator`."""
    return Path(f"{record_path(db, rec)}.{annotator}").exists()


def nstdb_info(rec):
    """(clean MIT-BIH record, SNR in dB, noise type) of an NSTDB record name such as '118e06' or '119e_6'."""
    clean, kind, snr = rec[:NST_CLEAN_CHARS], rec[NST_CLEAN_CHARS], rec[NST_CLEAN_CHARS + 1:]
    return clean, int(snr.replace("_", "-")), NST_NOISE.get(kind, kind)


def nstdb_noisy_spans(fs, n):
    """[(first, last + 1) samples] of the whole noisy segments of an NSTDB record of n samples (two-minute segments,
    every four minutes from the fifth minute). Only complete two-minute segments are returned: a record that ends
    inside a noisy segment (the distributed records, 650000 samples at 360 Hz, are noisy from minute 29 to their
    end, 65.6 s) has that partial segment left out, so the six segments of minutes 5 to 27 are scored and every
    resampled unit has the same length."""
    out, m = [], NOISE_FIRST_MIN
    while (m + NOISE_SEGMENT_MIN) * S_PER_MIN * fs <= n:
        out.append((int(m * S_PER_MIN * fs), int((m + NOISE_SEGMENT_MIN) * S_PER_MIN * fs)))
        m += NOISE_PERIOD_MIN
    return out


@archive.taped("data.db_info")
def db_info(db):
    """Version, terms of use, page and folder of `db` (config/databases.json), and whether the database folder
    has its LICENSE.txt."""
    folder, version, terms, page = DATABASES[db]
    return {"folder": folder, "version": version, "licence": terms, "page": page,
            "licence_file": (db_dir(db) / "LICENSE.txt").exists()}
