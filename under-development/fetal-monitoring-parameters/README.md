# Fetal monitoring parameters (under development)

Research code for fetal heart rate parameters and uterine activity. Experimental: not part of the
OSET API.

| File | Content |
|---|---|
| `FetalHeartRateParams.m`, `testFHRparamsDemonstration.m` | Fetal heart rate parameters as defined in the 2008 NICHD workshop report on electronic fetal monitoring (Macones et al.), and their demonstration on a synthetic heart rate |
| `UterineContractions.m`, `testUterineContraction01.m` | Uterine contractions (onsets, counts, tachysystole) as defined in the same report, from a uterine activity signal or an electrohysterogram, and its test script |
| `uterine_activity_rms.m`, `uterine_activity_rms.py` | Uterine activity index from multichannel abdominal recordings: sliding RMS of each channel in a frequency band, then the first principal component of the standardized RMS series (Reza Sameni, 2026) |
| `test_uterine_activity_rms_unit.m`, `test_uterine_activity_rms_unit.py` | Smoke tests of `uterine_activity_rms` on synthetic signals |

## uterine_activity_rms: status

The MATLAB and Python versions take the same arguments and give the same outputs (they agree to
rounding errors on the same input). On synthetic channels whose power follows a known contraction
profile, the index follows the profile (correlation above 0.95).

What is missing before it can move to the toolbox:

1. **A validation against a reference of the uterine activity.** The function was designed for
   abdominal fetal ECG recordings sampled at 200 Hz or more (default band 15 to 80 Hz, after the
   cancellation of the maternal ECG), with a simultaneous tocogram or intrauterine pressure. The
   sample records of OSET do not include such a recording: the fetal ECG records have no tocogram,
   and the Icelandic electrohysterogram records (`ehg_0005`, `ehg_0006`, 200 Hz) have no reference.
2. **Agreement with the tocogram.** On the records that have a tocogram (`ehg_0001` to `ehg_0004`,
   TPEHGT, 20 Hz, so only with the electrohysterogram band, for example 0.3 to 3 Hz), the
   correlation of the index with the lowpass filtered tocogram is 0.3 to 0.5, depending on the
   band and the window. This is not enough to present the index as a measure of the contractions.
3. **Robustness to artifacts.** A movement artifact raises the RMS of every window that contains
   it, which gives a rectangular pulse of the length of the window in the index. A robust power
   estimate (for example a median or a trimmed mean of the power in the window) and an artifact
   rejection step are to be designed and evaluated with the reference of item 1.
4. **Relation to `UterineContractions`.** That function has its own electrohysterogram envelope
   option; the two envelopes are to be compared, and one kept, when the reference is available.

Run the smoke tests from this folder: `python -m pytest test_uterine_activity_rms_unit.py`
(Python) and, in MATLAB after `setup_oset('nosave')`, `runtests('test_uterine_activity_rms_unit')`.
