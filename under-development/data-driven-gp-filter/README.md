# Data-driven Gaussian process and MAP filters for ECG denoising

Research code of the phase-domain and time-domain data-driven filters for ECG denoising, and the
MATLAB research scripts of the article:

Dumitru, M., Li, Q., Perez Alday, E. A., Bahrami Rad, A., Clifford, G. D., and Sameni, R. (2023).
A data-driven Gaussian process filter for electrocardiogram denoising. arXiv:2301.02607.

The toolbox functions of these filters are `ecg_den_phase_domain_gp` and `ecg_den_time_domain_gp`
(both languages). The Python research scripts of the article (the figures and the CSV pipelines)
are not part of this release.

## Filters (drafts)

| File | Content |
|---|---|
| [ECGPhaseDomainGPFilter.m](ECGPhaseDomainGPFilter.m) | Phase-domain GP filter (earlier draft of `ecg_den_phase_domain_gp`) |
| [ECGPhaseDomainMAPFilterFullCovariances.m](ECGPhaseDomainMAPFilterFullCovariances.m) | Phase-domain MAP filter with full covariance matrices |
| [ecg_den_phase_domain_gp_full_cov.m](ecg_den_phase_domain_gp_full_cov.m), [ecg_den_phase_domain_gp_full_cov_draft.m](ecg_den_phase_domain_gp_full_cov_draft.m) | Phase-domain GP filter with full covariance matrices (work in progress) |

## Test scripts (QT database, read from `datasets/test-data/`)

| File | Content |
|---|---|
| [test_ecg_map_filters.m](test_ecg_map_filters.m) | Phase- and time-domain MAP filters on QT database segments; writes the SNR table [GPFilteringResults.csv](GPFilteringResults.csv) |
| [testECGFeaturesBag.m](testECGFeaturesBag.m), [testECGFeaturesBag_SQI_under_noise.m](testECGFeaturesBag_SQI_under_noise.m) | Features and signal quality indexes of the filtered ECG, without and under added noise |

## Scripts of the article

| File | Content |
|---|---|
| [WaveletFilter.m](WaveletFilter.m) | Wavelet denoising (the benchmark) of the noisy signals stored as CSV files, for each noise level and repetition |
| [RezaFilter.m](RezaFilter.m) | The MATLAB GP filter on the same CSV signals, to compare with the Python implementation |
| [QTEstimationForGPFilter.m](QTEstimationForGPFilter.m) | QT estimation of the GP-filtered, wavelet-filtered and clean signals (uses `QT_analysis_single_lead.m` by Q. Li, not included) |
| [test_MAPFilter_QT_analysisMircea.m](test_MAPFilter_QT_analysisMircea.m) | The MATLAB filter and its QT analysis, for each baseline wander removal method |
