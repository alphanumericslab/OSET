function out = ecg_delineate_wavedet(data, fs, ecg_rpeaks_index, params, opts)
% ecg_delineate_wavedet - wavelet-based ECG delineator (wavedet) with given R peaks, per lead and multilead
%
%   P-wave, QRS and T-wave onsets, peaks and ends per lead, and the multilead
%   marks of the single-lead rules (SLR).
%
%   Method (Martinez et al. 2004): the quadratic-spline wavelet transform (WT)
%   at the dyadic scales 2^1..2^5 is, at each scale, a smoothed derivative of
%   the ECG, so a wave peak is a zero crossing of the WT between a pair of
%   modulus maxima of opposite sign, and a wave onset or end is where the WT
%   modulus falls below a fraction of the modulus maximum next to it (or
%   reaches a local minimum). Each lead is delineated alone: the QRS waves as
%   zero crossings between modulus maxima at scale 2^2 around the given R peak,
%   the QRS onset/end where the WT falls below a fraction of its first/last
%   peak, the T wave at scale 2^4 (2^5 if absent) and the P wave at scale 2^4
%   (2^5) in RR-adapted windows. The multilead marks are the single-lead rules
%   of ecg-kit (SLR.m; Laguna et al. 1994, Almeida et al. 2009): a peak is the
%   median over the leads, an onset (end) is the earliest (latest) lead mark
%   that slr_k other leads confirm within a tolerance of 4-12 ms. The marks are
%   searched with the given R peaks as the QRS fiducials, so every beat (normal
%   or not) should be given: the T window of a beat ends before the next given
%   R peak.
%
%   The port follows the MATLAB code of ecg-kit 1.0 (the single-lead path of
%   wavedet_3D.m with external QRS marks, as called by wavedet_interface.m)
%   line by line (MATLAB file:line in the comments); the corrections made for
%   OSET's comparisons are each behind a parameter that is true by default
%   (false, or params.faithful = true for all of them, gives the original
%   behaviour).
%
%   Not the reference design: the reference design and implementation of
%   wavedet are those of its authors and of ecg-kit
%   (https://github.com/marianux/ecg-kit). This is a reimplementation for
%   OSET inspired by the ecg-kit code and the authors' published papers,
%   made for OSET's own comparisons (the 12-lead delineation fusion and the
%   delineation benchmarks); it is not a standard or reference
%   implementation of wavedet, and results obtained with it are those of
%   this reimplementation, not of wavedet.
%   The fix_* flags, pad_edges and multilead_order_rules are described at the
%   defaults in the code (build_params).
%
%   Not ported: the internal QRS detector of wavedet (the R peaks are given);
%   the 3-lead spatial-loop mode, which wavedet_3D.m cannot reach in ecg-kit
%   1.0 (it reads the signal with linear indexing, wavedet_3D.m:1078); the
%   online filter design of qs_filter_design.m for rates with no cached bank
%   (replaced by the 'general' filter bank: the 250 Hz filters sinc-resampled
%   to fs).
%
% Syntax:
%   out = oset_wavedet.ecg_delineate_wavedet(data, fs, ecg_rpeaks_index)
%   out = oset_wavedet.ecg_delineate_wavedet(data, fs, ecg_rpeaks_index, params)
%   out = oset_wavedet.ecg_delineate_wavedet(..., Name=Value)
%   (or ecg_delineate_wavedet(...), the OSET function that calls it)
%
% Inputs:
%   data             - ECG in uV, leads x samples, or one lead (row or column
%                      vector); baseline wander already removed; finite
%   fs               - sampling frequency (Hz), any positive value
%   ecg_rpeaks_index - 1-based R-peak samples (required; [] for none), integer,
%                      strictly increasing, inside the record
%   params           - struct of overrides of the defaults ([] or omitted: the
%                      defaults; unknown fields are an error). params.faithful
%                      = true turns every fix off first. Main fields (defaults):
%                      filter_bank 'auto' ('qspfilt5' at 200/250/360/500/1000
%                      Hz, 'mat' cached ecg-kit banks at 100/125/128/180/256/
%                      257/333 Hz, else 'general'), nsamp 0 (samples per WT
%                      excerpt; 0: 2^16/250*fs), the QRS/T/P thresholds and
%                      windows of qrswavef.m/twavef.m/pwavef.m (Kron 20, Kroff
%                      14, Kq 15, Ks 8, Kton 4, Ktoff 2.5, Kpon 2, Kpoff 1.1,
%                      ...; times in seconds; see build_params), slr_k 2,
%                      refrper 0.275 s,
%                      slr_min_leads 3, slr_leads [] (1-based rows of the leads
%                      that enter the multilead rules; []: all delineated
%                      leads), and the fix flags (all true; each bug and
%                      fix is described at the defaults in build_params):
%                      fix_pa2_reference, fix_rprima_restriction2,
%                      fix_onset_k_after_r_restriction,
%                      fix_offset_k_after_rprima_restriction,
%                      fix_negative_qrs_zc_scale, fix_t5_tprima, fix_tscale,
%                      fix_rrant_clamp, fix_sample_constants_fs,
%                      fix_p_rms_first_beat, fix_p_prev_beat_guard,
%                      fix_intervalo_nan_piconset, fix_qrsoff_typo,
%                      fix_slr_ton, fix_wt_roundoff, fix_flat_beat,
%                      fix_lead_order_rules, fix_qs_wt_delay, pad_edges,
%                      multilead_order_rules.
%   Name-Value options:
%   leads            - 1-based rows of data to delineate ([], the default: all)
%
% Outputs:
%   out - struct:
%     Pon, P, Poff, QRSon, R, QRSoff, Ton, T, Tprima, Toff - multilead marks,
%         1 x numel(ecg_rpeaks_index) rows of 1-based samples, NaN where not
%         found; R is the multilead QRS fiducial (median of the R peaks)
%     per_lead - 1 x size(data,1) cell; [] for a lead not requested, else a
%         struct with 1 x n_beats rows Pon, P, Pprima, Poff, QRSon, Q, R, S,
%         Rprima, QRSoff, Ton, T, Tprima, Toff (1-based samples), Ptipo (1
%         normal, 0 inverted, 4 biphasic +/-, 5 biphasic -/+), Ttipo (0 normal,
%         1 inverted, 2 upwards only, 3 downwards only, 4 biphasic +/-, 5
%         biphasic -/+), Pscale and Tscale (WT scales), ok (logical) and error
%         (the error that made ecg-kit skip the lead, [] if none)
%     multilead_mode - 'SLR', or 'lead <i>' (1-based row) when fewer than
%         slr_min_leads leads were delineated (the multilead marks are then
%         that lead's, wavedet_interface.m:159-169), or 'none' (no lead
%         delineated: every mark, R included, is NaN)
%     filter_bank - 'qspfilt5', 'mat' or 'general'
%     params - the parameter struct used
%
%   Errors (identifier ecg_delineate_wavedet:<input>) for data that is not a
%   vector or a leads x samples matrix or holds NaN or Inf; a non-positive fs;
%   missing, non-integer, out-of-range or non-increasing R peaks; leads out of
%   range; an unknown param; an unknown filter_bank or one that does not
%   support fs; an nsamp shorter than the excerpt overlap.
%
% Requirements:
%   Signal Processing Toolbox, optional (sinc): only for filter_bank 'general', at sampling rates
%     without stored filters
%
% Example:
%   out = ecg_delineate_wavedet(ecg, 500, rpeaks);
%   qt_ms = 1000 * (out.Toff - out.QRSon) / 500;
%
% Licence:
%   GPL-2.0. Derived from ecg-kit (https://github.com/marianux/ecg-kit), whose
%   licence is the GNU General Public License v2.0 (full text:
%   third_party/wavedet/LICENSE); this port is a derivative work under the
%   same licence and keeps the attribution below. It is kept in
%   third_party/wavedet/ under that licence, apart from OSET, as the package
%   oset_wavedet (setup_oset adds third_party/wavedet/matlab to the path);
%   OSET calls it through ecg_delineate_wavedet.
%
% References:
%   Martinez JP, Almeida R, Olmos S, Rocha AP, Laguna P. A wavelet-based ECG
%   delineator: evaluation on standard databases. IEEE Trans Biomed Eng
%   2004;51(4):570-581. doi:10.1109/TBME.2003.821031
%   Almeida R, Martinez JP, Rocha AP, Laguna P. Multilead ECG delineation using
%   spatially projected leads from wavelet transform loops. IEEE Trans Biomed
%   Eng 2009;56(8):1996-2005. doi:10.1109/TBME.2009.2021658
%   Demski A, Llamedo Soria M. ecg-kit: a Matlab toolbox for cardiovascular
%   signal processing. J Open Res Softw 2016;4:e8. doi:10.5334/jors.86
%   Laguna P, Jane R, Caminal P. Automatic detection of wave boundaries in
%   multilead ECG signals: validation with the CSE database. Comput Biomed Res
%   1994;27(1):45-60 (the single-lead rules).
%
% Revision History:
%   2002-2012: wavedet.m / wavedet_3D.m (MATLAB; Martinez, Almeida et al.),
%              packaged in ecg-kit 1.0 (Llamedo Soria)
%   2026: Python port (ecg-diagnosis project) and MATLAB port of the Python
%         version, kept in sync with it
%   2026: slr_leads param (the leads that enter the multilead rules; the
%         fallback lead is taken from them when too few leads are delineated)
%   2026: input checks: an nsamp shorter than the excerpt overlap, an unknown
%         filter_bank and 'qspfilt5' at a rate it does not support are errors
%         (no silent fallback; 'auto' unchanged); a T window with one WT
%         extremum takes that extremum's branch (twavef.m:252)
%   2026: moved from matlab/tools/ecg/delineation/ to third_party/wavedet/
%         (package oset_wavedet, kept under GPL-2.0); the code is unchanged
%
% Authors:
%   Original: Juan Pablo Martinez, Rute Almeida, Salvador Olmos, Ana Paula Rocha, Pablo Laguna
%   (wavedet); Mariano Llamedo Soria (ecg-kit packaging, wavedet_interface, qs_filter_design)
%   Python and MATLAB implementation and migration to OSET:
%   Reza Sameni, 2026, with the fixes described at the defaults
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    data
    fs
    ecg_rpeaks_index
    params = []
    opts.leads = []
end
leads = opts.leads;
p = build_params(params);
% Input checks: a leads x samples matrix of finite values and integer, increasing R peaks inside the record.
x = double(data);
if isvector(x)
    x = x(:).';
end
if ~ismatrix(x) || size(x, 2) < 2 % one sample: wavedet_3D.m:1039's excerpt loop never runs
    error('ecg_delineate_wavedet:data', 'data must be a vector or a leads x samples matrix');
end
if ~all(isfinite(x(:)))
    error('ecg_delineate_wavedet:data', 'data contains NaN or Inf');
end
fs = double(fs);
if ~isscalar(fs) || ~isfinite(fs) || fs <= 0
    error('ecg_delineate_wavedet:fs', 'fs must be a positive number');
end
if isempty(ecg_rpeaks_index) && ~isnumeric(ecg_rpeaks_index)
    error('ecg_delineate_wavedet:rpeaks', 'ecg_rpeaks_index is required');
end
r = double(ecg_rpeaks_index(:)).';
if ~isempty(r) && (~all(isfinite(r)) || any(r ~= round(r)))
    error('ecg_delineate_wavedet:rpeaks', 'ecg_rpeaks_index must be integer sample indexes');
end
[n_l, n] = size(x);
if ~isempty(r) && (min(r) < 1 || max(r) > n)
    error('ecg_delineate_wavedet:rpeaks', 'ecg_rpeaks_index out of range');
end
if any(diff(r) <= 0)
    error('ecg_delineate_wavedet:rpeaks', 'ecg_rpeaks_index must be strictly increasing');
end
if isempty(leads)
    sel_leads = 1 : n_l;
else
    sel_leads = double(leads(:)).';
end
if any(sel_leads < 1 | sel_leads > n_l | sel_leads ~= round(sel_leads))
    error('ecg_delineate_wavedet:leads', 'leads out of range');
end

% The filter bank for this rate, and the edge padding that gives the first and last beats a valid WT.
path = wavedet_filter_path(fs, p);
pad0 = 0; pad1 = 0;
if p.pad_edges
    [pad0, pad1] = wavedet_edge_pad(fs, path);
end
qrs1 = r + pad0; % 1-based, in the padded record

fields = {'Pon', 'P', 'Pprima', 'Poff', 'Pscale', 'Ptipo', 'QRSon', 'Q', 'R', 'S', 'Rprima', ...
    'QRSoff', 'Ton', 'T', 'Tprima', 'Toff', 'Ttipo', 'Tscale'};
% the per-lead keys that are codes or scales, not samples
type_keys = {'Ptipo', 'Pscale', 'Ttipo', 'Tscale'};
% Single-lead delineation of each requested lead; a lead that raises a MATLAB error gets NaN marks.
per_lead = cell(1, n_l);
ok = [];
for li = sel_leads
    xi = x(li, :);
    if pad0 || pad1
        xi = [repmat(xi(1), 1, pad0), xi, repmat(xi(end), 1, pad1)];
    end
    try
        pos = wavedet_lead(xi, fs, qrs1, p);
        err = [];
    catch ME
        % an input error of this function (nsamp) is not a MATLAB error of wavedet: it is not caught per lead
        if startsWith(ME.identifier, 'ecg_delineate_wavedet:')
            rethrow(ME);
        end
        % wavedet_interface.m:66-76 skips the lead
        pos = struct();
        for k = 1 : numel(fields)
            pos.(fields{k}) = nan(1, numel(r));
        end
        err = ME.message;
    end
    % Back to 1-based samples of the unpadded record; a mark that falls in the padding is NaN.
    % The morphology codes and scales are not samples and are copied as they are.
    d = struct();
    for k = 1 : numel(fields)
        v = double(pos.(fields{k}));
        v = reshape(v, 1, []);
        if ~any(strcmp(fields{k}, type_keys))
            v = v - pad0;
            v(v < 1 | v > n) = NaN;
        end
        d.(fields{k}) = v;
    end
    d.ok = isempty(err);
    d.error = err;
    per_lead{li} = d;
    if isempty(err)
        ok(end + 1) = li; %#ok<AGROW>
    end
end

% Multilead marks: the SLR over the delineated leads (restricted to slr_leads when given), then the
% consistency rules of wavedet_interface.m and, with multilead_order_rules, those of wavedet_3D.m.
marks = {'Pon', 'P', 'Poff', 'QRSon', 'qrs', 'QRSoff', 'Ton', 'T', 'Tprima', 'Toff'};
if isempty(p.slr_leads)
    ml_leads = ok;
else
    ml_leads = ok(ismember(ok, double(p.slr_leads)));
end
nb = numel(r);
if numel(ml_leads) >= p.slr_min_leads
    % marks array (n_beats, 10 marks, n_leads); the R column holds the given R peaks, shared by all leads.
    m = nan(nb, numel(marks), numel(ml_leads));
    for j = 1 : numel(ml_leads)
        for c = 1 : numel(marks)
            if strcmp(marks{c}, 'qrs')
                m(:, c, j) = r(:);
            else
                m(:, c, j) = per_lead{ml_leads(j)}.(marks{c})(:);
            end
        end
    end
    mk = wavedet_slr(m, fs, p);
    ml = struct();
    for c = 1 : numel(marks)
        ml.(marks{c}) = reshape(mk(:, c), 1, []);
    end
    ml = wavedet_ml_rules(ml, p.multilead_order_rules);
    mode = 'SLR';
else
    % Too few leads for the SLR: the marks of the first multilead lead, else of the first delineated lead
    % (wavedet_interface.m:159-169); NaN when no lead was delineated.
    if ~isempty(ml_leads)
        src = ml_leads(1);
    elseif ~isempty(ok)
        src = ok(1);
    else
        src = [];
    end
    ml = struct();
    for c = 1 : numel(marks)
        if ~isempty(src) && ~strcmp(marks{c}, 'qrs')
            ml.(marks{c}) = per_lead{src}.(marks{c});
        else
            ml.(marks{c}) = nan(1, nb);
        end
    end
    if ~isempty(src)
        ml.qrs = r;
        mode = sprintf('lead %d', src);
    else
        mode = 'none';
    end
end
% Output: the multilead marks; the R peak of the multilead QRS is reported as R.
out = struct();
for k = {'Pon', 'P', 'Poff', 'QRSon', 'QRSoff', 'Ton', 'T', 'Tprima', 'Toff'}
    out.(k{1}) = ml.(k{1});
end
out.R = ml.qrs;
out.per_lead = per_lead;
out.multilead_mode = mode;
out.filter_bank = path;
out.params = p;
end

function p = build_params(params)
% The effective params: the defaults updated by params. params.faithful = true first turns every fix (the fix_*
% flags, pad_edges and multilead_order_rules) off, so that the given params can still switch single fixes on.
% An unknown name is an error (a misspelt param is not ignored).

% Parameters. Times in seconds unless stated. The thresholds and windows are the defaults coded in qrswavef.m,
% twavef.m, pwavef.m and SLR.m (identical to common/wavedet/Wavedet_Conf_Default.mat). A threshold factor K sets
% the onset or end where |WT| falls below 1/K of the modulus maximum next to it (Martinez et al. 2004, sec. II-D.2
% and Appendix, eqs. (A.9)-(A.14)).
p = struct();
% Filter bank and excerpts (wavedet_3D.m).
p.filter_bank = 'auto';          % 'auto': qspfilt5 at 200/250/360/500/1000 Hz, else the cached ecg-kit bank ('mat',
                                 % 100/125/128/180/256/257/333 Hz), else 'general' (sinc resampling of the 250 Hz bank)
p.nsamp = 0;                     % samples per WT excerpt; 0: 2^16/250*fs (wavedet_3D.m:819)
% QRS (qrswavef.m:62-169).
p.Kron = 20;                     % onset threshold factor when the first wave is R or S
                                 % paper Appendix eq. (A.9): xi_QRSon 0.05, first slope > 0 (R wave first)
p.Kroff = 14;                    % end threshold factor when the last wave is R or R'
                                 % paper Appendix eq. (A.10): xi_QRSend 0.71 (misprint for 0.071), last slope < 0
                                 % (fall of R); ecg-kit uses 1/14 = 0.071
p.Kq = 15;                       % onset threshold factor when the first wave is Q
                                 % paper Appendix eq. (A.9): xi_QRSon 0.07, first slope < 0 (Q wave); ecg-kit uses
                                 % 1/15 = 0.067
p.Ks = 8;                        % end threshold factor when the last wave is S
                                 % paper Appendix eq. (A.10): xi_QRSend 0.125, last slope > 0 (return from S)
p.umbral = 0.2;                  % relative threshold of the farther peaks paa/ppp (x max|W2| near the R peak)
p.umbral1p = 0.09;               % relative threshold of the peak after the first zero after the QRS
                                 % paper Appendix eq. (A.6): gamma_QRSpost 0.09 x max|W2| in the QRS search window
p.umbral1a = 0.06;               % relative threshold of the peak before the first zero before the QRS
                                 % paper Appendix eq. (A.5): gamma_QRSpre 0.06 x max|W2| in the QRS search window
p.umbral2a = 0.15;               % relative threshold of the second peak before the QRS
p.umbral2p = 0.18;               % relative threshold of the second peak after the QRS
p.QRS_window = 0.1;              % half window around the R peak for the main WT peaks
p.QRS_wtol_paa = 0.07;           % search window for the peak before pa
p.QRS_wtol_za = 0.08;            % search window for the zero before pa
p.QRS_wtol_pantza = 0.08;        % search window for the peak before za (and for zaa, the peak before zaa)
p.QRS_wtol_ppp = 0.13;           % search window for the peak after pp
p.QRS_wtol_zp = 0.13;            % search window for the zero after pp (and zpp)
p.QRS_wtol_ppostzp = 0.08;       % search window for the peak after zp (and after zpp)
p.farza = 0.16;                  % max time between za and the R peak
p.farzaa = 0.16;                 % max time between zaa and za
p.farzp = 0.16;                  % max time between the R peak and zp
p.farzpp = 0.16;                 % max time between zp and zpp
p.QRSon_window = 0.08;           % search window of the QRS onset before its WT peak
p.QRSoff_window = 0.08;          % search window of the QRS end after its WT peak
p.firstwaverestriction = 0.12;   % max time from the QRS onset to the R peak
p.Qwaverestriction = 0.05;       % max time from the QRS onset to the Q wave
p.Rwaverestriction = 0.08;       % max time from the QRS onset to the R wave (when it is the first wave)
p.Rprimarestriction1 = 0.12;     % max time from the R peak to the QRS end (when R' is the last wave)
p.Rprimarestriction2 = 0.05;     % max time from R' to the QRS end
p.Srestriction1 = 0.27;          % max time from the R peak to the QRS end (when S is the last wave)
p.Srestriction2 = 0.15;          % max time from S to the QRS end
% T wave (twavef.m:25-84).
p.Kton = 4;                      % T onset threshold factor
                                 % paper Appendix eq. (A.11): xi_Ton 0.25
p.Ktoff = 2.5;                   % T end threshold factor
                                 % paper Appendix eq. (A.12): xi_Tend 0.4
p.umbraldetT = 0.25;             % T-wave detection threshold (x RMS of W4 over the RR interval)
                                 % paper Appendix eq. (A.3): eps_T 0.25 x RMS(W4) between two consecutive QRS
p.umbralsig = 0.125;             % (1/8) relative threshold of a significant secondary peak (T and P)
                                 % paper Appendix eqs. (A.7), (A.8): gamma_T, gamma_P 0.125 x max|W4| in sw_T, sw_P
p.rrant_mintol = 0.5;            % min RR (s, and min ratio to the averaged RR) accepted in the averaged RR
p.rrant_maxtol = 1.5;            % max RR (s, and max ratio) accepted in the averaged RR
p.rrant_average = [0.8 0.2];     % weights of the exponentially averaged RR
p.inivent_tol = 0.1;             % T window start after the R peak
p.inivent_tol_S = 0.05;          % T window start after the S wave
p.finvent_tol = 0.240;           % T window end: margin before the next R peak
p.finvent_max = 0.6;             % T window end after the R peak (s, or x RR when RR > 1 s)
p.scale = 4;                     % WT scale of the T wave
p.scale2 = 5;                    % WT scale of the second T-wave search
p.scalezerocros = 3;             % WT scale of the T-peak zero crossing
p.scalezerocros2 = 4;            % fallback zero-crossing scale in the second search (t5.m)
p.min_vent = 0.1;                % min T window length
p.Tmax_Tmin_time_min = 0.2;      % max time between the two T-wave WT peaks
p.Tmax_Tmin_bifasic = 2.5;       % ratio factor for a biphasic T wave
p.T_bound_tol = 0.12;            % T onset/end search window
p.finvent_rr_frac = 0.4;         % T window end: at least min(this x RR, finvent_tol) before the next R peak
                                 % (twavef.m; unitless)
% P wave (pwavef.m:57-81).
p.umbraldetP = 0.02;             % P-wave detection threshold (x RMS of W4/W5 over the previous RR)
                                 % paper Appendix eq. (A.4): eps_P 0.02 x RMS(W4) between two consecutive QRS
p.inivent_tol_P = 0.34;          % P window start before the QRS onset
p.finvent_tol_P = 0.05;          % P window end before the QRS onset
p.Kpon = 2;                      % P onset threshold factor
                                 % paper Appendix eq. (A.13): xi_Pon 0.5
p.Kpoff = 1.1;                   % P end threshold factor
                                 % paper Appendix eq. (A.14): xi_Pend 0.9; ecg-kit uses 1/1.1 = 0.909
p.P_bound_tol = 0.1;             % P onset/end search window
p.min_vent_P = 0.1;              % min P window length
p.P_peaks_max_sep = 0.11;        % s: the two WT extrema of a P wave lie closer than this (pwave_task1.m)
% Multilead (SLR.m).
p.slr_k = 2;                     % a lead's onset/end is kept when k other leads lie within delta of it (SLR.m:75)
p.refrper = 0.275;               % refractory period between multilead beats (SLR.m:131)
p.slr_min_leads = 3;             % fewest delineated leads for the multilead rules (wavedet_interface.m:124)
p.slr_leads = [];                % 1-based rows of the leads that enter the multilead rules ([]: all delineated
                                 % leads); e.g. the 8 independent leads of a 12-lead ECG, since III, aVR, aVL and
                                 % aVF are combinations of I and II and cannot confirm a mark independently
% Fixes of the original, each true by default (false reproduces the original): the bug and the fix.
% qrswavef.m:251 counts the peak before pa from pp, so pa2 lands inside the QRS when the two main
% WT peaks have the same sign; fixed: counted from pa (as pp2 from pp, qrswavef.m:246)
p.fix_pa2_reference = true;
% qrswavef.m:198 reads Rprimarestriction1 (0.12 s) for the R'-to-QRS-end limit; fixed: Rprimarestriction2
p.fix_rprima_restriction2 = true;
% qrswavef.m:716 searches the onset of a re-labelled first wave with Ks, an end
% factor; fixed: Kron for S, Kq for Q, as qrswavef.m:618-625 assigns them
p.fix_onset_k_after_r_restriction = true;
% qrswavef.m:738 keeps Kroff (of R') when the last wave becomes S; fixed: Ks
p.fix_offset_k_after_rprima_restriction = true;
% qrswavef.m:517,542 search zp/zpp of a negative QRS at scale 2; fixed: scale 1, as every
% other QRS zero crossing (the QRS waves are zero crossings at the finest scale, Martinez 2004 sec. II-D.2)
p.fix_negative_qrs_zc_scale = true;
% t5.m:106,108,161,212,214 (scale-5 T search) put T' and the T end on the wrong side of the wave;
% fixed: the formulas of the scale-4 code (twavef.m)
p.fix_t5_tprima = true;
% twavef.m:551 reports scale 4 also when the scale-5 search found the T wave; fixed: the scale of the search
% that found it
p.fix_tscale = true;
% twavef.m:124-127 replaces any initial RR outside [0.5, 1.5] s by 0.5 s, also a long one, which
% cuts the T window short; fixed: the RR clamped to [0.5, 1.5] s
p.fix_rrant_clamp = true;
% the minimum of 2 samples between the two WT extrema of a wave is for 250 Hz; fixed: 2 fs/250
p.fix_sample_constants_fs = true;
% pwave_task1.m:43,48 take |mean| for the RMS at an excerpt's first beat, so its P threshold
% is near 0 (the WT has zero mean); fixed: the RMS
p.fix_p_rms_first_beat = true;
% pwavef.m:107 (> 1) leaves the P window of beat 2 unlimited by the T end of beat 1; fixed: >= 1
p.fix_p_prev_beat_guard = true;
% wavedet_3D.m:1587-1599 shorten the beat interval by a beat's position, so the last mark
% handed to the next excerpt comes from a wrong beat; fixed: the interval kept
p.fix_intervalo_nan_piconset = true;
% wavedet_3D.m:1665 writes a new field qrsoff, so the overlapping QRS end is kept; fixed: QRSoff
p.fix_qrsoff_typo = true;
% SLR.m:151 onsets = [1 4 6] (6 is the QRS end), so the multilead T onset is always NaN; fixed: [1 4 7]
p.fix_slr_ton = true;
% on a flat (quantised) stretch the WT is 0 +/- 1e-15 and the zero crossings there depend on rounding;
% fixed: WT values below the FIR error bound set to 0 (platform-independent results)
p.fix_wt_roundoff = true;
% qrswavef.m:232 with no slope around the R peak (dermax = 0) returns QRSon = R-2, QRSoff = R+2;
% fixed: the beat's QRS marks are NaN
p.fix_flat_beat = true;
% wavedet_3D.m:1766 tests the QRS onset only against the lead's R wave (NaN for a QS complex);
% fixed: also QRSon >= qrs -> NaN per lead (the multilead rule of wavedet_interface.m:155)
p.fix_lead_order_rules = true;
% qs_wt.m:104 drops 2D+2 samples of a two-stage cascade of delay D (2D+1 taps), so the WT of the cached
% banks is one sample early; fixed: 2D+1
p.fix_qs_wt_delay = true;
% the first l5 + 0.05 fs and last d5 samples have no WT (filter transient), so a beat there is not
% delineated; the record is extended with its edge value (flat: zero WT, no wave created)
p.pad_edges = true;
% the SLR picks onsets and ends of different leads independently, so Poff >= QRSon or
% QRSoff >= Ton can occur; the per-lead consistency rules are applied to the multilead marks
p.multilead_order_rules = true;
if isempty(params)
    return
end
if ~isstruct(params)
    error('ecg_delineate_wavedet:params', 'params must be a struct of overrides');
end
fn = fieldnames(p);
if isfield(params, 'faithful')
    if params.faithful
        for k = 1 : numel(fn)
            if startsWith(fn{k}, 'fix_') || any(strcmp(fn{k}, {'pad_edges', 'multilead_order_rules'}))
                p.(fn{k}) = false;
            end
        end
    end
    params = rmfield(params, 'faithful');
end
given = fieldnames(params);
unknown = setdiff(given, fn);
if ~isempty(unknown)
    error('ecg_delineate_wavedet:params', 'unknown wavedet params: %s', strjoin(sort(unknown), ', '));
end
for k = 1 : numel(given)
    p.(given{k}) = params.(given{k});
end
end
