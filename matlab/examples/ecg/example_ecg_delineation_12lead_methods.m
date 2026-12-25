% example_ecg_delineation_12lead_methods - The five delineators of
%   ecg_delineate_12lead (fiducial_source 'bayes', 'per_beat_median',
%   'average', 'wavedet' and 'lsim') on the PTB-XL sample record ecg_0006:
%   their fiducial points on two beats of lead V5, their global points on the
%   average beats of leads II, V2 and V5, and a table of the global intervals
%   (PR, P duration, QRS duration, QT).
%
%   Requirements: the wavedet reimplementation (third_party/wavedet/matlab on
%   the path; setup_oset adds it in a clone of the repository), for 'wavedet'
%   and the default fusion 'bayes'.
%
% Revision History:
%   2026: First release (OSET v5). Python twin:
%       python/examples/ecg/example_ecg_delineation_12lead_methods.py
%   2026: Renamed from test_ecg_delineation_12lead_methods (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% The five delineators of a 12-lead ECG in OSET, side by side on a PTB-XL record.
% ECG delineation finds the fiducial points of each beat: the onset, peak and end of the P wave, the onset
% and end of the QRS complex, and the peak and end of the T wave. From them come the global intervals of
% a clinical ECG report: the PR interval, the P-wave and QRS durations and the QT interval.
% `oset.ecg.delineation.ecg_delineate_12lead` runs a whole 12-lead chain (filtering, R peaks, beat
% grouping, the average beat of the dominant beats) and then one of five delineators, chosen by
% `fiducial_source`:
%
% * `"average"`: OSET's average-beat delineator (`ecg_delineate_avg_beat`) on the median beat of the
%   dominant beats, with global (multilead) points;
% * `"per_beat_median"`: the same delineator on every dominant beat alone, each point the median over the
%   beats (it removes the smearing of an averaged beat and the noise of a single beat);
% * `"wavedet"`: the wavelet delineator of Martinez et al. (2004), in `ecg_delineate_wavedet`, a
%   reimplementation for OSET inspired by the ecg-kit code and the authors' published papers, run on the
%   record with the R peaks of the chain, its per-beat marks merged as medians;
% * `"lsim"`: LSIM-Deli (`ecg_delineate_lsim`; Karimi and Sameni), a latent structure influence model
%   (coupled hidden Markov models) run on each lead, the global point of a beat being the median over the
%   leads; its initialisation is random, so the random state of OSET is set before it;
% * `"bayes"` (the default): a Bayesian fusion of the per-beat median, wavedet and a third configuration,
%   each corrected by its bias and weighted by the minimum-variance (BLUE) weights of its errors against
%   a reference, here the default: the global points of GE's 12SL program on 400 PTB-XL records.
%
% This example runs the five on the same record and shows where each puts the fiducial points: on three
% beats of lead II, and on the average beats of a few leads, then prints the global intervals of each.
%
% What to look for: the methods agree on the R peak (it is given: the chain's R peaks) and closely on the
% P peak and the T peak; they differ most on the boundaries, the onsets and ends of the waves, whose
% definition is a convention (where a slow wave leaves the baseline) rather than a sharp feature: the QRS
% onset and end and the T end (wavedet puts the QRS onset earlier and its end later, LSIM ends the T wave
% earlier), and the P onset (the fusion puts it later, the convention of 12SL). The differences of a few ms
% to a few tens of ms change the intervals by the same amounts.
%
% How good each is, against expert and device annotations on public databases (LUDB, QTDB, PTB-XL with the
% 12SL points), with confidence intervals and paired comparisons, is the subject of the benchmarks of OSET:
% see the benchmark suite ([benchmarks/README.md](../../../benchmarks/README.md)) and the ECG delineation
% leaderboard ([benchmarks/ecg-fiducial-points/LEADERBOARD.md](../../../benchmarks/ecg-fiducial-points/LEADERBOARD.md)).
% The benchmarks also compare OSET's delineators with external tools (ecg-kit, NeuroKit2, ECGDeli); these are
% used by the benchmarks only, never by OSET's functions or examples.
%
% Requirements: the wavedet reimplementation is an optional package with its own terms, in
% third_party/wavedet (Python: the extra `oset[wavedet]`, or third_party/wavedet/python/src on the Python
% path; MATLAB: third_party/wavedet/matlab on the path, which setup_oset adds in a clone of the
% repository). `"wavedet"` and the default fusion `"bayes"` need it; the other three methods do not.
%
% References: J. P. Martinez, R. Almeida, S. Olmos, A. P. Rocha and P. Laguna, "A wavelet-based ECG
% delineator: evaluation on standard databases," IEEE Trans. Biomed. Eng., 51(4):570-581, 2004,
% doi:10.1109/TBME.2003.821031. P. Wagner et al., "PTB-XL, a large publicly available electrocardiography
% dataset," Sci. Data, 7:154, 2020, doi:10.1038/s41597-020-0495-6. N. Strodthoff et al., "PTB-XL+, a
% comprehensive electrocardiographic feature dataset," Sci. Data, 10:279, 2023,
% doi:10.1038/s41597-023-02153-8.

clear
close all
clc

%% Data
% Sample record ecg_0006: a PTB-XL record (12 standard leads, 10 s at 500 Hz) stored as 16-bit ADC
% samples; the physical value in mV is (data - adc_zero) / adc_gain. `ecg_delineate_12lead` takes the
% ECG in uV.
rec = load('ecg_0006.mat');
fs = rec.fs;
leads = strsplit(rec.channel_names, ',');
ecg_mv = (double(rec.data) - rec.adc_zero') ./ rec.adc_gain'; % mV
ecg_uv = 1000*ecg_mv; % uV, the unit of ecg_delineate_12lead
fprintf('%d leads (%s), %.0f s at %.0f Hz\n', numel(leads), strjoin(leads, ', '), size(ecg_mv, 2)/fs, fs);

%% The five delineators
% The same chain is run five times, changing only `fiducial_source`; every other parameter keeps its
% default. LSIM draws its initialisation from OSET's random stream, which is seeded (`rng(0)`, MATLAB's
% start-up state) before each run, so that the MATLAB twin gives the same marks. LSIM is much slower than
% the others (it fits a model to every lead).
methods = {'bayes', 'per_beat_median', 'average', 'wavedet', 'lsim'};
results = cell(1, numel(methods));
for i = 1 : numel(methods)
    rng(0); % the random state of LSIM's initialisation (no effect on the other methods)
    results{i} = ecg_delineate_12lead(ecg_uv, fs, leads, fiducial_source=methods{i});
end
ref = results{1}; % the chain (filtering, R peaks, average beat) is the same for all the methods
fprintf('%d beats, all of the dominant shape: %d\n', numel(ref.r_peaks), all(ref.dominant));

%% The global intervals
% From each method's global points (ms): PR = QRS onset - P onset, P duration = P end - P onset,
% QRS duration = QRS end - QRS onset, QT = T end - QRS onset.
%
% What to look for: the spread over the methods, which is the size of the convention differences
% described above: a few ms for the P duration (104-108 ms), 16 ms for the QRS duration (wavedet's wider
% QRS, 110 ms against 92-96 ms), and about 20 ms for the PR interval (132-152 ms, LSIM the longest, with
% its earlier P onset) and for the QT interval (392-412 ms, LSIM the shortest, with its earlier T end).
names = {'bayes (default)', 'per_beat_median', 'average', 'wavedet', 'lsim'};
fprintf('%-18s %8s %11s %9s %8s\n', 'method', 'PR (ms)', 'P dur (ms)', 'QRS (ms)', 'QT (ms)');
for i = 1 : numel(methods)
    g = results{i}.global_points;
    fprintf('%-18s %8.0f %11.0f %9.0f %8.0f\n', names{i}, 1000*(g.QRSon - g.Pon)/fs, 1000*(g.Poff - g.Pon)/fs, ...
        1000*(g.QRSoff - g.QRSon)/fs, 1000*(g.Toff - g.QRSon)/fs);
end

%% (a) The fiducial points of every method on two beats of lead V5
% The filtered lead V5 (the chain's filtered signal, in mV) over beats 4 and 5, once per method, with the
% method's points of each beat: P wave (green), QRS complex (red) and T wave (blue); onsets as
% right-pointing triangles, peaks as circles, ends as left-pointing triangles; the dotted vertical lines
% are the QRS onset and the T end, the boundaries of the QT interval. V5 is shown because the limb leads
% of this record carry muscle noise, while V5 shows the P, QRS and T waves cleanly. The points of a beat
% are the method's global (multilead) points carried to the beat by template matching of its waves
% (`ecg_beat_points_template`): the same points as those of the table, beat by beat, and the same for
% every lead (a global onset may thus precede the visible onset in V5, since another lead starts
% earlier).
%
% What to look for: the peaks (circles) agree from panel to panel; the onsets and ends move: the QRS
% onset of wavedet earlier and its QRS end later, the T end of LSIM earlier, the P onset of LSIM earlier
% and that of the fusion later.
fids = {'Pon', 'P', 'Poff', 'QRSon', 'QRSoff', 'T', 'Toff'};
fid_colors = {[0 0.5 0], [0 0.5 0], [0 0.5 0], [1 0 0], [1 0 0], [0 0 1], [0 0 1]}; % P green, QRS red, T blue
fid_markers = {'>', 'o', '<', '>', '<', 'o', '<'}; % onsets, peaks, ends
fid_names = {'P onset', 'P peak', 'P end', 'QRS onset', 'QRS end', 'T peak', 'T end'};
lead_shown = find(strcmp(leads, 'V5'));
x_lead = ref.ecg_filtered(lead_shown, :)/1000; % mV
beats = [4 5]; % beats 4 and 5, inside the record
b0 = min(cellfun(@(r) r.beat_points.Pon(beats(1)), results));
b1 = max(cellfun(@(r) r.beat_points.Toff(beats(end)), results));
span = fix(b0 - 0.1*fs) : fix(b1 + 0.1*fs) - 1; % 100 ms of margin (1-based samples)
figure('Position', [50 50 1500 1300]);
tl = tiledlayout(numel(methods), 1, 'TileSpacing', 'compact');
for i = 1 : numel(methods)
    nexttile; hold on
    bp = results{i}.beat_points;
    h = plot((span - 1)/fs, x_lead(span), 'Color', [0.3 0.3 0.3], 'LineWidth', 1.2);
    hq = [];
    for b = beats
        for k = {'QRSon', 'Toff'}
            if isfinite(bp.(k{1})(b))
                hq = xline((bp.(k{1})(b) - 1)/fs, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2);
            end
        end
        for k = 1 : numel(fids)
            v = bp.(fids{k})(b);
            if isfinite(v)
                face = fid_colors{k};
                if fid_markers{k} == 'o', face = 'none'; end
                hf(k) = plot((v - 1)/fs, x_lead(v), fid_markers{k}, 'Color', fid_colors{k}, ...
                    'MarkerFaceColor', face, 'MarkerSize', 10, 'LineWidth', 2); %#ok<SAGROW>
            end
        end
    end
    title(sprintf('fiducial_source = "%s"', methods{i}), 'Interpreter', 'none', 'FontWeight', 'normal', ...
        'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0 1.0 0]);
    ylabel('V5 (mV)');
    grid on; box on
    axis tight
    yl = ylim; ylim(yl + [-0.08 0.08]*diff(yl)); % room for the markers at the extremes
    if i < numel(methods)
        set(gca, 'XTickLabel', []); % one time axis, under the last panel
    else
        xlabel('time (s)');
        lg = legend([h, hf, hq], [{'lead V5 (filtered)'}, fid_names, {'QRS onset and T end (QT)'}], ...
            'Orientation', 'horizontal', 'NumColumns', 9);
        lg.Layout.Tile = 'south';
    end
end
title(tl, '(a) The fiducial points of the five delineators on beats 4 and 5 of lead V5 (ecg\_0006, PTB-XL)');

%% (b) The global points of every method on the average beats
% Top: the average beat of the dominant beats (the chain's median beat, the same for every method) of
% leads II, V2 and V5, in mV against the time from the R peak (ms). Bottom, on the same time axis: one
% row per method with its global points as ticks (P onset, peak and end in green, QRS onset and end in
% red, T peak and end in blue). The global points are multilead, one set of points for all the leads, so
% the rows are the same under the three leads, while the leads show that each wave starts and ends at a
% different time in each lead (a global onset is close to the earliest lead onset, a global end to the
% latest lead end).
%
% What to look for: the rows line up at the peaks and part at the boundaries; the QRS end and the T end
% are where the methods differ most.
avg = ref.avg_beat/1000; % mV
c0 = ref.avg_center;
t_ms = 1000*((1:size(avg, 2)) - c0)/fs;
show = {'II', 'V2', 'V5'};
figure('Position', [50 50 1500 800]);
tl = tiledlayout(5, numel(show), 'TileSpacing', 'compact');
for col = 1 : numel(show)
    nexttile(col, [3 1]);
    hb = plot(t_ms, avg(strcmp(leads, show{col}), :), 'k', 'LineWidth', 1.5);
    title(sprintf('lead %s', show{col}), 'FontWeight', 'normal');
    grid on; box on
    xlim([-250 400]);
    if col == 1, ylabel('amplitude (mV)'); end
    nexttile(3*numel(show) + col, [2 1]); hold on
    for j = 1 : numel(methods)
        g = results{j}.global_points;
        for k = 1 : numel(fids)
            if isfinite(g.(fids{k}))
                tk = 1000*(g.(fids{k}) - c0)/fs;
                hw(k) = plot([tk tk], [j - 0.35, j + 0.35], 'Color', fid_colors{k}, 'LineWidth', 2.5); %#ok<SAGROW>
            end
        end
    end
    set(gca, 'YDir', 'reverse', 'YTick', 1:numel(methods));
    if col == 1
        set(gca, 'YTickLabel', methods, 'TickLabelInterpreter', 'none');
        ylabel('global points');
    else
        set(gca, 'YTickLabel', []);
    end
    ylim([0.5, numel(methods) + 0.5]);
    xlim([-250 400]);
    grid on; box on
    xlabel('time from the R peak (ms)');
end
lg = legend([hb, hw(1), hw(4), hw(6)], {'average beat', 'P onset, peak, end', 'QRS onset, end', 'T peak, end'}, ...
    'Orientation', 'horizontal');
lg.Layout.Tile = 'south';
title(tl, '(b) The global points of the five delineators on the average beats (ecg\_0006, PTB-XL)');
