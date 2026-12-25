% example_baseline_wander_dft - Baseline wander and powerline removal by
%   zeroing DFT bins (PTB record, 1 kHz).
%
% Revision History:
%   2018: First release (testBaselineWanderRemovalDFT)
%   2026: Renamed (snake_case). The record is converted to mV (ADC zero and
%       gain); one lead shown: spectra with the zeroed bands and zooms,
%       10 s before/after, and the circular edge transients. Python twin:
%       python/examples/ecg/example_baseline_wander_dft.py
%   2026: Renamed from test_baseline_wander_dft (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2018
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Baseline wander and powerline removal by zeroing DFT bins (PTB record, 1 kHz)
% A simple frequency-domain filter: the DFT of the whole record is computed, the bins of the baseline
% wander (below 0.4 Hz) and of the powerline and its odd harmonics (50, 150, 250 and 350 Hz, $\pm$0.5
% Hz) are set to zero together with their mirror bins, and the signal is reconstructed by the inverse
% DFT. Such a filter has an ideal (brick-wall) response but is non-causal and requires the whole
% record; it also causes ringing near abrupt changes.
%
% What to look for: the zeroed bands in the spectrum (the baseline wander below 0.4 Hz holds most of
% the power of this record, while its powerline bins are barely above their neighbours); the flat
% baseline after the filter; and the transients at both ends of the record: the DFT treats the record
% as periodic, so the jump between its last and first samples is filtered as if it were part of the
% signal.

clear
close all
clc

%% A PTB record and its DFT
% The sample record ecg_0008 (15 leads of the PTB Diagnostic ECG Database, 115.2 s at 1 kHz) is
% stored as 16-bit ADC samples; it is converted to mV with the record's ADC zero and gain (2000 ADC
% units per mV). The DFT of the whole record (115200 points, a resolution of about 0.009 Hz) is
% computed for every lead; lead II, which has a large baseline wander, is shown.
rec = load('ecg_0008.mat');
fs = rec.fs;
d = ((double(rec.data) - rec.adc_zero(:))./rec.adc_gain(:))'; % samples x leads (mV)
N = size(d, 1);
lead = find(strcmp(strsplit(rec.channel_names, ','), 'ii'));
S = fft(d, N, 1);
f = (0 : N - 1)*fs/N;
SS = 10*log10(abs(S).^2);

%% Zeroing the baseline and powerline bins
% The DC bin, the bins from 0.009 to 0.4 Hz and the bins within $\pm$0.5 Hz of 50, 150, 250 and 350 Hz
% are set to zero, with their mirror bins (negative frequencies), and the inverse DFT gives the
% filtered leads (real part).
bands = [0 0.4; 49.5 50.5; 149.5 150.5; 249.5 250.5; 349.5 350.5]; % zeroed bands (Hz)
S(1,:) = 0;
k1 = 2:ceil(.4*N/fs);
S(k1,:) = 0; S(N-k1+2,:) = 0;
for fc = [50 150 250 350] % powerline and its odd harmonics
    k = floor((fc - 0.5)*N/fs) : ceil((fc + 0.5)*N/fs);
    S(k,:) = 0; S(N-k+2,:) = 0;
end
SS1 = 10*log10(abs(S).^2);
dd = real(ifft(S, N, 1));
t = (0 : N - 1)/fs;

%% The spectrum before and after
% The squared magnitude of the DFT of lead II (dB re 1 mV$^2$), before and after zeroing the bins
% (shaded): (a) 0 to $f_s/2$; (b) zoom on 0-2 Hz; (c) zoom on 45-55 Hz.
%
% What to look for: the baseline wander is the large peak below 0.4 Hz, 30 to 40 dB above the ECG
% spectrum at 1-2 Hz; after the filter the bins below 0.4 Hz are gone (minus infinity in dB, not
% drawn) and the spectrum above is unchanged. Around 50 Hz the zeroed band is a 1 Hz gap, but this
% record has little powerline interference: the 50 Hz bins are not above their neighbours.
figure('Position', [50 50 1400 800]);
tl = tiledlayout(2, 2, 'TileSpacing', 'compact');
lims = {[0 fs/2], [0 2], [45 55]};
ttl = {'(a) 0 to fs/2', '(b) Zoom on 0-2 Hz (baseline wander)', '(c) Zoom on 45-55 Hz (powerline)'};
for p = 1 : 3
    if p == 1, nexttile([1 2]); else, nexttile; end
    sel = f >= lims{p}(1) & f <= lims{p}(2);
    plot(f(sel), SS(sel, lead), 'Color', [0.6 0.6 0.6], 'LineWidth', 0.6); hold on;
    plot(f(sel), SS1(sel, lead), 'b', 'LineWidth', 0.6);
    yl = ylim;
    for b = 1 : size(bands, 1)
        patch([bands(b, 1) bands(b, 2) bands(b, 2) bands(b, 1)], [yl(1) yl(1) yl(2) yl(2)], 'r', 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    end
    xlim(lims{p}); grid on; xlabel('frequency (Hz)'); ylabel('|DFT|^2 (dB re 1 mV^2)'); title(ttl{p});
    if p == 1, legend('before', 'after zeroing the bins', 'zeroed bands', 'Location', 'northeast', 'Orientation', 'horizontal'); end
end
title(tl, 'Lead II: the DFT bins of the baseline wander and of the powerline are set to zero');

% Zeroing bins is an ideal filter on the DFT grid: the rest of the spectrum is untouched.
%
%% The leads before and after, 10 s
% Lead II between 50 and 60 s, original and filtered.
%
% What to look for: the original baseline wanders by about 1 mV within these 10 s; the filtered lead
% has a flat baseline, with the beats unchanged.
w10 = t >= 50 & t <= 60;
figure('Position', [50 50 1400 600]);
tiledlayout(2, 1, 'TileSpacing', 'compact');
ax1 = nexttile; plot(t(w10), d(w10, lead), 'Color', [0.4 0.4 0.4], 'LineWidth', 0.8);
ylabel('amplitude (mV)'); grid on; title('(a) Original lead II');
ax2 = nexttile; plot(t(w10), dd(w10, lead), 'b', 'LineWidth', 0.8);
ylabel('amplitude (mV)'); grid on; title('(b) Filtered lead II (bins zeroed)'); xlabel('time (s)');
linkaxes([ax1 ax2], 'x');

%% The ends of the record: the circular edge transient
% The first and the last 3 s of lead II, original (minus its median, to share the axis) and filtered. The DFT sees the record as one period
% of a periodic signal, so the last sample (about 3.2 mV here) is followed by the first one (about
% -2.9 mV): a 6 mV step, which the filter cannot remove with the baseline (a step has power at all
% frequencies) and which it spreads over both ends of the record.
%
% What to look for: the filtered lead starts and ends near the original levels (about -3.1 and
% 2.9 mV, printed): the sharp edge of the step is kept; it returns towards zero within about 1 s and
% then oscillates slowly (the ringing of the brick-wall cut-off at 0.4 Hz, a period of about 2.5 s),
% so the beats of the first and last seconds sit on a false baseline. In practice the record is padded
% or tapered before the DFT, or the first and last seconds are discarded.
fprintf('lead II: first sample %.2f mV, last sample %.2f mV; filtered: first %.2f mV, last %.2f mV\n', ...
    d(1, lead), d(end, lead), dd(1, lead), dd(end, lead));
figure('Position', [50 50 1400 450]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
sels = {t <= 3, t >= t(end) - 3}; ttl = {'(a) The first 3 s', '(b) The last 3 s'};
for p = 1 : 2
    ax(p) = nexttile; %#ok<SAGROW>
    plot(t(sels{p}), d(sels{p}, lead) - median(d(:, lead)), 'Color', [0.5 0.5 0.5], 'LineWidth', 1); hold on;
    plot(t(sels{p}), dd(sels{p}, lead), 'b', 'LineWidth', 1.2);
    yline(0, 'k:');
    grid on; xlabel('time (s)'); title(ttl{p});
end
linkaxes(ax, 'y'); ylabel(ax(1), 'amplitude (mV)');
legend(ax(1), 'original (minus its median)', 'filtered', 'Location', 'southeast');
title(tl, 'The DFT filter treats the record as periodic: transients at both ends');

