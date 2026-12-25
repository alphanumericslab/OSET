function [positions, EXITFLAG] = fiducial_det_ppg(data, ecg_rpeaks_index, fs, varargin)
% fiducial_det_ppg - Photoplethysmogram (PPG) fiducial points per heart beat, given the ECG R-peaks.
%
%   Detects, in every cardiac cycle of a PPG synchronously recorded with an
%   ECG, the pulse onset, the u peak (maximal upslope), the systolic peak,
%   the dicrotic notch, the w peak (slope maximum after the notch) and the
%   diastolic peak. The ECG R-peaks define the beats: each pulse is searched
%   between its R-peak and the next one, at physiological delays (pulse
%   arrival time) from the R-peak. The detector is rule-based (local extrema
%   of the PPG and of its first derivative in beat-relative windows); it was
%   developed with the LSIM-based ECG delineator (ecg_delineate_lsim) and
%   shares its R-peak screening and beat-wise smoothing.
%
% Syntax:
%   [positions, EXITFLAG] = fiducial_det_ppg(data, ecg_rpeaks_index, fs)
%   [positions, EXITFLAG] = fiducial_det_ppg(data, ecg_rpeaks_index, fs, flag_post_processing)
%
% Inputs:
%   data: PPG signal, a row or column vector, any amplitude unit (it is
%       normalized by its moving standard deviation, so the fiducial points
%       do not depend on the unit).
%   ecg_rpeaks_index: ECG R-peak sample indexes (1-based), a vector with one
%       entry per heart beat, in the time base of data.
%   fs: Sampling frequency in Hz (any positive real value).
%   flag_post_processing (optional): 0 (default) or 1; 1 regularizes the
%       distance of each fiducial point to the systolic peak across beats
%       (step 5). [] takes the default.
%
% Outputs:
%   positions: struct of row vectors with one entry per input R-peak (sample
%       indexes, 1-based; NaN where not detected):
%              R: ECG R-peaks (the input ecg_rpeaks_index)
%          onset: pulse onset
%         u_peak: u peak (maximum of the first derivative, before the systolic peak)
%       sys_peak: systolic peak
%        d_notch: dicrotic notch
%         w_peak: w peak (maximum of the first derivative, after the dicrotic notch)
%      dias_peak: diastolic peak
%           f_hp: selected high-pass parameter in Hz (scalar, step 1)
%   EXITFLAG: struct with fields status ('succeeded', always in this
%       version) and message (empty).
%
% Requirements:
%   Signal Processing Toolbox (pwelch; via lp_filter_zero_phase)
%
% Method:
%   1. Pre-processing. The baseline (moving median over +-2 s followed by a
%      moving mean over +-1 s) is removed; the PPG is low-pass filtered at
%      8 Hz and high-pass filtered by subtracting a zero-phase low-pass at
%      f_hp Hz (lp_filter_zero_phase, -3 dB cut-offs), and normalized by its
%      moving standard deviation over +-5 s. The high-pass parameter f_hp is
%      increased from 0.5 to 1.5 Hz in steps of 0.1 Hz until the Welch power
%      below 2 Hz is less than 25% of the power below 5 Hz (stays 1.5 Hz if
%      never met). The first difference of the normalized PPG (dppg) and of a
%      more strongly high-passed copy (subtracted low-pass at f_hp + 0.25 Hz,
%      used for the dicrotic wave) are normalized in the same way.
%   2. R-peak screening. R-peaks whose preceding RR interval is more than
%      40% shorter than the local mean RR interval (unless longer than
%      0.8 s), or shorter than 0.25 s, are treated as false detections and
%      excluded (their outputs are NaN).
%   3. Per beat, from the R-peak R(p) to the next R-peak R(p+1):
%      - systolic peak: the most prominent local maximum of the PPG in
%        [R(p) + 70 ms, min(R(p+1) - 70 ms, R(p) + 1.75 s)];
%      - u peak: the most prominent local maximum of dppg between
%        R(p) + 10 ms and the systolic peak (steepest upstroke);
%      - onset: the last sample before the u peak where dppg, weighted by
%        a ramp rising from 0.05 to 1, is below 10% of dppg at the u peak
%        (the foot of the upstroke);
%      - systolic peak correction: when the upstroke flattens (dppg below
%        1% of its u-peak value) before the global maximum and the
%        onset-to-maximum time exceeds 160 ms, the systolic peak is moved
%        to that first flat point (early systolic peak of a late-peaking
%        pulse); otherwise a prominent local minimum of dppg (inflection)
%        between the u peak and the maximum, if any, is taken;
%      - dicrotic notch: the most prominent local minimum of the PPG
%        between max(onset + 210 ms, systolic peak + 70 ms) and
%        min(onset + 550 ms, R(p+1) - 30 ms), with a prominence of at least
%        1/50 of the systolic peak's (the window starts earlier when a
%        stronger maximum precedes the minimum); then the w peak is the
%        dppg maximum just after the notch and the diastolic peak the
%        maximum of the high-passed copy after the w peak;
%      - when no notch is found (or it is below the 5th percentile of the
%        PPG, i.e. not a notch), the w peak is taken from the derivative of
%        the high-passed copy and the notch and diastolic peak as the
%        minimum and the following maximum of that copy, linearly
%        detrended, within +-140 ms of the w peak.
%   4. Location refinement. The notch and the diastolic peak of step 3 are
%      extrema of high-passed copies of the PPG, which are shifted from
%      those of the pulse wave (the notch earlier, the diastolic peak later,
%      by up to tens of ms). Each is moved to the nearest local minimum
%      (notch) or maximum (diastolic peak) of the PPG after the baseline
%      removal and the 8 Hz low-pass only (no high-pass), within +-70 ms of
%      it, after the systolic peak and before the next R-peak - 10 ms (the
%      notch before the diastolic peak); it is kept where there is no such
%      extremum.
%   5. Optional post-processing (flag_post_processing = 1). For each point,
%      its distance to the systolic peak is smoothed across beats
%      (hr_smoother_conditional_z_score with thresholds 0.20 and 0.15 and a
%      half window of 180 beats, after an offset that brings the median to
%      at least 0.1 s); distances that deviate by more than 10% from their
%      moving median (+-120 beats) are replaced by the overall median, and
%      the point is placed at that distance from the systolic peak.
%
% Notes:
%   - All the cut-offs above are the -3 dB frequencies in Hz of
%     lp_filter_zero_phase, called with the cut-off normalized by fs (f/fs).
%     Until 2026 the calls passed 2*f/fs (Nyquist normalization), so every
%     cut-off was twice the stated one (16 Hz low-pass, f_hp search over 1 to
%     3 Hz); the fiducial points differ from those releases.
%   - The last kept beat, and beats whose R-peak was excluded in step 2,
%     are NaN. With fewer than 3 R-peaks all fields (R included) are NaN and
%     there is no f_hp field.
%   - With post-processing, a point missed in a beat where the systolic
%     peak was found receives the smoothed distance (it is no longer NaN).
%
% Example:
%   % Synchronous ECG and PPG sampled at fs; R-peaks from an ECG peak detector
%   [~, ~, rpeaks] = peak_det_likelihood(ecg, fs);   % consensus R-peaks
%   pos = fiducial_det_ppg(ppg, rpeaks, fs);
%   pat = (pos.sys_peak - pos.R) / fs;   % pulse arrival time to the systolic peak (s)
%
% References:
%   Elgendi M. On the analysis of fingertip photoplethysmogram signals.
%   Current Cardiology Reviews, 2012; 8(1): 14-25,
%   doi:10.2174/157340312801215782 (PPG waveform and its fiducial points).
%
% Revision History:
%   2024: First release
%   2026: Help rewritten (it described the inputs and outputs of the ECG
%       delineator). Post-processing: the offset max(0, 0.1*fs - md_temp) is
%       subtracted once (it was subtracted twice for w_peak, d_notch and
%       dias_peak), and the median distance md_temp omits the NaN of the last
%       beat (it was always NaN, which made the offset always 0).
%   2026: Filter cut-offs passed to lp_filter_zero_phase as f/fs (they were 2*f/fs, which
%       doubled every cut-off: 16 Hz low-pass, 1 to 3 Hz high-pass); fiducial points change.
%   2026: Location refinement of the dicrotic notch and the diastolic peak (step 4): they were the
%       extrema of high-passed copies of the PPG, which are shifted from those of the pulse wave (on a
%       synthetic pulse the notch was 24 ms early and the diastolic peak 28 ms late); fiducial points change.
%
% Authors:
%   Sajjad Karimi, Reza Sameni, 2024
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

EXITFLAG.status = 'succeeded';
EXITFLAG.message = [];

if nargin < 3
    error('The first 3 inputs are necessary for the fiducial detection')
end


fs_fd = fs;

% Window lengths in samples
sample_10ms = round(fs_fd*0.01);
sample_70ms = round(fs_fd*0.07);
sample_350ms = round(fs_fd*0.35);
sample_550ms = round(fs_fd*0.55);

% Check optional input arguments
if nargin > 3 && ~isempty(varargin{1})
    flag_post_processing = varargin{1};
else
    flag_post_processing = 0;
end


% Too few beats for the RR screening: all points NaN
if length(ecg_rpeaks_index)<3

    num_beats = length(ecg_rpeaks_index);
    positions = struct('R',nan(1,num_beats),'onset',nan(1,num_beats),'sys_peak',nan(1,num_beats),...
        'd_notch',nan(1,num_beats),'dias_peak',nan(1,num_beats),'u_peak',nan(1,num_beats),...
        'w_peak',nan(1,num_beats));

    return
end


data = data(:)';

% Select the high-pass parameter: raise f_hp until the residual power below
% 2 Hz is less than 25% of the power below 5 Hz (pulse band dominates)
for f_hp= 0.5:0.1:1.5

    % Baseline removal (moving median, then moving mean), 8 Hz low-pass,
    % high-pass by subtracting a low-pass at f_hp Hz, amplitude normalization
    ppg_raw = data(:)';
    ppg_raw = ppg_raw - (movmean(movmedian(ppg_raw(:),[floor(2*fs),floor(2*fs)]),[floor(1*fs),floor(1*fs)]))';
    ppg_denoised = lp_filter_zero_phase(ppg_raw, 8/fs);
    ppg_denoised = ppg_denoised - lp_filter_zero_phase(ppg_denoised, f_hp/fs);
    ppg_denoised = ppg_denoised./(movstd(ppg_denoised(:),[floor(5*fs),floor(5*fs)]))';

    % Welch spectrum (4 s windows, 50% overlap): power below 2 Hz versus below 5 Hz
    [a,b]=pwelch(ppg_denoised(:),round(4*fs),round(2*fs),round(4*fs),fs);
    ind_15 = find(b<=2,1,'last');
    ind_10 = find(b<=5,1,'last');
    if sum(a(1:ind_15(1)))/sum(a(1:ind_10(1)))<0.25
        break;
    end

end

positions_out.f_hp = f_hp;

% Final pre-processing with the selected f_hp (same steps as in the loop)
ppg_raw = data(:)';
ppg_raw = ppg_raw - (movmean(movmedian(ppg_raw(:),[floor(2*fs),floor(2*fs)]),[floor(1*fs),floor(1*fs)]))';
ppg_denoised = lp_filter_zero_phase(ppg_raw, 8/fs);
ppg_denoised = ppg_denoised - lp_filter_zero_phase(ppg_denoised, f_hp/fs);
data = ppg_denoised./(movstd(ppg_denoised(:),[floor(5*fs),floor(5*fs)]))';
% First derivative (first difference), normalized by twice its moving standard deviation
dppg = [0, (diff(data(:)))'];
dppg = 0.5*dppg./(movstd(dppg(:),[floor(5*fs),floor(5*fs)]))';


% More strongly high-passed copy and its derivative: the dicrotic wave stands
% out from the slow diastolic decay
data_cwd = data - lp_filter_zero_phase(data, (f_hp+0.25)/fs);
dppg_cwd = [0, (diff(data_cwd(:)))'];
dppg_cwd = 0.5*dppg_cwd./(movstd(dppg_cwd(:),[floor(5*fs),floor(5*fs)]))';

ecg_rpeaks_index = ecg_rpeaks_index(:);
ecg_rpeaks_index_org = ecg_rpeaks_index;
ind_org = 1:length(ecg_rpeaks_index_org);


% R-peak screening: local mean of the robust RR intervals (capped at 1.75 s)
% over a half window of 5 to 60 beats
rr_intervals_ecg = hr_smoother_conditional_z_score(ecg_rpeaks_index);
N = max(5,min(60,ceil(length(ecg_rpeaks_index)/20)));
rr_intervals_ecg(rr_intervals_ecg>1.75*fs) = 1.75*fs;
avg_intervals_ecg = movmean(rr_intervals_ecg,[N,N]);
% Exclude an R-peak whose preceding interval is > 40% shorter than the local
% mean (unless > 0.8 s) or shorter than 0.25 s: likely a false detection
index_remove = 1+find(((diff(ecg_rpeaks_index(:))./avg_intervals_ecg-1)<-0.4 & ~(diff(ecg_rpeaks_index(:))>0.8*fs)) | diff(ecg_rpeaks_index(:))<0.25*fs);
ecg_rpeaks_index(index_remove) =[];

index_remove2 = ind_org(index_remove);
index_remove = unique([index_remove2(:)]);

num_beats = length(ecg_rpeaks_index);
positions = struct('R',nan(1,num_beats),'onset',nan(1,num_beats),'sys_peak',nan(1,num_beats),...
    'd_notch',nan(1,num_beats),'dias_peak',nan(1,num_beats),'u_peak',nan(1,num_beats),...
    'w_peak',nan(1,num_beats));


ecg_rpeaks_index = ecg_rpeaks_index(:)';
sys_peak_index = nan*ecg_rpeaks_index;
sys_peak_index_max = nan*ecg_rpeaks_index; % global PPG maximum of the beat, before the correction
du_peak_index = nan*ecg_rpeaks_index;
dw_peak_index = nan*ecg_rpeaks_index;
onset_index = nan*ecg_rpeaks_index;

dnotch_peak_index = nan*ecg_rpeaks_index;
dias_peak_index = nan*ecg_rpeaks_index;

% A "notch" below the 5th percentile of the PPG is a pulse foot, not a notch
thr_5perc = prctile(data,5);
% Each beat is searched up to the next R-peak, so the last beat is not processed
for p = 1:num_beats-1

    % Systolic peak: most prominent PPG maximum between R + 70 ms and
    % min(next R - 70 ms, R + 1.75 s); P_sys is its prominence
    temp_index = ecg_rpeaks_index(p)+sample_70ms:min(ecg_rpeaks_index(p+1)-sample_70ms,ecg_rpeaks_index(p)+5*sample_350ms);

    [TF,P_sys] = islocalmax(data(temp_index),'MaxNumExtrema',1);
    TF = find(TF);
    if isempty(TF)
        continue;
    end
    P_sys = P_sys(TF(1));
    sys_peak_index(p) = temp_index(TF(1));
    sys_peak_index_max(p) = temp_index(TF(1));

    % u peak: steepest upstroke, the most prominent dppg maximum before the systolic peak
    temp_index = ecg_rpeaks_index(p)+sample_10ms:sys_peak_index_max(p);
    [TF,~] = islocalmax(dppg(temp_index),'MaxNumExtrema',1);
    TF = find(TF);
    if isempty(TF)
        continue;
    end
    du_peak_index(p) = temp_index(TF(1));

    % Onset: last sample before the u peak where the slope is below 10% of
    % the u-peak slope; the 0.05-to-1 ramp de-emphasizes the early samples,
    % so the foot closest to the upstroke is kept
    temp_index = ecg_rpeaks_index(p)+sample_10ms: du_peak_index(p);
    TF = find(dppg(temp_index).*linspace(0.05,1,length(temp_index))<0.1*dppg(du_peak_index(p)),1,'last');
    if isempty(TF)
        continue;
    end
    onset_index(p) = temp_index(TF(1));

    % Systolic peak correction: if the upstroke flattens (slope < 1% of the
    % u-peak slope) at least 20 ms before the global maximum of a long
    % upstroke (> 160 ms), the first flat point is the systolic peak
    temp_index = du_peak_index(p):sys_peak_index_max(p)-2*sample_10ms;
    TF = find(dppg(temp_index)<0.01*dppg(du_peak_index(p)),1,'first');
    if ~isempty(TF) && (sys_peak_index_max(p) -onset_index(p) > 2*(sample_70ms+sample_10ms))
        sys_peak_index(p) = temp_index(TF(1));
    else
        % Otherwise, a slope minimum (inflection, systolic shoulder) whose
        % prominence exceeds 5% of the slope drop from the u peak
        temp_index = du_peak_index(p):sys_peak_index_max(p)+sample_10ms;
        [TF,P_n] = islocalmin(dppg(temp_index),'MaxNumExtrema',1);
        TF = find(TF);
        if ~isempty(TF) && P_n(TF)>0.05*(dppg(du_peak_index(p)) - dppg(temp_index(TF(1))))
            sys_peak_index(p) = temp_index(TF(1));
        end
    end

    % Dicrotic notch: most prominent PPG minimum (prominence >= P_sys/50) in
    % [max(onset + 210 ms, systolic peak + 70 ms), min(onset + 550 ms, next R - 30 ms)]
    temp_index = max(onset_index(p)+3*sample_70ms, sys_peak_index_max(p)+sample_70ms):min( onset_index(p)+sample_550ms , ecg_rpeaks_index(p+1)-3*sample_10ms);
    [TFdn,Pdn] = islocalmin(data(temp_index),'MaxNumExtrema',1,'MinProminence',P_sys/50);
    TFdn = find(TFdn);

    [TFda,Pda] = islocalmax(data(temp_index),'MaxNumExtrema',1,'MinProminence',P_sys/50);
    TFda = find(TFda);


    % A stronger maximum before the minimum means the window started after
    % the notch: search again from max(onset + 160 ms, systolic peak + 50 ms)
    if ~isempty(TFdn) && ~isempty(TFda) && TFda< TFdn && Pdn(TFdn)<0.75*Pda(TFda)
        temp_index = max(onset_index(p)+2*(sample_70ms+sample_10ms), sys_peak_index_max(p)+sample_70ms-2*sample_10ms):min( onset_index(p)+sample_550ms , ecg_rpeaks_index(p+1)-3*sample_10ms);
        [TFdn,~] = islocalmin(data(temp_index),'MaxNumExtrema',1,'MinProminence',P_sys/50);
        TFdn = find(TFdn);
    end

    if isempty(TFdn) || data(temp_index(TFdn))<thr_5perc
        % No visible notch: locate the w peak on the derivative of the
        % high-passed copy, from its two most prominent maxima
        [TFdw,Pdw] = islocalmax(dppg_cwd(temp_index),'MaxNumExtrema',2);
        TFdw = find(TFdw);
        temp = dppg_cwd(temp_index);
        if ~isempty(TFdw)
            if ~isempty(TFdw)
                P = Pdw;
                if isscalar(TFdw)
                    P(TFdw) = 0;
                    [~, TF_minU] = max(P);
                    TFdw(2) = TF_minU;
                else
                    % Keep the earlier maximum unless the later one is higher
                    % (prominence + value) and of comparable prominence (< 2x)
                    P_min=P(TFdw(1)) + temp(TFdw(1));
                    P_minU=P(TFdw(2))+ temp(TFdw(2));
                    if P_min < P_minU && P(TFdw(1))/P(TFdw(2))<2
                        TFdw = flip(TFdw);
                    end
                end
            end
            dw_peak_index(p) = temp_index(TFdw(1));
            % Notch and diastolic peak: minimum and following maximum of the
            % linearly detrended high-passed copy within +-140 ms of the w peak
            temp_index = max(sys_peak_index_max(p),dw_peak_index(p)-2*sample_70ms):min(ecg_rpeaks_index(p+1)-sample_10ms,dw_peak_index(p)+2*sample_70ms);
            data_detrended =  data_cwd(temp_index) - linspace( data_cwd(temp_index(1)),data_cwd(temp_index(end)), length(temp_index));
            [TFdn,~] = islocalmin(data_detrended,'MaxNumExtrema',1);
            TFdn = find(TFdn);

            [TFdias,~] = islocalmax(data_detrended,'MaxNumExtrema',1);
            TFdias = find(TFdias);

            if ~isempty(TFdn) &&  ~isempty(TFdias) && TFdias > TFdn
                dnotch_peak_index(p) = temp_index(TFdn(1));
                dias_peak_index(p) = temp_index(TFdias);
            end

        end

    else
        % Notch found: the w peak is the dppg maximum in [notch - 20 ms, notch + 170 ms]
        dnotch_peak_index(p) = temp_index(TFdn(1));
        temp_index = temp_index(max(1,TFdn(1)-2*sample_10ms):min(length(temp_index),max(TFdn(1)+2*sample_70ms+3*sample_10ms)));
        [TFdw,~] = islocalmax(dppg(temp_index),'MaxNumExtrema',1);
        TFdw = find(TFdw);
        if ~isempty(TFdw)
            dw_peak_index(p) = temp_index(TFdw(1));
            % Diastolic peak: maximum of the high-passed copy after the w
            % peak, within three notch-to-w distances
            temp_index = dw_peak_index(p): min(ecg_rpeaks_index(p+1)-sample_10ms, dw_peak_index(p)+ 3*(dw_peak_index(p)-dnotch_peak_index(p)));
            [TFdias,~] = islocalmax(data_cwd(temp_index),'MaxNumExtrema',1);
            TFdias = find(TFdias);
            if ~isempty(TFdias)
                dias_peak_index(p) = temp_index(TFdias);
            end
        else
            % No w peak: the notch is not confirmed
            dnotch_peak_index(p) = nan;
        end
    end


end

% Location refinement: the notch and the diastolic peak were located on high-passed copies of the PPG,
% whose extrema are shifted from those of the pulse wave (notch earlier, diastolic peak later); each is
% moved to the nearest local minimum (notch) or maximum (diastolic peak) of the PPG low-passed at 8 Hz
% without high-pass, within +-70 ms, after the systolic peak and before the next R-peak - 10 ms
ppg_lp = lp_filter_zero_phase(ppg_raw, 8/fs); % ppg_raw: the PPG after the baseline removal
for p = 1:num_beats-1
    R_next = ecg_rpeaks_index(p+1);
    if ~isnan(dnotch_peak_index(p))
        if ~isnan(dias_peak_index(p)), hi = dias_peak_index(p) - 1; else, hi = R_next - sample_10ms; end
        dnotch_peak_index(p) = nearest_extremum(ppg_lp, dnotch_peak_index(p), ...
            max(dnotch_peak_index(p) - sample_70ms, sys_peak_index_max(p) + 1), min(dnotch_peak_index(p) + sample_70ms, hi), 'min');
    end
    if ~isnan(dias_peak_index(p))
        if ~isnan(dnotch_peak_index(p)), lo = dnotch_peak_index(p) + 1; else, lo = sys_peak_index_max(p) + 1; end
        dias_peak_index(p) = nearest_extremum(ppg_lp, dias_peak_index(p), ...
            max(dias_peak_index(p) - sample_70ms, lo), min(dias_peak_index(p) + sample_70ms, R_next - sample_10ms), 'max');
    end
end

positions.onset = onset_index;
positions.sys_peak = sys_peak_index;
positions.d_notch = dnotch_peak_index;
positions.dias_peak = dias_peak_index;
positions.u_peak = du_peak_index;
positions.w_peak = dw_peak_index;

% Post-processing: for each point, the distance to the systolic peak is
% smoothed across beats. The offset max(0, 0.1*fs - md_temp) raises the
% median distance to at least 0.1 s before the smoother (whose thresholds
% are relative to the median) and is removed afterwards; distances still
% more than 10% from their moving median (+-120 beats) take the median.
if flag_post_processing>0

    % Refine onset position relative to systolic peak
    this_fiducials = positions.onset;
    dur_qrs = sys_peak_index(:) - this_fiducials(:);
    md_temp = median(dur_qrs, 'omitnan'); % the last beat has no fiducial (NaN)
    dur_qrs = max(0,0.1*fs-md_temp) + dur_qrs;

    dur_qrs = hr_smoother_conditional_z_score([zeros(length(dur_qrs),1),dur_qrs],0.20,0.15,180);
    ind_median = abs(dur_qrs - movmedian(dur_qrs,[120,120]))/median(dur_qrs)>0.1;
    dur_qrs(ind_median) = median(dur_qrs);

    dur_qrs = round(dur_qrs-max(0,0.1*fs-md_temp));
    positions.onset = sys_peak_index(:)' - dur_qrs(:)'; % Onset position before systolic peak

    % Refine u_peak position relative to systolic peak
    this_fiducials = positions.u_peak;
    dur_qrs = sys_peak_index(:) - this_fiducials(:);
    md_temp = median(dur_qrs, 'omitnan'); % the last beat has no fiducial (NaN)
    dur_qrs = max(0,0.1*fs-md_temp) + dur_qrs;

    dur_qrs = hr_smoother_conditional_z_score([zeros(length(dur_qrs),1),dur_qrs],0.20,0.15,180);
    ind_median = abs(dur_qrs - movmedian(dur_qrs,[120,120]))/median(dur_qrs)>0.1;
    dur_qrs(ind_median) = median(dur_qrs);

    dur_qrs = round(dur_qrs-max(0,0.1*fs-md_temp));
    positions.u_peak = sys_peak_index(:)' - dur_qrs(:)'; % U wave peak position before systolic peak

    % Refine w_peak position relative to systolic peak
    this_fiducials = positions.w_peak;
    dur_qrs = this_fiducials(:) - sys_peak_index(:);
    md_temp = median(dur_qrs, 'omitnan'); % the last beat has no fiducial (NaN)
    dur_qrs = max(0,0.1*fs-md_temp) + dur_qrs;

    dur_qrs = hr_smoother_conditional_z_score([zeros(length(dur_qrs),1),dur_qrs],0.20,0.15,180);
    ind_median = abs(dur_qrs - movmedian(dur_qrs,[120,120]))/median(dur_qrs)>0.1;
    dur_qrs(ind_median) = median(dur_qrs);

    dur_qrs = round(dur_qrs-max(0,0.1*fs-md_temp));
    positions.w_peak  = sys_peak_index(:)' + dur_qrs(:)'; % W wave peak position after systolic peak

    % Refine dicrotic notch position relative to systolic peak
    this_fiducials = positions.d_notch;
    dur_qrs = this_fiducials(:) - sys_peak_index(:);
    md_temp = median(dur_qrs, 'omitnan'); % the last beat has no fiducial (NaN)
    dur_qrs = max(0,0.1*fs-md_temp) + dur_qrs;

    dur_qrs = hr_smoother_conditional_z_score([zeros(length(dur_qrs),1),dur_qrs],0.20,0.15,180);
    ind_median = abs(dur_qrs - movmedian(dur_qrs,[120,120]))/median(dur_qrs)>0.1;
    dur_qrs(ind_median) = median(dur_qrs);

    dur_qrs = round(dur_qrs-max(0,0.1*fs-md_temp));
    positions.d_notch  = sys_peak_index(:)' + dur_qrs(:)'; % Dicrotic notch position after systolic peak

    % Refine diastolic peak position relative to systolic peak
    this_fiducials = positions.dias_peak;
    dur_qrs = this_fiducials(:) - sys_peak_index(:);
    md_temp = median(dur_qrs, 'omitnan'); % the last beat has no fiducial (NaN)
    dur_qrs = max(0,0.1*fs-md_temp) + dur_qrs;

    dur_qrs = hr_smoother_conditional_z_score([zeros(length(dur_qrs),1),dur_qrs],0.20,0.15,180);
    ind_median = abs(dur_qrs - movmedian(dur_qrs,[120,120]))/median(dur_qrs)>0.1;
    dur_qrs(ind_median) = median(dur_qrs);

    dur_qrs = round(dur_qrs-max(0,0.1*fs-md_temp));
    positions.dias_peak  = sys_peak_index(:)' + dur_qrs(:)'; % Diastolic peak position after systolic peak


end

positions.R = ecg_rpeaks_index;

% Map the kept beats back to the input R-peaks; excluded R-peaks get NaN
L = length(ecg_rpeaks_index_org);
index_R = 1:L;
index_R(index_remove) =[];

positions_out.R = nan(1,L);      positions_out.R = ecg_rpeaks_index_org(:)';
positions_out.onset = nan(1,L);    positions_out.onset(index_R) = positions.onset;
positions_out.u_peak = nan(1,L);   positions_out.u_peak(index_R) = positions.u_peak;
positions_out.sys_peak = nan(1,L);      positions_out.sys_peak(index_R) = positions.sys_peak;

positions_out.d_notch = nan(1,L);      positions_out.d_notch(index_R) = positions.d_notch;
positions_out.w_peak = nan(1,L);  positions_out.w_peak(index_R) = positions.w_peak;
positions_out.dias_peak = nan(1,L);      positions_out.dias_peak(index_R) = positions.dias_peak;

positions = positions_out;


end


function k = nearest_extremum(v, i, lo, hi, kind)
% Sample number of the local minimum (kind 'min') or maximum ('max') of v nearest to the sample i within
% [lo, hi]; i itself when there is none (the earlier one on a tie of distances)
lo = max(lo, 2); hi = min(hi, length(v) - 1);
k = i;
if hi < lo
    return
end
idx = lo:hi;
a = v(idx); prev = v(idx - 1); nxt = v(idx + 1);
if strcmp(kind, 'min')
    ok = a < prev & a <= nxt;
else
    ok = a > prev & a >= nxt;
end
if ~any(ok)
    return
end
c = idx(ok);
[~, j] = min(abs(c - i));
k = c(j);
end
