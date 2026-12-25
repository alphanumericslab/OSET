function ecgkit_wavedet_batch(in_dir, out_dir)
% ecgkit_wavedet_batch - the original ecg-kit 1.0 wavedet on every input file of a folder (benchmark driver)
%
%   Runs ecg-kit's wavedet_interface (single-lead wavedet_3D on every lead, given R peaks, then ecg-kit's
%   multilead rules SLR when at least 3 leads were delineated) on each in_dir/*.mat and writes
%   out_dir/<same name>.mat. Called by benchmarks/common/external/ecgkit.py, which starts MATLAB once per
%   batch with restoredefaultpath and then adds only the ecg-kit folders wavedet needs (no OSET code).
%
%   Input file (written by ecgkit.py with scipy.io.savemat):
%     sig    - samples x leads, double, the ECG in uV (wavedet's thresholds are relative to its wavelet
%              transform, so the unit does not change the marks)
%     fs     - sampling frequency (Hz)
%     qrs    - 1-based R-peak samples (column), the external QRS marks
%     names  - lead names (cell of char), the header's desc
%
%   Output file (MATLAB -v7, read with scipy.io.loadmat):
%     single - 1 x leads struct of 1-based samples per given R peak (NaN when not found), the fields of
%              wavedet_interface's single_lead_positions (Pon P Poff Ptipo QRSon qrs Q R S QRSoff Ton T Tprima
%              Toff Ttipo); empty fields for a lead ecg-kit skipped
%     multi  - struct of wavedet_interface's multilead_positions (Pon P Poff QRSon qrs QRSoff Ton T Tprima Toff)
%     mode   - 'SLR' (>= 3 leads delineated) or 'lead' (fewer: ecg-kit returns the first delineated lead)
%     ok     - 1 x leads logical, the leads ecg-kit delineated without error
%     seconds - wall time of the call (s)
%     err    - the error text when the whole call failed ('' otherwise)
%
%   ecg-kit's own defaults: the configuration of ECGtask_ECG_delineation (setup.wavedet.QRS_detection_only =
%   false), every lead, start_end = the whole signal, start_offset 1.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

files = dir(fullfile(in_dir, '*.mat'));
cfg = struct();
cfg.setup.wavedet.QRS_detection_only = false;
fields = {'Pon' 'P' 'Poff' 'Ptipo' 'QRSon' 'qrs' 'Q' 'R' 'S' 'QRSoff' 'Ton' 'T' 'Tprima' 'Toff' 'Ttipo'};
for f = 1:numel(files)
    in = load(fullfile(in_dir, files(f).name));
    sig = double(in.sig);
    nl = size(sig, 2);
    names = cellstr(in.names);
    hdr = struct('nsig', nl, 'freq', double(in.fs), 'nsamp', size(sig, 1), 'desc', char(names), ...
                 'gain', ones(nl, 1), 'adczero', zeros(nl, 1), 'units', repmat('uV', nl, 1));
    qrs = double(in.qrs(:));
    single = struct();
    multi = struct();
    mode = '';
    ok = false(1, nl);
    err = '';
    t0 = tic;
    try
        [ml, sl] = wavedet_interface(sig, hdr, qrs, 1:nl, cfg, [1 size(sig, 1)], 1, []);
        for i = 1:nl
            for k = 1:numel(fields)
                v = [];
                if isfield(sl(i), fields{k})
                    v = double(sl(i).(fields{k}));
                end
                single(i).(fields{k}) = v(:)';
            end
            ok(i) = ~isempty(sl(i).qrs);
        end
        if ~isempty(ml)
            for fn = fieldnames(ml)'
                multi.(fn{1}) = double(ml.(fn{1})(:))';
            end
        end
        if sum(ok) >= 3
            mode = 'SLR';
        else
            mode = 'lead';
        end
    catch ME
        err = getReport(ME, 'basic');
    end
    seconds = toc(t0);
    save(fullfile(out_dir, files(f).name), 'single', 'multi', 'mode', 'ok', 'seconds', 'err', '-v7');
    fprintf(1, '\n%s %.2f s\n', files(f).name, seconds);
end
end
