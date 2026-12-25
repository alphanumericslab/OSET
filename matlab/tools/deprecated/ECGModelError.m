function E = ECGModelError(X,ECGmn,Phasemn,flag)
% ECGModelError - Deprecated: use ecg_gen_from_phase instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ECGModelError has been deprecated. Use ecg_gen_from_phase instead with required changes.');

Z = ecg_gen_from_phase(X, Phasemn);
if flag==0
    E = Z - ECGmn;
elseif flag==1
    E = Z;
end
