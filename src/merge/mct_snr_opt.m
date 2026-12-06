function u = mct_snr_opt(N, a)
%MCT_SNR_OPT SNR-optimal merging weights u = (N + a*a') \ a.
%   See mct_snr_est.m for the reference.
u = (N + a * a.') \ a;
end
