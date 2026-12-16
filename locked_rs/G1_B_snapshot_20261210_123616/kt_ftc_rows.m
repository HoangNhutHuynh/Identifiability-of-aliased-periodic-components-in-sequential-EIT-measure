function [X, delay] = kt_ftc_rows(dv, fs, nu, rec, opt, pairs, n_stim, scale)
%KT_FTC_ROWS FTC (Yerworth and Bayford FFT mode) on the stored rows only (G0, audit A1-07).
%   X = kt_ftc_rows(dv, fs, nu, rec, opt, pairs, n_stim, scale)
%   Same arithmetic as EIDORS frame_timing_correct(.., 'FFT') (checked in kt_test_g0), but
%   each stored row gets the delay of its own acquisition position in the device sequence,
%   ((s-1)K + k-1)/(S K) of a frame, K = measurements per injection; no reciprocal copies.
%   scale = 1  'stored':   FTC's own assumption (sequence spans the analysed frame)
%   scale = 1/D 'truetime': sequence spans the original frame (duty 1/D after removal)
%   Called 'adapted FTC' in the text; native FTC stays available in kt_try_ftc.
%
% Author: Hoang Nhut Huynh

K = max(pairs(:, 3));
delay = ((pairs(:, 1) - 1)*K + pairs(:, 3) - 1) / (n_stim*K) * scale;
dvc = kt_ftc_fft(dv, delay);
A = kt_analyze(dvc, fs, nu, zeros(size(dv, 1), 1), rec, {'naive'}, opt);
X = A.X.naive;
end
