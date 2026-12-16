function c = kt_ftc_fft(x, delay)
%KT_FTC_FFT EIDORS frame_timing_correct FFT mode with a per-row delay.
%   c = kt_ftc_fft(x, delay)   x: M x N rows of frames, delay: M x 1 (fraction of a frame)
%   With delay = (0:207)'/208 this reproduces frame_timing_correct(x, 'FFT', []) (kt_test_g0).
%
% Author: Hoang Nhut Huynh

N = size(x, 2);
Y = fft(x, [], 2) / N;
idx = 2:floor(N/2);
n = 1:numel(idx);
C = zeros(size(x));
C(:, 1) = Y(:, 1);
C(:, idx) = 2 * abs(Y(:, idx)) .* exp(1i*(angle(Y(:, idx)) - 2*pi*delay(:)*n/N));
c = real(ifft(C, N, 2)) * N;
end
