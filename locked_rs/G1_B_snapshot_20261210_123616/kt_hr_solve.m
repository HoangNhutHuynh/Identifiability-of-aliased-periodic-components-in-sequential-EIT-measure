function X = kt_hr_solve(rec, o)
%KT_HR_SOLVE Per-channel harmonic regression, then the shared reconstructor (HR of G1-A).
%   X = kt_hr_solve(rec, o)
%   o : output of kt_str_solve with rect weights (channel Gram o.G and right-hand side o.rc after
%       the per-channel constant is projected out), i.e. the least-squares fit of cos/sin of every
%       frequency on the acquisition times of each channel. A_mk = (J X_k)_m is estimated per
%       channel (pseudo-inverse: the fit is rank deficient for exact collisions), then X = R*A.
%
% Author: Hoang Nhut Huynh

[M, L] = size(o.rc);
A = zeros(M, L/2);
for m = 1:M
    q = pinv(reshape(o.G(m, :, :), L, L)) * o.rc(m, :).';
    A(m, :) = q(1:2:end) + 1i*q(2:2:end);
end
X = rec.R * A;
end
