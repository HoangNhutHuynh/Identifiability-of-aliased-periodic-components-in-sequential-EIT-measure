function ok = kt_test_g0()
%KT_TEST_G0 Analytic, noiseless checks for the G0 audit (signed frequencies, timing, FTC).
%   ok = kt_test_g0()   prints PASS/FAIL per test; errors are counted as FAIL.
%   Convention checked: kt_alias_map gives bin >= 0, signed = bin + ell*fs, and the data
%   at +bin are D(signed) J X for signed > 0 and D(signed) J conj(X) for signed < 0.
%   In the convention nu = beta + k*fs, beta in [-fs/2, fs/2): k = -ell when signed < 0
%   (example fs = 44, nu = 30: beta = -14, k = +1, code bin 14, signed -30, ell = -1).
%
% Author: Hoang Nhut Huynh

rng(7);
nf = 0;
tol = 1e-10;
S = 16; K = 4; M = S*K; N = 10;
stim = repelem((1:S)', K); kidx = repmat((1:K)', S, 1);
J = randn(M, N); X = randn(N, 1) + 1i*randn(N, 1);

% T1: alias map
C = kt_alias_map([10 20 30 40 22 44 44.01], 44, 0.005);
check('T1 alias map bins/signed/ell', 1 - double(isequal([C(1:4).bin], [10 20 14 4]) && isequal([C(1:4).signed], [10 20 -30 -40]) ...
      && isequal([C(1:4).ell], [0 0 -1 -1]) && ~C(5).valid && ~C(6).valid && C(7).valid), 0.5);

% T2: measurement-domain identity, several schedules and signed frequencies, D = 1 and 2
fs = 44; F = 440; tf = (0:F-1)/fs;
for P = [struct('duty', 0.9, 'shift', 0, 'dir', 1), struct('duty', 0.5, 'shift', 5, 'dir', -1), struct('duty', 1, 'shift', 15, 'dir', 1)]
    P.n_stim = S; P.mode = 'per_stim';
    tau = kt_timing_model(stim, kidx, fs, P);
    for nu = [10 30 40 22.5 43.9]
        y = real((J*X) .* exp(1i*2*pi*nu*(tau + tf)));
        for D = [1 2]
            fsd = fs/D; yd = y(:, 1:D:end);
            Cn = kt_alias_map(nu, fsd, 1e-6);
            Y = kt_spectrum(yd, fsd, Cn.bin, 'rect');
            JX = J*X; if Cn.signed < 0, JX = conj(JX); end
            Yp = exp(1i*2*pi*Cn.signed*tau) .* JX;
            check(sprintf('T2 Y = D(signed) J X~  nu %.1f D %d duty %.1f c %d d %+d', nu, D, P.duty, P.shift, P.dir), ...
                  norm(Y - Yp)/norm(Yp), tol);
        end
    end
end

% T3: single-component recovery for both signs (conjugate branch)
rec = kt_recon_matrix(J, ones(M, 1), 'tikhonov', 1e-14);
P = struct('n_stim', S, 'mode', 'per_stim', 'duty', 0.9, 'shift', 0, 'dir', 1);
tau = kt_timing_model(stim, kidx, fs, P);
for nu = [10 30]
    Cn = kt_alias_map(nu, fs, 1e-6);
    JX = J*X; if Cn.signed < 0, JX = conj(JX); end
    Xh = kt_solve(rec, exp(1i*2*pi*Cn.signed*tau) .* JX, tau, Cn.signed);
    check(sprintf('T3 single recovery nu %g (signed %g)', nu, Cn.signed), norm(Xh - X)/norm(X), 1e-6);
end

% T4: exact collision nu2 = nu1 + fs: separable with serial timing, not with duty 0
X2 = randn(N, 1) + 1i*randn(N, 1);
nus = [10 54];
Y = exp(1i*2*pi*nus(1)*tau) .* (J*X) + exp(1i*2*pi*nus(2)*tau) .* (J*X2);
Xh = kt_solve(rec, Y, tau, nus);
check('T4 joint recovery of an exact collision (duty 0.9)', norm(Xh - [X X2], 'fro')/norm([X X2], 'fro'), 1e-6);
A0 = [J, J];   % duty 0: D(nu) = I for both
check('T4 duty 0: stacked operator rank deficient (rank deficit)', 1 - double(rank(A0) < 2*N), 0.5);

% T5: timing model equals the written schedule
P = struct('n_stim', S, 'mode', 'per_stim', 'duty', 0.7, 'shift', 3, 'dir', -1);
tau = kt_timing_model(stim, kidx, fs, P);
check('T5 tau = duty T/S mod(d(s-1)-c, S)', norm(tau - 0.7/fs/S*mod(-(stim - 1) - 3, S))*fs, tol);

% T6: physical duty bound inside the fit grid
grid = 0:0.01:1; D = 2; gridd = grid(grid <= 1/D + 1e-9);
check('T6 constrained duty grid max - 1/D', max(max(gridd) - 1/D, 0), 1e-12);

% T7: FTC replica against EIDORS frame_timing_correct
if exist('frame_timing_correct', 'file') == 2
    x = randn(208, 64);
    xn = frame_timing_correct(x, 'FFT', []);
    xr = kt_ftc_fft(x, (0:207)'/208);
    check('T7 kt_ftc_fft == frame_timing_correct FFT', norm(xn - xr, 'fro')/norm(xn, 'fro'), tol);
else
    fprintf('SKIP T7 (frame_timing_correct not on the path)\n');
end

% T8: adapted FTC on half-stored rows, true timing (duty 1/D = 0.5): kt_ftc_rows delays follow
%     ((s-1)K + k-1)/(S K) * scale, and kt_ftc_fft with them aligns every row to the frame start
Sx = 16; Kx = 13; s8 = repelem((1:Sx)', Kx); k8 = repmat((1:Kx)', Sx, 1);
keep = mod(k8, 2) == 1;                         % about half of the rows, as in a half-stored record
pr = [s8(keep), zeros(nnz(keep), 1), k8(keep)];
pr(:, 3) = k8(keep);
Mx = size(pr, 1); Nf = 128; q = 9;               % integer-bin test signal below Nyquist
recx = kt_recon_matrix(eye(Mx), ones(Mx, 1), 'tikhonov', 1e-12);
optx = struct('window', 'rect', 'tol', 1e-6, 'l_max', 0);
[~, dl] = kt_ftc_rows(zeros(Mx, Nf), 1, 0.1, recx, optx, pr, Sx, 0.5);
dexp = ((pr(:, 1) - 1)*Kx + pr(:, 3) - 1) / (Sx*Kx) * 0.5;
check('T8a kt_ftc_rows delays, half-stored, scale 1/2', norm(dl - dexp), tol);
ph = 2*pi*rand(Mx, 1);
x = cos(2*pi*q*((0:Nf-1) + dl)/Nf + ph);
xc = kt_ftc_fft(x, dl);
check('T8b kt_ftc_fft aligns half-stored rows (duty 0.5)', norm(xc - cos(2*pi*q*(0:Nf-1)/Nf + ph), 'fro')/norm(xc, 'fro'), tol);

% T9 (C5): time-domain residual on the raw samples, sign convention of kt_solve
P = struct('n_stim', S, 'mode', 'per_stim', 'duty', 0.9, 'shift', 0, 'dir', 1);
tau = kt_timing_model(stim, kidx, fs, P);
y = real((J*X) .* exp(1i*2*pi*10*(tau + tf))) + real((J*X2) .* exp(1i*2*pi*30*(tau + tf)));
Cn = kt_alias_map([10 30], fs, 1e-6);                         % signed 10 and -30
q = kt_td_residual(y, fs, [Cn.signed], tau, J, [X X2], ones(M, 1));
check('T9a residual of the true images (fixed / scaled / data-only)', max([q.fixed q.scaled q.data]), tol);
Y = kt_spectrum(y, fs, [Cn.bin], 'rect');
Xh = [kt_solve(rec, Y(:, 1), tau, Cn(1).signed), kt_solve(rec, Y(:, 2), tau, Cn(2).signed)];
q = kt_td_residual(y, fs, [Cn.signed], tau, J, Xh, ones(M, 1));
check('T9b residual of the kt_solve images, signed -30 branch', q.fixed, 1e-8);
q = kt_td_residual(y, fs, [Cn.signed], tau, J, [Xh(:, 1), conj(Xh(:, 2))], ones(M, 1));
check('T9c wrong conjugation is detected (fixed residual > 0.1)', double(q.fixed < 0.1), 0.5);
% T9d-f (C5 addendum): Hann window, off-grid frequencies, frame offset 1 of D = 2 (own time
% origin), negative signed branch; target residual r_TD with the other line as fixed nuisance.
% Hann leakage between the two lines leaves r_TD about 5e-3, hence tolerance 0.02.
fsd = fs/2; P = struct('n_stim', S, 'mode', 'per_stim', 'duty', 0.45, 'shift', 3, 'dir', -1);
tau = kt_timing_model(stim, kidx, fsd, P);
nu9 = [10.03 36.07];                                          % signed 10.03 and -36.07 at 22 Hz
y = real((J*X) .* exp(1i*2*pi*nu9(1)*(tau + tf))) + real((J*X2) .* exp(1i*2*pi*nu9(2)*(tau + tf)));
yd = y(:, 2:2:end);
Cn = kt_alias_map(nu9, fsd, 1e-6);
Y = kt_spectrum(yd, fsd, [Cn.bin], 'hann');
Xh = [kt_solve(rec, Y(:, 1), tau, Cn(1).signed), kt_solve(rec, Y(:, 2), tau, Cn(2).signed)];
q = kt_td_residual(yd, fsd, [Cn.signed], tau, J, Xh, ones(M, 1), 2);
check('T9d Hann, offset 1, signed -36.07: target r_TD (factor 2, coherent gain, origin)', q.target_fixed_w, 0.02);
q = kt_td_residual(yd, fsd, [Cn.signed], tau + 1/fs, J, Xh, ones(M, 1), 2);
check('T9e time origin shifted by one original frame is detected (r_TD > 0.5)', double(q.target_fixed_w < 0.5), 0.5);
q = kt_td_residual(yd, fsd, [Cn.signed], tau, J, [Xh(:, 1), 0.5*Xh(:, 2)], ones(M, 1), 2);
check('T9f half amplitude: fixed r_TD = 0.5, scaled r_TD recovers it', abs(q.target_fixed_w - 0.5) + q.target_scaled_w, 0.04);

% T10 (C5): SHA-256 of arrays is deterministic and sensitive to one bit
h1 = kt_hash(X); h2 = kt_hash(X); Xb = X; Xb(1) = Xb(1) + eps(real(Xb(1)));
check('T10 kt_hash deterministic, 64 hex, changes with 1 ulp', 1 - double(strcmp(h1, h2) && numel(h1) == 64 && ~strcmp(h1, kt_hash(Xb))), 0.5);

ok = nf == 0;
fprintf('kt_test_g0: %s (%d failed)\n', ifelse(ok, 'ALL PASS', 'FAILURES'), nf);

    function check(name, err, lim)
        % expected 0; observed err; PASS if err < lim
        if err < lim, r = 'PASS'; else, r = 'FAIL'; nf = nf + 1; end
        fprintf('%s %s | observed %.3g, tolerance %.3g\n', r, name, err, lim);
    end
end

function s = ifelse(c, a, b)
if c, s = a; else, s = b; end
end
