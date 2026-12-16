function ok = kt_test_g1A()
%KT_TEST_G1A Noise-free unit tests of the G1-A solvers added after the gate (KT-WA, HR, STR off-grid).
%   ok = kt_test_g1A()   prints PASS/FAIL per test.
%
% Author: Hoang Nhut Huynh

rng(17);
nf = 0;
fs = 44; F = 440; tf = (0:F-1)/fs;
S = 16; K = 4; M = S*K; N = 10;
stim = repelem((1:S)', K); kidx = repmat((1:K)', S, 1);
J = randn(M, N); X = randn(N, 2) + 1i*randn(N, 2);
tau = kt_timing_model(stim, kidx, fs, struct('n_stim', S, 'mode', 'per_stim', 'duty', 0.9, 'shift', 0, 'dir', 1));
rec = kt_recon_matrix(J, ones(M, 1), 'tikhonov', 1e-14);
mk = @(nus) randn(M, 1) + real((J*X(:, 1)) .* exp(1i*2*pi*nus(1)*(tau + tf))) + real((J*X(:, 2)) .* exp(1i*2*pi*nus(2)*(tau + tf)));
rel = @(a, b) norm(a - b, 'fro')/norm(b, 'fro');

% A4 geometry: h1 11 Hz and h3 shifted by +0.5 bin (33.05 Hz, folded 10.95 Hz), Hann, off-grid
nus = [11 33.05]; y = mk(nus);
C = kt_alias_map(nus, fs, 1e-6);
Xw = kt_wa_solve(rec, y, fs, nus, tau, [C.bin], 'hann');
check('A-T1 KT-WA recovers a near collision (0.5 bin, off-grid, Hann, both branches, mean)', rel(Xw, X), 1e-6);
[Xs, o] = kt_str_solve(J, ones(M, 1), rec.RtR, F/2*rec.lam2, y, fs, tau, nus, ones(F, 1));
check('A-T2 STR recovers the same off-grid near collision (rect, true frequencies)', rel(Xs, X), 1e-6);
check('A-T3 HR recovers it (channel fit, 2 frequencies, distinct folded bins)', rel(kt_hr_solve(rec, o), X), 1e-6);
% exact collision: channel fit rank deficient, HR stays finite (pseudo-inverse)
nus = [11 33]; y = mk(nus);
[~, o] = kt_str_solve(J, ones(M, 1), rec.RtR, F/2*rec.lam2, y, fs, tau, nus, ones(F, 1));
check('A-T4 HR finite at an exact collision (pseudo-inverse)', double(~all(isfinite(reshape(kt_hr_solve(rec, o), [], 1)))), 0.5);

% A-T5/6 (G1-B preflight): kt_td_residual at an exact collision. r.fixed against an independent
% formula; the singular diagnostics are NaN without a solve (no warning).
nus = [11 33]; y = mk(nus); w = 0.5 + rand(M, 1);
C = kt_alias_map(nus, fs, 1e-6);
Xh = X; Xh(:, 2) = conj(X(:, 2));              % any images; kt_solve convention is not needed here
lastwarn('');
rr = kt_td_residual(y, fs, [C.signed], tau, J, Xh, w);
rp = kt_td_residual(y, fs, [C.bin], tau, J, Xh, w);         % PC-like: both folded to 11 Hz, identical columns
[msg, ~] = lastwarn;
yc = y - mean(y, 2); P = real((J*Xh(:, 1)) .* exp(1i*2*pi*11*(tau + tf))) + real((J*Xh(:, 2)) .* exp(1i*2*pi*33*(tau + tf)));
check('A-T5 r.fixed equals the independent formula at an exact collision', abs(rr.fixed - sum(w .* sum((yc - P).^2, 2))/sum(w .* sum(yc.^2, 2)))/rr.fixed, 1e-12);
check('A-T6a singular channel design: r.data NaN in every channel', double(~(isnan(rr.data) && rr.n_singular_data == M && isfinite(rp.fixed))), 0.5);
if ~isempty(msg), fprintf('  last warning: %s\n', msg); end
check('A-T6b no warning from kt_td_residual', double(~isempty(msg)), 0.5);

ok = nf == 0;
fprintf('kt_test_g1A: %s (%d failed)\n', pf(ok, 'ALL PASS', 'FAILURES'), nf);

    function check(name, err, lim)
        if err < lim, r = 'PASS'; else, r = 'FAIL'; nf = nf + 1; end
        fprintf('%s %s | observed %.3g, tolerance %.3g\n', r, name, err, lim);
    end
end

function s = pf(c, a, b)
if c, s = a; else, s = b; end
end
