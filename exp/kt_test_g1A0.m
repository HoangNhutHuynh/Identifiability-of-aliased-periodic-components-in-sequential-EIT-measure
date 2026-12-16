function [R, ok] = kt_test_g1A0(J, stim, kidx, label)
%KT_TEST_G1A0 Gate A0 / A0-H of G1 (addendum 1, sec. 1.1-1.2): STR and STR-H against kt_solve.
%   [R, ok] = kt_test_g1A0(J, stim, kidx, label)
%   J, stim, kidx : Jacobian and measurement map (random J or c2c2), label : text for the CSV
%   R  : struct array, one row per case (columns of G1_gate_A0.csv)
%   ok : every gate case PASS (op/rhs only when cond(H) >= 1e8) and A0-H2 fails as expected
%   Noise weights W (random, fixed) and P = diag(J'WJ) are built once and shared;
%   lam2t = (sum(w)/2)*lam2 (A0-H2: sum(w.^2)/2, the formula withdrawn in addendum 1).
%   Compared after X~ = a + 1i*s*b (s = sign of the signed frequency):
%     err_op   max over 5 random v of |H_STR v - (sum(w)/2)[Re G v~; s Im G v~]| (relative)
%     err_rhs  STR right-hand side against (sum(w)/2)[Re b; s Im b], b = kt normal rhs
%     err_X    images, err_pred raw-sample prediction (target + nuisance),
%     err_obj  |Phi_t - (sum(w)/2) sum Phi_kt - C(y)| / Phi_t
%   err_ktloc checks that the normal equations rebuilt here give the images of kt_solve.
%
% Author: Hoang Nhut Huynh

rng(11);
fs = 44; F = 440; tol = 1e-8;
[M, N] = size(J);
Ps = struct('n_stim', max(stim), 'mode', 'per_stim', 'duty', 0.9, 'shift', 3, 'dir', -1);
tau = kt_timing_model(stim, kidx, fs, Ps);
W = 0.5 + rand(M, 1);
rec = kt_recon_matrix(J, W, 'noser', 0.03);
Xtrue = randn(N, 3) + 1i*randn(N, 3);
c_true = randn(M, 1);
noise = randn(M, F);
n = (0:F-1).';
whann = 0.5 - 0.5*cos(2*pi*(n + 0.5)/F);       % window of kt_spectrum

% id, window, physical frequencies, class, lambda rule, noise
cs = {'A0-1',   'rect', 30,          'gate',          'sw',  0
      'A0-2',   'rect', [11 33],     'gate',          'sw',  0
      'A0-3',   'rect', [10 54],     'gate',          'sw',  0
      'A0-4',   'rect', [10 20 30],  'gate',          'sw',  0
      'A0-5a',  'rect', 30,          'gate',          'sw',  1
      'A0-5b',  'rect', [11 33],     'gate',          'sw',  1
      'A0-5c',  'rect', [10 54],     'gate',          'sw',  1
      'A0-5d',  'rect', [10 20 30],  'gate',          'sw',  1
      'A0-H1a', 'hann', 30,          'gate',          'sw',  0
      'A0-H1b', 'hann', [11 33],     'gate',          'sw',  0
      'A0-H1c', 'hann', [10 20 30],  'gate',          'sw',  0
      'A0-H2',  'hann', [11 33],     'expected_fail', 'sw2', 0
      'A0-H3a', 'hann', 44.05,       'report',        'sw',  1     % folds 0.5 bin from DC
      'A0-H3b', 'hann', 44.1,        'report',        'sw',  1     % folds 1 bin from DC
      'A0-H3c', 'hann', [10 10.1],   'report',        'sw',  1     % two bins 1 bin apart
      'A0-H3d', 'hann', 10.03,       'report',        'sw',  1 };  % 0.3 bin off the DFT grid

for i = 1:size(cs, 1)
    [id, win, nus, cls, lr, nz] = cs{i, :};
    K = numel(nus);
    if strcmp(win, 'hann'), wt = whann; else, wt = ones(F, 1); end
    sw = sum(wt);
    if strcmp(lr, 'sw'), lam2t = sw/2*rec.lam2; else, lam2t = sum(wt.^2)/2*rec.lam2; end

    y = repmat(c_true, 1, F);
    for k = 1:K
        y = y + real((J*Xtrue(:, k)) .* exp(1i*2*pi*nus(k)*(tau + (0:F-1)/fs)));
    end
    if nz, y = y + 0.03*sqrt(mean((y(:) - mean(y(:))).^2))*noise; end

    % kt_solve per bin, and its normal equations rebuilt here (G_kt, b_kt)
    C = kt_alias_map(nus, fs, 1e-6);
    sgn = sign([C.signed]);
    Xkt = zeros(N, K); Zkt = zeros(N, K); Phikt = 0; Cy2 = 0;
    Gkt = zeros(K*N); bkt = zeros(K*N, 1);
    for g = unique([C.group])
        id_g = find([C.group] == g);
        Y = kt_spectrum(y, fs, C(id_g(1)).bin, win);
        [Xg, Phig] = kt_solve(rec, Y, tau, [C(id_g).signed]);
        Xkt(:, id_g) = Xg;
        Phikt = Phikt + Phig;
        Cy2 = Cy2 + W.'*abs(Y).^2;
        A = zeros(M, numel(id_g)*N);
        for l = 1:numel(id_g)
            A(:, (l-1)*N + (1:N)) = exp(1i*2*pi*C(id_g(l)).signed*tau) .* J;
        end
        ix = reshape((id_g(:).' - 1)*N + (1:N).', [], 1);
        Gkt(ix, ix) = A' * (W .* A) + kron(eye(numel(id_g)), rec.lam2*rec.RtR);
        bkt(ix) = A' * (W .* Y);
    end
    Zkt = Xkt; Zkt(:, sgn < 0) = conj(Xkt(:, sgn < 0));
    zloc = reshape(Gkt \ bkt, N, K);

    [Xs, o] = kt_str_solve(J, W, rec.RtR, lam2t, y, fs, tau, nus, wt);

    % (1) normal operator on 5 random vectors, (2) right-hand side
    e_op = 0;
    for v = 1:5
        vv = randn(2*K*N, 1);
        V = reshape(vv, N, 2*K);
        gv = reshape(Gkt * reshape(V(:, 1:2:end) + 1i*V(:, 2:2:end).*sgn, [], 1), N, K);
        ex = to_real(gv, sgn, sw);
        e_op = max(e_op, norm(o.H*vv - ex)/max(norm(ex), 1e-12));
    end
    ex = to_real(reshape(bkt, N, K), sgn, sw);
    e_rhs = norm(o.r - ex)/max(norm(ex), 1e-12);
    % (3) images, (4) prediction on raw samples, (5) objective minus C(y)
    e_X = norm(Xs - Xkt, 'fro')/max(norm(Xkt, 'fro'), 1e-12);
    ykt = zeros(M, F);
    for k = 1:K
        ykt = ykt + real((J*Xkt(:, k)) .* exp(1i*2*pi*nus(k)*(tau + (0:F-1)/fs)));
    end
    ykt = ykt + sum((y - ykt) .* wt.', 2)/sw;
    ys = o.yhat + o.c;
    e_pred = norm(ys - ykt, 'fro')/max(norm(ys, 'fro'), 1e-12);
    yc = y - sum(y .* wt.', 2)/sw;
    Cy = W.'*sum(yc.^2 .* wt.', 2) - sw/2*Cy2;
    e_obj = abs(o.Phi - sw/2*Phikt - Cy)/abs(o.Phi);
    e_loc = norm(zloc - Zkt, 'fro')/max(norm(Zkt, 'fro'), 1e-12);

    cH = cond(o.H);
    cG = zeros(M, 1);
    for m = 1:M, cG(m) = cond(reshape(o.G(m, :, :), 2*K, 2*K)); end
    be = norm(o.H*o.u - o.r)/(norm(o.H, 1)*norm(o.u) + norm(o.r));
    e_all = max([e_op e_rhs e_X e_pred e_obj e_loc]);
    switch cls
        case 'gate'
            if cH < 1e8, st = pf(e_all <= tol, 'PASS', 'FAIL');
            else, st = pf(max([e_op e_rhs e_loc]) <= tol, 'PASS_OP_RHS_HIGHCOND', 'FAIL'); end
        case 'expected_fail', st = pf(e_X > tol, 'FAIL_AS_EXPECTED', 'UNEXPECTED_PASS');
        otherwise, st = 'REPORT';
    end
    R(i) = struct('J', label, 'M', M, 'N', N, 'case', id, 'window', win, ...
        'nus_hz', strjoin(arrayfun(@(x) sprintf('%g', x), nus, 'UniformOutput', false), ' '), ...
        'signed_hz', strjoin(arrayfun(@(x) sprintf('%g', x), [C.signed], 'UniformOutput', false), ' '), ...
        'class', cls, 'conditions_hold', pf(strcmp(cls, 'report'), 'no', 'yes'), ...
        'lam_rule', pf(strcmp(lr, 'sw'), 'sum(w)/2', 'sum(w.^2)/2'), 'alpha', 0.03, ...
        'lam2_kt', rec.lam2, 'lam2_t', lam2t, 'sum_w', sw, 'noise', nz, ...
        'nuisance', 'STR weighted projection per channel; KT channel mean (kt_spectrum)', ...
        'W_P', 'W random fixed; P = diag(JtWJ) once, shared', ...
        'cond_H', cH, 'cond_channel_gram_max', max(cG), 'cond_channel_gram_median', median(cG), ...
        'err_op', e_op, 'err_rhs', e_rhs, 'err_X', e_X, 'err_pred', e_pred, 'err_obj', e_obj, ...
        'err_ktloc', e_loc, 'backward_err', be, 'tol', tol, 'status', st);
    fprintf('%-7s %-4s %-12s %-18s op %.1e rhs %.1e X %.1e pred %.1e obj %.1e loc %.1e cond %.1e\n', ...
        id, win, R(i).nus_hz, st, e_op, e_rhs, e_X, e_pred, e_obj, e_loc, cH);
end
st = {R.status}; cl = {R.class};
fin = all(isfinite([R(strcmp(cl, 'gate')).err_op, R(strcmp(cl, 'gate')).err_rhs, R(strcmp(cl, 'gate')).err_X, R(strcmp(cl, 'gate')).err_obj]));
ok = fin && ~any(strcmp(st, 'FAIL')) && ~any(strcmp(st, 'UNEXPECTED_PASS')) && all(strncmp(st(strcmp(cl, 'gate')), 'PASS', 4));
fprintf('kt_test_g1A0 (%s): %s\n', label, pf(ok, 'GATE PASS', 'GATE FAIL'));
end

function ex = to_real(g, sgn, sw)
% (sum(w)/2) [Re g_k; s_k Im g_k] stacked as u = [a_1; b_1; a_2; ...]
ex = sw/2 * reshape([real(g); imag(g).*sgn], [], 1);
end

function s = pf(c, a, b)
if c, s = a; else, s = b; end
end
