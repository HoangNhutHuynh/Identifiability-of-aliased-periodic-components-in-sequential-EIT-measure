function ok = kt_test_g1T3()
%KT_TEST_G1T3 Unit tests for T3-T4 (random J, 16 x 13 per_stim): objective of many schedules,
%   common transform of two families (T3c exists, T3a/T3b broken at the fixed transformed schedule),
%   injection-slot form of the objective (kt_slot_prep, kt_phi_slot) = kt_phi_sched.
%   ok = kt_test_g1T3()   prints PASS/FAIL per test.
%
% Author: Hoang Nhut Huynh

rng(19);
nf = 0;
fs = 44; F = 440; tf = (0:F-1)/fs; S = 16; K = 13; M = S*K; N = 20; delta = 0.9;
stim = repelem((1:S)', K); kidx = repmat((1:K)', S, 1);
J = randn(M, N);
rec = kt_recon_matrix(J, 0.5 + rand(M, 1), 'noser', 0.03);
tau = kt_timing_model(stim, kidx, fs, struct('n_stim', S, 'mode', 'per_stim', 'duty', delta, 'shift', 0, 'dir', 1));
X = randn(N, 4) + 1i*randn(N, 4);

% objective of many schedules = kt_solve column by column
T = [tau, 0.5*tau, 0.3*tau + 1e-3];
Y = randn(M, 1) + 1i*randn(M, 1);
p = kt_phi_sched(rec, Y, -30, T);
q = zeros(1, 3);
for g = 1:3, [~, q(g)] = kt_solve(rec, Y, T(:, g), -30); end
check('T3-U1 kt_phi_sched = kt_solve objective', max(abs(p - q)./q), 1e-12);

cases = {'T3a', 2; 'T3b', 31.7; 'T3c', 15};
for i = 1:3
    nu2 = cases{i, 2};
    y = 0;
    for h = 1:3, y = y + real((J*X(:, h)) .* exp(1i*2*pi*10*h*(tau + tf))); end
    y = y + real((J*X(:, 4)) .* exp(1i*2*pi*nu2*(tau + tf)));
    C1 = kt_alias_map(10*(1:3), fs, 1e-9); C2 = kt_alias_map(nu2, fs, 1e-9);
    Yb = kt_spectrum(y, fs, [C1.bin, C2.bin], 'hann');
    phi = @(s1, s2, t) sum(arrayfun(@(h) kt_phi_sched(rec, Yb(:, h), s1(h), t), 1:3)) + kt_phi_sched(rec, Yb(:, 4), s2, t);
    p0 = phi([C1.signed], C2.signed, tau);
    worst = inf; eqs = []; eqb = {};
    for l1 = [-2 -1 1 2]
        b1 = kt_t3_branch(10, l1, fs, tau, delta, S);
        s1 = arrayfun(@(h) kt_alias_map(h*b1.nu, fs, 1e-9).signed, 1:3);
        best = inf;
        for l2 = -3:3
            b2 = kt_t3_branch(nu2, l2, fs, tau, delta, S);
            d = (phi(s1, b2.signed, b1.tau) - p0)/p0;              % signed relative change
            common = abs(b2.a - b1.a) < 1e-12 && strcmp(b2.branch, b1.branch);   % same direction and scale
            if common, eqs(end+1) = max(abs(d), max(abs(b2.tau - b1.tau))*fs); eqb{end+1} = b2.branch; end %#ok<AGROW>
            if abs(l2) <= 2, best = min(best, d); end
        end
        worst = min(worst, best);
    end
    if strcmp(cases{i, 1}, 'T3c')
        okc = numel(eqs) == 2 && all(isfinite(eqs)) && isequal(sort(eqb), {'mirror', 'same'});
        check(sprintf('T3-U2a T3c: exactly one mirror and one same-sign common transform, finite (%d found)', numel(eqs)), double(~okc), 0.5);
        check('T3-U2b T3c mirror transform keeps schedule and objective', bmax(eqs, eqb, 'mirror'), 1e-9);
        check('T3-U2c T3c same-sign transform keeps schedule and objective', bmax(eqs, eqb, 'same'), 1e-9);
    else
        check(sprintf('T3-U3 %s: every family-1 transform increases the objective at its fixed schedule (signed, min rel %.2g)', cases{i, 1}, worst), ...
              double(worst <= 1e-6), 0.5);
    end
end

% injection-slot form = kt_phi_sched: all directions and shifts, signed frequencies, boundary duties
Y4 = randn(M, 4) + 1i*randn(M, 4); s4 = [-30, 17, 2, -21.7]; dl = [0, 0.37, 0.9, 1, 1.5];
Q = kt_slot_prep(rec, Y4, stim); err = 0; canc = 0;
for d = [1 -1]
    for c = 0:S-1
        u = kt_timing_model(stim, kidx, fs, struct('n_stim', S, 'mode', 'per_stim', 'duty', 1, 'shift', c, 'dir', d));
        v = accumarray(stim, u, [S 1], @max);
        pfast = kt_phi_slot(Q, s4, v, dl); pdir = 0;
        for h = 1:4, pdir = pdir + kt_phi_sched(rec, Y4(:, h), s4(h), u*dl); end
        err = max(err, max(abs(pfast - pdir)./max(1, abs(pdir)))); canc = max(canc, sum(Q.yy)/min(pdir));
    end
end
check(sprintf('T3-U4 kt_phi_slot = kt_phi_sched (32 schedules x 5 duties incl. 0, 1, 1.5; Y''WY/Phi up to %.3g)', canc), err, 1e-10);

ok = nf == 0;
fprintf('kt_test_g1T3: %s (%d failed)\n', pf(ok, 'ALL PASS', 'FAILURES'), nf);

    function check(name, err, lim)
        if err < lim, r = 'PASS'; else, r = 'FAIL'; nf = nf + 1; end
        fprintf('%s %s | observed %.3g, tolerance %.3g\n', r, name, err, lim);
    end
end

function e = bmax(eqs, eqb, b)
% largest error of the common transforms of one branch type; inf when absent or non-finite
m = eqs(strcmp(eqb, b));
if isempty(m) || ~all(isfinite(m)), e = inf; else, e = max(m); end
end

function s = pf(c, a, b)
if c, s = a; else, s = b; end
end
