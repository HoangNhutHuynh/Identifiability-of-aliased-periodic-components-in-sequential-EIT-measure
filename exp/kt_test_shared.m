function ok = kt_test_shared()
%KT_TEST_SHARED Unit tests for kt_shared_prep / kt_phi_shared (random J, 8 x 8 per_stim, 3 bins).
%   T1 free part equals the sum of kt_phi_sched over the bins
%   T2 closed form equals the objective evaluated at the explicit minimiser (x = Zr v_max, c_h from x)
%   T3 no random perturbation of (x, c) lowers the objective (global minimum check, 2000 trials)
%   T4 constrained >= free; cost of a group is >= 0
%   T5 a scalar phase on one bin (as in the affine transform) leaves every objective unchanged;
%      a non-scalar (measurement-dependent) phase changes the constrained objective
%   T6 data generated with in-phase real images at the true signed frequency: cost of the true
%      hypothesis at the true schedule is at noise level, cost of a wrong alias order is not
%   T7 shape group (one coefficient, fixed spectral shape, mixed signs): closed form = explicit minimum
%   T8 ordering of the constraint levels: C3 >= C2 >= free
%   ok = kt_test_shared()   prints PASS/FAIL per test.
%
% Author: Hoang Nhut Huynh

rng(23);
nf = 0; fs = 44; S = 8; K = 8; M = S*K; N = 12; nb = 3;
stim = repelem((1:S)', K);
J = randn(M, N); w = 0.5 + rand(M, 1);
rec = kt_recon_matrix(J, w, 'noser', 0.03);
A = rec.H + rec.lam2*rec.RtR;
Y = randn(M, nb) + 1i*randn(M, nb);
s = [10.3, -13.7, 2.1];
T = rand(S, 5)/fs;
Q = kt_shared_prep(rec, Y, stim);
groups = {[1 2], 3};

% T1
[~, pf] = kt_phi_shared(Q, s, T, {});
ref = zeros(1, 5);
for h = 1:nb, ref = ref + kt_phi_sched(rec, Y(:, h), s(h), T(stim, :)); end
e1 = max(abs(pf - ref) ./ abs(ref));
nf = nf + rep('T1 free part = sum of kt_phi_sched', e1, 1e-10);

% T2, T3 (first schedule)
t = T(:, 1); tau = t(stim);
[ph, pf1, cs] = kt_phi_shared(Q, s, t, groups);
U = exp(-1i*2*pi*tau*s) .* Y;                     % u_h, M x nb
Z = rec.R * U;
direct = @(xs, cs_) obj(U, J, w, rec, xs, cs_, groups, Z);
[xs, cc] = minimiser(Z, A, groups);
e2 = abs(direct(xs, cc) - ph) / abs(ph);
nf = nf + rep('T2 closed form = objective at explicit minimiser', e2, 1e-10);
worst = inf;
for trial = 1:2000
    sc = 10^(-3 + 3*rand);
    xp = cellfun(@(x) x + sc*norm(x)*randn(size(x)), xs, 'UniformOutput', false);
    cp = cellfun(@(c) c + sc*abs(c).*(randn(size(c)) + 1i*randn(size(c))), cc, 'UniformOutput', false);
    worst = min(worst, direct(xp, cp) - ph);
end
nf = nf + rep('T3 no perturbation lowers the objective (min increase, negative = fail)', -min(0, worst)/abs(ph), 1e-12);

% T4
nf = nf + rep('T4 constrained >= free, costs >= 0', max([0, pf1 - ph, -cs(:).'] ./ abs(ph)), 1e-12);

% T5
Y2 = Y; Y2(:, 2) = Y2(:, 2) * exp(1i*1.234);
Q2 = kt_shared_prep(rec, Y2, stim);
[ph2, pf2] = kt_phi_shared(Q2, s, T, groups); [ph1, pf1b] = kt_phi_shared(Q, s, T, groups);
e5 = max(abs([ph2 - ph1, pf2 - pf1b]) ./ abs([ph1, pf1b]));
nf = nf + rep('T5a scalar phase per bin leaves the objectives unchanged', e5, 1e-10);
Y3 = Y; Y3(:, 2) = Y3(:, 2) .* exp(1i*2*pi*rand(M, 1));
Q3 = kt_shared_prep(rec, Y3, stim);
ph3 = kt_phi_shared(Q3, s, T, groups);
nf = nf + rep('T5b measurement-dependent phase changes the constrained objective (1 / rel. change)', ...
              1 / max(abs(ph3 - ph1) ./ abs(ph1)), 1e3);

% T6
x0 = randn(N, 1); c0 = [1+0.5i, 0.3-0.8i, 0.7i]; s0 = [10.3, 20.6, -13.7];
t0 = (0:S-1)'/(S*fs) * 0.9; tau0 = t0(stim);
Yd = zeros(M, nb);
for h = 1:nb, Yd(:, h) = exp(1i*2*pi*s0(h)*tau0) .* (J*x0) * c0(h); end
Yd = Yd + 1e-6*norm(Yd(:))/sqrt(numel(Yd)) * (randn(M, nb) + 1i*randn(M, nb));
Qd = kt_shared_prep(rec, Yd, stim);
[~, ~, ct] = kt_phi_shared(Qd, s0, t0, {1, 2, 3});
[~, ~, cw] = kt_phi_shared(Qd, s0 + [44 0 0], t0, {1, 2, 3});
nf = nf + rep('T6 true hypothesis cost << wrong alias cost (ratio)', ct(1) / cw(1), 1e-6);

% T7 shape group (level C3), mixed signs: closed form = objective at the explicit minimiser, and no
%    perturbation lowers it; T8 constraint ordering C3 >= C2 >= free on the same bins
gsh = [1.3*exp(1i*0.4), 0.6*exp(-1i*1.1)]; s7 = [10.3, -13.7, 2.1];
G7 = {struct('bins', [1 2], 'shape', gsh)};                 % bin 3 free (as in obj7)
[p7, f7] = kt_phi_shared(Q, s7, t, G7);
U7 = exp(-1i*2*pi*tau*s7) .* Y; Z7 = rec.R * U7;
X7 = Z7(:, 1:2); X7(:, s7(1:2) < 0) = conj(X7(:, s7(1:2) < 0));
Wv = (conj(gsh(1))*X7(:, 1) + conj(gsh(2))*X7(:, 2)) / norm(gsh);
Kw = [real(Wv) imag(Wv)].' * A * [real(Wv) imag(Wv)]; [Vw, Ew] = eig((Kw + Kw.')/2); [~, iw] = max(diag(Ew));
xw = [real(Wv) imag(Wv)] * Vw(:, iw); cw = (xw.' * A * (conj(gsh(1))*X7(:, 1) + conj(gsh(2))*X7(:, 2))) / ((xw.' * A * xw) * norm(gsh)^2);
d7 = @(x, c) obj7(U7, J, w, rec, x, c, gsh, s7, Z7);
e7 = abs(d7(xw, cw) - p7) / abs(p7);
nf = nf + rep('T7a shape group: closed form = objective at explicit minimiser (mixed signs)', e7, 1e-10);
worst = inf;
for trial = 1:2000
    sc = 10^(-3 + 3*rand);
    worst = min(worst, d7(xw + sc*norm(xw)*randn(size(xw)), cw + sc*abs(cw)*(randn + 1i*randn)) - p7);
end
nf = nf + rep('T7b shape group: no perturbation lowers the objective', -min(0, worst)/abs(p7), 1e-12);
p8 = kt_phi_shared(Q, s7, t, {[1 2]});
nf = nf + rep('T8 ordering: C3 >= C2 >= free', max([0, p8 - p7, f7 - p8] ./ abs(p7)), 1e-12);

ok = nf == 0;
fprintf('kt_test_shared: %s\n', pf_(ok));
end

function f = obj7(U, J, w, rec, x, c, g, s, Z)
f = 0;
for h = 1:size(U, 2)
    if h <= 2
        z = c*g(h)*x; if s(h) < 0, z = conj(z); end
    else
        z = Z(:, h);
    end
    r = U(:, h) - J*z;
    f = f + real(w.' * abs(r).^2) + rec.lam2 * real(z' * rec.RtR * z);
end
end

function f = obj(U, J, w, rec, xs, cs, groups, Z)
% direct objective: bins in groups use c_h x_g, others the free estimate Z_h
nb = size(U, 2); Zm = Z;
for k = 1:numel(groups)
    hs = groups{k};
    for t = 1:numel(hs), Zm(:, hs(t)) = cs{k}(t) * xs{k}; end
end
f = 0;
for h = 1:nb
    r = U(:, h) - J*Zm(:, h);
    f = f + real(w.' * abs(r).^2) + rec.lam2 * real(Zm(:, h)' * rec.RtR * Zm(:, h));
end
end

function [xs, cs] = minimiser(Z, A, groups)
xs = cell(1, numel(groups)); cs = xs;
for k = 1:numel(groups)
    hs = groups{k}; Zr = [];
    for t = 1:numel(hs), Zr = [Zr, real(Z(:, hs(t))), imag(Z(:, hs(t)))]; end %#ok<AGROW>
    Kk = Zr.' * A * Zr; Kk = (Kk + Kk.')/2;
    [V, E] = eig(Kk); [~, i] = max(diag(E));
    x = Zr * V(:, i); xs{k} = x; q = x.' * A * x;
    cs{k} = arrayfun(@(h) (x.' * A * Z(:, h)) / q, hs);      % c_h = (Z_h' A x)^* / q = x' A Z_h / q
end
end

function nf = rep(name, e, tol)
nf = ~(e <= tol);
fprintf('  %-82s %.3g  %s\n', name, e, pf_(~nf));
end

function s = pf_(ok)
if ok, s = 'PASS'; else, s = 'FAIL'; end
end
