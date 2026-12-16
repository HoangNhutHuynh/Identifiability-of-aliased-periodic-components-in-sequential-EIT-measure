function [X, out] = kt_str_solve(J, W, P, lam2t, y, fs, tau, nus, wt)
%KT_STR_SOLVE Time-domain real least squares over raw samples (STR / STR-H, G1-A).
%   [X, out] = kt_str_solve(J, W, P, lam2t, y, fs, tau, nus, wt)
%   y    : M x F raw data, frame f at t = f/fs + tau_m (as kt_timing_model)
%   W    : M x 1 noise weights, P : N x N prior operator, both fixed by the caller
%   nus  : physical frequencies (sign ignored), all K components solved jointly
%   wt   : F x 1 weights of the squared residual (ones = STR, Hann of kt_spectrum = STR-H)
%   Model  y_mf = c_m + sum_k [cos(th) (J a_k)_m - sin(th) (J b_k)_m],
%          th = 2*pi*|nu_k|*(f/fs + tau_m)
%   min    sum_m W_m sum_f wt_f (y_mf - yhat_mf)^2 + lam2t * sum_k (a_k'P a_k + b_k'P b_k)
%   c_m is eliminated by the wt-weighted projection of every channel. The normal matrix
%   is accumulated per block, H_pq = J' diag(W .* G(:,p,q)) J with G_m = Bt_m' diag(wt) Bt_m
%   (2K x 2K, Bt = cos/sin basis after the projection); the MF x 2KN design is never formed
%   (G1 addendum 1, sec. 1.5). Equivalence to kt_solve: lam2t = (sum(wt)/2) * lam2.
%   X(:,k) = a_k + 1i*b_k, the positive-frequency amplitude image (convention of kt_solve).
%   out.H, out.r : normal matrix and right-hand side, u = [a_1; b_1; a_2; b_2; ...]
%   out.u, out.Phi (objective at the optimum), out.yhat (M x F target prediction, no c),
%   out.c (M x 1 nuisance), out.G (M x 2K x 2K channel Gram after the projection),
%   out.rc (M x 2K channel right-hand side, used by the per-channel regression HR of G1-A),
%   out.t_build / out.t_solve (s, accumulation of H and the solve, A5)
%
% Author: Hoang Nhut Huynh

t0 = tic;
[M, F] = size(y);
N = size(J, 2);
K = numel(nus);
L = 2*K;
W = W(:);
wr = reshape(wt, 1, F);
sw = sum(wr);
t = (0:F-1)/fs;

B = zeros(M, F, L);
for k = 1:K
    th = 2*pi*abs(nus(k))*(tau(:) + t);
    B(:, :, 2*k-1) = cos(th);
    B(:, :, 2*k) = -sin(th);
end
Bt = B - sum(B .* wr, 2)/sw;            % constant of every channel projected out (weights wt)
yt = y - sum(y .* wr, 2)/sw;

G = zeros(M, L, L);
r = zeros(M, L);
for p = 1:L
    r(:, p) = sum(Bt(:, :, p) .* yt .* wr, 2);
    for q = p:L
        G(:, p, q) = sum(Bt(:, :, p) .* Bt(:, :, q) .* wr, 2);
        G(:, q, p) = G(:, p, q);
    end
end

H = zeros(L*N);
rhs = zeros(L*N, 1);
for p = 1:L
    ip = (p-1)*N + (1:N);
    rhs(ip) = J.' * (W .* r(:, p));
    for q = p:L
        iq = (q-1)*N + (1:N);
        H(ip, iq) = J.' * ((W .* G(:, p, q)) .* J);
        H(iq, ip) = H(ip, iq).';
    end
    H(ip, ip) = H(ip, ip) + lam2t*P;
end
t_build = toc(t0); t0 = tic;
u = H \ rhs;
t_solve = toc(t0);
U = reshape(u, N, L);
X = U(:, 1:2:end) + 1i*U(:, 2:2:end);

Q = reshape(J*U, M, 1, L);
out.yhat = sum(B .* Q, 3);
out.c = sum((y - out.yhat) .* wr, 2)/sw;
res = yt - sum(Bt .* Q, 3);
out.Phi = sum(W .* sum(res.^2 .* wr, 2)) + lam2t*sum(sum(U .* (P*U)));
out.H = H;
out.r = rhs;
out.u = u;
out.G = G;
out.rc = r;
out.t_build = t_build;
out.t_solve = t_solve;
end
