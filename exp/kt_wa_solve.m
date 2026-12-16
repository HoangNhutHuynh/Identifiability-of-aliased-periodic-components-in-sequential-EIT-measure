function [X, Phi] = kt_wa_solve(rec, dv, fs, nus, tau, betas, win)
%KT_WA_SOLVE Window-aware k-t solve of one group of near-colliding components (G1 A4, diagnostic).
%   [X, Phi] = kt_wa_solve(rec, dv, fs, nus, tau, betas, win)
%   dv    : M x F record (kt_spectrum removes the channel mean)
%   nus   : 1 x K physical frequencies (> 0) of the group, betas : analysis bins (Hz)
%   The DTFT of kt_spectrum at beta of y_mf = Re{g_mk exp(i 2 pi nu_k f/fs)}, g = exp(i 2 pi nu tau).*(J X),
%   after the mean removal, is exactly
%     Z(beta) = sum_k g_k [L(nu_k - beta) - L(-beta) mu_k] + conj(g_k) [L(-nu_k - beta) - L(-beta) conj(mu_k)],
%   L(d) = sum_f w_f exp(i 2 pi d f/fs) / sum(w), mu = mean_f exp(i 2 pi nu f/fs) (leakage of every
%   component into every bin, both branches). X enters with its conjugate, so the solve is real-linear
%   in (Re X, Im X):  min sum_j ||Z_j - B_j u||^2_W + nb*lam2 * sum_k X_k' P X_k,  nb = numel(betas)
%   (penalty scaled so each data block has the weight of one k-t bin; author's choice, addendum 2).
%   Correlation of the noise between bins is not modelled: diagnostic only.
%   X : N x K images in the convention of kt_solve; Phi : objective at the optimum.
%
% Author: Hoang Nhut Huynh

J = rec.J; W = rec.w(:);
[M, F] = size(dv);
N = size(J, 2); K = numel(nus); nb = numel(betas);
n = (0:F-1).';
if strcmp(win, 'hann'), w = 0.5 - 0.5*cos(2*pi*(n + 0.5)/F); else, w = ones(F, 1); end
L = @(d) sum(w .* exp(1i*2*pi*d*n/fs)) / sum(w);
mu = @(v) mean(exp(1i*2*pi*v*n/fs));
Z = kt_spectrum(dv, fs, betas, win);

H = zeros(2*K*N); b = zeros(2*K*N, 1); Bs = cell(1, nb);
for j = 1:nb
    B = zeros(M, 2*K*N);
    for k = 1:K
        E = exp(1i*2*pi*nus(k)*tau(:));
        a = L(nus(k) - betas(j)) - L(-betas(j))*mu(nus(k));
        c = L(-nus(k) - betas(j)) - L(-betas(j))*conj(mu(nus(k)));
        B(:, (2*k-2)*N + (1:N)) = (a*E + c*conj(E)) .* J;            % Re X_k
        B(:, (2*k-1)*N + (1:N)) = 1i*(a*E - c*conj(E)) .* J;         % Im X_k
    end
    H = H + real(B' * (W .* B));
    b = b + real(B' * (W .* Z(:, j)));
    Bs{j} = B;
end
Pb = kron(eye(2*K), rec.RtR);
H = H + nb*rec.lam2*Pb;
u = H \ b;
U = reshape(u, N, 2*K);
X = U(:, 1:2:end) + 1i*U(:, 2:2:end);
Phi = nb*rec.lam2*(u.'*Pb*u);
for j = 1:nb
    Phi = Phi + W.'*abs(Z(:, j) - Bs{j}*u).^2;
end
end
