function r = kt_td_residual(dv, fs, nus, tau, J, X, w, it)
%KT_TD_RESIDUAL Residuals on the raw time-domain samples (G0-Close C5 diagnostics).
%   r = kt_td_residual(dv, fs, nus, tau, J, X, w, it)
%   dv  : M x F data; the channel mean (DC) is removed here, drift is not modelled.
%         Frame n (0-based) of channel m is taken at t = n/fs + tau(m): the time origin of
%         kt_spectrum, i.e. the first frame of the record or frame offset passed in.
%   nus : 1 x C signed frequencies (kt_alias_map .signed)
%   X   : N x C complex images in the convention of kt_solve (positive-frequency component).
%         kt_spectrum returns a for a*cos(2*pi*f*t + p) (factor 2 of the one-sided spectrum and
%         the Hann coherent gain are divided out there), so component c contributes
%         Re{(J X_c)_m exp(1i*2*pi*|nus(c)|*t)} with no further scaling.
%   w   : M x 1 channel weights
%   it  : optional index of a target component (column of X); the others are the nuisance
%   Relative weighted RSS (squared ratios, sum_m w_m sum_n e^2 / sum_m w_m sum_n y^2):
%     (G1-B preflight, 2026-12-10: r.data, r.scaled and the scaled target residual are NaN, without a
%      solve, when their design is rank deficient; r.fixed has no solve and is unchanged)
%     r.data    per-channel least squares on cos/sin of every |nus|, no image constraint; it
%               depends only on the folded frequencies (tau(m) is a phase per channel)
%     r.fixed   the k-t prediction of all components, no free parameter
%     r.scaled  the same with one complex scale per component (2 real parameters each)
%   Target residual (norm ratio), with it given:
%     r_TD = ||y - y_nuis - y_target|| / ||y - y_nuis||, y_nuis = fixed k-t prediction of the
%     other components; r.target_fixed_* (no free parameter) and r.target_scaled_* (one complex
%     scale for the target); suffix _w with weights w, _u unweighted.
%
% Author: Hoang Nhut Huynh

if nargin < 8, it = []; end
y = dv - mean(dv, 2);
[M, F] = size(y);
w = w(:);
T = tau(:) + (0:F-1)/fs;                          % M x F acquisition times
den = sum(w .* sum(y.^2, 2));
a = abs(nus(:)).';
C = numel(a);

rss = zeros(M, 1);
for m = 1:M
    B = [cos(2*pi*T(m, :).' * a), sin(2*pi*T(m, :).' * a)];   % F x 2C
    if singular(B), rss(m) = NaN; continue; end              % singular design (e.g. exact collision): N/A, no solve
    rss(m) = sum((y(m, :).' - B*(B \ y(m, :).')).^2);
end
r.data = sum(w .* rss) / den;                     % NaN when any channel design is singular
r.n_singular_data = nnz(isnan(rss));

P = zeros(M, F);
U = zeros(M*F, 2*C);
for c = 1:C
    z = (J*X(:, c)) .* exp(1i*2*pi*a(c)*T);
    P = P + real(z);
    U(:, 2*c-1) = real(z(:));
    U(:, 2*c) = -imag(z(:));
end
r.fixed = sum(w .* sum((y - P).^2, 2)) / den;
sw = repmat(sqrt(w), F, 1);                       % column-major order of y(:)
if singular(U .* sw)                               % e.g. two components with the same |nus|: N/A, no solve
    r.scaled = NaN;
else
    b = (U .* sw) \ (y(:) .* sw);
    r.scaled = sum(((y(:) - U*b) .* sw).^2) / den;
end

if ~isempty(it)
    zt = reshape(U(:, 2*it-1), M, F);             % Re of the target prediction
    e0 = y - (P - zt);                            % data minus the fixed nuisance prediction
    Ut = U(:, 2*it-1:2*it);
    vs = {w, ones(M, 1)};
    for k = 1:2
        vv = vs{k}; sv = repmat(sqrt(vv), F, 1);
        d0 = sum(vv .* sum(e0.^2, 2));
        rf = sqrt(sum(vv .* sum((e0 - zt).^2, 2)) / d0);
        if singular(Ut .* sv)
            rs = NaN;
        else
            bt = (Ut .* sv) \ (e0(:) .* sv);
            rs = sqrt(sum(((e0(:) - Ut*bt) .* sv).^2) / d0);
        end
        if k == 1, r.target_fixed_w = rf; r.target_scaled_w = rs;
        else, r.target_fixed_u = rf; r.target_scaled_u = rs; end
    end
end
end

function s = singular(B)
% numerically rank deficient: smallest singular value below 1e-8 of the largest (rank() with its default
% tolerance, about max(size)*eps, can call exactly dependent cos/sin columns over 10 s full rank)
sv = svd(B);
s = sv(end) < 1e-8*sv(1);
end
