function [Phi, PhiFree, cost] = kt_phi_shared(Q, s, T, groups)
%KT_PHI_SHARED Objective of one hypothesis with shared real images, many per_stim schedules at once.
%   [Phi, PhiFree, cost] = kt_phi_shared(Q, s, T, groups)
%   Q      : kt_shared_prep output (nb bins)
%   s      : 1 x nb signed frequency of the component in each bin (kt_solve convention)
%   T      : S x G injection times (s), one schedule per column (tau_m = T(grp_m, g))
%   groups : cell array; each element constrains the bins it names, bins in no group keep a free image.
%            numeric vector hs  : the components of bins hs share one REAL image up to one complex
%                                 coefficient per bin, Z_h = c_h x (x real, N x 1) [levels C1, C2]
%            struct('bins', hs, 'shape', g): one real image and ONE complex coefficient for the group, with a
%                                 fixed complex spectral shape g (1 x numel(hs)) on the positive-frequency
%                                 images, X_h = c g_h x, X_h = Z_h (s_h > 0) or conj(Z_h) (s_h < 0) [level C3]
%            {} = free model (PhiFree).
%   Objective (same units as kt_phi_sched / kt_solve):
%     Phi = sum_h [ ||u_h - J Z_h||_W^2 + lam2 Z_h' RtR Z_h ],  u_h = conj(D_h) Y_h.
%   Closed form (exact global minimum over x and c): with A = J'WJ + lam2 RtR and the free estimates
%   Z_h = A \ J'W u_h, let Zr = [Re Z_h, Im Z_h]_{h in group} (N x 2n) and K = Zr' A Zr (2n x 2n).
%     free:       sum_h yy_h - sum_h Z_h' A Z_h  (= sum of kt_phi_sched)
%     group cost: trace(K) - lambda_max(K) >= 0   (shared real image, maximiser x = Zr v_max)
%   shape group: W = sum_h conj(g_h) X_h / ||g||, K_W = [Re W, Im W]' A [Re W, Im W] (2 x 2),
%     cost = sum_h Z_h' A Z_h - lambda_max(K_W)
%   Phi = PhiFree + sum over groups of the cost; cost is ngroups x G.
%   A common phase per bin (Z_h -> e^{i theta_h} Z_h) rotates the (Re, Im) pair of that bin and leaves the
%   eigenvalues of K unchanged, so any data change that multiplies each bin by a scalar phase (the affine
%   frequency-timing transform of Proposition 3) leaves Phi unchanged.
%
% Author: Hoang Nhut Huynh

nb = numel(s); G = size(T, 2); ng = numel(groups);
assert(size(T, 1) == Q.S && numel(Q.P) == nb, 'kt_phi_shared: T must be S x G and s must match the bins of Q');
inb = [];
for k = 1:ng
    if isstruct(groups{k}), inb = [inb, groups{k}.bins(:).']; else, inb = [inb, groups{k}(:).']; end %#ok<AGROW>
end
assert(numel(unique(inb)) == numel(inb) && all(inb >= 1 & inb <= nb), 'kt_phi_shared: groups must be disjoint bin indices');
Phi = zeros(1, G); PhiFree = zeros(1, G); cost = zeros(ng, G);
CH = 512;                                            % schedules per chunk (memory: N x CH complex per bin)
for c0 = 1:CH:G
    cc = c0:min(G, c0 + CH - 1); nc = numel(cc);
    Z = cell(1, nb); AZ = Z;
    for h = 1:nb
        B = exp(-1i*2*pi*s(h)*T(:, cc));
        Z{h} = Q.P{h} * B; AZ{h} = Q.AP{h} * B;
        PhiFree(cc) = PhiFree(cc) + Q.yy(h) - real(sum(conj(Z{h}) .* AZ{h}, 1));
    end
    for k = 1:ng
        if isstruct(groups{k})                       % level C3: one coefficient, fixed spectral shape
            hs = groups{k}.bins; gsh = groups{k}.shape(:).'; assert(numel(gsh) == numel(hs), 'kt_phi_shared: shape size');
            Wc = zeros(size(Z{hs(1)})); AWc = Wc; tot = zeros(1, nc);
            for t = 1:numel(hs)
                h = hs(t); tot = tot + real(sum(conj(Z{h}) .* AZ{h}, 1));
                if s(h) > 0, Xh = Z{h}; AXh = AZ{h}; else, Xh = conj(Z{h}); AXh = conj(AZ{h}); end
                Wc = Wc + conj(gsh(t)) * Xh; AWc = AWc + conj(gsh(t)) * AXh;
            end
            Wc = Wc / norm(gsh); AWc = AWc / norm(gsh);
            p = sum(real(Wc) .* real(AWc), 1); q = sum(imag(Wc) .* imag(AWc), 1);
            r = 0.5*(sum(real(Wc) .* imag(AWc), 1) + sum(imag(Wc) .* real(AWc), 1));
            cost(k, cc) = tot - (0.5*(p + q) + hypot(0.5*(p - q), r));
            continue
        end
        hs = groups{k}; n2 = 2*numel(hs);
        Zr = cell(1, n2); AZr = Zr;
        for t = 1:numel(hs)
            Zr{2*t-1} = real(Z{hs(t)}); Zr{2*t} = imag(Z{hs(t)});
            AZr{2*t-1} = real(AZ{hs(t)}); AZr{2*t} = imag(AZ{hs(t)});   % A is real
        end
        Kv = zeros(n2, n2, nc);
        for a = 1:n2
            for b = a:n2
                v = 0.5*(sum(Zr{a} .* AZr{b}, 1) + sum(Zr{b} .* AZr{a}, 1));
                Kv(a, b, :) = v; Kv(b, a, :) = v;
            end
        end
        if n2 == 2                                   % lambda_min of a 2 x 2 PSD matrix, stable form
            p = squeeze(Kv(1, 1, :)).'; q = squeeze(Kv(2, 2, :)).'; r = squeeze(Kv(1, 2, :)).';
            cost(k, cc) = 0.5*(p + q) - hypot(0.5*(p - q), r);
        else
            for g = 1:nc
                Kg = Kv(:, :, g); e = eig(Kg);
                cost(k, cc(g)) = trace(Kg) - max(e);
            end
        end
    end
end
Phi = PhiFree + sum(cost, 1);
end
