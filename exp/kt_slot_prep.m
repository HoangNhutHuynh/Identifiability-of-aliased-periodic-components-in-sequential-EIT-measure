function Q = kt_slot_prep(rec, Y, grp)
%KT_SLOT_PREP Injection-slot form of the kt_phi_sched objective (G1 T3-R; Reviewer 2, 2026-12-11).
%   Q = kt_slot_prep(rec, Y, grp)
%   rec : kt_recon_matrix output, Y : M x nb data at the bins, grp : M x 1 injection index (1..S)
%   For a schedule constant within each injection (per_stim), the minimised objective of kt_phi_sched is
%   Phi = Y'WY - Re(u' W J R u), u = conj(D) .* Y = K b, K(m, p) = Y_m [grp_m = p], b_p = exp(-i 2 pi s tau_p)
%   (needs R = (J'WJ + lam2 RtR) \ J'W). Q.Q(:, :, h) = K' W J R K (S x S), Q.yy(h) = Y' W Y.
%   Same estimator, exact algebra; evaluated by kt_phi_slot.
%
% Author: Hoang Nhut Huynh

M = numel(grp); S = max(grp); nb = size(Y, 2);
A = rec.w(:) .* (rec.J * rec.R);                  % W J R, M x M
Q.Q = zeros(S, S, nb); Q.yy = zeros(1, nb);
for h = 1:nb
    K = sparse(1:M, grp(:), Y(:, h), M, S);
    Q.Q(:, :, h) = full(K' * (A * K));
    Q.yy(h) = real(rec.w(:).' * abs(Y(:, h)).^2);
end
end
