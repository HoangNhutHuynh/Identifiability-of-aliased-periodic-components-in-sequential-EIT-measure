function Q = kt_shared_prep(rec, Y, grp)
%KT_SHARED_PREP Injection-slot form for kt_phi_shared (exploratory shared-image analysis, 2026-12-17).
%   Q = kt_shared_prep(rec, Y, grp)
%   rec : kt_recon_matrix output, Y : M x nb data at the bins (kt_spectrum), grp : M x 1 injection index.
%   For a schedule constant within each injection (per_stim), tau_m = t_{grp(m)}, the phase-corrected data of
%   bin h are u_h = conj(D_h) .* Y_h = (Y_h .* E) b_h, b_h(p) = exp(-i 2 pi s_h t_p), E(m, p) = [grp_m = p].
%   The free estimate is Z_h = R u_h = P_h b_h with P_h = R (Y_h .* E); A Z_h = AP_h b_h with
%   A = J'WJ + lam2 RtR. Q.P{h}, Q.AP{h} (N x S), Q.yy(h) = Y_h' W Y_h, Q.S = number of injection slots.
%   Same algebra as kt_slot_prep; exact, no approximation.
%
% Author: Hoang Nhut Huynh

grp = grp(:); M = size(Y, 1); nb = size(Y, 2);
assert(numel(grp) == M && all(grp >= 1) && all(grp == round(grp)), 'kt_shared_prep: grp must be M x 1 positive integers');
S = max(grp);
E = sparse((1:M).', grp, 1, M, S);
A = rec.H + rec.lam2 * rec.RtR;
Q.P = cell(1, nb); Q.AP = cell(1, nb); Q.yy = zeros(1, nb); Q.S = S;
for h = 1:nb
    K = full(spdiags(Y(:, h), 0, M, M) * E);          % M x S, Y_m in column grp_m
    Q.P{h} = rec.R * K;
    Q.AP{h} = A * Q.P{h};
    Q.yy(h) = real(rec.w(:).' * abs(Y(:, h)).^2);
end
end
