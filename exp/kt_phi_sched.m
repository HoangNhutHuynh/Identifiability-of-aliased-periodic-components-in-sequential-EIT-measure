function Phi = kt_phi_sched(rec, Y, s, T)
%KT_PHI_SCHED MAP objective of one bin for many schedules at once (G1 T3-T4).
%   Phi = kt_phi_sched(rec, Y, s, T)
%   Y : M x 1 data at the bin (kt_spectrum), s : signed frequency (kt_solve convention)
%   T : M x G acquisition offsets, one schedule per column
%   Phi(g) = min_Z sum_m w_m |Y_m - (D_g J Z)_m|^2 + lam2 Z' RtR Z,  D_g = diag(exp(i 2 pi s T(:,g))),
%   i.e. the Phi of kt_solve(rec, Y, T(:,g), s) for every column (one frequency: Z = R*(D'*Y)).
%   shortcut: RtR must be diagonal (NOSER, Tikhonov); use kt_solve column by column otherwise.
%
% Author: Hoang Nhut Huynh

assert(isdiag(rec.RtR), 'kt_phi_sched: diagonal RtR only');
p = diag(rec.RtR);
D = exp(1i*2*pi*s*T);
Z = rec.R * (conj(D) .* Y(:));
r = Y(:) - D .* (rec.J*Z);
Phi = real(rec.w(:).'*abs(r).^2 + rec.lam2*(p.'*abs(Z).^2));
end
