function Phi = kt_phi_slot(Q, s, v, dl)
%KT_PHI_SLOT Objective of kt_phi_sched summed over bins, per_stim schedules tau_p = dl * v_p (kt_slot_prep).
%   Phi = kt_phi_slot(Q, s, v, dl)
%   s : 1 x nb signed frequency of each bin, v : S x 1 slot time (s) of each injection at duty 1,
%   dl : 1 x G duties. Phi(g) = sum_h [ Q.yy(h) - Re(b' Q.Q(:,:,h) b) ], b = exp(-i 2 pi s_h v dl(g)).
%
% Author: Hoang Nhut Huynh

Phi = zeros(1, numel(dl));
for h = 1:numel(s)
    b = exp(-1i*2*pi*s(h)*(v(:)*dl(:).'));          % S x G
    Phi = Phi + Q.yy(h) - real(sum(conj(b) .* (Q.Q(:, :, h)*b), 1));
end
end
