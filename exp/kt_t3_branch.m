function b = kt_t3_branch(nu, ell, fs, tau, delta, S)
%KT_T3_BRANCH Alternative alias order of a line and the schedule transform that maps it (G1 T3-T4).
%   b = kt_t3_branch(nu, ell, fs, tau, delta, S)
%   nu : true physical frequency (> 0); ell : candidate signed alias order at the folded bin
%   (signed = bin + ell*fs, kt_alias_map convention); tau : true schedule (equal-slot per_stim,
%   duty delta, S slots). b.nu = |bin + ell*fs|, b.signed, b.branch = 'true' | 'mirror' | 'same',
%   b.q, b.a = nu/b.nu, b.tau = transformed schedule (addendum 1 sec. 3.1):
%     same sign as the true line:  nu' = nu + q f_r,  tau' = a*tau
%     opposite sign (mirror):      nu' = q f_r - nu,  tau' = c0 - a*tau,  c0 = a*delta*T*(S-1)/S
%   b.delta_p = a*delta (feasible on its own when <= 1), b.d_flip = mirror (reverses the slot order).
%
% Author: Hoang Nhut Huynh

C = kt_alias_map(nu, fs, 1e-9);
b.signed = C.bin + ell*fs;
b.nu = abs(b.signed);
b.a = nu / b.nu;
b.delta_p = b.a*delta;
if ell == C.ell
    b.branch = 'true'; b.q = 0; b.tau = tau; b.d_flip = false;
elseif sign(b.signed) == sign(C.signed)
    b.branch = 'same'; b.q = round((b.nu - nu)/fs); b.tau = b.a*tau; b.d_flip = false;
else
    b.branch = 'mirror'; b.q = round((b.nu + nu)/fs);
    b.tau = b.a*delta*(S - 1)/(S*fs) - b.a*tau; b.d_flip = true;
end
end
