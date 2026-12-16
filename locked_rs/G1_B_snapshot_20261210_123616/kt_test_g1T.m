function [R, ok] = kt_test_g1T(J, stim, kidx, label)
%KT_TEST_G1T Gate T1 / T2 of G1 (addendum 1, sec. 3.1-3.2): mirror and same-sign families.
%   [R, ok] = kt_test_g1T(J, stim, kidx, label)
%   J, stim, kidx : Jacobian and measurement map with K = max(kidx) per injection
%   R  : struct array, one row per combination (columns of G1_gate_T.csv)
%   ok : every feasible combination PASS
%   Branches (f_r = fs, T = 1/fs, a = nu/nu'):
%     mirror     nu' = q f_r - nu, tau' = c0 - a tau, X' = conj(X) exp(-i 2 pi nu' c0)
%     same-sign  nu' = nu + q f_r, tau' = c0 + a tau, X' = X exp(-i 2 pi nu' c0)
%   equal-slot per_stim: mirror delta' = a delta, d' = -d, c' = mod(1-c,S), c0 = a delta T (S-1)/S;
%   same-sign delta' = a delta, same d, c, c0 = 0. per_meas uses c0 = a delta T (SK-1)/(SK);
%   its mirror reverses the read order k, so tau' is tested for membership, not assumed.
%   T1: one component; T2: harmonics h = 1..H (H = 2, 3, 4), nu'_h = h nu'_1, one tau'.
%   Checks: real data y' = y; complex z' = conj(z) (mirror) or z (same-sign); images X'
%   of kt_solve against the map of X; tau' in the family (formula and best fit over d, c,
%   least-squares duty); tau' in [0, T); delta' <= 1; MAP objective (Hann, W, P, lam2 fixed)
%   equal without noise and with one noise realization. Reported only: best schedule on the
%   duty grid 0:0.01:1 (all d, c) for nu' and its objective difference to the exact tau'.
%   feasible = in family and delta' <= 1 and tau' in [0, T).
%
% Author: Hoang Nhut Huynh

rng(13);
fs = 44; F = 440; T = 1/fs; tf = (0:F-1)/fs;
[M, N] = size(J);
S = max(stim); Kq = max(kidx);
W = 0.5 + rand(M, 1);
rec = kt_recon_matrix(J, W, 'noser', 0.03);
X0 = randn(N, 4) + 1i*randn(N, 4);
noise = randn(M, F);
grid = 0:0.01:1;
tol_d = 1e-10; tol_s = 1e-12; tol_o = 1e-9;
U = struct();
for mode = {'per_stim', 'per_meas'}
    U.(mode{1}) = zeros(M, 2*S);                 % u of every (d, c): tau = duty*u/fs
    for d = [1 -1]
        for c = 0:S-1
            P = struct('n_stim', S, 'mode', mode{1}, 'duty', 1, 'shift', c, 'dir', d);
            U.(mode{1})(:, (d < 0)*S + c + 1) = kt_timing_model(stim, kidx, fs, P)*fs;
        end
    end
end

i = 0;
for H = 1:4
    for r0 = [0.30 0.45 0.70 1.30 1.70 2.30]
        nu = r0*fs;
        for br = {'mirror', 'same'}
            if strcmp(br{1}, 'mirror'), qs = ceil(r0 + 1e-9):floor(3 + r0);
            else, qs = setdiff(ceil(-r0 + 1e-9):floor(3 - r0), 0); end
            for q = qs
                if strcmp(br{1}, 'mirror'), nup = q*fs - nu; else, nup = nu + q*fs; end
                a = nu/nup;
                for mode = {'per_stim', 'per_meas'}
                    if strcmp(mode{1}, 'per_stim'), Sk = S; else, Sk = S*Kq; end
                    for delta = [0.3 0.6 0.9 1.0]
                        for c = [0 5]
                            for d = [1 -1]
                                i = i + 1;
                                R(i) = one(H, nu, nup, a, br{1}, q, mode{1}, Sk, delta, c, d); %#ok<AGROW>
                            end
                        end
                    end
                end
            end
        end
    end
end
st = {R.status};
num = struct2cell(rmfield(R, {'J', 'test', 'branch', 'model', 'status'}));
ok = all(ismember(st, {'PASS', 'INFEASIBLE'})) && all(isfinite(cell2mat(num(:)))) && numel(R) == 3840;   % 3840 = locked grid
fprintf('kt_test_g1T (%s): %d combinations, %d PASS, %d FAIL, %d infeasible (%d of them with an algebra failure); %s\n', ...
    label, numel(R), sum(strcmp(st, 'PASS')), sum(strcmp(st, 'FAIL')), sum(strncmp(st, 'INFEASIBLE', 10)), ...
    sum(strcmp(st, 'INFEASIBLE_ALGEBRA_FAIL')), pf(ok, 'GATE PASS', 'GATE FAIL'));

    function row = one(H, nu, nup, a, br, q, mode, Sk, delta, c, d)
        mir = strcmp(br, 'mirror');
        P = struct('n_stim', S, 'mode', mode, 'duty', delta, 'shift', c, 'dir', d);
        tau = kt_timing_model(stim, kidx, fs, P);
        if mir, dp = -d; cp = mod(1 - c, S); c0 = a*delta*T*(Sk - 1)/Sk; tp = c0 - a*tau;
        else, dp = d; cp = c; c0 = 0; tp = c0 + a*tau; end
        deltap = a*delta;
        h = 1:H; nus = h*nu; nups = h*nup;
        X = X0(:, h);
        Xp = X .* exp(-1i*2*pi*nups*c0);
        if mir, Xp = conj(X) .* exp(-1i*2*pi*nups*c0); end
        % data
        y = 0; yp = 0; ez = 0;
        for k = 1:H
            z = (J*X(:, k)) .* exp(1i*2*pi*nus(k)*(tau + tf));
            zp = (J*Xp(:, k)) .* exp(1i*2*pi*nups(k)*(tp + tf));
            y = y + real(z); yp = yp + real(zp);
            if mir, ez = max(ez, norm(zp - conj(z), 'fro')/norm(z, 'fro'));
            else, ez = max(ez, norm(zp - z, 'fro')/norm(z, 'fro')); end
        end
        ey = norm(yp - y, 'fro')/norm(y, 'fro');
        % schedule: formula member, best member over (d, c), range, duty bound
        Pp = struct('n_stim', S, 'mode', mode, 'duty', deltap, 'shift', cp, 'dir', dp);
        es = max(abs(tp - kt_timing_model(stim, kidx, fs, Pp)))/T;
        Um = U.(mode);
        dl = (Um.' * tp)*fs ./ max(sum(Um.^2, 1).', eps);
        res = max(abs(tp - Um .* dl.'/fs), [], 1)/T;
        [efam, jb] = min(res);
        inrange = all(tp >= -tol_s*T & tp < T);
        infam = efam <= tol_s;
        feas = infam && deltap <= 1 + tol_s && inrange;
        % MAP objective (Hann), noiseless and one noise realization; images
        C = kt_alias_map(nus, fs, 1e-6); Cp = kt_alias_map(nups, fs, 1e-6);
        valid = all([C.valid]) && all([Cp.valid]);
        sn = 0.03*sqrt(mean(y(:).^2));
        [Phi0, Xh0] = phi(y, C, tau); [Phi0p, Xh0p] = phi(y, Cp, tp);
        [Phi1, Xh1] = phi(y + sn*noise, C, tau); [Phi1p, Xh1p] = phi(y + sn*noise, Cp, tp);
        eo0 = abs(Phi0p - Phi0)/abs(Phi0);
        eo1 = abs(Phi1p - Phi1)/abs(Phi1);
        mapX = @(Z) pf(mir, conj(Z), Z) .* exp(-1i*2*pi*nups*c0);
        eX = max(norm(Xh0p - mapX(Xh0), 'fro')/norm(Xh0, 'fro'), norm(Xh1p - mapX(Xh1), 'fro')/norm(Xh1, 'fro'));
        % best schedule on the duty grid for nu' (reported only)
        [gbest, gi] = grid_best(y + sn*noise, Cp, Um);
        [jd, jg] = ind2sub([2*S numel(grid)], gi);
        alg = max([ey ez eX]) <= tol_d && max(eo0, eo1) <= tol_o && valid;
        if feas, st = pf(alg && es <= tol_s, 'PASS', 'FAIL');
        else, st = pf(alg, 'INFEASIBLE', 'INFEASIBLE_ALGEBRA_FAIL'); end
        row = struct('J', label, 'test', pf(H == 1, 'T1', 'T2'), 'H', H, 'nu_over_fr', nu/fs, ...
            'branch', br, 'q', q, 'nup_over_fr', nup/fs, 'a', a, 'model', mode, ...
            'delta', delta, 'd', d, 'c', c, 'delta_p', deltap, 'd_p', dp, 'c_p', cp, 'c0_over_T', c0/T, ...
            'err_data_real', ey, 'err_data_complex', ez, 'err_coef', eX, 'err_sched_formula_over_T', es, ...
            'err_family_best_over_T', efam, 'family_best_d', 1 - 2*(jb > S), 'family_best_c', mod(jb - 1, S), ...
            'family_best_delta', dl(jb), 'tau_in_range', double(inrange), 'in_family', double(infam), ...
            'feasible', double(feas), 'bins_valid', double(valid), 'err_obj_noiseless', eo0, 'err_obj_noise', eo1, ...
            'grid_delta', grid(jg), 'grid_d', 1 - 2*(jd > S), 'grid_c', mod(jd - 1, S), ...
            'grid_dPhi_rel', (gbest - Phi1p)/abs(Phi1p), 'status', st);
    end

    function [Phi, Xh] = phi(y, C, tau)
        Phi = 0; Xh = zeros(N, numel(C));
        for g = unique([C.group])
            ig = find([C.group] == g);
            [Xg, p] = kt_solve(rec, kt_spectrum(y, fs, C(ig(1)).bin, 'hann'), tau, [C(ig).signed]);
            Xh(:, ig) = Xg; Phi = Phi + p;
        end
    end

    function [best, ib] = grid_best(y, C, Um)
        % objective of every (d, c, duty) at the frequencies of C; one-component bins vectorised
        Pg = 0;
        for g = unique([C.group])
            ig = find([C.group] == g);
            Y = kt_spectrum(y, fs, C(ig(1)).bin, 'hann');
            p = zeros(2*S, numel(grid));
            if numel(ig) == 1
                for jg2 = 1:numel(grid)
                    Dm = exp(1i*2*pi*C(ig).signed*grid(jg2)*Um/fs);       % M x 2S
                    Z = rec.R * (conj(Dm) .* Y);
                    r = Y - Dm .* (J*Z);
                    p(:, jg2) = real(W.' * abs(r).^2 + rec.lam2*sum(conj(Z) .* (rec.RtR*Z), 1)).';
                end
            else
                for jg2 = 1:numel(grid)
                    for jj = 1:2*S
                        [~, p(jj, jg2)] = kt_solve(rec, Y, grid(jg2)*Um(:, jj)/fs, [C(ig).signed]);
                    end
                end
            end
            Pg = Pg + p;
        end
        [best, ib] = min(Pg(:));
    end
end

function s = pf(c, a, b)
if c, s = a; else, s = b; end
end
