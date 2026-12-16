% run_G1_B_refcheck  Diagnostic for erratum B-REF-01 (Reviewer 2, 2026-12-11); G1_protocol_addendum_5.md (v2)
% sec. 2 + G1_addendum5_impl_correction_2026-12-11.md (provenance, guards; locked before the run).
% The N/A rule of the 100 fps reference in run_G1_B could not fire. This separately versioned diagnostic
% regenerates the 100 fps records of G1-B at SNR 300 dB (negligible synthetic noise, relative noise scale
% 1e-15; not literally zero) with the nonlinear forward (same geometries, signals, phantom), and the same
% records with the linear forward of the SAME forward model (Mdl.fwd.J: Jacobian of that mesh, geometry and
% electrodes at background 1, normalisation v/vh - 1, tau = 0, same trajectory). Data are regenerated under
% the matching configuration; bytewise identity with the G1-B arrays is not claimed (they were not stored).
% Checks before any metric (abort on failure):
%   code: every dependency equals the copy in the historical G1-B snapshot (runs/G1_B_snapshot_20261210_123616);
%   data: the unmodelled/modelled line list of the regenerated 300 dB nonlinear 100 fps record reproduces
%         runs/G1_B_lines.csv (record 100fps_ref; frequency, and power / floor to the printed 6 digits, 1e-5);
%   W finite and positive; samples finite; line-fit design of full column rank (checked before the solve).
% For every analysed component k (W = noise weights of the 30 dB, seed 100001 nonlinear 100 fps record:
% the G1-B reference record of seed 1 at 30 dB; one weighting configuration, not every noise realisation):
%   design: rank and condition number of the per-channel line-fit design (cos/sin of all lines + constant)
%   resid_near_abs / resid_near_db: strongest power of the residual after that fit among the local Hann DTFT
%       at the five points -2, -1, 0, +1, +2 bins of the line (not a continuous maximum or a global search),
%       absolute and relative to the fitted power of the line (dB)
%   eta_w = ||Z_NL - Z_L||_W / ||Z_L||_W of the complex fitted line coefficients over channels, eta_u
%       unweighted, dz_abs_w = ||Z_NL - Z_L||_W, mag_rel = | ||Z_NL||_W - ||Z_L||_W | / ||Z_L||_W,
%       phase_deg = angle(Z_L' W Z_NL)
%   reference images from both records with one shared inverse operator (W above, NOSER, alpha 0.03,
%       naive at the unaliased bin): rho (manuscript), signed rho, ||X_NL - X_L|| / ||X_L|| (area weighted,
%       no phase or conjugate adjustment), and rho / signed rho of each against the truth.
%   Every ratio is NaN when its denominator is < 1e-9 x the largest value of that quantity over the analysed
%   components of the record; the column flags names the reason ('ok' otherwise). Norms are exported.
% Departure from the linearised model, not a unique decomposition of nonlinear mixing; contamination inside
% the fitted span is not identified by the residual. No endpoint of G1-B changes; the reference stays
% conditional whatever the outcome. 36 rows (3 geometries x 3 signals x 4 analysed lines); primary = the
% 15 G1-B geometry-target combinations.
% Output folder runs/G1_B_refcheck_<time>/ (never overwrites): refcheck.csv, code/, console.txt. 20-30 min.
%
% Author: Hoang Nhut Huynh

cd(fileparts(mfilename('fullpath')));
kt_addpaths;
base = kt_config();
base.save_figs = false; base.save_mat = false;
if isempty(base.eidors_startup), base.eidors_startup = fullfile(fileparts(pwd), 'eidors-v3.12-ng', 'eidors', 'startup.m'); end   % EIDORS beside the project (kt_config unchanged: G1-B provenance)
kt_init_eidors(base);
out = fullfile('runs', ['G1_B_refcheck_' datestr(now, 'yyyymmdd_HHMMSS')]);
assert(~exist(out, 'dir'), 'run_G1_B_refcheck: %s exists', out); mkdir(out); mkdir(fullfile(out, 'code'));
files = [dir('core/*.m'); dir('exp/*.m'); dir('eidors/*.m'); dir('*.m')];
for i = 1:numel(files), copyfile(fullfile(files(i).folder, files(i).name), fullfile(out, 'code')); end
for f = {'G1_protocol_addendum_5.md', 'G1_addendum5_impl_correction_2026-12-11.md'}
    p = fullfile('manuscript', 'R2', 'G1', f{1}); if exist(p, 'file'), copyfile(p, fullfile(out, 'code')); end
end
diary(fullfile(out, 'console.txt'));
fprintf('run_G1_B_refcheck, output %s\n', out);
v = ver; fprintf('%s %s\n', v(strcmp({v.Name}, 'MATLAB')).Name, version);
try, fprintf('EIDORS %s\n', eidors_obj('eidors_version')); catch, fprintf('EIDORS version: not reported\n'); end
fprintf('threads %d, %s\n', maxNumCompThreads, computer);
for i = 1:numel(files)
    f = fopen(fullfile(files(i).folder, files(i).name)); b = fread(f, inf, '*uint8'); fclose(f);
    fprintf('sha256 %s %s\n', kt_hash(b), files(i).name);
end
% --- code provenance: dependencies equal the historical G1-B run
hist = fullfile('runs', 'G1_B_snapshot_20261210_123616'); bad = {};
for d = {'kt_simulate', 'kt_build_models', 'kt_phantom', 'kt_config', 'kt_analyze', 'kt_spectrum', 'kt_noise_floor', ...
         'kt_recon_matrix', 'kt_alias_map', 'kt_compare', 'kt_timing_model', 'kt_solve', 'kt_warp_shape', 'kt_init_eidors'}
    p = which(d{1}); hc = fhash(p); hh = fhash(fullfile(hist, [d{1} '.m']));
    fprintf('dep %s: %s | %s | %s\n', d{1}, p, hc, pf(strcmp(hc, hh), 'same as G1-B', 'DIFFERS from G1-B'));
    if ~strcmp(hc, hh), bad{end+1} = d{1}; end %#ok<SAGROW>
end
hl = fhash(fullfile('runs', 'G1_B_lines.csv'));
if ~isempty(bad) || ~strcmp(hl, '3e18b386af9d3ae30f95f8968ece33f01f66c11c0624075e7cc586cb0a956564')
    diary off; error('run_G1_B_refcheck: provenance failed (%s; G1_B_lines.csv %s), see %s', strjoin(bad, ' '), hl, out);
end
HL = readtable(fullfile('runs', 'G1_B_lines.csv'), 'Delimiter', ',', 'VariableNamingRule', 'preserve', 'TextType', 'char');
rH = strcmp(HL.record, '100fps_ref');

fid = fopen(fullfile(out, 'refcheck.csv'), 'w');
fprintf(fid, ['geometry,signal,component,primary_g1b_target,nu_hz,design_rank,design_cond,resid_near_abs,resid_near_db,resid_near_freq_hz,' ...
             'eta_w,eta_u,dz_abs_w,mag_rel,phase_deg,rho_nl_lin,rho_signed_nl_lin,xdiff_rel,rho_true_nl,rho_true_lin,rho_signed_true_nl,rho_signed_true_lin,' ...
             'zl_norm_w,zn_norm_w,zl_norm_u,xl_norm,xn_norm,xt_norm,flags\n']);
GEO = struct('name', {'Bm', 'Bs', 'Be'}, 'fwd_shape', {'circle', 'pig_23kg', 'circle'}, 'rot', {0, 0, 11.25});
SIG = struct('name', {'S1', 'S2', 'S3'}, 'f0', {10, 11, 14});
TGT = struct('S1', {{'hfov_h3'}}, 'S2', {{'hfov_f0', 'hfov_h3'}}, 'S3', {{'cardiac', 'hfov_h3'}});   % run_G1_B
fR = 100; FR = round(base.sim.duration*fR); df = fR/FR; n = (0:FR-1).';
wh = 0.5 - 0.5*cos(2*pi*(n + 0.5)/FR);
nrow = 0; nprim = 0; lmax = 0;
for gi = 1:3
    G = GEO(gi);
    cfg = base; cfg.sim.forward = 'nonlinear'; cfg.model.fwd_shape = G.fwd_shape; cfg.model.inv_elec_rot_deg = G.rot;
    clear kt_simulate
    Mdl = kt_build_models(cfg, true); I = Mdl.inv; M = size(I.J, 1);
    for si = 1:3
        cfg.sim.f0 = SIG(si).f0;
        c0 = cfg; c0.acq.fs = fR; c0.sim.snr_db = 300; c0.seed = 1;          % = cR0 of run_G1_B
        cN = c0; cN.sim.forward = 'nonlinear';
        cL = c0; cL.sim.forward = 'linear';
        dN = kt_simulate(cN, Mdl, zeros(M, 1));
        dL = kt_simulate(cL, Mdl, zeros(M, 1));
        [nu_all, Xt_all, names, an] = kt_phantom(cfg, I.cent, I.R);
        % regenerated reference record vs runs/G1_B_lines.csv (100fps_ref)
        [fk_, pr_] = spec_peaks(dN, fR, nu_all);
        hm = rH & strcmp(HL.geometry, G.name) & strcmp(HL.signal, SIG(si).name);
        hf = HL.freq_hz(hm); hp = HL.power_rel_floor(hm);
        ok = numel(fk_) == numel(hf) && all(abs(fk_(:) - hf(:)) <= 1e-6*max(1, abs(hf(:))));
        if ok, e_ = max(abs(pr_(:) - hp(:)) ./ abs(hp(:))); ok = e_ <= 1e-5; lmax = max(lmax, e_); end
        fprintf('%s %s: regenerated 100 fps lines vs G1_B_lines.csv: %d vs %d, %s\n', G.name, SIG(si).name, numel(fk_), numel(hf), pf(ok, 'match', 'MISMATCH'));
        if ~ok, fclose(fid); diary off; error('run_G1_B_refcheck: regenerated reference differs from G1-B (%s %s), see %s', G.name, SIG(si).name, out); end
        cW = c0; cW.sim.snr_db = 30; cW.seed = 100001;                       % = cR of run_G1_B, seed 1, 30 dB
        dW = kt_simulate(cW, Mdl, zeros(M, 1));                               % reuses the cached 300 dB record
        CW = kt_alias_map(nu_all, fR, 2*df);
        W = kt_noise_floor(dW, fR, [CW.bin], 'hann', 4*df);
        assert(all(isfinite(W(:)) & W(:) > 0), 'run_G1_B_refcheck: W not finite and positive');
        [AN, EN, rk, cnd] = linefit(dN, fR, nu_all);   % not 'cd': the script shares the base workspace
        AL = linefit(dL, fR, nu_all);
        rec = kt_recon_matrix(I.J, W, 'noser', base.rec.alpha);
        opt = struct('window', 'hann', 'tol', 2*df, 'l_max', 2);
        XN = kt_analyze(dN, fR, nu_all(an), zeros(M, 1), rec, {'naive'}, opt).X.naive;
        XL = kt_analyze(dL, fR, nu_all(an), zeros(M, 1), rec, {'naive'}, opt).X.naive;
        ia = find(an);
        assert(numel(ia) == 4 && all(isfinite([XN(:); XL(:); AN(:); AL(:)])), 'run_G1_B_refcheck: 4 finite analysed components expected');
        nw = @(z) sqrt(real(z' * (W(:) .* z)));
        na = @(x) sqrt(sum(I.area .* abs(x).^2));
        zlw = arrayfun(@(c) nw(AL(:, c)), ia); znw = arrayfun(@(c) nw(AN(:, c)), ia); zlu = arrayfun(@(c) norm(AL(:, c)), ia);
        xl = arrayfun(@(k) na(XL(:, k)), 1:4); xn = arrayfun(@(k) na(XN(:, k)), 1:4); xt = arrayfun(@(c) na(Xt_all(:, c)), ia);
        pl = arrayfun(@(c) mean(abs(AN(:, c)).^2), ia);
        for k = 1:4
            c = ia(k); fl = {};
            okw = zlw(k) >= 1e-9*max(zlw); oku = zlu(k) >= 1e-9*max(zlu); okn = znw(k) >= 1e-9*max(znw);
            okp = pl(k) >= 1e-9*max(pl); okl = xl(k) >= 1e-9*max(xl); okx = xn(k) >= 1e-9*max(xn); okt = xt(k) >= 1e-9*max(xt);
            if ~okw, fl{end+1} = 'zl_w_small'; end %#ok<AGROW>
            if ~oku, fl{end+1} = 'zl_u_small'; end %#ok<AGROW>
            if ~okn, fl{end+1} = 'zn_w_small'; end %#ok<AGROW>
            if ~okp, fl{end+1} = 'line_power_small'; end %#ok<AGROW>
            if ~okl, fl{end+1} = 'xl_small'; end %#ok<AGROW>
            if ~okx, fl{end+1} = 'xn_small'; end %#ok<AGROW>
            if ~okt, fl{end+1} = 'xt_small'; end %#ok<AGROW>
            if isempty(fl), fl = {'ok'}; end
            fk = nu_all(c) + (-2:2)*df;
            Ek = 2 * (EN .* wh.') * exp(-1i*2*pi*n*fk/fR) / sum(wh);       % residual DTFT at five points
            [pr, kr] = max(mean(abs(Ek).^2, 1));
            dz = AN(:, c) - AL(:, c);
            r1 = kt_compare(XN(:, k), XL(:, k), I.area);
            r2 = kt_compare(XN(:, k), Xt_all(:, c), I.area);
            r3 = kt_compare(XL(:, k), Xt_all(:, c), I.area);
            prim = any(strcmp(names{c}, TGT.(SIG(si).name)));
            fprintf(fid, ['%s,%s,%s,%d,%.6g,%d,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.17g,%.17g,%.6g,%.17g,%.17g,%.17g,%.17g,' ...
                          '%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%s\n'], ...
                G.name, SIG(si).name, names{c}, prim, nu_all(c), rk, cnd, pr, gd(10*log10(pr/pl(k)), okp), fk(kr), ...
                gd(nw(dz)/zlw(k), okw), gd(norm(dz)/zlu(k), oku), nw(dz), gd(abs(znw(k) - zlw(k))/zlw(k), okw), ...
                gd(angle(AL(:, c)' * (W(:) .* AN(:, c)))*180/pi, okw && okn), ...
                gd(r1.rho, okl && okx), gd(sgn(XN(:, k), XL(:, k), I.area), okl && okx), gd(na(XN(:, k) - XL(:, k))/xl(k), okl), ...
                gd(r2.rho, okx && okt), gd(r3.rho, okl && okt), gd(sgn(XN(:, k), Xt_all(:, c), I.area), okx && okt), ...
                gd(sgn(XL(:, k), Xt_all(:, c), I.area), okl && okt), zlw(k), znw(k), zlu(k), xl(k), xn(k), xt(k), strjoin(fl, '+'));
            nrow = nrow + 1; nprim = nprim + prim;
        end
        fprintf('%s %s done\n', G.name, SIG(si).name);
    end
end
fclose(fid);
fprintf('rows %d (primary %d); largest relative line-power difference to G1_B_lines.csv %.3g\n', nrow, nprim, lmax);
assert(nrow == 36 && nprim == 15, 'run_G1_B_refcheck: 36 rows and 15 primary targets expected');
fprintf('sha256 %s refcheck.csv\n', fhash(fullfile(out, 'refcheck.csv')));
diary off;

function x = gd(x, ok)
% guarded ratio: NaN when its denominator failed the 1e-9 check
if ~ok, x = NaN; end
end

function h = fhash(p)
f = fopen(p); assert(f > 0, 'run_G1_B_refcheck: cannot open %s', p); b = fread(f, inf, '*uint8'); fclose(f);
h = kt_hash(b);
end

function r = sgn(x, y, a)
% signed correlation: Re<x, y> / (||x|| ||y||), area weighted, no phase or conjugate adjustment
r = real(sum(a .* conj(x) .* y)) / sqrt(sum(a .* abs(x).^2) * sum(a .* abs(y).^2));
end

function [A, E, rk, cd] = linefit(dv, fs, nu)
% per-channel least squares of cos/sin of every frequency (and a constant) on t = (0:F-1)/fs:
% dv_m(t) = c_m + sum_k Re{A_mk exp(i 2 pi nu_k t)}; E = residual. Rank checked before the solve.
assert(all(isfinite(dv(:))), 'linefit: non-finite samples');
F = size(dv, 2); t = (0:F-1).'/fs;
B = [ones(F, 1), cos(2*pi*t*nu), -sin(2*pi*t*nu)];
s = svd(B); rk = sum(s > max(size(B))*eps(s(1))); cd = s(1)/s(end);
assert(rk == size(B, 2), 'linefit: design rank %d of %d', rk, size(B, 2));
Q = B \ dv.';
K = numel(nu);
A = (Q(2:K+1, :) + 1i*Q(K+2:end, :)).';
E = dv - (B*Q).';
end

function [f, r] = spec_peaks(dv, fs, nu_all)
% the line list of spec_lines in run_G1_B (frequency, power / floor), same rule and constants
F = size(dv, 2); df = fs/F; n = (0:F-1).';
w = 0.5 - 0.5*cos(2*pi*(n + 0.5)/F);
y = dv - mean(dv, 2);
sd = sqrt(mean(dv(:).^2)) / 10^(40/20);
floor0 = 4*sd^2*sum(w.^2)/sum(w)^2;
k = 1:floor(F/2) - 1;
Y = 2 * (y .* w.') * exp(-1i*2*pi*n*k/F) / sum(w);
P = mean(abs(Y).^2, 1);
pk = find(P > 100*floor0 & P >= [0 P(1:end-1)] & P >= [P(2:end) 0]);
f = k(pk)*df; r = P(pk)/floor0;
r = str2double(arrayfun(@(x) sprintf('%.6g', x), r, 'UniformOutput', false));   % as printed in G1_B_lines.csv
f = str2double(arrayfun(@(x) sprintf('%.6g', x), f, 'UniformOutput', false));
end

function s = pf(c, a, b)
if c, s = a; else, s = b; end
end
