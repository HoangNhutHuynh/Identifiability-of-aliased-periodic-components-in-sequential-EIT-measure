% run_G1_B  G1-B: nonlinear forward, model mismatch and analytic truth (Reviewer 2, 2026-12-10).
% Protocol: G1_protocol_lock.md sec. 2, G1_protocol_addendum_1.md sec. 2, G1_protocol_addendum_2.md sec. 4.
% Geometries: Bm (circle f2c2 -> circle c2c2, mesh mismatch), Bs (pig_23kg outline -> circle c2c2),
%   Be (circle -> c2c2 with the electrodes rotated +11.25 deg; truth not rotated, rotated truth = diagnostic).
% Signals S1-S3 as G1-A, nonlinear EIDORS forward (16 solves per frame), 20/30/40 dB, seeds 1:20,
%   schedule true and MAP-estimated (shared by every method).
% Methods: naive, pc, ftc (FFT correction with the per-measurement delays of the schedule in use),
%   tprior (temporal prior, Adler 2007 data form), kt_single, kt (joint), str, strh, hr.
% Primary reference: analytic phantom truth on the c2c2 centroids (normalised coordinates).
% Secondary reference (conditional): simultaneous 100 fps, 10 s, same phantom/forward/SNR definition,
%   independent noise (seed + 100000), each component at its own unaliased bin, same solver;
%   N/A for a target when an unmodelled line of the noise-free 100 fps record lies within 2 bins.
% Writes, in runs/ (prefix G1_B_ or G1_B_smoke_): rows, cells (paired differences, bootstrap 2000 seed 0,
%   rank reversal truth vs reference), support (support, group IDs, within/between-group orthogonality
%   violations, DC/Nyquist, off-grid), truth (registration sensitivity, truth overlap), lines (spectral
%   lines of the noise-free records), ledger (warnings, non-finite outputs), snapshot. No figures.
% SMOKE_B = true: S1, 30 dB, seed 1 for the geometries in RUN_B; technical check only (sizes, timing).
% Approximate run time: forward 20-30 min, reconstruction 1-2 h.
%
% Author: Hoang Nhut Huynh

cd(fileparts(mfilename('fullpath')));
kt_addpaths;
if ~exist('RUN_B', 'var'), RUN_B = {'Bm', 'Bs', 'Be'}; end
if ~exist('SMOKE_B', 'var'), SMOKE_B = false; end
assert(~isempty(RUN_B) && all(ismember(RUN_B, {'Bm', 'Bs', 'Be'})), 'run_G1_B: RUN_B must be a subset of Bm Bs Be');
if ~exist('runs', 'dir'), mkdir('runs'); end
gate = {'G1_gate_A0.csv', 'e17a9a9d07e251952f12bc67f5ee4d1ebac1a11df37feb846242cea86acd3e98', {'PASS', 'PASS_OP_RHS_HIGHCOND', 'FAIL_AS_EXPECTED', 'REPORT'};
        'G1_gate_T.csv',  '66341f7c6e0fc0619255d18754d4fb54aaf6d73c98069fb55b4a6a75bd9759ad', {'PASS', 'INFEASIBLE'}};
for i = 1:2
    f = fopen(fullfile('runs', gate{i, 1})); b = fread(f, inf, '*uint8'); fclose(f);
    assert(strcmp(kt_hash(b), gate{i, 2}), 'run_G1_B: runs/%s is not the reviewed gate file', gate{i, 1});
    t = readtable(fullfile('runs', gate{i, 1}), 'Delimiter', ',', 'VariableNamingRule', 'preserve');
    assert(all(ismember(cellstr(t.status), gate{i, 3})), 'run_G1_B: runs/%s has a failed gate row', gate{i, 1});
end

base = kt_config();
base.save_figs = false; base.save_mat = false;
base.sim.forward = 'nonlinear';
base.rec.methods = {'naive', 'yerworth', 'kt_single', 'kt'};
base.rec.try_eidors_ftc = false;
base.rec.timing_method = 'map';
kt_init_eidors(base);

pref = 'G1_B_'; if SMOKE_B, pref = 'G1_B_smoke_'; end
snap = fullfile('runs', [pref 'snapshot_' datestr(now, 'yyyymmdd_HHMMSS')]);
mkdir(snap);
files = [dir('core/*.m'); dir('exp/*.m'); dir('eidors/*.m'); dir('*.m')];
for i = 1:numel(files), copyfile(fullfile(files(i).folder, files(i).name), snap); end
diary(fullfile(snap, 'console.txt'));
v = ver; fprintf('%s %s\n', v(strcmp({v.Name}, 'MATLAB')).Name, version);
try, fprintf('EIDORS %s\n', eidors_obj('eidors_version')); catch, fprintf('EIDORS version: not reported\n'); end
fprintf('threads %d, %s, RUN_B = %s, SMOKE_B = %d\n', maxNumCompThreads, computer, strjoin(RUN_B, ' '), SMOKE_B);
for i = 1:numel(files)
    f = fopen(fullfile(files(i).folder, files(i).name)); b = fread(f, inf, '*uint8'); fclose(f);
    fprintf('sha256 %s %s\n', kt_hash(b), files(i).name);
end
ok0 = kt_test_g0();
rng(3); stim4 = repelem((1:16)', 4); k4 = repmat((1:4)', 16, 1);
[~, okA0] = kt_test_g1A0(randn(64, 10), stim4, k4, 'random');
okA = kt_test_g1A();
if ~(ok0 && okA0 && okA), diary off; error('run_G1_B: preflight failed, see %s', snap); end

GEO = struct('name', {'Bm', 'Bs', 'Be'}, 'fwd_shape', {'circle', 'pig_23kg', 'circle'}, 'rot', {0, 0, 11.25});
GEO = GEO(ismember({GEO.name}, RUN_B));
SIG = struct('name', {'S1', 'S2', 'S3'}, 'f0', {10, 11, 14});
TGT = struct('S1', {{'hfov_h3'}}, 'S2', {{'hfov_f0', 'hfov_h3'}}, 'S3', {{'cardiac', 'hfov_h3'}});
PAIR = struct('S1', {{}}, 'S2', {{'hfov_f0', 'hfov_h3'}}, 'S3', {{'cardiac', 'hfov_h3'}});
SNR = [20 30 40]; SEEDS = 1:20; TIM = {'true', 'estimate'};
if SMOKE_B, SIG = SIG(1); SNR = 30; SEEDS = 1; end
EST = {'naive', 'pc', 'ftc', 'tprior', 'kt_single', 'kt', 'str', 'strh', 'hr'};
fs = base.acq.fs; F = round(base.sim.duration*fs); fR = 100; FR = round(base.sim.duration*fR);
whann = 0.5 - 0.5*cos(2*pi*((0:F-1).' + 0.5)/F);

op = @(n) fopen(fullfile('runs', [pref n '.csv']), 'w');
fid = op('rows');    fprintf(fid, 'geometry,signal,snr_db,timing,seed,component,estimator,metric,value\n');
fsup = op('support'); fprintf(fsup, 'geometry,signal,timing,support,groups,within_group,between_group_hann,between_group_rect,dc_nyquist,off_grid\n');
ftru = op('truth');   fprintf(ftru, 'geometry,signal,item,component,value,note\n');
flin = op('lines');   fprintf(flin, 'geometry,signal,record,freq_hz,power_rel_floor,modelled,near_component\n');
fled = op('ledger');  fprintf(fled, 'geometry,signal,snr_db,timing,seed,kind,source,detail\n');
ACC = zeros(0, 11);   % geo, sig, snr, timing, seed, comp, est, rho_true, relerr_true, rho_ref, relerr_ref
REFNA = false(numel(GEO), numel(SIG), 8);
NAMES = {};
t_all = tic;
for gi = 1:numel(GEO)
    G = GEO(gi);
    cfg = base; cfg.model.fwd_shape = G.fwd_shape; cfg.model.inv_elec_rot_deg = G.rot;
    clear kt_simulate                      % its forward cache is keyed on phantom and schedule, not geometry
    Mdl = kt_build_models(cfg, true); I = Mdl.inv; M = size(I.J, 1); N = size(I.J, 2);
    if ~strcmp(G.fwd_shape, 'circle'), fprintf(ftru, '%s,all,star_shaped_rays,all,%d,rays crossing the outline exactly once (of 3600)\n', G.name, star_check(G.fwd_shape)); end
    for si = 1:numel(SIG)
        S0 = SIG(si); cfg.sim.f0 = S0.f0;
        P_true = struct('n_stim', I.n_stim, 'mode', cfg.acq.timing, 'duty', cfg.acq.duty, 'shift', cfg.acq.shift, 'dir', cfg.acq.dir);
        tau_true = kt_timing_model(Mdl.fwd.stim_idx, Mdl.fwd.k_idx, fs, P_true);
        cR = cfg; cR.acq.fs = fR;
        [nu_all, ~, names_all, an] = kt_phantom(cfg, I.cent, I.R);
        nu = nu_all(an); names = names_all(an); NAMES{si} = names;
        % truth registration sensitivity and truth overlap (addendum 1 sec. 2.2-2.3)
        truth_rows(ftru, G.name, S0.name, cfg, I, names_all, an, G.rot, PAIR.(S0.name));
        % noise-free records (cached by kt_simulate; the noisy runs reuse them) and spectral lines
        c0 = cfg; c0.sim.snr_db = 300; c0.seed = 1; cR0 = cR; cR0.sim.snr_db = 300; cR0.seed = 1;
        t0 = tic;
        dv0 = kt_simulate(c0, Mdl, tau_true);
        dvR0 = kt_simulate(cR0, Mdl, zeros(M, 1));
        fprintf('%s %s: nonlinear forward %.1f min (M %d, N %d, F %d, F_ref %d)\n', G.name, S0.name, toc(t0)/60, M, N, size(dv0, 2), size(dvR0, 2));
        spec_lines(flin, G.name, S0.name, '44fps', dv0, fs, nu_all, names, nu);
        nearR = spec_lines(flin, G.name, S0.name, '100fps_ref', dvR0, fR, nu_all, names, nu);
        REFNA(gi, si, 1:numel(nu)) = nearR;
        optR = struct('window', 'hann', 'tol', 2*fR/FR, 'l_max', 2);
        for snr = SNR
            for ti = 1:2
                for seed = SEEDS
                    cfg.sim.snr_db = snr; cfg.rec.timing_source = TIM{ti}; cfg.seed = seed;
                    pre = sprintf('%s,%s,%g,%s,%d', G.name, S0.name, snr, TIM{ti}, seed);
                    lastwarn('');
                    out = kt_sim_core(cfg, Mdl);
                    A = out.A; C = A.C; valid = [C.valid]; tau = out.tau; rec = out.rec; dv = out.dv; Xt = out.Xt;
                    nC = numel(nu);
                    opt = struct('window', cfg.rec.window, 'tol', 2*fs/F, 'l_max', cfg.rec.l_max);
                    % secondary reference: simultaneous 100 fps, independent noise
                    cR.sim.snr_db = snr; cR.seed = seed + 100000;
                    dvR = kt_simulate(cR, Mdl, zeros(M, 1));
                    CRa = kt_alias_map(nu_all, fR, optR.tol);
                    wR = kt_noise_floor(dvR, fR, [CRa.bin], 'hann', 4*fR/FR);
                    recR = kt_recon_matrix(I.J, wR, cfg.rec.prior, cfg.rec.alpha);
                    XR = kt_analyze(dvR, fR, nu, zeros(M, 1), recR, {'naive'}, optR).X.naive;
                    % methods
                    X = struct('naive', A.X.naive, 'pc', A.X.yerworth, 'kt_single', A.X.kt_single, 'kt', A.X.kt);
                    X.ftc = kt_analyze(kt_ftc_fft(dv, tau*fs), fs, nu, zeros(M, 1), rec, {'naive'}, opt).X.naive;
                    X.tprior = kt_time_prior(rec, dv, fs, [C.bin], cfg.rec.window, 2, 0.8);
                    [Xs, os] = kt_str_solve(I.J, rec.w, rec.RtR, F/2*rec.lam2, dv, fs, tau, nu(valid), ones(F, 1));
                    Xh = kt_str_solve(I.J, rec.w, rec.RtR, sum(whann)/2*rec.lam2, dv, fs, tau, nu(valid), whann);
                    X.str = nan(N, nC); X.str(:, valid) = Xs;
                    X.strh = nan(N, nC); X.strh(:, valid) = Xh;
                    X.hr = nan(N, nC); X.hr(:, valid) = kt_hr_solve(rec, os);
                    [msg, id] = lastwarn;
                    if ~isempty(msg), fprintf(fled, '%s,warning,%s,"%s"\n', pre, id, regexprep(strrep(msg, '"', ''''), '\s+', ' ')); end
                    for r = 1:size(out.rows, 1)
                        if strcmp(out.rows{r, 3}, 'timing')
                            fprintf(fid, '%s,timing,%s,%s,%.17g\n', pre, out.rows{r, 4}, out.rows{r, 5}, out.rows{r, 6});
                        end
                    end
                    for k = 1:numel(EST)
                        if any(~isfinite(X.(EST{k})(:, valid)), 'all'), fprintf(fled, '%s,non_finite,%s,\n', pre, EST{k}); end
                    end
                    for c = find(valid)
                        pn = {};
                        if ismember(names{c}, PAIR.(S0.name)), pn = setdiff(PAIR.(S0.name), names(c)); end
                        for k = 1:numel(EST)
                            x = X.(EST{k})(:, c);
                            mv = metrics(x, Xt, c, XR(:, c), I, names, pn);
                            for q = 1:size(mv, 1)
                                fprintf(fid, '%s,%s,%s,%s,%.17g\n', pre, names{c}, EST{k}, mv{q, 1}, mv{q, 2});
                            end
                            g = @(n) mv{strcmp(mv(:, 1), n), 2};
                            ACC(end+1, :) = [gi, si, snr, ti, seed, c, k, g('rho_true'), g('relerr_true'), g('rho_ref'), g('relerr_ref')]; %#ok<SAGROW>
                        end
                    end
                    if seed == SEEDS(1) && snr == SNR(1)
                        fprintf(fsup, '%s\n', support_line(G.name, S0.name, TIM{ti}, C, valid, names, nu, fs, F));
                    end
                end
                fprintf('%s %s %d dB %s: done, %.1f min elapsed\n', G.name, S0.name, snr, TIM{ti}, toc(t_all)/60);
            end
        end
    end
end
fclose(fid); fclose(fsup); fclose(ftru); fclose(flin); fclose(fled);

% --- paired differences (KT - comparator), bootstrap, best baseline and rank reversal truth vs reference
rng(0); IDX = randi(numel(SEEDS), numel(SEEDS), 2000);
fc = op('cells');
fprintf(fc, ['geometry,signal,snr_db,timing,target,comparator,med_drho_true,lo95,hi95,med_drelerr_true,lo95_e,hi95_e,' ...
             'mean_rho_true_kt,mean_rho_true_comp,mean_rho_ref_kt,mean_rho_ref_comp,ref_status,rank_reversal,best_baseline_truth,best_baseline_ref\n']);
ik = find(strcmp(EST, 'kt')); base_ids = setdiff(1:numel(EST), ik);
for gi = 1:numel(GEO)
    for si = 1:numel(SIG)
        for snr = SNR
            for ti = 1:2
                for tg = TGT.(SIG(si).name)
                    c = find(strcmp(NAMES{si}, tg{1}));
                    sel = ACC(:, 1) == gi & ACC(:, 2) == si & ACC(:, 3) == snr & ACC(:, 4) == ti & ACC(:, 6) == c;
                    V = nan(numel(SEEDS), numel(EST), 4);
                    for s = 1:numel(SEEDS)
                        for k = 1:numel(EST)
                            a = ACC(sel & ACC(:, 5) == SEEDS(s) & ACC(:, 7) == k, 8:11);
                            if size(a, 1) == 1, V(s, k, :) = a; end
                        end
                    end
                    mt = squeeze(mean(V(:, :, 1), 1)); mr = squeeze(mean(V(:, :, 3), 1));
                    [~, bt] = max(mt(base_ids)); [~, br] = max(mr(base_ids));
                    refna = REFNA(gi, si, c);
                    for k = base_ids
                        d = V(:, ik, 1) - V(:, k, 1); e = V(:, ik, 2) - V(:, k, 2);
                        [lo, hi] = ci(d, IDX); [loe, hie] = ci(e, IDX);
                        st = pf(refna, 'NA_contaminated', 'conditional');
                        rv = 'NA';
                        if ~refna, rv = pf(sign(mt(ik) - mt(k)) ~= sign(mr(ik) - mr(k)), 'reversed', 'same'); end
                        fprintf(fc, '%s,%s,%g,%s,%s,%s,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%s,%s,%s,%s\n', ...
                            GEO(gi).name, SIG(si).name, snr, TIM{ti}, tg{1}, EST{k}, median(d), lo, hi, median(e), loe, hie, ...
                            mt(ik), mt(k), mr(ik), mr(k), st, rv, EST{base_ids(bt)}, pf(refna, 'NA', EST{base_ids(br)}));
                    end
                end
            end
        end
    end
end
fclose(fc);
for f = {'rows', 'cells', 'support', 'truth', 'lines', 'ledger'}
    h = fopen(fullfile('runs', [pref f{1} '.csv'])); b = fread(h, inf, '*uint8'); fclose(h);
    fprintf('sha256 %s %s%s.csv\n', kt_hash(b), pref, f{1});
end
fprintf('run_G1_B: %.1f min\n', toc(t_all)/60);
diary off;

function mv = metrics(x, Xt, c, xr, I, names, pn)
% invariant (manuscript) and phase-sensitive metrics against the truth, ROI halves, reference,
% cross-talk and mixing coefficients on span{truth_c, truth_partner}
a = I.area; xt = Xt(:, c);
st = kt_compare(x, xt, a);
ip = sum(a .* conj(x) .* xt);
n1 = sqrt(sum(a .* abs(x).^2)); n2 = sqrt(sum(a .* abs(xt).^2));
ph = angle(conj(ip))*180/pi; if n1/n2 < 1e-6, ph = NaN; end
L = I.cent(:, 1) < 0; R = ~L;
sl = kt_compare(x(L), xt(L), a(L)); sr = kt_compare(x(R), xt(R), a(R));
sref = kt_compare(x, xr, a);
mv = {'rho_true', st.rho; 'relerr_true', st.relerr; 'amp_true', st.amp; ...
      'rho_true_signed', real(ip)/(n1*n2); 'rho_true_noconj', abs(ip)/(n1*n2); 'phase_err_deg', ph; ...
      'rho_true_left', sl.rho; 'rho_true_right', sr.rho; 'rho_ref', sref.rho; 'relerr_ref', sref.relerr};
if ~isempty(pn)
    xp = Xt(:, strcmp(names, pn{1}));
    ct = kt_compare(x, xp, a);
    B = [xt, xp]; Gm = B' * (a .* B); cf = Gm \ (B' * (a .* x));
    mv = [mv; {'crosstalk_rho', ct.rho; 'mix_coef_own', abs(cf(1)); 'mix_coef_partner', abs(cf(2)); 'mix_gram_cond', cond(Gm)}];
end
end

function truth_rows(fid, geo, sig, cfg, I, names_all, an, rot, pairn)
% centroid truth vs 7-point quadrature (degree 3: centroid 27/60, edge midpoints 8/60, vertices 3/60)
nd = I.nodes; el = I.elems;
P = {nd(el(:, 1), :), nd(el(:, 2), :), nd(el(:, 3), :)};
pts = {(P{1} + P{2} + P{3})/3, (P{1} + P{2})/2, (P{2} + P{3})/2, (P{3} + P{1})/2, P{1}, P{2}, P{3}};
wq = [27 8 8 8 3 3 3]/60;
[~, Xc] = kt_phantom(cfg, pts{1}, I.R);
Xq = 0;
for q = 1:7, [~, Xp] = kt_phantom(cfg, pts{q}, I.R); Xq = Xq + wq(q)*Xp; end
for c = find(an)
    dif = abs(Xq(:, c) - Xc(:, c)) / max(abs(Xc(:, c)));
    cq = kt_compare(Xq(:, c), Xc(:, c), I.area);
    fprintf(fid, '%s,%s,quad_vs_centroid_n_elements,%s,%d,elements where the 7-point truth differs (rel > 1e-12)\n', geo, sig, names_all{c}, nnz(dif > 1e-12));
    fprintf(fid, '%s,%s,quad_vs_centroid_max_rel,%s,%.17g,max over elements of |quad - centroid| / max|truth|\n', geo, sig, names_all{c}, max(dif));
    fprintf(fid, '%s,%s,quad_vs_centroid_rho,%s,%.17g,\n', geo, sig, names_all{c}, cq.rho);
    if rot ~= 0     % rotated-truth diagnostic: phantom rotated with the electrodes
        r = -rot*pi/180; Rm = [cos(r) sin(r); -sin(r) cos(r)];
        [~, Xr] = kt_phantom(cfg, I.cent * Rm, I.R);
        cr = kt_compare(Xr(:, c), Xc(:, c), I.area);
        fprintf(fid, '%s,%s,rotated_truth_rho,%s,%.17g,truth rotated +%g deg vs unrotated truth\n', geo, sig, names_all{c}, cr.rho, rot);
    end
end
if numel(pairn) == 2
    c1 = strcmp(names_all, pairn{1}); c2 = strcmp(names_all, pairn{2});
    ct = kt_compare(Xc(:, c1), Xc(:, c2), I.area);
    fprintf(fid, '%s,%s,truth_overlap_rho,%s+%s,%.17g,rho between the two colliding truths\n', geo, sig, pairn{1}, pairn{2}, ct.rho);
end
end

function near = spec_lines(fid, geo, sig, recname, dv, fs, nu_all, names, nu)
% lines of a noise-free record above 100 x the 40 dB noise floor of a Hann bin (20 dB), unmodelled
% when no phantom frequency folds within 2 bins; near(c) = an unmodelled line within 2 bins of nu(c)
F = size(dv, 2); df = fs/F; n = (0:F-1).';
w = 0.5 - 0.5*cos(2*pi*(n + 0.5)/F);
y = dv - mean(dv, 2);
sd = sqrt(mean(dv(:).^2)) / 10^(40/20);
floor0 = 4*sd^2*sum(w.^2)/sum(w)^2;
k = 1:floor(F/2) - 1;
Y = 2 * (y .* w.') * exp(-1i*2*pi*n*k/F) / sum(w);
P = mean(abs(Y).^2, 1);
fold = @(f) abs(mod(f + fs/2, fs) - fs/2);
pk = find(P > 100*floor0 & P >= [0 P(1:end-1)] & P >= [P(2:end) 0]);
near = false(1, numel(nu));
for j = pk
    f = k(j)*df;
    modl = any(abs(fold(nu_all) - f) <= 2*df);
    nc = find(abs(fold(nu) - f) <= 2*df);
    if ~modl, near(nc) = true; end
    fprintf(fid, '%s,%s,%s,%.6g,%.6g,%d,%s\n', geo, sig, recname, f, P(j)/floor0, modl, strjoin(names(nc), ' '));
end
end

function n = star_check(name)
% rays from the boundary centroid that cross the outline exactly once (star-shaped check)
S = shape_library('get', name);
B = S.boundary(:, 1:2); B = B - mean(B, 1);
B2 = circshift(B, -1); n = 0;
for th = (0:3599)*2*pi/3600
    d = [cos(th) sin(th)]; cnt = 0;
    for e = 1:size(B, 1)
        A = [d(:), -(B2(e, :) - B(e, :)).'];
        if abs(det(A)) < 1e-14, continue; end
        st = A \ B(e, :).';
        if st(1) > 0 && st(2) >= 0 && st(2) < 1, cnt = cnt + 1; end
    end
    n = n + (cnt == 1);
end
end

function s = support_line(geo, sig, tim, C, valid, names, nu, fs, F)
df = fs/F; iv = find(valid); b = [C.bin];
wg = {}; vh = {}; vr = {}; dn = {};
for i = iv
    if b(i) < 2*df || abs(b(i) - fs/2) < df, dn{end+1} = sprintf('%s:hann', names{i}); end %#ok<AGROW>
    for j = iv(iv > i)
        same = C(i).group == C(j).group;
        if same && abs(b(i) - b(j)) > 1e-9, wg{end+1} = sprintf('%s/%s:bins_differ_%.3gbin', names{i}, names{j}, abs(b(i) - b(j))/df); end %#ok<AGROW>
        if ~same && abs(b(i) - b(j)) < 2*df, vh{end+1} = sprintf('%s/%s', names{i}, names{j}); end %#ok<AGROW>
        if ~same && abs(b(i) - b(j)) < 1e-9, vr{end+1} = sprintf('%s/%s', names{i}, names{j}); end %#ok<AGROW>
    end
end
og = names(iv(abs(nu(iv)/df - round(nu(iv)/df)) > 1e-9));
sup = strjoin(arrayfun(@(i) sprintf('%s:%.6g(%.6g)', names{i}, nu(i), C(i).signed), iv, 'UniformOutput', false), ' ');
grp = strjoin(arrayfun(@(i) sprintf('%s:%d', names{i}, C(i).group), 1:numel(C), 'UniformOutput', false), ' ');
s = sprintf('%s,%s,%s,%s,%s,%s,%s,%s,%s,%s', geo, sig, tim, sup, grp, strjoin(wg, ' '), strjoin(vh, ' '), strjoin(vr, ' '), strjoin(dn, ' '), strjoin(og, ' '));
end

function [lo, hi] = ci(d, IDX)
bm = sort(median(d(IDX), 1));
lo = (bm(50) + bm(51))/2; hi = (bm(1950) + bm(1951))/2;     % 2.5 / 97.5 % of 2000
end

function s = pf(c, a, b)
if c, s = a; else, s = b; end
end
