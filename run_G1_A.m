% run_G1_A  G1-A: A1-A5, k-t against stacked timestamp regression (Reviewer 2, 2026-12-09).
% Protocol: manuscript/R2/G1/G1_protocol_lock.md, G1_protocol_addendum_1.md, G1_protocol_addendum_2.md
% (addendum 2 wins). Stops unless runs/G1_gate_A0.csv and G1_gate_T.csv are the reviewed gate files.
%   A1 S1 (f0 10 Hz, h3 aliased), A2 S2 (f0 11 Hz, exact collision h1/h3), A3 S3 (f0 14 Hz, h3 on the
%   cardiac line), A4 S2 with h3 moved by dbin in {+-0.25, +-0.5, +-1, +-2} bins (KT-WA at 0.5 and 1
%   bin, 30 dB); 3 SNR x 2 schedules (true, MAP estimate shared by all estimators) x seeds 1:20.
%   A5 runs inside A1-A3 (30 dB, seed 1, 1 warm-up + 5 timed repetitions).
%   Linear forward on the f2c2 Jacobian, reconstruction on c2c2 (addendum 2, sec. 3).
% Estimators: naive, pc (= 'yerworth', folded frequency), kt (joint within 2 bins), str (rect),
%   strh (Hann), hr (per-channel fit, then R), simref (simultaneous data, secondary reference),
%   ktwa (A4 diagnostic). Same W (kt_noise_floor), NOSER, alpha 0.03, support (valid analysed lines).
% Writes, in runs/: G1_A_rows.csv (every seed, component, estimator, metric), G1_A_cells.csv
%   (paired seed differences, bootstrap 2000 with seed 0, class per target and per cell),
%   G1_A_support.csv (support, orthogonality violations, off-grid lines), G1_A5_cost.csv,
%   G1_A_snapshot_<time>/ (code, sha256, console). Metrics only, no figures.
% Set RUN_A = {'A1'} etc. before calling to run a subset (RUN of other scripts is ignored). Approximate run time: 1-1.5 h.
%
% Author: Hoang Nhut Huynh

cd(fileparts(mfilename('fullpath')));
kt_addpaths;
if ~exist('RUN_A', 'var'), RUN_A = {'A1', 'A2', 'A3', 'A4'}; end
assert(~isempty(RUN_A) && all(ismember(RUN_A, {'A1', 'A2', 'A3', 'A4'})), 'run_G1_A: RUN_A must be a subset of A1 A2 A3 A4');
if ~exist('runs', 'dir'), mkdir('runs'); end

% --- the gate files reviewed on 2026-12-09 (addendum 2, sec. 1): stop otherwise
gate = {'G1_gate_A0.csv', 'e17a9a9d07e251952f12bc67f5ee4d1ebac1a11df37feb846242cea86acd3e98', {'PASS', 'PASS_OP_RHS_HIGHCOND', 'FAIL_AS_EXPECTED', 'REPORT'};
        'G1_gate_T.csv',  '66341f7c6e0fc0619255d18754d4fb54aaf6d73c98069fb55b4a6a75bd9759ad', {'PASS', 'INFEASIBLE'}};
for i = 1:2
    f = fopen(fullfile('runs', gate{i, 1})); b = fread(f, inf, '*uint8'); fclose(f);
    assert(strcmp(kt_hash(b), gate{i, 2}), 'run_G1_A: runs/%s is not the reviewed gate file', gate{i, 1});
    t = readtable(fullfile('runs', gate{i, 1}), 'Delimiter', ',', 'VariableNamingRule', 'preserve');
    assert(all(ismember(cellstr(t.status), gate{i, 3})), 'run_G1_A: runs/%s has a failed gate row', gate{i, 1});
end

base = kt_config();
base.save_figs = false; base.save_mat = false;
base.sim.forward = 'linear';
base.rec.methods = {'naive', 'yerworth', 'kt'};
base.rec.try_eidors_ftc = false;
base.rec.timing_method = 'map';
kt_init_eidors(base);

snap = fullfile('runs', ['G1_A_snapshot_' datestr(now, 'yyyymmdd_HHMMSS')]);
mkdir(snap);
files = [dir('core/*.m'); dir('exp/*.m'); dir('eidors/*.m'); dir('*.m')];
for i = 1:numel(files), copyfile(fullfile(files(i).folder, files(i).name), snap); end
diary(fullfile(snap, 'console.txt'));
v = ver; fprintf('%s %s\n', v(strcmp({v.Name}, 'MATLAB')).Name, version);
try, fprintf('EIDORS %s\n', eidors_obj('eidors_version')); catch, fprintf('EIDORS version: not reported\n'); end
fprintf('threads %d, %s, RUN = %s\n', maxNumCompThreads, computer, strjoin(RUN_A, ' '));
for i = 1:numel(files)
    f = fopen(fullfile(files(i).folder, files(i).name)); b = fread(f, inf, '*uint8'); fclose(f);
    fprintf('sha256 %s %s\n', kt_hash(b), files(i).name);
end
% --- preflight (addendum 2, sec. 8)
ok0 = kt_test_g0();
rng(3); stim4 = repelem((1:16)', 4); k4 = repmat((1:4)', 16, 1);
[~, okA0] = kt_test_g1A0(randn(64, 10), stim4, k4, 'random');
okA = kt_test_g1A();
if ~(ok0 && okA0 && okA), diary off; error('run_G1_A: preflight failed, see %s', snap); end

Mdl = kt_build_models(base, true);
I = Mdl.inv;
fs = base.acq.fs; F = round(base.sim.duration*fs); df = fs/F; N = size(I.J, 2);
whann = 0.5 - 0.5*cos(2*pi*((0:F-1).' + 0.5)/F);
EST = {'naive', 'pc', 'kt', 'str', 'strh', 'hr', 'simref', 'ktwa'};
TIM = {'true', 'estimate'};
SNR = [20 30 40];
SEEDS = 1:20;
TGT = struct('S1', {{'hfov_h3'}}, 'S2', {{'hfov_f0', 'hfov_h3'}}, 'S3', {{'cardiac', 'hfov_h3'}});
PAIR = struct('S1', {{}}, 'S2', {{'hfov_f0', 'hfov_h3'}}, 'S3', {{'cardiac', 'hfov_h3'}});
jobs = struct('exp', {}, 'sig', {}, 'f0', {}, 'dbin', {});
for e = RUN_A
    switch e{1}
        case 'A1', jobs(end+1) = struct('exp', 'A1', 'sig', 'S1', 'f0', 10, 'dbin', 0); %#ok<SAGROW>
        case 'A2', jobs(end+1) = struct('exp', 'A2', 'sig', 'S2', 'f0', 11, 'dbin', 0); %#ok<SAGROW>
        case 'A3', jobs(end+1) = struct('exp', 'A3', 'sig', 'S3', 'f0', 14, 'dbin', 0); %#ok<SAGROW>
        case 'A4'
            for db = [-2 -1 -0.5 -0.25 0.25 0.5 1 2]
                jobs(end+1) = struct('exp', 'A4', 'sig', 'S2', 'f0', 11, 'dbin', db); %#ok<SAGROW>
            end
    end
end

fid = fopen(fullfile('runs', 'G1_A_rows.csv'), 'w');
fprintf(fid, 'exp,signal,dbin,snr_db,timing,seed,component,estimator,metric,value\n');
fsup = fopen(fullfile('runs', 'G1_A_support.csv'), 'w');
fprintf(fsup, 'exp,signal,dbin,timing,support,groups,violations_hann,violations_rect,off_grid\n');
fcost = fopen(fullfile('runs', 'G1_A5_cost.csv'), 'w');
fprintf(fcost, 'exp,signal,timing,estimator,stage,median_s,bytes,threads,computer,note\n');
ACC = zeros(0, 8);       % job, snr, timing, seed, component, estimator, rho_true, relerr_true
NAMES = cell(1, numel(jobs));
t_all = tic;
for jb = 1:numel(jobs)
    J0 = jobs(jb);
    cfg = base; cfg.sim.f0 = J0.f0;
    if J0.dbin ~= 0
        ih = find(strcmp({cfg.sim.components.name}, 'hfov_h3'));
        cfg.sim.components(ih).harm = 0;
        cfg.sim.components(ih).nu = 3*J0.f0 + J0.dbin*df;
    end
    for snr = SNR
        for ti = 1:2
            for seed = SEEDS
                cfg.sim.snr_db = snr; cfg.rec.timing_source = TIM{ti}; cfg.seed = seed;
                out = kt_sim_core(cfg, Mdl);
                A = out.A; C = A.C; valid = [C.valid]; nu = out.nu; tau = out.tau; rec = out.rec;
                dv = out.dv; names = out.names; Xt = out.Xt; nC = numel(nu);
                NAMES{jb} = names;
                pre = sprintf('%s,%s,%g,%g,%s,%d', J0.exp, J0.sig, J0.dbin, snr, TIM{ti}, seed);
                X = struct('naive', A.X.naive, 'pc', A.X.yerworth, 'kt', A.X.kt, 'simref', A.X.simref);
                [Xs, os] = kt_str_solve(I.J, rec.w, rec.RtR, F/2*rec.lam2, dv, fs, tau, nu(valid), ones(F, 1));
                [Xh, oh] = kt_str_solve(I.J, rec.w, rec.RtR, sum(whann)/2*rec.lam2, dv, fs, tau, nu(valid), whann);
                X.str = nan(N, nC); X.str(:, valid) = Xs;
                X.strh = nan(N, nC); X.strh(:, valid) = Xh;
                X.hr = nan(N, nC); X.hr(:, valid) = kt_hr_solve(rec, os);
                X.ktwa = nan(N, nC);
                if strcmp(J0.exp, 'A4') && any(abs(J0.dbin) == [0.5 1]) && snr == 30
                    ih = find(strcmp(names, 'hfov_h3'));
                    ig = find([C.group] == C(ih).group & valid);
                    X.ktwa(:, ig) = kt_wa_solve(rec, dv, fs, nu(ig), tau, [C(ig).bin], 'hann');
                end
                % timing rows of kt_sim_core (estimate only)
                for r = 1:size(out.rows, 1)
                    if strcmp(out.rows{r, 3}, 'timing')
                        fprintf(fid, '%s,timing,%s,%s,%.17g\n', pre, out.rows{r, 4}, out.rows{r, 5}, out.rows{r, 6});
                    end
                end
                % image metrics
                for c = find(valid)
                    pn = setdiff(PAIR.(J0.sig), names(c));
                    if ~ismember(names{c}, PAIR.(J0.sig)), pn = {}; end
                    for k = 1:numel(EST)
                        x = X.(EST{k})(:, c);
                        if all(isnan(x)), continue; end
                        st = kt_compare(x, Xt(:, c), I.area);
                        [rn, en, ph] = noconj(x, Xt(:, c), I.area);
                        sr = kt_compare(x, X.simref(:, c), I.area);
                        mv = {'rho_true', st.rho; 'relerr_true', st.relerr; 'amp_true', st.amp; ...
                              'rho_true_noconj', rn; 'relerr_true_noconj', en; 'phase_err_deg', ph; ...
                              'rho_ref', sr.rho; 'relerr_ref', sr.relerr};
                        if ~isempty(pn)
                            ct = kt_compare(x, Xt(:, strcmp(names, pn{1})), I.area);
                            mv(end+1, :) = {'crosstalk_rho', ct.rho}; %#ok<SAGROW>
                        end
                        for q = 1:size(mv, 1)
                            fprintf(fid, '%s,%s,%s,%s,%.17g\n', pre, names{c}, EST{k}, mv{q, 1}, mv{q, 2});
                        end
                        ACC(end+1, :) = [jb, snr, ti, seed, c, k, st.rho, st.relerr]; %#ok<SAGROW>
                    end
                end
                % raw-sample residual of every estimator with all its components
                for k = [2 3 4 5 6]
                    nus = [C(valid).signed];
                    if k == 2, nus = [C(valid).bin]; end
                    rr = kt_td_residual(dv, fs, nus, tau, I.J, X.(EST{k})(:, valid), rec.w);
                    fprintf(fid, '%s,all,%s,resid_td_fixed,%.17g\n', pre, EST{k}, rr.fixed);
                end
                % stacked operator of each collision group (weighted): ranks and principal angles
                for g = unique([C(valid).group])
                    ig = find([C.group] == g & valid);
                    if numel(ig) < 2, continue; end
                    Q = cell(1, numel(ig)); B = [];
                    for l = 1:numel(ig)
                        Bl = sqrt(rec.w) .* exp(1i*2*pi*C(ig(l)).signed*tau) .* I.J;
                        Q{l} = orth(Bl); B = [B, Bl]; %#ok<AGROW>
                    end
                    cs = svd(Q{1}'*Q{2});
                    gname = strjoin(names(ig), '+');
                    fprintf(fid, '%s,%s,kt,rank_stack,%d\n%s,%s,kt,rank_single,%d\n', pre, gname, rank(B), pre, gname, size(Q{1}, 2));
                    fprintf(fid, '%s,%s,kt,cos_max,%.17g\n%s,%s,kt,n_cos_gt_0p99,%d\n', pre, gname, max(cs), pre, gname, sum(cs > 0.99));
                end
                if seed == 1 && snr == 30
                    fprintf(fsup, '%s\n', support_line(J0, TIM{ti}, C, valid, names, nu, fs, F));
                    if J0.dbin == 0, cost(fcost, J0, TIM{ti}, rec, dv, fs, tau, C, valid, nu, whann, I, F, base.rec.alpha); end
                end
            end
            fprintf('%s %s dbin %+g %d dB %s: done, %.1f min elapsed\n', J0.exp, J0.sig, J0.dbin, snr, TIM{ti}, toc(t_all)/60);
        end
    end
end
fclose(fid); fclose(fsup); fclose(fcost);

% --- paired seed differences, bootstrap (addendum 1 sec. 1.3, addendum 2 sec. 3)
rng(0); IDX = randi(numel(SEEDS), numel(SEEDS), 2000);
PAIRS = {'kt', 'str'; 'kt', 'strh'; 'strh', 'str'};
MARG = [0.01 0.02];
fc = fopen(fullfile('runs', 'G1_A_cells.csv'), 'w');
fprintf(fc, 'exp,signal,dbin,snr_db,timing,pair,target,metric,median_diff,lo95,hi95,margin,class\n');
nmet = zeros(1, size(PAIRS, 1)); ncell = 0;
for jb = 1:numel(jobs)
    J0 = jobs(jb);
    for snr = SNR
        for ti = 1:2
            if J0.dbin == 0, ncell = ncell + 1; end
            for p = 1:size(PAIRS, 1)
                cls = {};
                pre = sprintf('%s,%s,%g,%g,%s,%s-%s', J0.exp, J0.sig, J0.dbin, snr, TIM{ti}, PAIRS{p, 1}, PAIRS{p, 2});
                for tg = TGT.(J0.sig)
                    c = find(strcmp(NAMES{jb}, tg{1}));
                    for mtr = 1:2
                        d = nan(numel(SEEDS), 1);
                        for s = 1:numel(SEEDS)
                            a = ACC(ACC(:, 1) == jb & ACC(:, 2) == snr & ACC(:, 3) == ti & ACC(:, 4) == SEEDS(s) & ACC(:, 5) == c, :);
                            v1 = a(a(:, 6) == find(strcmp(EST, PAIRS{p, 1})), 6 + mtr);
                            v2 = a(a(:, 6) == find(strcmp(EST, PAIRS{p, 2})), 6 + mtr);
                            if numel(v1) == 1 && numel(v2) == 1, d(s) = v1 - v2; end
                        end
                        bm = sort(median(d(IDX), 1));
                        lo = (bm(50) + bm(51))/2; hi = (bm(1950) + bm(1951))/2;     % 2.5 / 97.5 % of 2000
                        m = MARG(mtr);
                        if any(~isfinite(d)), k = 'solver_failure';
                        elseif lo >= -m && hi <= m, k = 'met';
                        elseif lo > m || hi < -m, k = 'difference';
                        else, k = 'inconclusive'; end
                        cls{end+1} = k; %#ok<SAGROW>
                        fprintf(fc, '%s,%s,%s,%.17g,%.17g,%.17g,%g,%s\n', pre, tg{1}, pf(mtr == 1, 'rho_true', 'relerr_true'), median(d), lo, hi, m, k);
                    end
                end
                if any(strcmp(cls, 'solver_failure')), k = 'not_met_solver_failure';
                elseif all(strcmp(cls, 'met')), k = 'met';
                elseif any(strcmp(cls, 'difference')), k = 'difference';
                else, k = 'inconclusive'; end
                fprintf(fc, '%s,ALL,cell,NaN,NaN,NaN,NaN,%s\n', pre, k);
                if J0.dbin == 0 && strcmp(k, 'met'), nmet(p) = nmet(p) + 1; end
            end
        end
    end
end
fclose(fc);
for p = 1:size(PAIRS, 1)
    fprintf('%s - %s met the specified margins in %d/%d tested cells (A1-A3 run here)\n', PAIRS{p, 1}, PAIRS{p, 2}, nmet(p), ncell);
end
for f = {'G1_A_rows.csv', 'G1_A_cells.csv', 'G1_A_support.csv', 'G1_A5_cost.csv'}
    h = fopen(fullfile('runs', f{1})); b = fread(h, inf, '*uint8'); fclose(h);
    fprintf('sha256 %s %s\n', kt_hash(b), f{1});
end
fprintf('run_G1_A: %.1f min\n', toc(t_all)/60);
diary off;

function [rho, e, ph] = noconj(x, xt, a)
% phase-invariant, no conjugation; ph = phase of x relative to the truth (deg), NaN below 1e-6
ip = sum(a .* conj(x) .* xt);
n1 = sqrt(sum(a .* abs(x).^2)); n2 = sqrt(sum(a .* abs(xt).^2));
rho = abs(ip)/(n1*n2);
e = sqrt(max(n1^2 + n2^2 - 2*abs(ip), 0))/n2;
ph = angle(conj(ip))*180/pi;
if n1/n2 < 1e-6, ph = NaN; end
end

function s = support_line(J0, tim, C, valid, names, nu, fs, F)
% support, k-t groups, pairs that break the orthogonality conditions (addendum 1 sec. 1.1, erratum A1-E1)
df = fs/F; iv = find(valid); b = [C.bin];
vh = {}; vr = {};
for i = iv
    if b(i) < 2*df, vh{end+1} = sprintf('%s<2bin_DC', names{i}); end %#ok<AGROW>
    if abs(b(i) - fs/2) < df, vh{end+1} = sprintf('%s<1bin_Nyq', names{i}); end %#ok<AGROW>
    for j = iv(iv > i)
        if C(i).group ~= C(j).group && abs(b(i) - b(j)) < 2*df, vh{end+1} = sprintf('%s/%s_diff', names{i}, names{j}); end %#ok<AGROW>
        if abs(b(i) - b(j)) < 1e-9 && C(i).group ~= C(j).group, vr{end+1} = sprintf('%s/%s_same', names{i}, names{j}); end %#ok<AGROW>
    end
end
og = names(iv(abs(nu(iv)/df - round(nu(iv)/df)) > 1e-9));
sup = strjoin(arrayfun(@(i) sprintf('%s:%.6g(%.6g)', names{i}, nu(i), C(i).signed), iv, 'UniformOutput', false), ' ');
grp = strjoin(arrayfun(@(i) sprintf('%s:%d', names{i}, C(i).group), iv, 'UniformOutput', false), ' ');
s = sprintf('%s,%s,%g,%s,%s,%s,%s,%s,%s', J0.exp, J0.sig, J0.dbin, tim, sup, grp, strjoin(vh, ' '), strjoin(vr, ' '), strjoin(og, ' '));
end

function cost(fc, J0, tim, rec, dv, fs, tau, C, valid, nu, whann, I, F, alpha)
% A5: 1 warm-up + 5 timed repetitions, median; bytes of the largest matrix each estimator forms
iv = find(valid); M = size(I.J, 1); N = size(I.J, 2); K = numel(iv);
t = zeros(6, 8);
for r = 1:6
    t0 = tic; rk = kt_recon_matrix(I.J, rec.w, 'noser', alpha); t(r, 1) = toc(t0);
    t0 = tic; Y = kt_spectrum(dv, fs, [C(iv).bin], 'hann'); t(r, 2) = toc(t0);
    t0 = tic;
    for g = unique([C(iv).group])
        ig = iv([C(iv).group] == g);
        kt_solve(rk, Y(:, find(iv == ig(1), 1)), tau, [C(ig).signed]);
    end
    t(r, 3) = toc(t0);
    [~, os] = kt_str_solve(I.J, rec.w, rec.RtR, F/2*rec.lam2, dv, fs, tau, nu(iv), ones(F, 1));
    t(r, 4) = os.t_build; t(r, 5) = os.t_solve;
    [~, oh] = kt_str_solve(I.J, rec.w, rec.RtR, sum(whann)/2*rec.lam2, dv, fs, tau, nu(iv), whann);
    t(r, 6) = oh.t_build; t(r, 7) = oh.t_solve;
    t0 = tic; kt_hr_solve(rec, os); t(r, 8) = toc(t0);
end
md = median(t(2:end, :), 1);
gmax = max(arrayfun(@(g) nnz([C(iv).group] == g), unique([C(iv).group])));
bKT = max(8*N*M, 16*(gmax*N)^2*(gmax > 1));
bSTR = 8*(2*K*N)^2;
rows = {'kt', 'factor', md(1), 8*N*M, 'kt_recon_matrix (R and normal matrix)';
        'kt', 'transform', md(2), 16*M*K, 'kt_spectrum';
        'kt', 'solve', md(3), bKT, 'kt_solve per group (joint LN x LN when a group has >1 line)';
        'str', 'build', md(4), bSTR, 'normal matrix accumulated per block';
        'str', 'solve', md(5), bSTR, 'dense solve';
        'strh', 'build', md(6), bSTR, 'normal matrix accumulated per block';
        'strh', 'solve', md(7), bSTR, 'dense solve';
        'hr', 'solve', md(8), 8*N*M + 8*M*(2*K)^2, 'per-channel pinv + R; channel Gram shared with the str build'};
for r = 1:size(rows, 1)
    fprintf(fc, '%s,%s,%s,%s,%s,%.6g,%.0f,%d,%s,%s\n', J0.exp, J0.sig, tim, rows{r, 1}, rows{r, 2}, rows{r, 3}, ...
        rows{r, 4}, maxNumCompThreads, computer, rows{r, 5});
end
end

function s = pf(c, a, b)
if c, s = a; else, s = b; end
end
