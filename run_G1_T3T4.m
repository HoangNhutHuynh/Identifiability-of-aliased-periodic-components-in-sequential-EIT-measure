% run_G1_T3T4  G1-T: T3 (two families, common schedule) and T4 (independent constraints).
% Protocol: G1_protocol_addendum_1.md sec. 3.3-3.4, G1_protocol_addendum_2.md sec. 5 (T3c |ell| <= 3),
% G1_protocol_addendum_4.md (execution details, locked before the run).
% T3: family 1 = 10 Hz with h1-h3; family 2 = one line: T3a 2.0 Hz (unaliased), T3b 31.7 Hz (aliased),
%   T3c 15 Hz (positive control: q1 = 2, q2 = 3 give one common transform). f_r 44 fps, true schedule
%   per_stim delta 0.9 c 0 d +1; family-2 amplitude -20/-10/0 dB of the family-1 fundamental; 30 dB;
%   seeds 1:20; linear forward on the f2c2 Jacobian, reconstruction on c2c2; NOSER, alpha 0.03, Hann,
%   W from kt_noise_floor; no drift line. Candidates: signed alias order ell in -2..2 for each family
%   (T3c: -3..3 for both). Hypothesis (ell1, ell2) = fundamental and line at bin + ell*f_r, harmonics h*nu0'.
%   (i)  objective at the fixed transformed schedule of each family-1 branch (no refit), best ell2;
%   (ii) objective after refitting one common equal-slot schedule on the grid (d, c, duty 0:0.01:1.5;
%        duty <= 1 is the physical bound), per hypothesis;
%   (iii) objective differences and feasibility. No selection threshold.
% T4: which information removes which branch: duty bound, known direction, known family-2 frequency
%   (reference), known schedule; on the T3 hypotheses (per seed) and on the T1/T2 combinations
%   (runs/G1_gate_T.csv). Removing a branch is not a proof of uniqueness.
% Writes, in runs/: G1_T3_hyp.csv, G1_T3_fixed.csv, G1_T4_summary.csv, G1_T4_T12_constraints.csv,
%   G1_T3T4_snapshot_<time>/ (code, sha256, console). No figures. Approximate run time: 10-20 min.
%
% Author: Hoang Nhut Huynh

cd(fileparts(mfilename('fullpath')));
kt_addpaths;
if ~exist('runs', 'dir'), mkdir('runs'); end
gate = {'G1_gate_A0.csv', 'e17a9a9d07e251952f12bc67f5ee4d1ebac1a11df37feb846242cea86acd3e98', {'PASS', 'PASS_OP_RHS_HIGHCOND', 'FAIL_AS_EXPECTED', 'REPORT'};
        'G1_gate_T.csv',  '66341f7c6e0fc0619255d18754d4fb54aaf6d73c98069fb55b4a6a75bd9759ad', {'PASS', 'INFEASIBLE'}};
for i = 1:2
    f = fopen(fullfile('runs', gate{i, 1})); b = fread(f, inf, '*uint8'); fclose(f);
    assert(strcmp(kt_hash(b), gate{i, 2}), 'run_G1_T3T4: runs/%s is not the reviewed gate file', gate{i, 1});
    t = readtable(fullfile('runs', gate{i, 1}), 'Delimiter', ',', 'VariableNamingRule', 'preserve');
    assert(all(ismember(cellstr(t.status), gate{i, 3})), 'run_G1_T3T4: runs/%s has a failed gate row', gate{i, 1});
    if i == 2, TT = t; end
end

base = kt_config();
base.save_figs = false; base.save_mat = false;
base.sim.forward = 'linear'; base.sim.snr_db = 30; base.sim.f0 = 10;
kt_init_eidors(base);
snap = fullfile('runs', ['G1_T3T4_snapshot_' datestr(now, 'yyyymmdd_HHMMSS')]);
mkdir(snap);
files = [dir('core/*.m'); dir('exp/*.m'); dir('eidors/*.m'); dir('*.m')];
for i = 1:numel(files), copyfile(fullfile(files(i).folder, files(i).name), snap); end
diary(fullfile(snap, 'console.txt'));
v = ver; fprintf('%s %s\n', v(strcmp({v.Name}, 'MATLAB')).Name, version);
try, fprintf('EIDORS %s\n', eidors_obj('eidors_version')); catch, fprintf('EIDORS version: not reported\n'); end
fprintf('threads %d, %s\n', maxNumCompThreads, computer);
for i = 1:numel(files)
    f = fopen(fullfile(files(i).folder, files(i).name)); b = fread(f, inf, '*uint8'); fclose(f);
    fprintf('sha256 %s %s\n', kt_hash(b), files(i).name);
end
if ~(kt_test_g0() && kt_test_g1T3()), diary off; error('run_G1_T3T4: preflight failed, see %s', snap); end

Mdl = kt_build_models(base, true); I = Mdl.inv;
fs = base.acq.fs; F = round(base.sim.duration*fs); S = I.n_stim; delta = base.acq.duty;
P_true = struct('n_stim', S, 'mode', 'per_stim', 'duty', delta, 'shift', base.acq.shift, 'dir', base.acq.dir);
assert(strcmp(base.acq.timing, 'per_stim') && base.acq.shift == 0 && base.acq.dir == 1 && delta == 0.9, 'run_G1_T3T4: locked true schedule changed');
tau_true = kt_timing_model(Mdl.fwd.stim_idx, Mdl.fwd.k_idx, fs, P_true);
% schedule grid: dir x shift x duty 0:0.01:1.5 (columns), duty <= 1 = physical bound
dg = 0:0.01:1.5; [gD, gC, gL] = ndgrid([1 -1], 0:S-1, dg);
Tg = zeros(size(I.J, 1), numel(gD));
for g = 1:numel(gD)
    Tg(:, g) = kt_timing_model(I.stim_idx, I.k_idx, fs, struct('n_stim', S, 'mode', 'per_stim', 'duty', gL(g), 'shift', gC(g), 'dir', gD(g)));
end
inb = gL(:).' <= 1 + 1e-12; dk = gD(:).' == base.acq.dir;

comps = base.sim.components(1:3);                     % hfov_f0, h2, h3 (harm 1-3)
assert(isequal({comps.name}, {'hfov_f0', 'hfov_h2', 'hfov_h3'}), 'run_G1_T3T4: kt_config components changed');
line2 = base.sim.components(strcmp({base.sim.components.name}, 'cardiac'));
line2.name = 'line2'; line2.harm = 0; line2.phase_deg = 0;
CASES = {'T3a', 2.0, -2:2; 'T3b', 31.7, -2:2; 'T3c', 15.0, -3:3};
AMPDB = [-20 -10 0]; SEEDS = 1:20;
fh = fopen(fullfile('runs', 'G1_T3_hyp.csv'), 'w');
fprintf(fh, 'case,amp_db,seed,ell1,ell2,is_true,branch1,branch2,nu0_hz,nu2_hz,a1,a2,phi_tau_known,phi_grid_free,phi_grid_bound,d_bound,c_bound,duty_bound,phi_grid_bound_dknown,duty_bound_dknown\n');
ff = fopen(fullfile('runs', 'G1_T3_fixed.csv'), 'w');
fprintf(ff, 'case,amp_db,seed,ell1,branch1,q1,a1,delta_p,duty_feasible,d_flip,ell2_best,ell2_common,phi_true,phi_fixed_best,phi_fixed_common,dphi_best,dphi_common\n');
SUM = struct('case', {}, 'amp_db', {}, 'seed', {}, 'info', {}, 'true_best', {}, 'gap', {}, 'best_alt', {});
t_all = tic;
for ci = 1:size(CASES, 1)
    [cname, nu2, L] = CASES{ci, :};
    for adb = AMPDB
        cfg = base;
        ln = line2; ln.nu = nu2; ln.amp = abs(comps(1).amp)*10^(adb/20);
        cfg.sim.components = [comps, ln];
        for seed = SEEDS
            cfg.seed = seed;
            dv = kt_simulate(cfg, Mdl, tau_true);
            C = kt_alias_map([10 20 30 nu2], fs, 2*fs/F);
            assert(numel(unique([C.group])) == 4 && all([C.valid]), 'run_G1_T3T4: lines share a bin or fold onto DC/Nyquist');
            w = kt_noise_floor(dv, fs, [C.bin], 'hann', 4*fs/F);
            rec = kt_recon_matrix(I.J, w, 'noser', base.rec.alpha);
            Yb = kt_spectrum(dv, fs, [C.bin], 'hann');
            nL = numel(L);
            B1 = cell(1, nL); B2 = cell(1, nL);
            F1 = zeros(nL, numel(gD)); F2 = F1; F1t = zeros(1, nL); F2t = F1t; F1x = F1t; F2x = zeros(nL, nL);
            for i = 1:nL
                B1{i} = kt_t3_branch(10, L(i), fs, tau_true, delta, S);
                B2{i} = kt_t3_branch(nu2, L(i), fs, tau_true, delta, S);
            end
            for i = 1:nL
                s1 = arrayfun(@(h) kt_alias_map(h*B1{i}.nu, fs, 1e-9).signed, 1:3);
                for h = 1:3
                    F1(i, :) = F1(i, :) + kt_phi_sched(rec, Yb(:, h), s1(h), Tg);
                    F1t(i) = F1t(i) + kt_phi_sched(rec, Yb(:, h), s1(h), tau_true);
                    F1x(i) = F1x(i) + kt_phi_sched(rec, Yb(:, h), s1(h), B1{i}.tau);
                end
                F2(i, :) = kt_phi_sched(rec, Yb(:, 4), B2{i}.signed, Tg);
                F2t(i) = kt_phi_sched(rec, Yb(:, 4), B2{i}.signed, tau_true);
                for j = 1:nL, F2x(j, i) = kt_phi_sched(rec, Yb(:, 4), B2{i}.signed, B1{j}.tau); end   % row: family-1 transform
            end
            it1 = find(L == C(1).ell); it2 = find(L == C(4).ell);
            pt = F1t(it1) + F2t(it2);
            % (ii) per hypothesis
            PH = struct('free', nan(nL), 'bound', nan(nL), 'dk', nan(nL), 'tau', nan(nL));
            for i = 1:nL
                for j = 1:nL
                    tot = F1(i, :) + F2(j, :);
                    [pf_, ~] = min(tot);
                    tb = tot; tb(~inb) = inf; [pb, gb] = min(tb);
                    tb(~dk) = inf; [pd, gk] = min(tb);
                    PH.free(i, j) = pf_; PH.bound(i, j) = pb; PH.dk(i, j) = pd; PH.tau(i, j) = F1t(i) + F2t(j);
                    fprintf(fh, '%s,%g,%d,%d,%d,%d,%s,%s,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%d,%d,%.2f,%.17g,%.2f\n', ...
                        cname, adb, seed, L(i), L(j), i == it1 && j == it2, B1{i}.branch, B2{j}.branch, B1{i}.nu, B2{j}.nu, ...
                        B1{i}.a, B2{j}.a, PH.tau(i, j), pf_, pb, gD(gb), gC(gb), gL(gb), pd, gL(gk));
                end
            end
            % (i) fixed transformed schedule of every family-1 branch
            for i = setdiff(1:nL, it1)
                [pxb, jb] = min(F1x(i) + F2x(i, :));
                jc = find(arrayfun(@(j) abs(B2{j}.a - B1{i}.a) < 1e-12 && ~strcmp(B2{j}.branch, 'true'), 1:nL));
                pxc = NaN; lc = NaN;
                if ~isempty(jc), pxc = F1x(i) + F2x(i, jc); lc = L(jc); end
                fprintf(ff, '%s,%g,%d,%d,%s,%d,%.17g,%.17g,%d,%d,%d,%g,%.17g,%.17g,%.17g,%.17g,%.17g\n', cname, adb, seed, L(i), ...
                    B1{i}.branch, B1{i}.q, B1{i}.a, B1{i}.delta_p, B1{i}.delta_p <= 1 + 1e-12, B1{i}.d_flip, L(jb), lc, ...
                    pt, pxb, pxc, pxb - pt, pxc - pt);
            end
            % T4 information sets (per seed): is the true hypothesis the minimum, gap to the best alternative
            sets = {'no_duty_bound', PH.free, true(nL); 'duty_bound', PH.bound, true(nL); 'duty_bound+direction', PH.dk, true(nL); ...
                    'duty_bound+direction+reference', PH.dk, (1:nL).' > 0 & (1:nL) == it2; 'known_schedule', PH.tau, true(nL); ...
                    'reference_only', PH.free, (1:nL).' > 0 & (1:nL) == it2};
            for k = 1:size(sets, 1)
                V = sets{k, 2}; V(~sets{k, 3}) = NaN; vt = V(it1, it2); V(it1, it2) = NaN;
                [va, ia] = min(V(:)); [ai, aj] = ind2sub([nL nL], ia);
                SUM(end+1) = struct('case', cname, 'amp_db', adb, 'seed', seed, 'info', sets{k, 1}, ...
                    'true_best', double(vt < va), 'gap', va - vt, 'best_alt', sprintf('%d,%d', L(ai), L(aj))); %#ok<SAGROW>
            end
        end
        fprintf('%s %+d dB: done, %.1f min elapsed\n', cname, adb, toc(t_all)/60);
    end
end
fclose(fh); fclose(ff);

% --- T4 summary over seeds
fs4 = fopen(fullfile('runs', 'G1_T4_summary.csv'), 'w');
fprintf(fs4, 'case,amp_db,info,n_seeds,n_true_best,median_gap,min_gap,max_gap,best_alt_ell1,best_alt_ell2\n');   % 2026-12-11: tuple split (was unquoted)
for ci = 1:size(CASES, 1)
    for adb = AMPDB
        for info = unique({SUM.info}, 'stable')
            q = SUM(strcmp({SUM.case}, CASES{ci, 1}) & [SUM.amp_db] == adb & strcmp({SUM.info}, info{1}));
            [u, ~, k] = unique({q.best_alt}); [~, im] = max(accumarray(k(:), 1));
            fprintf(fs4, '%s,%g,%s,%d,%d,%.17g,%.17g,%.17g,%s\n', CASES{ci, 1}, adb, info{1}, numel(q), sum([q.true_best]), ...
                median([q.gap]), min([q.gap]), max([q.gap]), u{im});
        end
    end
end
fclose(fs4);
% --- T4 on the T1/T2 combinations: what removes the alternative branch
fc = fopen(fullfile('runs', 'G1_T4_T12_constraints.csv'), 'w');
fprintf(fc, 'test,model,branch,a_lt_1,n,removed_by_family_or_direction,removed_by_duty_bound,removed_by_either,surviving_both,removed_by_known_schedule,removed_by_reference\n');
br = cellstr(TT.branch); md = cellstr(TT.model); ts = cellstr(TT.test);
for tsn = {'T1', 'T2'}
    for m = {'per_stim', 'per_meas'}
        for b = {'mirror', 'same'}
            for al = [1 0]
                s = strcmp(ts, tsn{1}) & strcmp(md, m{1}) & strcmp(br, b{1}) & (TT.a < 1) == al;
                if ~any(s), continue; end
                % mirror: d' = -d (and not in the per_meas family); same-sign keeps d; duty bound: delta' <= 1
                rdir = (TT.in_family(s) == 0) | strcmp(b{1}, 'mirror');
                rdut = TT.delta_p(s) > 1 + 1e-12;
                fprintf(fc, '%s,%s,%s,%d,%d,%d,%d,%d,%d,%d,%d\n', tsn{1}, m{1}, b{1}, al, nnz(s), nnz(rdir), nnz(rdut), ...
                    nnz(rdir | rdut), nnz(~(rdir | rdut)), nnz(abs(TT.a(s) - 1) > 1e-12), nnz(s));
            end
        end
    end
end
fclose(fc);
for f = {'G1_T3_hyp.csv', 'G1_T3_fixed.csv', 'G1_T4_summary.csv', 'G1_T4_T12_constraints.csv'}
    h = fopen(fullfile('runs', f{1})); b = fread(h, inf, '*uint8'); fclose(h);
    fprintf('sha256 %s %s\n', kt_hash(b), f{1});
end
fprintf('run_G1_T3T4: %.1f min\n', toc(t_all)/60);
diary off;
