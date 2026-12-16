% run_G1_T3R  T3-R: T3 hypotheses with continuous duty refinement (Reviewer 2, 2026-12-11).
% Protocol: G1_protocol_addendum_5.md (v2, frozen) + G1_addendum5_impl_correction_2026-12-11.md (dated
% implementation correction after the Reviewer 2 pre-run audit, locked before the run).
% Purpose: remove the duty-grid confound of T3(ii) without adding optimisation bias. Same signals, seeds,
% W, prior, alpha, candidate sets and objective as run_G1_T3T4; data regenerated deterministically.
% Historical regression GATE (every block, before refinement; aborts on mismatch): for all 5940 hypotheses,
%   Phi at the true schedule and the grid minima (duty <= 1, <= 1.5, duty <= 1 with known direction)
%   against runs/G1_T3_hyp.csv, relative tolerance 1e-8 (denominator max(1, |Phi_old|)).
% Search policy, identical for every hypothesis, both directions, all 16 shifts, duty domains [0, 1]
% (physical) and [0, 1.5] (extended diagnostic domain; historical label no_duty_bound); no oracle start:
%   A: grid profile 0.01 (endpoints included); in every (d, c) the 2 lowest local minima (endpoints count)
%      are refined in [delta_k - 0.01, delta_k + 0.01] clipped to the domain, by three nested uniform
%      searches of 201 points (spacings 1e-4, 1e-6, 1e-8); conv = |best(stage 2) - best(stage 3)|.
%   B (initialisation sensitivity): the same on the 0.02 subgrid (brackets +-0.02) for the 4 best (d, c)
%      of A overall and the 4 best (d, c) of A in the known direction; sens = max |Phi_A - Phi_B| over
%      each set (B replaces A only if lower). Best sampled point kept across grid and all stages.
%   Refinement uses the exact injection-slot form of the same objective (kt_slot_prep, kt_phi_slot),
%   checked against kt_phi_sched on the whole grid of every hypothesis (tolerance 1e-9, aborts) and
%   re-evaluated with kt_phi_sched at the final point of every profile (reported values; tolerance 1e-9).
%   Exact transformed anchors are evaluated for algebraic verification only.
% Gap g = min over alternatives of Phi* - Phi*(true). Tie rule (locked): eps = 10 * max(diag_true,
%   diag_alt, 1e-9 |Phi*(true)|), diag = max(conv, sens) of the information set (unrestricted or known
%   direction); grid stage eps = 1e-9 |Phi(true)|. g > eps true preferred, |g| <= eps numerically
%   unresolved, g < -eps alternative preferred. eps is a heuristic numerical resolution band, not a
%   certified optimisation error bound or a statistical threshold. Two nested grids do not certify a
%   global minimum. No selection threshold; any outcome is reported.
% T3c: refined optima mapped through the common transforms (same branch type and scale) in both
%   directions: identity of the objective at corresponding parameters (1e-9), whether the mapped schedule
%   is a feasible candidate (per_stim (d, c), duty in the domain), and optimizer status (a feasible mapped
%   point lower than the reported optimum by more than eps = optimizer unresolved; never used to re-rank).
% Output folder runs/G1_T3R_<time>/ (never overwrites): hyp.csv (11880 rows), map.csv (240), gaps.csv
%   (1800), summary.csv (90), regression.csv (180), code/, console.txt.
% BENCH_T3R = true before the call: one block (T3c, 0 dB, seed 1) into runs/G1_T3R_bench_<time>/ with a
%   projected total time; the variable is cleared by the script.
%
% Author: Hoang Nhut Huynh

cd(fileparts(mfilename('fullpath')));
kt_addpaths;
bench = exist('BENCH_T3R', 'var') && isequal(BENCH_T3R, true); clear BENCH_T3R   % never leaks into a later run
chk = {'G1_gate_A0.csv', 'e17a9a9d07e251952f12bc67f5ee4d1ebac1a11df37feb846242cea86acd3e98';
       'G1_gate_T.csv',  '66341f7c6e0fc0619255d18754d4fb54aaf6d73c98069fb55b4a6a75bd9759ad';
       'G1_T3_hyp.csv',  '022f598bd7cbe647cd9d735aea774ab68c905f2f9c9f691fe2a555d853d6ece2'};
for i = 1:3
    f = fopen(fullfile('runs', chk{i, 1})); b = fread(f, inf, '*uint8'); fclose(f);
    assert(strcmp(kt_hash(b), chk{i, 2}), 'run_G1_T3R: runs/%s is not the reviewed file', chk{i, 1});
end
H3 = readtable(fullfile('runs', 'G1_T3_hyp.csv'), 'Delimiter', ',', 'VariableNamingRule', 'preserve', 'TextType', 'char');
hc = 1*strcmp(H3.case, 'T3a') + 2*strcmp(H3.case, 'T3b') + 3*strcmp(H3.case, 'T3c');
HK = [hc(:), H3.amp_db(:), H3.seed(:), H3.ell1(:), H3.ell2(:)];
HV = [H3.phi_tau_known(:), H3.phi_grid_free(:), H3.phi_grid_bound(:), H3.phi_grid_bound_dknown(:)];
assert(numel(hc) == 5940 && all(hc > 0) && size(unique(HK, 'rows'), 1) == 5940 && size(unique(HK(:, 1:3), 'rows'), 1) == 180 ...
       && all(isfinite(HV(:))), 'run_G1_T3R: G1_T3_hyp.csv keys or values not as reviewed (5940 unique, 180 blocks, finite)');

base = kt_config();
base.save_figs = false; base.save_mat = false;
base.sim.forward = 'linear'; base.sim.snr_db = 30; base.sim.f0 = 10;
assert(strcmp(base.acq.timing, 'per_stim') && base.acq.shift == 0 && base.acq.dir == 1 && base.acq.duty == 0.9 ...
       && base.acq.fs == 44 && round(base.sim.duration*base.acq.fs) == 440, 'run_G1_T3R: locked acquisition changed');
if isempty(base.eidors_startup), base.eidors_startup = fullfile(fileparts(pwd), 'eidors-v3.12-ng', 'eidors', 'startup.m'); end   % EIDORS beside the project (kt_config unchanged: G1-B provenance)
kt_init_eidors(base);
out = fullfile('runs', [pf(bench, 'G1_T3R_bench_', 'G1_T3R_') datestr(now, 'yyyymmdd_HHMMSS')]);
assert(~exist(out, 'dir'), 'run_G1_T3R: %s exists', out); mkdir(out); mkdir(fullfile(out, 'code'));
files = [dir('core/*.m'); dir('exp/*.m'); dir('eidors/*.m'); dir('*.m')];
for i = 1:numel(files), copyfile(fullfile(files(i).folder, files(i).name), fullfile(out, 'code')); end
for f = {'G1_protocol_addendum_5.md', 'G1_addendum5_impl_correction_2026-12-11.md'}
    p = fullfile('manuscript', 'R2', 'G1', f{1}); if exist(p, 'file'), copyfile(p, fullfile(out, 'code')); end
end
diary(fullfile(out, 'console.txt'));
fprintf('run_G1_T3R %s, output %s\n', pf(bench, 'BENCH (one block)', 'FULL'), out);
v = ver; fprintf('%s %s\n', v(strcmp({v.Name}, 'MATLAB')).Name, version);
try, fprintf('EIDORS %s\n', eidors_obj('eidors_version')); catch, fprintf('EIDORS version: not reported\n'); end
fprintf('threads %d, %s\n', maxNumCompThreads, computer);
for d = {'kt_phi_sched', 'kt_slot_prep', 'kt_phi_slot', 'kt_t3_branch', 'kt_simulate', 'kt_spectrum', 'kt_noise_floor', ...
         'kt_recon_matrix', 'kt_alias_map', 'kt_timing_model', 'kt_build_models', 'kt_config'}
    fprintf('which %s: %s\n', d{1}, which(d{1}));
end
for i = 1:numel(files)
    f = fopen(fullfile(files(i).folder, files(i).name)); b = fread(f, inf, '*uint8'); fclose(f);
    fprintf('sha256 %s %s\n', kt_hash(b), files(i).name);
end
if ~(kt_test_g0() && kt_test_g1T3()), diary off; error('run_G1_T3R: preflight failed, see %s', out); end

Mdl = kt_build_models(base, true); I = Mdl.inv; M = size(I.J, 1);
fs = base.acq.fs; F = round(base.sim.duration*fs); S = I.n_stim; delta = base.acq.duty;
assert(S == 16, 'run_G1_T3R: 16 injection slots expected');
P_true = struct('n_stim', S, 'mode', 'per_stim', 'duty', delta, 'shift', base.acq.shift, 'dir', base.acq.dir);
tau_true = kt_timing_model(Mdl.fwd.stim_idx, Mdl.fwd.k_idx, fs, P_true);
dg = 0:0.01:1.5; nd = numel(dg); DIRS = [1 -1];                % DIRS(1) = known direction
U = zeros(M, 2, S);                                            % tau = duty * U(:, dir, c+1), in seconds
for a = 1:2
    for c = 0:S-1
        U(:, a, c+1) = kt_timing_model(I.stim_idx, I.k_idx, fs, struct('n_stim', S, 'mode', 'per_stim', 'duty', 1, 'shift', c, 'dir', DIRS(a)));
    end
end
grp = I.stim_idx(:); assert(isequal(unique(grp).', 1:S), 'run_G1_T3R: injection index not 1..S');
V = zeros(S, 2, S);                                            % slot time of each injection pattern (duty 1)
for q = 1:2*S
    u = U(:, q); V(:, q) = accumarray(grp, u, [S 1], @max);
    assert(isequal(V(:, q), accumarray(grp, u, [S 1], @min)), 'run_G1_T3R: schedule not constant within an injection');
end
[gA, gC, gK] = ndgrid(1:2, 0:S-1, 1:nd);                      % same column order as run_G1_T3T4
Tg = zeros(M, numel(gA));
for g = 1:numel(gA), Tg(:, g) = dg(gK(g)) * U(:, gA(g), gC(g)+1); end
in1 = reshape(dg(gK) <= 1 + 1e-12, 1, []); dkm = reshape(gA == 1, 1, []);

comps = base.sim.components(1:3);
assert(isequal({comps.name}, {'hfov_f0', 'hfov_h2', 'hfov_h3'}), 'run_G1_T3R: kt_config components changed');
line2 = base.sim.components(strcmp({base.sim.components.name}, 'cardiac'));
line2.name = 'line2'; line2.harm = 0; line2.phase_deg = 0;
CASES = {'T3a', 2.0, -2:2; 'T3b', 31.7, -2:2; 'T3c', 15.0, -3:3};
AMPDB = [-20 -10 0]; SEEDS = 1:20; BOUNDS = [1 1.5];
if bench, CASES = CASES(3, :); AMPDB = 0; SEEDS = 1; end
op = @(n, h) fopen_hdr(fullfile(out, n), h);
fh = op('hyp.csv', ['case,amp_db,seed,ell1,ell2,is_true,branch1,branch2,a1,a2,duty_domain_max,phi_grid,phi_ref,dir_ref,c_ref,duty_ref,' ...
    'phi_grid_dk,phi_ref_dk,c_ref_dk,duty_ref_dk,conv,init_sens,conv_dk,init_sens_dk,n_eval,n_min_refined,fast_direct_rel,phi_anchor_algebraic,anchor_duty']);
fm = op('map.csv', ['case,amp_db,seed,duty_domain_max,ell1,ell2,branch,phi_true_opt,phi_alt_at_mapped_true_opt,identity_rel_fwd,mapped_duty_fwd,' ...
    'mapped_fwd_feasible,phi_alt_opt,phi_true_at_mapped_alt_opt,identity_rel_back,mapped_duty_back,mapped_back_feasible,eps,status']);
fg = op('gaps.csv', 'case,amp_db,seed,info,stage,phi_true,phi_alt,gap,eps,diag_true,diag_alt,alt_ell1,alt_ell2,class');
fr = op('regression.csv', 'case,amp_db,seed,n_hyp,rel_tau_known,rel_grid_free,rel_grid_bound,rel_grid_bound_dknown,rel_fast_vs_direct_grid');
SUM = struct('case', {}, 'amp_db', {}, 'info', {}, 'stage', {}, 'gap', {}, 'eps', {}, 'b1', {}, 'b2', {});
NR = zeros(1, 4); t_all = tic;                                % rows: hyp, map, gaps, regression
for ci = 1:size(CASES, 1)
    [cname, nu2, L] = CASES{ci, :}; nL = numel(L);
    for adb = AMPDB
        cfg = base;
        ln = line2; ln.nu = nu2; ln.amp = abs(comps(1).amp)*10^(adb/20);
        cfg.sim.components = [comps, ln];
        for seed = SEEDS
            t_blk = tic; cfg.seed = seed;
            dv = kt_simulate(cfg, Mdl, tau_true);
            C = kt_alias_map([10 20 30 nu2], fs, 2*fs/F);
            assert(numel(unique([C.group])) == 4 && all([C.valid]), 'run_G1_T3R: lines share a bin or fold onto DC/Nyquist');
            w = kt_noise_floor(dv, fs, [C.bin], 'hann', 4*fs/F);
            assert(all(isfinite(w(:)) & w(:) > 0), 'run_G1_T3R: non-finite or non-positive W');
            rec = kt_recon_matrix(I.J, w, 'noser', base.rec.alpha);
            Yb = kt_spectrum(dv, fs, [C.bin], 'hann');
            B1 = cell(1, nL); B2 = B1; S1 = B1;
            for i = 1:nL
                B1{i} = kt_t3_branch(10, L(i), fs, tau_true, delta, S);
                B2{i} = kt_t3_branch(nu2, L(i), fs, tau_true, delta, S);
                S1{i} = arrayfun(@(h) kt_alias_map(h*B1{i}.nu, fs, 1e-9).signed, 1:3);
            end
            phiH = @(i, j, T) kt_phi_sched(rec, Yb(:, 1), S1{i}(1), T) + kt_phi_sched(rec, Yb(:, 2), S1{i}(2), T) + ...
                              kt_phi_sched(rec, Yb(:, 3), S1{i}(3), T) + kt_phi_sched(rec, Yb(:, 4), B2{j}.signed, T);
            QS = kt_slot_prep(rec, Yb, grp);
            fast = @(i, j, ia, icc, dl) kt_phi_slot(QS, [S1{i}, B2{j}.signed], V(:, ia, icc), dl);
            F1 = zeros(nL, numel(gA)); F2 = F1; F1t = zeros(1, nL); F2t = F1t;
            for i = 1:nL
                for h = 1:3
                    F1(i, :) = F1(i, :) + kt_phi_sched(rec, Yb(:, h), S1{i}(h), Tg);
                    F1t(i) = F1t(i) + kt_phi_sched(rec, Yb(:, h), S1{i}(h), tau_true);
                end
                F2(i, :) = kt_phi_sched(rec, Yb(:, 4), B2{i}.signed, Tg);
                F2t(i) = kt_phi_sched(rec, Yb(:, 4), B2{i}.signed, tau_true);
            end
            it1 = find(L == C(1).ell); it2 = find(L == C(4).ell);
            % --- historical regression gate (all hypotheses of the block) and fast-vs-direct check on the grid
            hb = HK(:, 1) == find(strcmp({'T3a', 'T3b', 'T3c'}, cname)) & HK(:, 2) == adb & HK(:, 3) == seed;
            assert(nnz(hb) == nL^2, 'run_G1_T3R: %s %g dB seed %d: %d historical rows, %d expected', cname, adb, seed, nnz(hb), nL^2);
            GR = zeros(1, 5);
            for i = 1:nL
                for j = 1:nL
                    tot = F1(i, :) + F2(j, :);
                    nw = [F1t(i) + F2t(j), min(tot), min(tot(in1)), min(tot(in1 & dkm))];
                    k = find(hb & HK(:, 4) == L(i) & HK(:, 5) == L(j));
                    assert(numel(k) == 1 && all(isfinite(nw)) && all(isfinite(tot)), 'run_G1_T3R: key or finite check failed (%d, %d)', L(i), L(j));
                    GR(1:4) = max(GR(1:4), abs(nw - HV(k, :)) ./ max(1, abs(HV(k, :))));
                    P3 = reshape(tot, 2, S, nd);
                    for q = 1:2*S
                        [ia, icc] = ind2sub([2 S], q); pd = squeeze(P3(ia, icc, :)).';
                        GR(5) = max(GR(5), max(abs(fast(i, j, ia, icc, dg) - pd) ./ max(1, abs(pd))));
                    end
                end
            end
            fprintf(fr, '%s,%g,%d,%d,%.3g,%.3g,%.3g,%.3g,%.3g\n', cname, adb, seed, nL^2, GR); NR(4) = NR(4) + 1;
            if any(GR(1:4) > 1e-8) || ~(GR(5) <= 1e-9)
                fclose('all'); diary off;
                error('run_G1_T3R: regression gate failed at %s %g dB seed %d (rel %.3g %.3g %.3g %.3g, fast %.3g), see %s', cname, adb, seed, GR, out);
            end
            R = struct();                         % per domain: R(b).phi(i,j) = Phi*, .opt{i,j} = [dir c duty]
            for bi = 1:2
                bd = BOUNDS(bi); inb = dg <= bd + 1e-12;
                for i = 1:nL
                    for j = 1:nL
                        P3 = reshape(F1(i, :) + F2(j, :), 2, S, nd);
                        P3(:, :, ~inb) = inf;
                        fun = @(ia, icc, dl) fast(i, j, ia, icc, dl);
                        RA = inf(2, S); XA = nan(2, S); CV = zeros(2, S); nev = 0; nmin = 0;
                        for q = 1:2*S
                            [ia, icc] = ind2sub([2 S], q);
                            [RA(q), XA(q), CV(q), ne, nm] = refine_profile(fun, ia, icc, squeeze(P3(ia, icc, :)).', dg, 0.01, 1, bd);
                            nev = nev + ne; nmin = nmin + nm;
                        end
                        [~, o] = sort(RA(:)); qall = o(1:4).';
                        [~, o] = sort(RA(1, :)); qdk = 1 + 2*(o(1:4) - 1);          % profiles of the known direction
                        RB = RA; SB = zeros(2, S);
                        for q = union(qall, qdk)
                            [ia, icc] = ind2sub([2 S], q);
                            [rb, xb, cb, ne, nm] = refine_profile(fun, ia, icc, squeeze(P3(ia, icc, :)).', dg, 0.02, 2, bd);
                            nev = nev + ne; nmin = nmin + nm; SB(q) = abs(RA(q) - rb);
                            if rb < RB(q), RB(q) = rb; XA(q) = xb; CV(q) = max(CV(q), cb); end
                        end
                        TT = zeros(M, 2*S);
                        for q = 1:2*S, [ia, icc] = ind2sub([2 S], q); TT(:, q) = XA(q) * U(:, ia, icc); end
                        RD = reshape(phiH(i, j, TT), 2, S);                         % reported: direct evaluator
                        fdr = max(abs(RD(:) - RB(:)) ./ max(1, abs(RD(:))));
                        if ~(fdr <= 1e-9 && all(isfinite(RD(:))))
                            fclose('all'); diary off;
                            error('run_G1_T3R: fast vs direct %.3g at %s %g dB seed %d (%d, %d), see %s', fdr, cname, adb, seed, L(i), L(j), out);
                        end
                        [best, q] = min(RD(:)); [ia, icc] = ind2sub([2 S], q);
                        [bestdk, qd] = min(RD(1, :));
                        gm = min(P3, [], 3);
                        an = B1{i}; pa = phiH(i, j, an.tau);
                        R(bi).phi(i, j) = best; R(bi).dk(i, j) = bestdk; R(bi).grid(i, j) = min(gm(:)); R(bi).gdk(i, j) = min(gm(1, :));
                        R(bi).opt{i, j} = [DIRS(ia), icc - 1, XA(q)];
                        R(bi).eps(i, j) = max(CV(q), max(SB(qall))); R(bi).epsdk(i, j) = max(CV(1, qd), max(SB(qdk)));
                        fprintf(fh, '%s,%g,%d,%d,%d,%d,%s,%s,%.17g,%.17g,%g,%.17g,%.17g,%d,%d,%.12f,%.17g,%.17g,%d,%.12f,%.17g,%.17g,%.17g,%.17g,%d,%d,%.3g,%.17g,%.12f\n', ...
                            cname, adb, seed, L(i), L(j), i == it1 && j == it2, B1{i}.branch, B2{j}.branch, B1{i}.a, B2{j}.a, bd, ...
                            min(gm(:)), best, DIRS(ia), icc - 1, XA(q), R(bi).gdk(i, j), bestdk, qd - 1, XA(1, qd), CV(q), max(SB(qall)), ...
                            CV(1, qd), max(SB(qdk)), nev, nmin, fdr, pa, an.delta_p);
                        NR(1) = NR(1) + 1;
                    end
                end
                % T3c: map the refined optima through every common transform (same branch type and scale)
                if strcmp(cname, 'T3c')
                    nm = 0;
                    ot = R(bi).opt{it1, it2}; tt = ot(3) * U(:, (ot(1) < 0) + 1, ot(2) + 1);
                    for i = setdiff(1:nL, it1)
                        for j = find(arrayfun(@(jj) abs(B2{jj}.a - B1{i}.a) < 1e-12 && strcmp(B2{jj}.branch, B1{i}.branch), 1:nL))
                            bb = B1{i}; mir = strcmp(bb.branch, 'mirror');
                            tf = bb.a*tau_like(tt, ot(3), mir, S, fs);
                            oa = R(bi).opt{i, j}; ta = oa(3) * U(:, (oa(1) < 0) + 1, oa(2) + 1);
                            tb = back_map(ta, oa(3), bb.a, mir, S, fs);
                            p1 = R(bi).phi(it1, it2); p2 = phiH(i, j, tf); p3 = R(bi).phi(i, j); p4 = phiH(it1, it2, tb);
                            idf = abs(p2 - p1)/max(1, abs(p1)); idb = abs(p4 - p3)/max(1, abs(p3));
                            [okf, df_] = in_space(tf, U, bd, fs); [okb, db_] = in_space(tb, U, bd, fs);
                            e = 10*max([R(bi).eps(it1, it2), R(bi).eps(i, j), 1e-9*abs(p1)]);
                            st = {};
                            if ~(idf <= 1e-9 && idb <= 1e-9), st{end+1} = 'identity_fail'; end %#ok<AGROW>
                            if okf && p2 < p3 - e, st{end+1} = 'alt_optimizer_unresolved'; end %#ok<AGROW>
                            if okb && p4 < p1 - e, st{end+1} = 'true_optimizer_unresolved'; end %#ok<AGROW>
                            if isempty(st), st = {'ok'}; end
                            fprintf(fm, '%s,%g,%d,%g,%d,%d,%s,%.17g,%.17g,%.3g,%.12f,%d,%.17g,%.17g,%.3g,%.12f,%d,%.3g,%s\n', cname, adb, seed, bd, ...
                                L(i), L(j), bb.branch, p1, p2, idf, df_, okf, p3, p4, idb, db_, okb, e, strjoin(st, '+'));
                            nm = nm + 1; NR(2) = NR(2) + 1;
                        end
                    end
                    assert(nm == 2, 'run_G1_T3R: %d common transforms at T3c (2 expected)', nm);
                end
            end
            % information sets: grid vs refined
            ref = repmat((1:nL) == it2, nL, 1);
            sets = {'duty_bound', 1, 'phi', 'eps', true(nL); 'duty_bound+direction', 1, 'dk', 'epsdk', true(nL); ...
                    'duty_bound+direction+reference', 1, 'dk', 'epsdk', ref; ...
                    'extended_duty_domain', 2, 'phi', 'eps', true(nL); 'reference_only', 2, 'phi', 'eps', ref};
            for k = 1:size(sets, 1)
                for stg = {'grid', 'refined'}
                    fld = sets{k, 3};
                    if strcmp(stg{1}, 'grid'), fld = pf(strcmp(fld, 'phi'), 'grid', 'gdk'); end
                    Vh = R(sets{k, 2}).(fld); Vh(~sets{k, 5}) = NaN; vt = Vh(it1, it2); Vh(it1, it2) = NaN;
                    [va, ia] = min(Vh(:)); [ai, aj] = ind2sub([nL nL], ia);
                    E = R(sets{k, 2}).(sets{k, 4}); et = E(it1, it2); ea = E(ai, aj);
                    ep = 10*max([et, ea, 1e-9*abs(vt)]);
                    if strcmp(stg{1}, 'grid'), ep = 1e-9*abs(vt); end
                    gp = va - vt; cls = pf(gp > ep, 'true_preferred', pf(gp < -ep, 'alt_preferred', 'unresolved'));
                    assert(isfinite(gp) && isfinite(ep), 'run_G1_T3R: non-finite gap');
                    fprintf(fg, '%s,%g,%d,%s,%s,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%d,%d,%s\n', cname, adb, seed, sets{k, 1}, stg{1}, ...
                        vt, va, gp, ep, et, ea, L(ai), L(aj), cls);
                    NR(3) = NR(3) + 1;
                    SUM(end+1) = struct('case', cname, 'amp_db', adb, 'info', sets{k, 1}, 'stage', stg{1}, ...
                        'gap', gp, 'eps', ep, 'b1', L(ai), 'b2', L(aj)); %#ok<SAGROW>
                end
            end
            if bench
                tb_ = toc(t_blk); w25 = 120*25 + 60*49;
                fprintf('BENCH block %s %+d dB seed %d: %.1f s; projected full run %.1f h (scaled by hypotheses per block)\n', ...
                    cname, adb, seed, tb_, tb_*w25/nL^2/3600);
            end
        end
        fprintf('%s %+d dB: done, %.1f min elapsed\n', cname, adb, toc(t_all)/60);
    end
end
fclose(fh); fclose(fm); fclose(fg); fclose(fr);
fs4 = op('summary.csv', 'case,amp_db,info,stage,n_seeds,n_true_preferred,n_unresolved,n_alt_preferred,median_gap,min_gap,max_gap,median_eps,max_eps,alt_ell1_most_frequent,alt_ell2_most_frequent');
ns = 0;
for ci = 1:size(CASES, 1)
    for adb = AMPDB
        for info = unique({SUM.info}, 'stable')
            for stg = {'grid', 'refined'}
                q = SUM(strcmp({SUM.case}, CASES{ci, 1}) & [SUM.amp_db] == adb & strcmp({SUM.info}, info{1}) & strcmp({SUM.stage}, stg{1}));
                g = [q.gap]; e = [q.eps];
                pairs = [q.b1; q.b2].'; [u, ~, kk] = unique(pairs, 'rows'); [~, im] = max(accumarray(kk, 1));
                fprintf(fs4, '%s,%g,%s,%s,%d,%d,%d,%d,%.17g,%.17g,%.17g,%.3g,%.3g,%d,%d\n', CASES{ci, 1}, adb, info{1}, stg{1}, numel(q), ...
                    sum(g > e), sum(abs(g) <= e), sum(g < -e), median(g), min(g), max(g), median(e), max(e), u(im, 1), u(im, 2));
                ns = ns + 1;
            end
        end
    end
end
fclose(fs4);
fprintf('rows: hyp %d, map %d, gaps %d, regression %d, summary %d\n', NR, ns);
if ~bench
    assert(isequal([NR ns], [11880 240 1800 180 90]), 'run_G1_T3R: row counts differ from the locked design');
end
for f = {'hyp.csv', 'map.csv', 'gaps.csv', 'regression.csv', 'summary.csv'}
    h = fopen(fullfile(out, f{1})); b = fread(h, inf, '*uint8'); fclose(h);
    fprintf('sha256 %s %s\n', kt_hash(b), f{1});
end
fprintf('run_G1_T3R: %.1f min\n', toc(t_all)/60);
diary off;

function fid = fopen_hdr(name, hdr)
fid = fopen(name, 'w'); fprintf(fid, '%s\n', hdr);
end

function [phi, x, conv, nev, nmin] = refine_profile(fun, ia, icc, p, dg, step, sub, bd)
% grid profile p over dg (inf outside the domain); subgrid every 'sub' points; the 2 lowest local minima
% (endpoints count) refined in +-step by three nested 201-point uniform searches (1e-4, 1e-6, 1e-8 scale);
% the best sampled point over the grid and every stage is kept
idx = 1:sub:numel(dg); q = p(idx); d = dg(idx);
lm = find(q <= [inf q(1:end-1)] & q <= [q(2:end) inf] & isfinite(q));
[~, o] = sort(q(lm)); lm = lm(o(1:min(2, numel(lm)))); nmin = numel(lm);
[phi, k0] = min(q); x = d(k0); conv = 0; nev = 0;
for k = lm
    lo = max(0, d(k) - step); hi = min(bd, d(k) + step); prev = NaN; vbest = inf; xbest = NaN;
    for h = [1e-4 1e-6 1e-8] * (step/0.01)                % nominal spacing of the stage
        xs = linspace(lo, hi, 201); v = fun(ia, icc, xs); nev = nev + 201;
        [vb, kb] = min(v); xb = xs(kb);
        if vb < vbest, vbest = vb; xbest = xb; end
        if h < 1e-4*(step/0.01), cv = abs(prev - vb); end   % ends as |best(stage 2) - best(stage 3)|
        prev = vb; lo = max(0, xb - h); hi = min(bd, xb + h);   % next stage: +-one spacing, 201 points
    end
    if vbest < phi, phi = vbest; x = xbest; conv = cv; end
end
end

function [ok, dl] = in_space(t, U, bd, fs)
% is schedule t a candidate of the search: duty * U(:, dir, c+1) with duty in [0, bd]
best = inf; dl = NaN;
for q = 1:size(U, 2)*size(U, 3)
    u = U(:, q); d = (u.'*t)/(u.'*u); r = max(abs(t - d*u))*fs;
    if r < best, best = r; dl = d; end
end
ok = best <= 1e-9 && dl >= -1e-12 && dl <= bd + 1e-12;
end

function t = tau_like(tt, dlt, mir, S, fs)
% schedule of the transformed branch divided by a: mirror (c0/a - tau), same-sign tau
if mir, t = dlt*(S - 1)/(S*fs) - tt; else, t = tt; end
end

function t = back_map(ta, dlta, a, mir, S, fs)
% inverse of the transform: mirror tau = delta*(S-1)/(S fs) - tau'/a with delta = delta'/a; same-sign tau'/a
if mir, t = (dlta/a)*(S - 1)/(S*fs) - ta/a; else, t = ta/a; end
end

function s = pf(c, a, b)
if c, s = a; else, s = b; end
end
