% run_G1_T5  T5: HFOV duty tension, branch profiles under the locked scoring (Reviewer 2 approval, 2026-12-12).
% Protocol: G1_protocol_addendum_1.md sec. 3.5, G1_protocol_addendum_2.md sec. 6, G1_protocol_addendum_5.md sec. 3,
%   Reviewer 2 novelty audit 2026-12-12 sec. 5; choices the protocol leaves open: G1_T5_execution_note_2026-12-12.md
%   (written before the run). Retrospective oracle diagnostic: it does not change G0, does not rescue a low-rate claim
%   and infers no physical schedule (no independent timestamps).
% Real record (HFOV pig, CHB_pig06-55.get, 44 fps, D = 2, f_r = 22 fps), each decimation offset o = 0, 1:
%   nu0 read from the frozen runs/C5_F0.csv (component f0), cardiac line from the same file; components h1 = nu0,
%   h2 = 2 nu0, cardiac (the G0 set). Branches (oracle diagnostic): true nu0, mirror f_r - nu0, same-sign nu0 + f_r
%   (q = 1); h2 follows the branch, cardiac fixed; all fold onto the same three isolated bins.
%   36 cells: W full/low x alpha 0.01/0.03/0.1 x segment all/first/second half x model per_stim/per_meas.
%   Per cell and branch: grid delta_r 0:0.01:0.75 (both directions, 16 shifts), then the T3-R search policy for every
%   (d, c) (A: 2 lowest local minima, three nested 201-point searches; B: 0.02 subgrid for the 4 best (d, c) overall and
%   the 4 best in each direction) in two domains: feasible delta_r <= 0.5 (= 1/D) and expanded delta_r <= 0.75
%   (diagnostic, infeasible above 0.5). Grid results kept. Branch order within each (offset, cell, domain, direction
%   set, stage), tie rule of T3-R. No objective is compared across cells.
%   Exact reductions: per_stim slot form (kt_slot_prep, one group per injection); per_meas the same algebra with one
%   group per measurement; both checked against kt_phi_sched on the whole grid of every cell and branch (1e-9) and
%   re-evaluated with kt_phi_sched at every reported point (1e-9).
% Held-out conditional reconstruction score (W full, alpha 0.03, per_stim, each offset and branch): schedule fitted on
%   half A (equal-slot = refined optimum of the cell; free = one time per injection, coordinate descent from it, gauge
%   min tau = 0, tau in [0, tau_max], <= 20 sweeps, stop |dPhi|/|Phi| < 1e-6), then images re-estimated on half B with
%   the same W, prior, lambda and objective; halves swapped. tau_max = 0.5/f_r (feasible) and 1/f_r (expanded,
%   diagnostic). Not a predictive score.
% HFOV-like simulation (Bs, Be of G1-B): f0 = nu0, 44 fps, per_stim duty 1, shift 0, dir +1, keep 1 of 2 frames (both
%   offsets), 30 dB, seeds 1-20; same branches, search and domains, per_stim, W full, alpha 0.03.
%   Question: does the unconstrained (expanded) duty exceed 1/D.
% Gates (abort): hashes of the frozen C5 files; f0 and cardiac recomputed exactly; J and both W against C5_refhash.csv;
%   kt_estimate_timing_map reproduces the C5 F0 duties (unconstrained and bounded) at both offsets; the T5 grid of
%   (W full, 0.03, all, per_stim, true branch) equals kt_estimate_timing_map on the same grid (1e-8).
% Output runs/G1_T5_<time>/ (never overwrites): cells.csv (1296 rows), rank.csv (2592), profile_grid.csv (16416),
%   heldout.csv (48), sim.csv (480), code/, console.txt. Metrics only, no figures.
%
% Author: Hoang Nhut Huynh

cd(fileparts(mfilename('fullpath')));
kt_addpaths;
chk = {'C5_F0.csv',      '254fe1ca4d42ede907d2dcd70056f59f37e71e195bc1cd1fadb7bbea5a6535d9';
       'C5_refhash.csv', '98f0b7326e3cd7e1bbbfcf0741a37de63db440b025897ad6334ec6a04e39258e'};
for i = 1:2
    f = fopen(fullfile('runs', chk{i, 1})); b = fread(f, inf, '*uint8'); fclose(f);
    assert(strcmp(kt_hash(b), chk{i, 2}), 'run_G1_T5: runs/%s is not the frozen C5 file', chk{i, 1});
end
f = fopen(fullfile('runs', 'C5_F0.csv')); c5 = textscan(f, '%s %s %s %f %s %s %s %f', 'Delimiter', ','); fclose(f);
f = fopen(fullfile('runs', 'C5_refhash.csv')); rhs = textscan(f, '%s %s %s %f %s %f', 'Delimiter', ',', 'HeaderLines', 1); fclose(f);
assert(numel(c5{1}) == 4485 && numel(c5{8}) == 4485, 'run_G1_T5: C5_F0.csv not parsed as 4485 rows');
c5v = @(o, a, b, c) c5pick(c5, o, a, b, c);
rh = @(var, item) rhs{5}{strcmp(rhs{1}, var) & strcmp(rhs{2}, 'hfov') & strcmp(rhs{3}, item)};
nu0 = c5v(NaN, 'signal', 'global', 'f0');
ncard = c5v(0, 'cardiac', 'freq', 'nu_ref');
assert(isequal(ncard, c5v(1, 'cardiac', 'freq', 'nu_ref')) && isequal(nu0, c5v(0, 'h1', 'freq', 'nu_ref')) ...
       && abs(c5v(0, 'h2', 'freq', 'nu_ref') - 2*nu0) <= 1e-12, 'run_G1_T5: C5 frequencies inconsistent');
D = 2;
dun = arrayfun(@(o) c5v(o, 'timing', 'decimated', 'duty_unconstrained_x_factor'), 0:D-1);
dxf = arrayfun(@(o) c5v(o, 'timing', 'decimated', 'duty_x_factor'), 0:D-1);

base = kt_config();
base.save_figs = false; base.save_mat = false;
base.rec.eidors_temporal = {'time_prior'}; base.real.extra_search = {}; base.decim.low = struct('margin', 3);   % as run_C5
if isempty(base.eidors_startup), base.eidors_startup = fullfile(fileparts(pwd), 'eidors-v3.12-ng', 'eidors', 'startup.m'); end
kt_init_eidors(base);
out = fullfile('runs', ['G1_T5_' datestr(now, 'yyyymmdd_HHMMSS')]);
assert(~exist(out, 'dir'), 'run_G1_T5: %s exists', out); mkdir(out); mkdir(fullfile(out, 'code'));
files = [dir('core/*.m'); dir('exp/*.m'); dir('eidors/*.m'); dir('*.m')];
for i = 1:numel(files), copyfile(fullfile(files(i).folder, files(i).name), fullfile(out, 'code')); end
for f = {'G1_protocol_addendum_1.md', 'G1_protocol_addendum_2.md', 'G1_protocol_addendum_5.md', 'G1_T5_execution_note_2026-12-12.md'}
    p = fullfile('manuscript', 'R2', 'G1', f{1}); if exist(p, 'file'), copyfile(p, fullfile(out, 'code')); end
end
diary(fullfile(out, 'console.txt'));
fprintf('run_G1_T5, output %s\n', out);
vv = ver; fprintf('%s %s\n', vv(strcmp({vv.Name}, 'MATLAB')).Name, version);
try, fprintf('EIDORS %s\n', eidors_obj('eidors_version')); catch, fprintf('EIDORS version: not reported\n'); end
fprintf('threads %d, %s\n', maxNumCompThreads, computer);
for d = {'kt_phi_sched', 'kt_slot_prep', 'kt_phi_slot', 'kt_estimate_timing_map', 'kt_simulate', 'kt_spectrum', ...
         'kt_noise_floor', 'kt_recon_matrix', 'kt_alias_map', 'kt_timing_model', 'kt_build_models', 'kt_read_goe_raw', 'kt_config'}
    fprintf('which %s: %s\n', d{1}, which(d{1}));
end
for i = 1:numel(files)
    f = fopen(fullfile(files(i).folder, files(i).name)); b = fread(f, inf, '*uint8'); fclose(f);
    fprintf('sha256 %s %s\n', kt_hash(b), files(i).name);
end
for i = 1:2, fprintf('sha256 %s runs/%s (frozen)\n', chk{i, 2}, chk{i, 1}); end
if ~(kt_test_g0() && kt_test_g1T3()), diary off; error('run_G1_T5: preflight failed, see %s', out); end

% ================= real record =================
R = kt_r2_records(base); cfg = R(strcmp({R.name}, 'hfov')).cfg;
assert(cfg.real.fs == 44 && cfg.real.n_harm == 2 && isequal(cfg.real.f0_search, [8 12]) && isequal(cfg.real.cardiac_search, [1.5 3.5]) ...
       && strcmp(cfg.rec.prior, 'noser') && strcmp(cfg.rec.window, 'hann') && cfg.rec.tol_factor == 2 && cfg.decim.factor == D ...
       && isempty(cfg.real.extra_excl) && ~isfield(cfg.decim.low, 'excl_band'), 'run_G1_T5: HFOV record settings differ from C5');
Mdl = kt_build_models(cfg, false); I = Mdl.inv;
[vr, pairs, info] = kt_read_goe_raw(cfg.real.files, cfg.acq.n_elec);
mrow = kt_match_rows(I.fmdl, pairs);
J = I.J(mrow, :); stim = I.stim_idx(mrow); kidx = pairs(:, 3); M = size(J, 1); S = I.n_stim;
dv = vr ./ mean(vr, 2) - 1; fs = cfg.real.fs; F = size(dv, 2);
fprintf('%s: %d frames at %g Hz, %d measurements, %d injections\n', info.format, F, fs, M, S);
% f0 and cardiac line exactly as kt_exp_decim (must equal the frozen C5 values)
g = sum(dv, 1); fgrid = 0:fs/F/4:fs/2; G = abs(kt_spectrum(g, fs, fgrid, 'hann'));
band = fgrid >= cfg.real.f0_search(1) & fgrid <= cfg.real.f0_search(2);
fb = fgrid(band); [~, ib] = max(G(band)); f0 = fb(ib);
nh = f0 * (1:cfg.real.n_harm);
bandc = fgrid >= cfg.real.cardiac_search(1) & fgrid <= cfg.real.cardiac_search(2);
fbh = abs(mod(nh + fs/2, fs) - fs/2);
for k = 1:numel(fbh), bandc = bandc & abs(fgrid - fbh(k)) > 2*fs/F; end
fcg = fgrid(bandc); [~, ic] = max(G(bandc)); fc = fcg(ic);
assert(isequal(f0, nu0) && isequal(fc, ncard), 'run_G1_T5: f0 %.17g / cardiac %.17g differ from C5 (%.17g / %.17g)', f0, fc, nu0, ncard);
nu = [nu0, 2*nu0, ncard];
C = kt_alias_map(nu, fs, 2*fs/F);
assert(all([C.valid]) && all([C.ell] == 0) && numel(unique([C.group])) == 3, 'run_G1_T5: reference components not isolated at 44 fps');
w_full = kt_noise_floor(dv, fs, [C.bin], 'hann', 4*fs/F);
r0 = kt_recon_matrix(J, w_full, 'noser', 0.03);
assert(strcmp(kt_hash(J), rh('F0', '_J')) && strcmp(kt_hash(r0.w), rh('F0', '_w_full')), 'run_G1_T5: J or full-rate W differ from C5');
fr = fs/D;
Cd = kt_alias_map(nu, fr, 2*fr/floor(F/D));
assert(all([Cd.valid]) && numel(unique([Cd.group])) == 3, 'run_G1_T5: lines share a bin at %g fps (joint solve needed)', fr);
bins = [Cd.bin]; sig0 = [Cd.signed];
BN = {'true_oracle', 'mirror', 'same_sign'}; nuB = [nu0, fr - nu0, nu0 + fr]; aB = nu0 ./ nuB;
SB = zeros(3, 3);
for bb = 1:3
    Cb = kt_alias_map([nuB(bb), 2*nuB(bb)], fr, 1e-9);
    assert(max(abs([Cb.bin] - bins(1:2))) < 1e-9, 'run_G1_T5: branch %s does not fold onto the record bins', BN{bb});
    SB(bb, :) = [Cb.signed, Cd(3).signed];
end
assert(max(abs(SB(1, :) - sig0)) == 0, 'run_G1_T5: true branch differs from the record alias map');
fprintf('nu0 = %.17g Hz (runs/C5_F0.csv, hfov, signal/global/f0); cardiac %.17g Hz (C5_F0, nu_ref, offsets 0 and 1)\n', nu0, ncard);
fprintf('bins at %g fps: %.17g %.17g %.17g Hz\n', fr, bins);
for bb = 1:3
    fprintf('branch %-11s nu %.17g Hz, signed %.17g %.17g %.17g, a = nu0/nu = %.17g (oracle diagnostic)\n', BN{bb}, nuB(bb), SB(bb, :), aB(bb));
end

DIRS = [1 -1]; MODELS = {'per_stim', 'per_meas'};
UM = cell(1, 2);                                                % tau = duty_r * U(:, dir, c+1), seconds at f_r
for mi = 1:2
    U = zeros(M, 2, S);
    for a = 1:2
        for c = 0:S-1
            U(:, a, c+1) = kt_timing_model(stim, kidx, fr, struct('n_stim', S, 'mode', MODELS{mi}, 'duty', 1, 'shift', c, 'dir', DIRS(a)));
        end
    end
    UM{mi} = U;
end
grp = stim(:); Sq = max(grp); pres = accumarray(grp, 1, [Sq 1]) > 0;   % slot-form size: injections 1..max present
fprintf('injections with stored measurements: %d of %d (%s)\n', nnz(pres), S, mat2str(find(pres).'));
VS = zeros(Sq, 2, S);
for q = 1:2*S
    u = UM{1}(:, q); VS(:, q) = accumarray(grp, u, [Sq 1], @max);
    assert(isequal(VS(:, q), accumarray(grp, u, [Sq 1], @min)), 'run_G1_T5: per_stim schedule not constant within an injection');
end
GRP = {grp, (1:M).'}; VM = {VS, UM{2}};
dg = 0:0.01:0.75; nd = numel(dg); BOUNDS = [0.5 0.75];
[gA, gC, gK] = ndgrid(1:2, 0:S-1, 1:nd);                       % same column order as kt_estimate_timing_map
TG = cell(1, 2);
for mi = 1:2
    TG{mi} = zeros(M, numel(gA));
    for k = 1:numel(gA), TG{mi}(:, k) = dg(gK(k)) * UM{mi}(:, gA(k), gC(k)+1); end
end

op = @(n, h) fopen_hdr(fullfile(out, n), h);
fce = op('cells.csv', ['offset,W,alpha,segment,model,branch,nu_branch,a,domain_max,info,phi_grid,dir_grid,shift_grid,duty_grid,' ...
    'n_grid_ties,phi_ref,dir_ref,shift_ref,duty_ref,duty_ref_x_D,at_bound,conv,init_sens,phi_h1,phi_h2,phi_cardiac,' ...
    'fast_direct_rel_grid,fast_direct_rel_final,n_eval']);
frk = op('rank.csv', 'offset,W,alpha,segment,model,domain_max,info,stage,branch,rank,phi,gap_to_best,eps,class');
fpg = op('profile_grid.csv', 'offset,W,alpha,segment,model,branch,duty_r,phi_min,dir,shift');
fho = op('heldout.csv', ['offset,fit_half,score_half,branch,domain_max,schedule,phi_fit,phi_heldout,n_sweeps,converged,' ...
    'n_bound_hits,fast_direct_rel,dir0,shift0,duty0,tau_frames']);
WN = {'full', 'low'}; AL = [0.01 0.03 0.1]; SEG = {'all', 'first_half', 'second_half'};
INFO = {'both_dirs', 'dir_plus', 'dir_minus'};
NR = zeros(1, 5); t_all = tic;                                 % cells, rank, profile_grid, heldout, sim
HO = cell(D, 2, 3, 2);                                          % equal-slot optimum per offset, fit half, branch, domain
for o = 0:D-1
    dvd = dv(:, 1+o:D:end); Fd = size(dvd, 2); nh2 = floor(Fd/2);
    Cdo = kt_alias_map(nu, fr, 2*fr/Fd);
    assert(isequal([Cdo.bin], bins) && isequal([Cdo.signed], sig0), 'run_G1_T5: offset %d alias map differs', o);
    w_low = kt_noise_floor(dvd, fr, abs(mod(nu + fr/2, fr) - fr/2), 'hann', 4*fr/Fd);
    rl = kt_recon_matrix(J, w_low, 'noser', 0.03);
    assert(strcmp(kt_hash(rl.w), rh('F1', sprintf('o%d_w_recon', o))), 'run_G1_T5: low-rate W of offset %d differs from C5 F1', o);
    % --- C5 regression (same function, same inputs as G0/C5 F0)
    Yd = kt_spectrum(dvd, fr, bins, 'hann');
    P0 = struct('n_stim', S, 'mode', 'per_stim', 'duty', 1, 'shift', 0, 'dir', 1);
    Pu = kt_estimate_timing_map(Yd, sig0, stim, kidx, fr, P0, cfg.rec.duty_grid, r0);
    Pb = kt_estimate_timing_map(Yd, sig0, stim, kidx, fr, P0, cfg.rec.duty_grid(cfg.rec.duty_grid <= 1/D + 1e-9), r0);
    fprintf('offset %d: C5 regression: unconstrained duty x D %.4f (C5 %.4f), bounded %.4f (C5 %.4f), bounded shift %d dir %+d\n', ...
        o, Pu.duty*D, dun(o+1), Pb.duty*D, dxf(o+1), Pb.shift, Pb.dir);
    if ~(abs(Pu.duty*D - dun(o+1)) < 1e-9 && abs(Pb.duty*D - dxf(o+1)) < 1e-9)
        fclose('all'); diary off; error('run_G1_T5: C5 duty regression failed at offset %d, see %s', o, out);
    end
    [~, i75] = kt_estimate_timing_map(Yd, sig0, stim, kidx, fr, P0, dg, r0);
    SEGI = {1:Fd, 1:nh2, nh2+1:2*nh2};
    fprintf('offset %d: %d frames, halves %d + %d\n', o, Fd, nh2, nh2);
    for wi = 1:2
        for ai = 1:3
            for si = 1:3
                for mi = 1:2
                    rec = kt_recon_matrix(J, pf(wi == 1, w_full, w_low), 'noser', AL(ai));
                    Y = kt_spectrum(dvd(:, SEGI{si}), fr, bins, 'hann');
                    Q = kt_slot_prep(rec, Y, GRP{mi}); V = VM{mi}; U = UM{mi};
                    pre = sprintf('%d,%s,%g,%s,%s', o, WN{wi}, AL(ai), SEG{si}, MODELS{mi});
                    RES = cell(1, 2);   % RES{bi}: 3 branches x 3 direction sets
                    for bb = 1:3
                        s = SB(bb, :);
                        phiD = @(T) phi_direct(rec, Y, s, T);
                        Pg = reshape(phiD(TG{mi}), 2, S, nd);
                        fast = @(ia, icc, dl) kt_phi_slot(Q, s, V(:, ia, icc), dl);
                        fgr = 0;
                        for q = 1:2*S
                            [ia, icc] = ind2sub([2 S], q); pd = squeeze(Pg(ia, icc, :)).';
                            fgr = max(fgr, max(abs(fast(ia, icc, dg) - pd) ./ max(1, abs(pd))));
                        end
                        if ~(fgr <= 1e-9 && all(isfinite(Pg(:))))
                            fclose('all'); diary off; error('run_G1_T5: fast vs direct %.3g on the grid at %s %s, see %s', fgr, pre, BN{bb}, out);
                        end
                        if wi == 1 && ai == 2 && si == 1 && mi == 1 && bb == 1
                            reg = max(abs(Pg(:) - i75.phi(:)) ./ max(1, abs(i75.phi(:))));
                            fprintf('offset %d: T5 grid vs kt_estimate_timing_map (W full, 0.03, all, per_stim, true): rel %.3g\n', o, reg);
                            if ~(reg <= 1e-8), fclose('all'); diary off; error('run_G1_T5: grid regression failed (%.3g), see %s', reg, out); end
                        end
                        [pmin, im] = min(reshape(Pg, 2*S, nd), [], 1);
                        for k = 1:nd
                            [ia, icc] = ind2sub([2 S], im(k));
                            fprintf(fpg, '%s,%s,%.2f,%.17g,%d,%d\n', pre, BN{bb}, dg(k), pmin(k), DIRS(ia), icc - 1);
                        end
                        NR(3) = NR(3) + nd;
                        for bi = 1:2
                            Z = fit_branch(fast, phiD, Pg, U, dg, BOUNDS(bi));
                            for k = 1:3
                                z = Z(k); ph = arrayfun(@(h) kt_phi_sched(rec, Y(:, h), s(h), z.tau), 1:3);
                                fprintf(fce, ['%s,%s,%.17g,%.17g,%g,%s,%.17g,%d,%d,%.2f,%d,%.17g,%d,%d,%.12f,%.12f,%d,%.3g,%.3g,' ...
                                    '%.17g,%.17g,%.17g,%.3g,%.3g,%d\n'], pre, BN{bb}, nuB(bb), aB(bb), BOUNDS(bi), INFO{k}, ...
                                    z.pg, z.dg, z.cg, z.xg, z.ties, z.phi, z.dr, z.c, z.x, z.x*D, z.x >= BOUNDS(bi) - 1e-6, ...
                                    z.conv, z.sens, ph, fgr, z.fdr, z.nev);
                                NR(1) = NR(1) + 1;
                            end
                            RES{bi} = [RES{bi}; Z];
                            if wi == 1 && ai == 2 && mi == 1 && si > 1, HO{o+1, si-1, bb, bi} = Z(1); end
                        end
                    end
                    for bi = 1:2
                        for k = 1:3
                            Zk = RES{bi}(:, k);
                            NR(2) = NR(2) + rank_rows(frk, sprintf('%s,%g,%s,grid', pre, BOUNDS(bi), INFO{k}), BN, [Zk.pg], [], 'grid');
                            NR(2) = NR(2) + rank_rows(frk, sprintf('%s,%g,%s,refined', pre, BOUNDS(bi), INFO{k}), BN, [Zk.phi], ...
                                max([Zk.conv; Zk.sens], [], 1), 'refined');
                        end
                    end
                end
            end
            fprintf('offset %d W %s alpha %g: done, %.1f min elapsed\n', o, WN{wi}, AL(ai), toc(t_all)/60);
        end
    end
    % --- held-out conditional reconstruction score (W full, alpha 0.03, per_stim)
    rec = kt_recon_matrix(J, w_full, 'noser', 0.03);
    YH = {kt_spectrum(dvd(:, SEGI{2}), fr, bins, 'hann'), kt_spectrum(dvd(:, SEGI{3}), fr, bins, 'hann')};
    for fh = 1:2
        sh = 3 - fh;
        for bb = 1:3
            s = SB(bb, :); QA = kt_slot_prep(rec, YH{fh}, grp);
            for bi = 1:2
                z = HO{o+1, fh, bb, bi}; tmax = BOUNDS(bi)/fr; if bi == 2, tmax = 1/fr; end   % feasible 0.5 T; expanded [0, T] (addendum 1)
                t0 = accumarray(grp, z.tau, [Sq 1], @max);
                p0 = phi_free(QA, s, t0);
                assert(abs(p0 - z.phi)/max(1, abs(z.phi)) <= 1e-9, 'run_G1_T5: free-form start differs from the equal-slot optimum');
                [t, phf, nsw, cvg, nbh] = free_cd(QA, s, t0, tmax, pres);
                tf = t(grp); pd = phi_direct(rec, YH{fh}, s, tf); fdr = abs(pd - phf)/max(1, abs(pd));
                if ~(fdr <= 1e-9 && pd <= z.phi + 1e-9*max(1, abs(z.phi)))
                    fclose('all'); diary off; error('run_G1_T5: free schedule check failed (%.3g) at offset %d, see %s', fdr, o, out);
                end
                pre = sprintf('%d,%s,%s,%s,%g', o, SEG{fh+1}, SEG{sh+1}, BN{bb}, BOUNDS(bi));
                te = accumarray(grp, z.tau, [Sq 1], @max); te(pres) = te(pres) - min(te(pres));
                fprintf(fho, '%s,equal_slot,%.17g,%.17g,0,NaN,NaN,0,%d,%d,%.12f,%s\n', pre, z.phi, ...
                    phi_direct(rec, YH{sh}, s, z.tau), z.dr, z.c, z.x, sprintf('%.8f;', te(pres)*fr));
                fprintf(fho, '%s,free,%.17g,%.17g,%d,%d,%d,%.3g,%d,%d,%.12f,%s\n', pre, pd, phi_direct(rec, YH{sh}, s, tf), ...
                    nsw, cvg, nbh, fdr, z.dr, z.c, z.x, sprintf('%.8f;', t(pres)*fr));
                NR(4) = NR(4) + 2;
            end
        end
    end
    fprintf('offset %d: held-out done, %.1f min elapsed\n', o, toc(t_all)/60);
end
fclose(fce); fclose(frk); fclose(fpg); fclose(fho);

% ================= HFOV-like simulation (Bs, Be) =================
fsi = op('sim.csv', ['geometry,seed,offset,branch,nu_branch,a,domain_max,phi_grid,duty_grid,phi_ref,dir_ref,shift_ref,duty_ref,' ...
    'duty_ref_x_D,exceeds_1_over_D,at_bound,conv,init_sens,rank_ref,gap_ref,eps_ref,class_ref,rank_grid,phi_true_schedule,fast_direct_rel']);
GEO = struct('name', {'Bs', 'Be'}, 'fwd_shape', {'pig_23kg', 'circle'}, 'rot', {0, 11.25});
for gi = 1:2
    cg = base; cg.sim.forward = 'nonlinear'; cg.sim.snr_db = 30; cg.sim.f0 = nu0; cg.acq.duty = 1;
    cg.model.fwd_shape = GEO(gi).fwd_shape; cg.model.inv_elec_rot_deg = GEO(gi).rot;
    assert(strcmp(cg.acq.timing, 'per_stim') && cg.acq.shift == 0 && cg.acq.dir == 1 && cg.acq.fs == fs && strcmp(cg.model.shape, 'circle'), ...
        'run_G1_T5: simulation acquisition differs from G1-B');
    clear kt_simulate                                          % its forward cache is keyed on phantom and schedule, not geometry
    Mg = kt_build_models(cg, true); Ig = Mg.inv; Mm = size(Ig.J, 1); Sg = Ig.n_stim; Fs = round(cg.sim.duration*fs);
    tau_true = kt_timing_model(Mg.fwd.stim_idx, Mg.fwd.k_idx, fs, struct('n_stim', Sg, 'mode', 'per_stim', 'duty', 1, 'shift', 0, 'dir', 1));
    [nu_all, ~, names_all] = kt_phantom(cg, Ig.cent, Ig.R);
    ix = cellfun(@(n) find(strcmp(names_all, n)), {'hfov_f0', 'hfov_h2', 'cardiac'});
    nus = nu_all(ix);
    assert(nus(1) == nu0 && abs(nus(2) - 2*nu0) <= 1e-12, 'run_G1_T5: simulated frequencies differ');
    C44 = kt_alias_map(nu_all, fs, 2*fs/Fs);
    Cs = kt_alias_map(nus, fr, 2*fr/floor(Fs/D));
    assert(all([Cs.valid]) && numel(unique([Cs.group])) == 3, 'run_G1_T5: simulated lines not isolated at %g fps', fr);
    binS = [Cs.bin]; SBs = zeros(3, 3);
    for bb = 1:3
        Cb = kt_alias_map([nuB(bb), 2*nuB(bb)], fr, 1e-9);
        assert(max(abs([Cb.bin] - binS(1:2))) < 1e-9, 'run_G1_T5: simulated branch %s off the bins', BN{bb});
        SBs(bb, :) = [Cb.signed, Cs(3).signed];
    end
    Us = zeros(Mm, 2, Sg);
    for a = 1:2
        for c = 0:Sg-1
            Us(:, a, c+1) = kt_timing_model(Ig.stim_idx, Ig.k_idx, fr, struct('n_stim', Sg, 'mode', 'per_stim', 'duty', 1, 'shift', c, 'dir', DIRS(a)));
        end
    end
    gs = Ig.stim_idx(:); assert(isequal(unique(gs).', 1:Sg), 'run_G1_T5: simulated injections not 1..S'); Vg = zeros(Sg, 2, Sg);
    for q = 1:2*Sg, Vg(:, q) = accumarray(gs, Us(:, q), [Sg 1], @max); end
    Tgs = zeros(Mm, numel(gA));
    for k = 1:numel(gA), Tgs(:, k) = dg(gK(k)) * Us(:, gA(k), gC(k)+1); end
    tts = 0.5*Us(:, 1, 1);                                     % true schedule at f_r: delta_r = 1/D, shift 0, dir +1
    assert(max(abs(tts - tau_true)) <= 1e-15, 'run_G1_T5: true schedule at f_r differs from the acquisition');
    fprintf('%s: %d measurements, %d frames; nu %.17g %.17g %.17g\n', GEO(gi).name, Mm, Fs, nus);
    for seed = 1:20
        cg.seed = seed;
        dvs = kt_simulate(cg, Mg, tau_true);
        ws = kt_noise_floor(dvs, fs, [C44.bin], 'hann', 4*fs/Fs);
        assert(all(isfinite(ws(:)) & ws(:) > 0), 'run_G1_T5: non-finite or non-positive W (simulation)');
        rec = kt_recon_matrix(Ig.J, ws, 'noser', 0.03);
        for o = 0:D-1
            Y = kt_spectrum(dvs(:, 1+o:D:end), fr, binS, 'hann'); Q = kt_slot_prep(rec, Y, gs);
            RS = cell(1, 2); PT = zeros(1, 3); FG = zeros(1, 3);
            for bb = 1:3
                s = SBs(bb, :);
                phiD = @(T) phi_direct(rec, Y, s, T);
                Pg = reshape(phiD(Tgs), 2, Sg, nd);
                fast = @(ia, icc, dl) kt_phi_slot(Q, s, Vg(:, ia, icc), dl);
                for q = 1:2*Sg
                    [ia, icc] = ind2sub([2 Sg], q); pd = squeeze(Pg(ia, icc, :)).';
                    FG(bb) = max(FG(bb), max(abs(fast(ia, icc, dg) - pd) ./ max(1, abs(pd))));
                end
                if ~(FG(bb) <= 1e-9), fclose('all'); diary off; error('run_G1_T5: sim fast vs direct %.3g, see %s', FG(bb), out); end
                PT(bb) = phiD(tts);
                for bi = 1:2, Z = fit_branch(fast, phiD, Pg, Us, dg, BOUNDS(bi)); RS{bi} = [RS{bi}, Z(1)]; end
            end
            for bi = 1:2
                z = RS{bi}; [rr, gp, ep, cl] = rank_of([z.phi], max([z.conv; z.sens], [], 1), 'refined');
                rg = rank_of([z.pg], [], 'grid');
                for bb = 1:3
                    fprintf(fsi, '%s,%d,%d,%s,%.17g,%.17g,%g,%.17g,%.2f,%.17g,%d,%d,%.12f,%.12f,%d,%d,%.3g,%.3g,%d,%.17g,%.17g,%s,%d,%.17g,%.3g\n', ...
                        GEO(gi).name, seed, o, BN{bb}, nuB(bb), aB(bb), BOUNDS(bi), z(bb).pg, z(bb).xg, z(bb).phi, z(bb).dr, z(bb).c, ...
                        z(bb).x, z(bb).x*D, z(bb).x > 1/D + 1e-9, z(bb).x >= BOUNDS(bi) - 1e-6, z(bb).conv, z(bb).sens, ...
                        rr(bb), gp(bb), ep(bb), cl{bb}, rg(bb), PT(bb), max(FG(bb), z(bb).fdr));
                    NR(5) = NR(5) + 1;
                end
            end
        end
    end
    fprintf('%s: done, %.1f min elapsed\n', GEO(gi).name, toc(t_all)/60);
end
fclose(fsi);
fprintf('rows: cells %d, rank %d, profile_grid %d, heldout %d, sim %d\n', NR);
assert(isequal(NR, [1296 2592 16416 48 480]), 'run_G1_T5: row counts differ from the locked design');
for f = {'cells.csv', 'rank.csv', 'profile_grid.csv', 'heldout.csv', 'sim.csv'}
    h = fopen(fullfile(out, f{1})); b = fread(h, inf, '*uint8'); fclose(h);
    fprintf('sha256 %s %s\n', kt_hash(b), f{1});
end
fprintf('run_G1_T5: %.1f min\n', toc(t_all)/60);
diary off;

function fid = fopen_hdr(name, hdr)
fid = fopen(name, 'w'); fprintf(fid, '%s\n', hdr);
end

function x = c5pick(c5, o, a, b, c)
% one value of the frozen C5_F0.csv, record hfov (o = NaN: rows without offset)
if isnan(o), ko = isnan(c5{4}); else, ko = c5{4} == o; end
k = find(strcmp(c5{2}, 'hfov') & ko & strcmp(c5{5}, a) & strcmp(c5{6}, b) & strcmp(c5{7}, c));
assert(numel(k) == 1, 'run_G1_T5: C5_F0.csv hfov %s/%s/%s offset %g: %d rows', a, b, c, o, numel(k));
x = c5{8}(k);
end

function Phi = phi_direct(rec, Y, s, T)
% objective summed over the isolated bins, kt_phi_sched (original form) per bin
Phi = 0;
for h = 1:numel(s), Phi = Phi + kt_phi_sched(rec, Y(:, h), s(h), T); end
end

function Phi = phi_free(Q, s, T)
% kt_phi_slot with one time per injection per column: T is S x G (seconds)
Phi = zeros(1, size(T, 2));
for h = 1:numel(s)
    B = exp(-1i*2*pi*s(h)*T);
    Phi = Phi + Q.yy(h) - real(sum(conj(B) .* (Q.Q(:, :, h)*B), 1));
end
end

function [t, ph, nsw, cvg, nbh] = free_cd(Q, s, t0, tmax, pres)
% coordinate descent over the injection times in [0, tmax]: per coordinate three nested 201-point searches
% (spacing tmax/200, then +-one spacing, twice); a move is accepted only if it lowers Phi; gauge min tau = 0
% after every sweep (common shift: a unit phase per bin, Phi unchanged); <= 20 sweeps, stop |dPhi|/|Phi| < 1e-6
t = t0(:); t(~pres) = 0; t(pres) = t(pres) - min(t(pres)); ph = phi_free(Q, s, t); cvg = false;
for nsw = 1:20
    p0 = ph;
    for p = find(pres).'
        lo = 0; hi = tmax; h = tmax/200;
        for stg = 1:3
            xs = linspace(lo, hi, 201); T = repmat(t, 1, 201); T(p, :) = xs;
            [vb, kb] = min(phi_free(Q, s, T));
            if vb < ph, ph = vb; t(p) = xs(kb); end
            lo = max(0, t(p) - h); hi = min(tmax, t(p) + h); h = h/100;
        end
    end
    t(pres) = t(pres) - min(t(pres));
    p2 = phi_free(Q, s, t);
    assert(abs(p2 - ph) <= 1e-9*max(1, abs(ph)), 'run_G1_T5: gauge shift changed Phi');
    ph = p2;
    if abs(p0 - ph)/abs(ph) < 1e-6, cvg = true; break; end
end
nbh = nnz(t(pres) > tmax - tmax/200);
end

function Z = fit_branch(fast, phiD, Pg, U, dg, bd)
% T3-R search policy for every (d, c) in the domain duty <= bd; Z(k) for direction sets k = both, +1, -1
S = size(Pg, 2); M = size(U, 1); DIRS = [1 -1];
Pg(:, :, dg > bd + 1e-12) = inf;
RA = inf(2, S); XA = nan(2, S); CV = zeros(2, S); nev = 0;
for q = 1:2*S
    [ia, icc] = ind2sub([2 S], q);
    [RA(q), XA(q), CV(q), ne] = refine_profile(fast, ia, icc, squeeze(Pg(ia, icc, :)).', dg, 0.01, 1, bd);
    nev = nev + ne;
end
sets = {1:2*S, 1:2:2*S, 2:2:2*S};
QB = cell(1, 3);
for k = 1:3, qs = sets{k}; [~, o] = sort(RA(qs)); QB{k} = qs(o(1:4)); end
RB = RA; SB = zeros(2, S);
for q = unique([QB{:}])
    [ia, icc] = ind2sub([2 S], q);
    [rb, xb, cb, ne] = refine_profile(fast, ia, icc, squeeze(Pg(ia, icc, :)).', dg, 0.02, 2, bd);
    nev = nev + ne; SB(q) = abs(RA(q) - rb);
    if rb < RB(q), RB(q) = rb; XA(q) = xb; CV(q) = max(CV(q), cb); end
end
TT = zeros(M, 2*S);
for q = 1:2*S, TT(:, q) = XA(q) * U(:, q); end
RD = reshape(phiD(TT), 2, S);                                 % reported: direct evaluator
fdr = max(abs(RD(:) - RB(:)) ./ max(1, abs(RD(:))));
assert(fdr <= 1e-9 && all(isfinite(RD(:))), 'run_G1_T5: fast vs direct %.3g at the refined points', fdr);
for k = 1:3
    Pk = Pg; if k == 2, Pk(2, :, :) = inf; elseif k == 3, Pk(1, :, :) = inf; end
    [pg, ig] = min(Pk(:)); [ia, icc, id] = ind2sub(size(Pk), ig);
    z = struct('pg', pg, 'dg', DIRS(ia), 'cg', icc - 1, 'xg', dg(id), 'ties', nnz(abs(Pk(:) - pg) <= 1e-9*abs(pg)));
    qs = sets{k}; [z.phi, j] = min(RD(qs)); q = qs(j); [ia, icc] = ind2sub([2 S], q);
    z.dr = DIRS(ia); z.c = icc - 1; z.x = XA(q); z.conv = CV(q); z.sens = max(SB(QB{k}));
    z.tau = XA(q) * U(:, q); z.fdr = fdr; z.nev = nev;
    Z(k) = z; %#ok<AGROW>
end
end

function [phi, x, conv, nev, nmin] = refine_profile(fun, ia, icc, p, dg, step, sub, bd)
% verbatim from run_G1_T3R: grid profile p over dg (inf outside the domain); subgrid every 'sub' points; the 2 lowest
% local minima (endpoints count) refined in +-step by three nested 201-point uniform searches (1e-4, 1e-6, 1e-8 scale);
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

function [rk, gap, ep, cls] = rank_of(phis, diags, stage)
% branch order within one configuration; tie rule of T3-R: eps = 10 max(diag_b, diag_best, 1e-9 |Phi_best|)
% (grid stage: 1e-9 |Phi_best|); the best branch has gap 0, eps NaN
[~, ord] = sort(phis); rk = zeros(1, 3); rk(ord) = 1:3; best = ord(1);
gap = phis - phis(best); ep = nan(1, 3); cls = repmat({'best'}, 1, 3);
for b = setdiff(1:3, best)
    if strcmp(stage, 'grid'), ep(b) = 1e-9*abs(phis(best)); else, ep(b) = 10*max([diags(b), diags(best), 1e-9*abs(phis(best))]); end
    cls{b} = pf(gap(b) <= ep(b), 'unresolved_with_best', 'worse');
end
end

function n = rank_rows(fid, pre, BN, phis, diags, stage)
[rk, gap, ep, cls] = rank_of(phis, diags, stage);
for b = 1:3
    fprintf(fid, '%s,%s,%d,%.17g,%.17g,%.17g,%s\n', pre, BN{b}, rk(b), phis(b), gap(b), ep(b), cls{b});
end
n = 3;
end

function s = pf(c, a, b)
if c, s = a; else, s = b; end
end
