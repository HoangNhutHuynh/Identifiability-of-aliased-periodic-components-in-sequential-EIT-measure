% run_G1_SI  EXPLORATORY: shared real-image constraints on the alias / timing hypotheses (2026-12-17).
% Question (pre-submission review, comment A3): is the non-identifiability of P2-P3 a product of assumption (A5)
%   (free complex image per component)? Three constraint levels replace (A5), everything else unchanged:
%     C1 in-phase: every component has a real image times one complex coefficient (Z_h = c_h x_h, x_h real)
%     C2 family:   h1 and h2 share one real image with a free complex coefficient each (X_h = c_h x); others C1
%     C3 shape:    h1 and h2 share one real image and ONE complex coefficient with a fixed spectral shape g
%                  (X_h = c g_h x); others C1. T3: g from the simulated truth (oracle). HFOV: g from the
%                  full-rate record (oracle: full-rate schedule and frequencies, principal shared image).
%   Prediction (algebra, Proposition 3): an exact affine transform multiplies the image of component g by
%   exp(-i 2 pi s'_g c0). C1 and C2 absorb any such phase, so every co-transformed branch stays tied (negative
%   control). C3 fixes the relative phase of h1 and h2 and can remove a transform only if that phase pattern
%   changes; a same-sign transform with c0 = 0 leaves every image unchanged, so no image constraint removes it.
%   Simulation note: h3 has a different support (right lung) from h1 and h2 (both lungs), so h3 is not grouped.
% Exact closed form (kt_phi_shared): constrained objective = free objective + trace(K) - lambda_max(K) per group,
%   K = Zr' A Zr of the free estimates; global minimum, no iteration.
% Part T3 (linear simulations of run_G1_T3R, regenerated deterministically): 3 cases x 3 amplitudes x 20 seeds,
%   every hypothesis (ell1, ell2); per constraint, grid of run_G1_T3R (duty 0:0.01:1.5, both directions,
%   16 shifts) and duty refinement of the 4 best (direction, shift) in two domains (duty <= 1, <= 1.5).
%   Gate: free objective at the refined optimum of the locked T3-R hyp.csv reproduces phi_ref (1e-8).
%   Exact-transform check (T3c): constrained objective of each compatible alternative at the transformed true
%   schedule equals that of the true hypothesis at the true schedule.
% Part HFOV (record of run_G1_T5): offsets 0/1, W full/low, alpha 0.01/0.03/0.1, segment all, per_stim; branches
%   oracle / mirror / same-sign; grid duty_r 0:0.01:0.75, both directions, 16 shifts, refinement of the 4 best
%   (direction, shift) in the physical (<= 0.5) and extended (<= 0.75) domain.
%   Gate: free grid profile equals the locked T5 profile_grid.csv (1e-8) for every cell.
% Not a gate, not a change of G0/G1 endpoints: C1/C2 are modelling assumptions. The simulated truth satisfies C1
%   (real masks times complex amplitudes); C2 is mis-specified for the third harmonic (right lung only), which
%   tests a wrong shared-support assumption. For the HFOV record neither assumption is known to hold.
% Options (set before running): RUN_SI = {'T3', 'HFOV'} (default both); T3_CASES = {'T3a','T3b','T3c'} (default);
%   BENCH_SI = true runs one T3c block and one HFOV offset.
% Output runs/G1_SI_<time>/: t3_hyp.csv, t3_dec.csv, t3_affine.csv, hfov.csv, hfov_rank.csv, hfov_shape.csv,
%   code/, console.txt.
% Run time (estimate printed per block): T3 about 1-3 h (T3c alone about half), HFOV a few minutes.
%
% Author: Hoang Nhut Huynh

cd(fileparts(mfilename('fullpath')));
kt_addpaths;
if ~exist('RUN_SI', 'var'), RUN_SI = {'T3', 'HFOV'}; end
if ~exist('T3_CASES', 'var'), T3_CASES = {'T3a', 'T3b', 'T3c'}; end
bench = exist('BENCH_SI', 'var') && isequal(BENCH_SI, true);
run_si = RUN_SI; t3_cases = T3_CASES; clear RUN_SI T3_CASES BENCH_SI
T3R_DIR = fullfile('runs', 'G1_T3R_20261211_213544'); T5_DIR = fullfile('runs', 'G1_T5_20261212_124256');
LOCK = {fullfile(T3R_DIR, 'hyp.csv'); fullfile(T5_DIR, 'profile_grid.csv')};
for i = 1:2, assert(exist(LOCK{i}, 'file') == 2, 'run_G1_SI: %s not found', LOCK{i}); end

base = kt_config();
base.save_figs = false; base.save_mat = false;
if isempty(base.eidors_startup), base.eidors_startup = fullfile(fileparts(pwd), 'eidors-v3.12-ng', 'eidors', 'startup.m'); end
kt_init_eidors(base);
out = fullfile('runs', [pf(bench, 'G1_SI_bench_', 'G1_SI_') datestr(now, 'yyyymmdd_HHMMSS')]);
assert(~exist(out, 'dir'), 'run_G1_SI: %s exists', out); mkdir(out); mkdir(fullfile(out, 'code'));
files = [dir('core/*.m'); dir('exp/*.m'); dir('eidors/*.m'); dir('*.m')];
for i = 1:numel(files), copyfile(fullfile(files(i).folder, files(i).name), fullfile(out, 'code')); end
diary(fullfile(out, 'console.txt'));
fprintf('run_G1_SI %s, parts %s, output %s\n', pf(bench, 'BENCH', 'FULL'), strjoin(run_si, '+'), out);
vv = ver; fprintf('%s %s\n', vv(strcmp({vv.Name}, 'MATLAB')).Name, version);
try, fprintf('EIDORS %s\n', eidors_obj('eidors_version')); catch, fprintf('EIDORS version: not reported\n'); end
for i = 1:numel(files)
    f = fopen(fullfile(files(i).folder, files(i).name)); b = fread(f, inf, '*uint8'); fclose(f);
    fprintf('sha256 %s %s\n', kt_hash(b), files(i).name);
end
for i = 1:2
    f = fopen(LOCK{i}); b = fread(f, inf, '*uint8'); fclose(f);
    fprintf('sha256 %s %s (locked input)\n', kt_hash(b), LOCK{i});
end
if ~(kt_test_shared() && kt_test_g1T3()), diary off; error('run_G1_SI: preflight failed, see %s', out); end
op = @(n, h) fopen_hdr(fullfile(out, n), h);
CN = {'free', 'C1_inphase', 'C2_family', 'C3_shape'}; NK = numel(CN);
t_all = tic;

% ======================================================================= Part T3
if ismember('T3', run_si)
    base3 = base; base3.sim.forward = 'linear'; base3.sim.snr_db = 30; base3.sim.f0 = 10;
    assert(strcmp(base3.acq.timing, 'per_stim') && base3.acq.shift == 0 && base3.acq.dir == 1 && base3.acq.duty == 0.9 ...
           && base3.acq.fs == 44 && round(base3.sim.duration*base3.acq.fs) == 440, 'run_G1_SI: locked T3 acquisition changed');
    H3 = readtable(LOCK{1}, 'Delimiter', ',', 'VariableNamingRule', 'preserve', 'TextType', 'char');
    Mdl = kt_build_models(base3, true); I = Mdl.inv; M = size(I.J, 1);
    fs = base3.acq.fs; F = round(base3.sim.duration*fs); S = I.n_stim; delta = base3.acq.duty;
    P_true = struct('n_stim', S, 'mode', 'per_stim', 'duty', delta, 'shift', base3.acq.shift, 'dir', base3.acq.dir);
    tau_true = kt_timing_model(Mdl.fwd.stim_idx, Mdl.fwd.k_idx, fs, P_true);
    grp = I.stim_idx(:); assert(isequal(unique(grp).', 1:S), 'run_G1_SI: injection index not 1..S');
    DIRS = [1 -1]; dg = 0:0.01:1.5; nd = numel(dg); BOUNDS = [1 1.5];
    V = zeros(S, 2, S);                                        % slot time of each injection at duty 1 (s)
    for a = 1:2
        for c = 0:S-1
            u = kt_timing_model(I.stim_idx, I.k_idx, fs, struct('n_stim', S, 'mode', 'per_stim', 'duty', 1, 'shift', c, 'dir', DIRS(a)));
            V(:, a, c+1) = accumarray(grp, u, [S 1], @max);
            assert(isequal(V(:, a, c+1), accumarray(grp, u, [S 1], @min)), 'run_G1_SI: schedule not constant within an injection');
        end
    end
    tt = accumarray(grp, kt_timing_model(I.stim_idx, I.k_idx, fs, P_true), [S 1], @max);   % true slot times
    TG = grid_cols(V, dg);                                      % S x (2*S*nd), column order (dir, shift, duty)
    comps = base3.sim.components(1:3);
    assert(isequal({comps.name}, {'hfov_f0', 'hfov_h2', 'hfov_h3'}), 'run_G1_SI: kt_config components changed');
    line2 = base3.sim.components(strcmp({base3.sim.components.name}, 'cardiac'));
    line2.name = 'line2'; line2.harm = 0; line2.phase_deg = 0;
    CASES = {'T3a', 2.0, -2:2; 'T3b', 31.7, -2:2; 'T3c', 15.0, -3:3};
    CASES = CASES(ismember(CASES(:, 1), t3_cases), :);
    AMPDB = [-20 -10 0]; SEEDS = 1:20;
    if bench, CASES = CASES(strcmp(CASES(:, 1), 'T3c'), :); AMPDB = 0; SEEDS = 1; end
    assert(strcmp(comps(1).region, comps(2).region) && ~strcmp(comps(3).region, comps(1).region), ...
           'run_G1_SI: expected h1, h2 on one support and h3 on another (kt_config)');
    g12 = [comps(1).amp*exp(1i*comps(1).phase_deg*pi/180), comps(2).amp*exp(1i*comps(2).phase_deg*pi/180)];
    fprintf('T3 oracle shape of h1, h2 (simulated truth): %s\n', mat2str(g12, 6));
    GRPS = {{}, {1, 2, 3, 4}, {[1 2], 3, 4}, {struct('bins', [1 2], 'shape', g12), 3, 4}};
    fh = op('t3_hyp.csv', ['case,amp_db,seed,ell1,ell2,is_true,branch1,branch2,a1,a2,constraint,duty_domain_max,' ...
        'phi_grid,phi_ref,dir_ref,shift_ref,duty_ref,sens,cost_at_ref,free_gate_rel']);
    fd = op('t3_dec.csv', 'case,amp_db,seed,constraint,duty_domain_max,stage,phi_true,phi_alt,gap,eps,alt_ell1,alt_ell2,class');
    fa = op('t3_affine.csv', 'case,amp_db,seed,ell1,ell2,branch,a,constraint,phi_true_at_true,phi_alt_at_transformed,rel_diff');
    nblk = size(CASES, 1)*numel(AMPDB)*numel(SEEDS); kb = 0; gate_max = 0;
    for ci = 1:size(CASES, 1)
        [cname, nu2, L] = CASES{ci, :}; nL = numel(L);
        for adb = AMPDB
            cfg = base3;
            ln = line2; ln.nu = nu2; ln.amp = abs(comps(1).amp)*10^(adb/20);
            cfg.sim.components = [comps, ln];
            for seed = SEEDS
                t_blk = tic; kb = kb + 1; cfg.seed = seed;
                dv = kt_simulate(cfg, Mdl, tau_true);
                C = kt_alias_map([10 20 30 nu2], fs, 2*fs/F);
                assert(numel(unique([C.group])) == 4 && all([C.valid]), 'run_G1_SI: lines share a bin');
                w = kt_noise_floor(dv, fs, [C.bin], 'hann', 4*fs/F);
                rec = kt_recon_matrix(I.J, w, 'noser', base3.rec.alpha);
                Yb = kt_spectrum(dv, fs, [C.bin], 'hann');
                Q = kt_shared_prep(rec, Yb, grp);
                B1 = cell(1, nL); B2 = B1; S1 = B1;
                for i = 1:nL
                    B1{i} = kt_t3_branch(10, L(i), fs, tau_true, delta, S);
                    B2{i} = kt_t3_branch(nu2, L(i), fs, tau_true, delta, S);
                    S1{i} = arrayfun(@(h) kt_alias_map(h*B1{i}.nu, fs, 1e-9).signed, 1:3);
                end
                it1 = find(L == C(1).ell); it2 = find(L == C(4).ell);
                hb = strcmp(H3.case, cname) & H3.amp_db == adb & H3.seed == seed;
                assert(nnz(hb) == 2*nL^2, 'run_G1_SI: %s %g dB seed %d: %d locked rows, %d expected', cname, adb, seed, nnz(hb), 2*nL^2);
                PH = nan(NK, 2, nL, nL); ALT = cell(NK, 2);
                for i = 1:nL
                    for j = 1:nL
                        s = [S1{i}, B2{j}.signed];
                        for bi = 1:2
                            r = find(hb & H3.ell1 == L(i) & H3.ell2 == L(j) & abs(H3.duty_domain_max - BOUNDS(bi)) < 1e-9);
                            assert(numel(r) == 1, 'run_G1_SI: locked row missing');
                            tr = H3.duty_ref(r) * V(:, (H3.dir_ref(r) < 0) + 1, H3.c_ref(r) + 1);
                            [~, pfr] = kt_phi_shared(Q, s, tr, {});
                            grel = abs(pfr - H3.phi_ref(r)) / max(1, abs(H3.phi_ref(r))); gate_max = max(gate_max, grel);
                            if ~(grel <= 1e-8)
                                fclose('all'); diary off;
                                error('run_G1_SI: free gate %.3g at %s %g dB seed %d (%d, %d), see %s', grel, cname, adb, seed, L(i), L(j), out);
                            end
                        end
                        for k = 1:NK
                            Pg = kt_phi_shared(Q, s, TG, GRPS{k});
                            for bi = 1:2
                                fun = @(T) kt_phi_shared(Q, s, T, GRPS{k});
                                z = refine_best(fun, Pg, V, dg, BOUNDS(bi), S);
                                [~, ~, cst] = kt_phi_shared(Q, s, z.T, GRPS{k});
                                PH(k, bi, i, j) = z.phi; ALT{k, bi}(i, j) = z.sens;
                                fprintf(fh, '%s,%g,%d,%d,%d,%d,%s,%s,%.17g,%.17g,%s,%g,%.17g,%.17g,%d,%d,%.12f,%.3g,%.17g,%.3g\n', ...
                                    cname, adb, seed, L(i), L(j), i == it1 && j == it2, B1{i}.branch, B2{j}.branch, B1{i}.a, B2{j}.a, ...
                                    CN{k}, BOUNDS(bi), z.pg, z.phi, DIRS(z.ia), z.icc - 1, z.x, z.sens, sum(cst), gate_max);
                            end
                        end
                    end
                end
                % decisions: true hypothesis against the best alternative, per constraint and domain
                for k = 1:NK
                    for bi = 1:2
                        P = squeeze(PH(k, bi, :, :)); pt = P(it1, it2); P(it1, it2) = inf;
                        [pa, q] = min(P(:)); [ia_, ja_] = ind2sub([nL nL], q);
                        Sn = ALT{k, bi}; e = 10*max([Sn(it1, it2), Sn(ia_, ja_), 1e-9*abs(pt)]);
                        gap = pa - pt;
                        fprintf(fd, '%s,%g,%d,%s,%g,refined,%.17g,%.17g,%.17g,%.3g,%d,%d,%s\n', cname, adb, seed, CN{k}, ...
                            BOUNDS(bi), pt, pa, gap, e, L(ia_), L(ja_), cls(gap, e));
                    end
                end
                % exact transform check (every case; only compatible pairs exist exactly in T3c)
                for i = setdiff(1:nL, it1)
                    for j = find(arrayfun(@(jj) abs(B2{jj}.a - B1{i}.a) < 1e-12 && strcmp(B2{jj}.branch, B1{i}.branch), 1:nL))
                        tf = accumarray(grp, B1{i}.tau(:), [S 1], @max);
                        if ~isequal(tf, accumarray(grp, B1{i}.tau(:), [S 1], @min)), continue; end
                        for k = 1:NK
                            p1 = kt_phi_shared(Q, [S1{it1}, B2{it2}.signed], tt, GRPS{k});
                            p2 = kt_phi_shared(Q, [S1{i}, B2{j}.signed], tf, GRPS{k});
                            fprintf(fa, '%s,%g,%d,%d,%d,%s,%.17g,%s,%.17g,%.17g,%.3g\n', cname, adb, seed, L(i), L(j), ...
                                B1{i}.branch, B1{i}.a, CN{k}, p1, p2, abs(p2 - p1)/max(1, abs(p1)));
                        end
                    end
                end
                el = toc(t_all);
                fprintf('T3 block %d/%d (%s %g dB seed %d) %.1f s, elapsed %.1f min, ETA %.1f min, free gate max %.2g\n', ...
                    kb, nblk, cname, adb, seed, toc(t_blk), el/60, el/kb*(nblk - kb)/60, gate_max);
            end
        end
    end
    fclose(fh); fclose(fd); fclose(fa);
    summarize_t3(fullfile(out, 't3_dec.csv'), fullfile(out, 't3_affine.csv'));
end

% ======================================================================= Part HFOV
if ismember('HFOV', run_si)
    baseh = base;
    baseh.rec.eidors_temporal = {'time_prior'}; baseh.real.extra_search = {}; baseh.decim.low = struct('margin', 3);   % as run_G1_T5
    R = kt_r2_records(baseh); cfg = R(strcmp({R.name}, 'hfov')).cfg; D = 2;
    Mdl = kt_build_models(cfg, false); I = Mdl.inv;
    [vr, pairs] = kt_read_goe_raw(cfg.real.files, cfg.acq.n_elec);
    mrow = kt_match_rows(I.fmdl, pairs);
    J = I.J(mrow, :); stim = I.stim_idx(mrow); kidx = pairs(:, 3); M = size(J, 1); S = I.n_stim;
    dv = vr ./ mean(vr, 2) - 1; fs = cfg.real.fs; F = size(dv, 2);
    g = sum(dv, 1); fgrid = 0:fs/F/4:fs/2; G = abs(kt_spectrum(g, fs, fgrid, 'hann'));
    band = fgrid >= cfg.real.f0_search(1) & fgrid <= cfg.real.f0_search(2);
    fb = fgrid(band); [~, ib] = max(G(band)); nu0 = fb(ib);
    bandc = fgrid >= cfg.real.cardiac_search(1) & fgrid <= cfg.real.cardiac_search(2);
    fbh = abs(mod(nu0*(1:cfg.real.n_harm) + fs/2, fs) - fs/2);
    for k = 1:numel(fbh), bandc = bandc & abs(fgrid - fbh(k)) > 2*fs/F; end
    fcg = fgrid(bandc); [~, ic] = max(G(bandc)); ncard = fcg(ic);
    nu = [nu0, 2*nu0, ncard];
    C = kt_alias_map(nu, fs, 2*fs/F);
    w_full = kt_noise_floor(dv, fs, [C.bin], 'hann', 4*fs/F);
    % oracle spectral shape of h1, h2 from the full-rate record (unaliased at 44 fps): full-rate equal-slot schedule
    % (kt_estimate_timing_map, as G0/C5), free images, principal shared real image, coefficients g_h
    r0 = kt_recon_matrix(J, w_full, 'noser', 0.03); A0 = r0.H + r0.lam2*r0.RtR;
    assert(all([C.ell] == 0), 'run_G1_SI: HFOV components not unaliased at the full rate');
    Yf = kt_spectrum(dv, fs, [C.bin], 'hann');
    P0 = struct('n_stim', S, 'mode', 'per_stim', 'duty', 1, 'shift', 0, 'dir', 1);
    Pe = kt_estimate_timing_map(Yf, [C.signed], stim, kidx, fs, P0, cfg.rec.duty_grid, r0);
    Pf = P0; Pf.duty = Pe.duty; Pf.shift = Pe.shift; Pf.dir = Pe.dir;
    tauf = kt_timing_model(stim, kidx, fs, Pf);
    X1 = kt_solve(r0, Yf(:, 1), tauf, nu(1)); X2 = kt_solve(r0, Yf(:, 2), tauf, nu(2));
    Xr = [real(X1), imag(X1), real(X2), imag(X2)]; K0 = Xr.' * A0 * Xr; K0 = (K0 + K0.')/2;
    [V0, E0] = eig(K0); [lm0, i0] = max(diag(E0)); x0 = Xr * V0(:, i0);
    gfull = [x0.' * A0 * X1, x0.' * A0 * X2] / (x0.' * A0 * x0);
    fprintf(['HFOV full-rate shape: schedule duty %.4f shift %d dir %+d; shared real image explains %.4f of the A-norm of the ' ...
             'h1/h2 images; g = %s\n'], Pf.duty, Pf.shift, Pf.dir, lm0/trace(K0), mat2str(gfull, 6));
    fsh = op('hfov_shape.csv', 'offset,duty_full,shift_full,dir_full,shared_fraction,g1_re,g1_im,g2_re,g2_im');
    fr = fs/D; Cd = kt_alias_map(nu, fr, 2*fr/floor(F/D)); bins = [Cd.bin]; sig0 = [Cd.signed];
    BN = {'true_oracle', 'mirror', 'same_sign'}; nuB = [nu0, fr - nu0, nu0 + fr];
    SB = zeros(3, 3);
    for bb = 1:3, Cb = kt_alias_map([nuB(bb), 2*nuB(bb)], fr, 1e-9); SB(bb, :) = [Cb.signed, Cd(3).signed]; end
    assert(max(abs(SB(1, :) - sig0)) == 0, 'run_G1_SI: HFOV true branch differs from the record alias map');
    fprintf('HFOV: nu0 %.17g Hz, cardiac %.17g Hz, bins at %g fps %s\n', nu0, ncard, fr, mat2str(bins, 8));
    grp = stim(:); Sq = max(grp); DIRS = [1 -1];
    VS = zeros(Sq, 2, S);
    for a = 1:2
        for c = 0:S-1
            u = kt_timing_model(stim, kidx, fr, struct('n_stim', S, 'mode', 'per_stim', 'duty', 1, 'shift', c, 'dir', DIRS(a)));
            VS(:, a, c+1) = accumarray(grp, u, [Sq 1], @max);
        end
    end
    dg = 0:0.01:0.75; nd = numel(dg); BOUNDS = [0.5 0.75];
    TG = grid_cols(VS, dg);
    PG = readtable(LOCK{2}, 'Delimiter', ',', 'VariableNamingRule', 'preserve', 'TextType', 'char');
    WN = {'full', 'low'}; AL = [0.01 0.03 0.1];
    fho = op('hfov.csv', ['offset,W,alpha,constraint,branch,nu_branch,duty_domain_max,phi_grid,phi_ref,dir_ref,shift_ref,' ...
        'duty_ref,duty_ref_x_D,at_bound,sens,cost_h12_or_h1,cost_other,free_gate_rel']);
    frk = op('hfov_rank.csv', 'offset,W,alpha,constraint,duty_domain_max,branch,rank,phi,gap_to_best,eps,class');
    OFF = 0:D-1; if bench, OFF = 0; end
    for o = OFF
        dvd = dv(:, 1+o:D:end); Fd = size(dvd, 2);
        w_low = kt_noise_floor(dvd, fr, abs(mod(nu + fr/2, fr) - fr/2), 'hann', 4*fr/Fd);
        Y = kt_spectrum(dvd, fr, bins, 'hann');
        go = gfull .* exp(1i*2*pi*nu(1:2)*o/fs);                 % shape at the time origin of offset o
        fprintf(fsh, '%d,%.12f,%d,%d,%.6f,%.12g,%.12g,%.12g,%.12g\n', o, Pf.duty, Pf.shift, Pf.dir, lm0/trace(K0), ...
            real(go(1)), imag(go(1)), real(go(2)), imag(go(2)));
        GRPS = {{}, {1, 2, 3}, {[1 2], 3}, {struct('bins', [1 2], 'shape', go), 3}};
        for wi = 1:2
            for ai = 1:3
                rec = kt_recon_matrix(J, pf(wi == 1, w_full, w_low), 'noser', AL(ai));
                Q = kt_shared_prep(rec, Y, grp);
                ZZ = cell(3, NK);
                for bb = 1:3
                    s = SB(bb, :);
                    % gate: free grid profile (min over direction and shift per duty) = locked T5 profile_grid.csv
                    Pfg = kt_phi_shared(Q, s, TG, {});
                    pmin = min(reshape(Pfg, 2*S, nd), [], 1);
                    rows = PG.offset == o & strcmp(PG.W, WN{wi}) & abs(PG.alpha - AL(ai)) < 1e-12 & strcmp(PG.segment, 'all') ...
                           & strcmp(PG.model, 'per_stim') & strcmp(PG.branch, BN{bb});
                    lk = sortrows([PG.duty_r(rows), PG.phi_min(rows)], 1);
                    assert(size(lk, 1) == nd && max(abs(lk(:, 1).' - dg)) < 1e-9, 'run_G1_SI: locked HFOV profile rows missing');
                    grel = max(abs(pmin - lk(:, 2).') ./ max(1, abs(lk(:, 2).')));
                    if ~(grel <= 1e-8)
                        fclose('all'); diary off;
                        error('run_G1_SI: HFOV free gate %.3g (offset %d, W %s, alpha %g, %s), see %s', grel, o, WN{wi}, AL(ai), BN{bb}, out);
                    end
                    for k = 1:NK
                        Pg = pf(k == 1, Pfg, []); if k > 1, Pg = kt_phi_shared(Q, s, TG, GRPS{k}); end
                        fun = @(T) kt_phi_shared(Q, s, T, GRPS{k});
                        for bi = 1:2
                            z = refine_best(fun, Pg, VS, dg, BOUNDS(bi), S);
                            [~, ~, cst] = kt_phi_shared(Q, s, z.T, GRPS{k});
                            if isempty(cst), c1 = 0; c2 = 0; else, c1 = cst(1); c2 = sum(cst(2:end)); end
                            if bi == 1, ZZ{bb, k} = z; else, ZZ{bb, k}(bi) = z; end
                            fprintf(fho, '%d,%s,%g,%s,%s,%.17g,%g,%.17g,%.17g,%d,%d,%.12f,%.12f,%d,%.3g,%.17g,%.17g,%.3g\n', ...
                                o, WN{wi}, AL(ai), CN{k}, BN{bb}, nuB(bb), BOUNDS(bi), z.pg, z.phi, DIRS(z.ia), z.icc - 1, ...
                                z.x, z.x*D, z.x >= BOUNDS(bi) - 1e-6, z.sens, c1, c2, grel);
                        end
                    end
                end
                for k = 1:NK
                    for bi = 1:2
                        ph = arrayfun(@(bb) ZZ{bb, k}(bi).phi, 1:3); sn = arrayfun(@(bb) ZZ{bb, k}(bi).sens, 1:3);
                        [~, ord] = sort(ph); best = ph(ord(1));
                        for rnk = 1:3
                            bb = ord(rnk); gap = ph(bb) - best; e = 10*max([sn(bb), sn(ord(1)), 1e-9*abs(best)]);
                            if rnk == 1
                                gap2 = ph(ord(2)) - best; e2 = 10*max([sn(ord(2)), sn(ord(1)), 1e-9*abs(best)]);
                                c = pf(gap2 > e2, 'preferred', 'tied_best');
                            else
                                c = pf(gap > e, 'worse', 'tied_best');
                            end
                            fprintf(frk, '%d,%s,%g,%s,%g,%s,%d,%.17g,%.17g,%.3g,%s\n', o, WN{wi}, AL(ai), CN{k}, BOUNDS(bi), ...
                                BN{bb}, rnk, ph(bb), gap, e, c);
                        end
                        if wi == 1 && ai == 2
                            fprintf('HFOV offset %d (W full, alpha 0.03) %-10s domain <= %.2f: %s\n', o, CN{k}, BOUNDS(bi), ...
                                strjoin(arrayfun(@(r) sprintf('%s %.6g', BN{ord(r)}, ph(ord(r)) - best), 1:3, 'UniformOutput', false), ' | '));
                        end
                    end
                end
            end
        end
        fprintf('HFOV offset %d done, elapsed %.1f min\n', o, toc(t_all)/60);
    end
    fclose(fho); fclose(frk); fclose(fsh);
end

for f = {'t3_hyp.csv', 't3_dec.csv', 't3_affine.csv', 'hfov.csv', 'hfov_rank.csv', 'hfov_shape.csv'}
    p = fullfile(out, f{1});
    if exist(p, 'file'), h = fopen(p); b = fread(h, inf, '*uint8'); fclose(h); fprintf('sha256 %s %s\n', kt_hash(b), f{1}); end
end
fprintf('run_G1_SI: %.1f min\n', toc(t_all)/60);
diary off;

% ======================================================================= local functions
function fid = fopen_hdr(name, hdr)
fid = fopen(name, 'w'); fprintf(fid, '%s\n', hdr);
end

function TG = grid_cols(V, dg)
% S x (2*S*nd) slot times, column order (direction, shift, duty) as ndgrid(1:2, 0:S-1, 1:nd)
[S, na, nc] = size(V); nd = numel(dg);
TG = zeros(S, na*nc*nd); k = 0;
for kd = 1:nd
    for c = 1:nc
        for a = 1:na
            k = k + 1; TG(:, k) = dg(kd) * V(:, a, c);
        end
    end
end
end

function z = refine_best(fun, Pg, V, dg, bd, S)
% grid optimum inside duty <= bd, then fminbnd on duty for the 4 best (direction, shift); sens = |difference|
% between two refinement brackets (+-0.01 and +-0.02) of the reported (direction, shift)
nd = numel(dg); P3 = reshape(Pg, 2, S, nd); P3(:, :, dg > bd + 1e-12) = inf;
[m2, k2] = min(P3, [], 3); [pg, q0] = min(m2(:));
[~, o] = sort(m2(:)); cand = o(1:4).';
opts = optimset('TolX', 1e-10, 'Display', 'off');
z.pg = pg; z.phi = inf;
for q = cand
    [ia, icc] = ind2sub([2 S], q); d0 = dg(k2(q)); v = V(:, ia, icc);
    f1 = @(x) fun(x * v);
    [x1, p1] = fminbnd(f1, max(0, d0 - 0.01), min(bd, d0 + 0.01), opts);
    [x2, p2] = fminbnd(f1, max(0, d0 - 0.02), min(bd, d0 + 0.02), opts);
    pv = [m2(q), p1, p2]; xv = [d0, x1, x2]; [pb, kb] = min(pv);
    if pb < z.phi
        z.phi = pb; z.x = xv(kb); z.ia = ia; z.icc = icc; z.sens = abs(p1 - p2); z.T = z.x * v;
    end
end
if ~isfield(z, 'x')                                  % all candidates infinite cannot happen inside the domain
    [ia, icc] = ind2sub([2 S], q0); z.x = dg(k2(q0)); z.ia = ia; z.icc = icc; z.sens = 0; z.T = z.x * V(:, ia, icc);
end
end

function c = cls(gap, e)
if gap > e, c = 'true_preferred'; elseif gap < -e, c = 'alt_preferred'; else, c = 'unresolved'; end
end

function summarize_t3(fdec, faff)
T = readtable(fdec, 'Delimiter', ',', 'TextType', 'char', 'VariableNamingRule', 'preserve');
fprintf('\nT3 decisions (refined; true hypothesis vs best alternative):\n');
fprintf('%-5s %-11s %-6s %6s %6s %6s %12s\n', 'case', 'constraint', 'domain', 'true', 'unres', 'alt', 'median gap');
[G, gc, gk, gd] = findgroups(T.('case'), T.constraint, T.duty_domain_max);
for g = 1:max(G)
    r = G == g;
    fprintf('%-5s %-11s %-6g %6d %6d %6d %12.4g\n', gc{g}, gk{g}, gd(g), nnz(strcmp(T.class(r), 'true_preferred')), ...
        nnz(strcmp(T.class(r), 'unresolved')), nnz(strcmp(T.class(r), 'alt_preferred')), median(T.gap(r)));
end
if exist(faff, 'file')
    A = readtable(faff, 'Delimiter', ',', 'TextType', 'char', 'VariableNamingRule', 'preserve');
    if height(A)
        fprintf('\nExact transforms (alternative at the transformed true schedule vs true at the true schedule):\n');
        [G, gc, gk, gb] = findgroups(A.('case'), A.constraint, A.branch);
        for g = 1:max(G)
            r = G == g; fprintf('%-5s %-11s %-7s n %4d  max rel diff %.3g  median %.3g\n', gc{g}, gk{g}, gb{g}, nnz(r), ...
                max(A.rel_diff(r)), median(A.rel_diff(r)));
        end
    end
end
end

function s = pf(c, a, b)
if c, s = a; else, s = b; end
end
