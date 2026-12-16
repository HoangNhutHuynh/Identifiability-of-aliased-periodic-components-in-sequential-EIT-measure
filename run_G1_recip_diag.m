% run_G1_recip_diag  EXPLORATORY reciprocity diagnostic on existing models (Reviewer 2 full-text audit 2026-12-12, sec. 3-4).
% Checks the reviewer's conditional algebra on the project's own Jacobians; not a gate, not a new simulation, no rerun of
% G1-A/B, no change to G0 frequencies, no priority claim. Not a validated physical frequency-selection experiment.
% Fixed before any output was seen:
%   numerical rank = number of singular values > 1e-10 * sigma_1 (MATLAB default rank also printed);
%   noise weights W = I (equal weights; the whitened operator equals the plain one);
%   acquisition: locked G1 schedule per_stim, duty 0.9, shift 0, dir +1, 44 fps;
%   collisions (signed Hz): A2 (+11, -33), A3 (+2, -42) [q = -1]; illustrative q = -2 (+11, -77), q = -3 (+11, -121);
%   alternative hypothesis for the range test: first line moved by one frame rate, (s1 + 44, s2) (same signed bin);
%   random complex images, rng(1).
% Part 1, c2c2 (simulation inverse model, 208 rows): reciprocal pair mapping (drive pair <-> measuring pair) and polarity,
%   relative row discrepancy, singular spectrum and rank of J0 (one row per pair, lower row index), per pair and case:
%   normalised delay, |det B| against 2|sin(pi q f_r dtau)|, singular values and condition of B against
%   sqrt((1+|cos|)/(1-|cos|)); rank of the stacked operator [D1 J, D2 J] with all rows and with J0 rows only, against
%   sum_p rank(B_p); range-projection residual of data from hypothesis H onto range(A_H') (two-line and single-line).
% Part 2, HFOV record (pig_23kg inverse model): which of the 208 nominal rows are acquired (native) and whether they hold
%   one row per reciprocal pair; reciprocal completion is not counted as measurement.
% Output runs/G1_recip_diag_<time>/: pairs.csv, summary.csv, sv_J0.csv, console.txt.
%
% Author: Hoang Nhut Huynh

cd(fileparts(mfilename('fullpath')));
kt_addpaths;
base = kt_config(); base.save_figs = false; base.save_mat = false;
base.rec.eidors_temporal = {'time_prior'}; base.real.extra_search = {}; base.decim.low = struct('margin', 3);
if isempty(base.eidors_startup), base.eidors_startup = fullfile(fileparts(pwd), 'eidors-v3.12-ng', 'eidors', 'startup.m'); end
kt_init_eidors(base);
out = fullfile('runs', ['G1_recip_diag_' datestr(now, 'yyyymmdd_HHMMSS')]);
assert(~exist(out, 'dir'), 'run_G1_recip_diag: %s exists', out); mkdir(out);
copyfile([mfilename('fullpath') '.m'], out);
diary(fullfile(out, 'console.txt'));
fprintf('run_G1_recip_diag (EXPLORATORY), output %s\n', out);
RTOL = 1e-10; nrank = @(x) nnz(x > RTOL*x(1));                % x: singular values, descending
fsm = fopen(fullfile(out, 'summary.csv'), 'w'); fprintf(fsm, 'part,case,item,value\n');
put = @(pt, cs, it, v) fprintf(fsm, '%s,%s,%s,%.17g\n', pt, cs, it, v);

% ================= Part 1: c2c2 =================
Mdl = kt_build_models(base, false); I = Mdl.inv; J = I.J; [M, N] = size(J);
partner = recip_partner(I.fmdl);
half = find((1:M).' < partner); P = numel(half); J0 = J(half, :);
rd = zeros(P, 2);
for p = 1:P
    a = half(p); b = partner(a);
    rd(p, :) = [norm(J(a, :) - J(b, :)), norm(J(a, :) + J(b, :))] / norm(J(a, :));
end
s0 = svd(J0); sJ = svd(J);
f = fopen(fullfile(out, 'sv_J0.csv'), 'w'); fprintf(f, 'k,sigma_J0,sigma_J\n');
for k = 1:numel(sJ), fprintf(f, '%d,%.17g,%.17g\n', k, s0(min(k, end))*(k <= numel(s0)), sJ(k)); end
fclose(f);
fprintf('c2c2: M %d, N %d, reciprocal pairs %d\n', M, N, P);
fprintf('row discrepancy |J_a - J_b|/|J_a|: max %.3g (polarity +); |J_a + J_b|/|J_a|: min %.3g\n', max(rd(:, 1)), min(rd(:, 2)));
fprintf('rank (cutoff %g sigma_1 / MATLAB default): J %d / %d, J0 %d / %d; sigma_P(J0)/sigma_1 %.3g\n', RTOL, nrank(sJ), rank(J), ...
    nrank(s0), rank(J0), s0(end)/s0(1));
put('c2c2', 'all', 'n_pairs', P); put('c2c2', 'all', 'max_rowdiff_plus', max(rd(:, 1))); put('c2c2', 'all', 'min_rowdiff_minus', min(rd(:, 2)));
put('c2c2', 'all', 'rank_J', nrank(sJ)); put('c2c2', 'all', 'rank_J0', nrank(s0)); put('c2c2', 'all', 'sigmaP_over_sigma1_J0', s0(end)/s0(1));
fs = 44;
tau = kt_timing_model(I.stim_idx, I.k_idx, fs, struct('n_stim', I.n_stim, 'mode', 'per_stim', 'duty', 0.9, 'shift', 0, 'dir', 1));
CASES = {'A2', 11, -33; 'A3', 2, -42; 'q-2', 11, -77; 'q-3', 11, -121};
fpr = fopen(fullfile(out, 'pairs.csv'), 'w');
fprintf(fpr, ['case,pair,row_a,row_b,inj_a,inj_b,dtau_over_T,rowdiff_plus,rowdiff_minus,absdet,absdet_formula,' ...
    'sv1,sv2,cond,cond_formula\n']);
rng(1); X = complex(randn(N, 2), randn(N, 2));
Dm = @(s) exp(1i*2*pi*s*tau);
for ci = 1:size(CASES, 1)
    [cn, s1, s2] = CASES{ci, :}; q = (s2 - s1)/fs;
    assert(abs(q - round(q)) < 1e-12 && round(q) ~= 0, 'run_G1_recip_diag: %s is not an exact collision', cn);
    rB = 0; dmin = inf; cmax = 0; emax = 0;
    for p = 1:P
        a = half(p); b = partner(a); dt = tau(b) - tau(a);
        B = [exp(1i*2*pi*s1*tau(a)), exp(1i*2*pi*s2*tau(a)); exp(1i*2*pi*s1*tau(b)), exp(1i*2*pi*s2*tau(b))];
        sb = svd(B); cs = abs(cos(pi*q*fs*dt));
        df = 2*abs(sin(pi*q*fs*dt)); cf = sqrt((1 + cs)/max(1 - cs, realmin));
        fprintf(fpr, '%s,%d,%d,%d,%d,%d,%.12f,%.3g,%.3g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n', cn, p, a, b, I.stim_idx(a), ...
            I.stim_idx(b), dt*fs, rd(p, 1), rd(p, 2), abs(det(B)), df, sb(1), sb(2), sb(1)/sb(2), cf);
        rB = rB + nrank(sb); dmin = min(dmin, abs(det(B))); cmax = max(cmax, sb(1)/sb(2)); emax = max(emax, abs(abs(det(B)) - df));
    end
    AH = [Dm(s1) .* J, Dm(s2) .* J]; AA = [Dm(s1 + fs) .* J, Dm(s2) .* J];
    sA = svd(AH); sA0 = svd(AH(half, :)); sAA = svd(AA); sAA0 = svd(AA(half, :));
    y = AH*X(:); y0 = y(half);
    r2 = rres(AA, y, RTOL); r2h = rres(AA(half, :), y0, RTOL);
    y1 = Dm(s1) .* (J*X(:, 1));                               % single line at s1, alternative s1 + 44
    da = Dm(s1 + fs); r1 = rres(da .* J, y1, RTOL); r1h = rres(da(half) .* J(half, :), y1(half), RTOL);
    fprintf(['%s (s %+g, %+g Hz, q %d): min|det B| %.4g, max cond %.4g, |numeric-formula| %.2g; sum rank B_p %d; rank [D1J D2J] ' ...
        'all rows %d (MATLAB %d), J0 rows %d; alt (%+g, %+g): rank %d / %d\n'], cn, s1, s2, round(q), dmin, cmax, emax, rB, ...
        nrank(sA), rank(AH), nrank(sA0), s1 + fs, s2, nrank(sAA), nrank(sAA0));
    fprintf('   range residual of H data on range(H''): two lines all rows %.3g, J0 rows %.3g; one line all rows %.3g, J0 rows %.3g\n', ...
        r2, r2h, r1, r1h);
    V = {'q', round(q); 'min_absdet', dmin; 'max_cond_B', cmax; 'max_det_formula_err', emax; 'sum_rank_B', rB; ...
         'rank_A_all', nrank(sA); 'rank_A_J0rows', nrank(sA0); 'rank_Aalt_all', nrank(sAA); 'rank_Aalt_J0rows', nrank(sAA0); ...
         'sigmaMin_over_sigma1_A_all', sA(min(M, end))/sA(1); 'range_resid_2line_all', r2; 'range_resid_2line_J0rows', r2h; ...
         'range_resid_1line_all', r1; 'range_resid_1line_J0rows', r1h};
    for k = 1:size(V, 1), put('c2c2', cn, V{k, 1}, V{k, 2}); end
end
fclose(fpr);

% ================= Part 2: HFOV native rows =================
R = kt_r2_records(base); cfg = R(strcmp({R.name}, 'hfov')).cfg;
Mh = kt_build_models(cfg, false); Ih = Mh.inv;
ph = recip_partner(Ih.fmdl);
[~, pairs] = kt_read_goe_raw(cfg.real.files, cfg.acq.n_elec);
mrow = kt_match_rows(Ih.fmdl, pairs);
nat = false(size(Ih.J, 1), 1); nat(mrow) = true;
hp = find((1:numel(ph)).' < ph); cnt = nat(hp) + nat(ph(hp));
rdh = arrayfun(@(a) norm(Ih.J(a, :) - Ih.J(ph(a), :))/norm(Ih.J(a, :)), hp);
sh = svd(Ih.J(mrow, :));
fprintf(['HFOV (pig_23kg): nominal rows %d, acquired %d (unique %d); pairs with 0/1/2 acquired rows: %d/%d/%d; ' ...
    'max reciprocal row discrepancy %.3g; rank of acquired rows %d (MATLAB %d)\n'], numel(ph), numel(mrow), numel(unique(mrow)), ...
    nnz(cnt == 0), nnz(cnt == 1), nnz(cnt == 2), max(rdh), nrank(sh), rank(Ih.J(mrow, :)));
V = {'rows_nominal', numel(ph); 'rows_acquired', numel(mrow); 'pairs_0_acquired', nnz(cnt == 0); 'pairs_1_acquired', nnz(cnt == 1); ...
     'pairs_2_acquired', nnz(cnt == 2); 'max_rowdiff_plus', max(rdh); 'rank_acquired', nrank(sh)};
for k = 1:size(V, 1), put('hfov', 'native', V{k, 1}, V{k, 2}); end
fclose(fsm);
diary off;

function partner = recip_partner(fm)
% reciprocal row of every measurement: drive pair of one = measuring pair of the other (as unordered pairs)
key = zeros(0, 4);
for s = 1:numel(fm.stimulation)
    sp = full(fm.stimulation(s).stim_pattern); mp = full(fm.stimulation(s).meas_pattern);
    for k = 1:size(mp, 1), key(end+1, :) = [sort([find(sp > 0), find(sp < 0)]), sort([find(mp(k, :) > 0), find(mp(k, :) < 0)])]; end %#ok<AGROW>
end
M = size(key, 1); partner = zeros(M, 1);
for m = 1:M
    k = find(all(key(:, 1:2) == key(m, 3:4), 2) & all(key(:, 3:4) == key(m, 1:2), 2));
    assert(numel(k) == 1, 'run_G1_recip_diag: row %d has %d reciprocal rows', m, numel(k));
    partner(m) = k;
end
assert(isequal(partner(partner), (1:M).') && all(partner ~= (1:M).'), 'run_G1_recip_diag: pairing is not an involution');
end

function r = rres(A, y, rtol)
% relative residual of y after projection onto range(A) (numerical range, cutoff rtol * sigma_1)
[U, S] = svd(A, 'econ'); s = diag(S); U = U(:, s > rtol*s(1));
r = norm(y - U*(U'*y))/norm(y);
end
