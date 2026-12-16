% run_G1_recip_export  Export the HFOV native-row mapping and spectrum behind G1_recip_diag (Reviewer 2, R-RC03, 2026-12-12).
% No new forward experiment: same record, same inverse model and the same calls as run_G1_recip_diag part 2.
% Writes runs/G1_recip_export_<time>/: hfov_native_rows.csv (one row per nominal measurement: index, injection, position,
%   reciprocal partner, stored flag, stored column of the record, partner stored flag, reciprocal row discrepancy),
%   hfov_sv.csv (singular values of the stored-row Jacobian and of the full nominal Jacobian), console.txt with SHA-256 of
%   every dependency (code files, the .get record).
%
% Author: Hoang Nhut Huynh

cd(fileparts(mfilename('fullpath')));
kt_addpaths;
base = kt_config(); base.save_figs = false; base.save_mat = false;
base.rec.eidors_temporal = {'time_prior'}; base.real.extra_search = {}; base.decim.low = struct('margin', 3);
if isempty(base.eidors_startup), base.eidors_startup = fullfile(fileparts(pwd), 'eidors-v3.12-ng', 'eidors', 'startup.m'); end
kt_init_eidors(base);
out = fullfile('runs', ['G1_recip_export_' datestr(now, 'yyyymmdd_HHMMSS')]);
assert(~exist(out, 'dir'), 'run_G1_recip_export: %s exists', out); mkdir(out);
diary(fullfile(out, 'console.txt'));
R = kt_r2_records(base); cfg = R(strcmp({R.name}, 'hfov')).cfg;
deps = [cellfun(@which, {'run_G1_recip_export', 'run_G1_recip_diag', 'kt_read_goe_raw', 'kt_match_rows', 'kt_build_models', ...
    'kt_r2_records', 'kt_config'}, 'UniformOutput', false), cfg.real.files];
for i = 1:numel(deps)
    f = fopen(deps{i}); b = fread(f, inf, '*uint8'); fclose(f);
    fprintf('sha256 %s %s\n', kt_hash(b), deps{i});
end
Mh = kt_build_models(cfg, false); Ih = Mh.inv; J = Ih.J; M = size(J, 1);
fm = Ih.fmdl; key = zeros(0, 4);
for s = 1:numel(fm.stimulation)
    sp = full(fm.stimulation(s).stim_pattern); mp = full(fm.stimulation(s).meas_pattern);
    for k = 1:size(mp, 1), key(end+1, :) = [sort([find(sp > 0), find(sp < 0)]), sort([find(mp(k, :) > 0), find(mp(k, :) < 0)])]; end %#ok<AGROW>
end
partner = zeros(M, 1);
for m = 1:M
    k = find(all(key(:, 1:2) == key(m, 3:4), 2) & all(key(:, 3:4) == key(m, 1:2), 2));
    assert(numel(k) == 1, 'run_G1_recip_export: row %d has %d reciprocal rows', m, numel(k)); partner(m) = k;
end
[~, pairs] = kt_read_goe_raw(cfg.real.files, cfg.acq.n_elec);
mrow = kt_match_rows(fm, pairs);
col = zeros(M, 1); col(mrow) = 1:numel(mrow);                  % stored column of the record (0 = not stored)
f = fopen(fullfile(out, 'hfov_native_rows.csv'), 'w');
fprintf(f, 'row,injection,position,drive_e1,drive_e2,meas_e1,meas_e2,partner,stored,stored_column,partner_stored,rowdiff_plus\n');
for m = 1:M
    fprintf(f, '%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%.3g\n', m, Ih.stim_idx(m), Ih.k_idx(m), key(m, :), partner(m), col(m) > 0, col(m), ...
        col(partner(m)) > 0, norm(J(m, :) - J(partner(m), :))/norm(J(m, :)));
end
fclose(f);
s1 = svd(J(mrow, :)); s2 = svd(J);
f = fopen(fullfile(out, 'hfov_sv.csv'), 'w'); fprintf(f, 'k,sigma_stored_rows,sigma_all_nominal_rows\n');
for k = 1:M, fprintf(f, '%d,%.17g,%.17g\n', k, s1(min(k, end))*(k <= numel(s1)), s2(k)); end
fclose(f);
fprintf('HFOV: %d nominal rows, %d stored; pairs with 0/1/2 stored rows %d/%d/%d; rank(1e-10 sigma_1) stored %d, nominal %d; sigma_min/sigma_1 stored %.3g\n', ...
    M, numel(mrow), sum(~col & ~col(partner))/2, sum(xor(col > 0, col(partner) > 0))/2, sum(col > 0 & col(partner) > 0)/2, ...
    nnz(s1 > 1e-10*s1(1)), nnz(s2 > 1e-10*s2(1)), s1(end)/s1(1));
diary off;
