% run_C5  G0-Close C5 (Reviewer 2, 2026-12-09): frequency x noise-weight factorial and B c003 sweep.
% Protocol: manuscript/R2/G0_postrun/C5_protocol_lock.md and C5_protocol_addendum_1.md (before running).
% Every variant: duty <= 1/D inside the schedule fit, adapted FTC with nominal timing (as V4/V5),
% alpha 0.03, NOSER, Hann, tol_factor 2, D = 2, abstention margin 3, bands of kt_r2_records.
%   name  frequency  W recon  W schedule  records    role
%   F0    oracle     full     full        all 9      = V4 (rerun: regression check + reference hashes)
%   F1    oracle     low      low         all 9      new
%   F2    low-rate   full     full        all 9      new, hybrid diagnostic (not a low-rate-only pipeline)
%   F3    low-rate   low      low         all 9      = V5 (rerun: regression check + reference hashes)
%   F1z   oracle     low      full        all 9      frozen schedule of F0, only the recon W changes
%   F2z   low-rate   full     low         all 9      frozen schedule of F3, only the recon W changes
%   S5    low-rate   low      low         g08-c003   sweep of line1, settings of V5
%   S4    oracle     full     full        g08-c003   sweep of line1, settings of V4
% Low-rate frequencies always come from kt_lowrate_freq as locked in G0 (its candidate scoring
% uses its own low-rate W), so F2/F2z have the frequencies of F3 and F1/F1z those of F0.
% Writes, in runs/: C5_<name>.csv, C5_manifest.csv, C5_refhash.csv, C5_sweep.csv, C5_snapshot_<time>/
% Metrics only, no figures. Approximate run time: 25 min per factorial variant, 5 min per sweep.
%
% Author: Hoang Nhut Huynh

cd(fileparts(mfilename('fullpath')));
kt_addpaths;
% regression runs F0/F3 first (addendum 1)
if ~exist('RUN', 'var'), RUN = {'F0', 'F3', 'F1', 'F2', 'F1z', 'F2z', 'S5', 'S4'}; end
if ~exist('runs', 'dir'), mkdir('runs'); end

base = kt_config();
base.save_figs = false; base.save_mat = false;
base.rec.eidors_temporal = {'time_prior'};
base.real.extra_search = {};
base.decim.low = struct();
base.decim.low.margin = 3;
kt_init_eidors(base);

% --- freeze: code snapshot, versions, unit tests (stop on failure)
snap = fullfile('runs', ['C5_snapshot_' datestr(now, 'yyyymmdd_HHMMSS')]);
mkdir(snap);
files = [dir('core/*.m'); dir('exp/*.m'); dir('eidors/*.m'); dir('*.m')];
for i = 1:numel(files), copyfile(fullfile(files(i).folder, files(i).name), snap); end
diary(fullfile(snap, 'unit_tests_and_versions.txt'));
v = ver; fprintf('%s %s\n', v(strcmp({v.Name}, 'MATLAB')).Name, version);
try, fprintf('EIDORS %s\n', eidors_obj('eidors_version')); catch, fprintf('EIDORS version: not reported\n'); end
fprintf('RUN = %s\n', strjoin(RUN, ' '));
for i = 1:numel(files)                            % same values as sha256sum of the files
    f = fopen(fullfile(files(i).folder, files(i).name)); b = fread(f, inf, '*uint8'); fclose(f);
    fprintf('sha256 %s %s\n', kt_hash(b), files(i).name);
end
ok = kt_test_g0();
diary off;
assert(ok, 'run_C5: unit tests failed, see %s', snap);

V = { 'F0',  'full', 'full', 'full', {};
      'F1',  'full', 'low',  'low',  {};
      'F2',  'low',  'full', 'full', {};
      'F3',  'low',  'low',  'low',  {};
      'F1z', 'full', 'low',  'full', {};
      'F2z', 'low',  'full', 'low',  {};
      'S5',  'low',  'low',  'low',  {'g08-c003'};
      'S4',  'full', 'full', 'full', {'g08-c003'} };
R = kt_r2_records(base);
fm = opencsv('C5_manifest.csv', ['variant,record,subject,offset,target,f_source,nu_hat,beta,signed,alias_order,status,' ...
    'candidates,margin,duty_x_D,schedule_source,shift,dir,weights_source,M_used,ftc_mode,Fd,duty_max,candidate_objectives\n']);
fh = opencsv('C5_refhash.csv', 'variant,record,item,nu_ref,sha256,norm\n');
fsw = opencsv('C5_sweep.csv', ['variant,record,offset,k_bin,nu,is_run_freq,method,rho,amp,relerr,relerr_noconj,rho_noconj,rho_conj,' ...
    'phase_rad,disc_complex,rho_vs_k0,amp_vs_k0,rss_data,rss_kt_fixed,rss_kt_scaled,rtd_target_fixed_w,' ...
    'rtd_target_scaled_w,rtd_target_fixed_u,rtd_target_scaled_u\n']);
for k = 1:size(V, 1)
    if ~any(strcmp(RUN, V{k, 1})), continue; end
    fid = fopen(fullfile('runs', ['C5_' V{k, 1} '.csv']), 'a');
    for r = 1:numel(R)
        if ~isempty(V{k, 5}) && ~any(strcmp(V{k, 5}, R(r).name)), continue; end
        cfg = R(r).cfg;
        cfg.decim.low.margin = base.decim.low.margin;
        cfg.decim.duty_max = 1; cfg.decim.ftc = 'truetime';
        cfg.decim.freq_source = V{k, 2}; cfg.decim.weights = V{k, 3}; cfg.decim.timing_weights = V{k, 4};
        if V{k, 1}(1) == 'S', cfg.decim.sweep = struct('target', 'line1', 'k', -4:0.25:4); end
        cfg.tag = ['C5_' V{k, 1} '_' R(r).name]; cfg.notes = ['G0-Close C5 ' V{k, 1}];
        try
            out = kt_exp_decim(cfg);
        catch err
            fclose(fid); fclose(fm); fclose(fh); fclose(fsw);
            rethrow(err);
        end
        kt_write_rows(fid, cfg.tag, R(r).name, out.rows);
        for i = 1:size(out.manifest, 1)
            m = out.manifest(i, :);
            fprintf(fm, '%s,%s,%s,%d,%s,%s,%.17g,%.17g,%.17g,%d,%s,%s,%.17g,%.4f,%s,%g,%g,%s,%d,%s,%d,%g,%s\n', ...
                V{k, 1}, R(r).name, cfg.subject, m{1}, m{2}, m{3}, m{4}, m{5}, m{6}, m{7}, m{8}, m{9}, ...
                m{10}, m{11}, m{12}, m{13}, m{14}, m{15}, m{16}, m{17}, m{18}, 1, m{19});
        end
        for i = 1:size(out.refhash, 1)
            h = out.refhash(i, :);
            fprintf(fh, '%s,%s,%s,%.17g,%s,%.17g\n', V{k, 1}, R(r).name, h{1}, h{2}, h{3}, h{4});
        end
        for i = 1:size(out.sweep, 1)
            fprintf(fsw, ['%s,%s' repmat(',%.17g', 1, size(out.sweep, 2)) '\n'], V{k, 1}, R(r).name, out.sweep(i, :));
        end
    end
    fclose(fid);
    fprintf('C5 %s done\n', V{k, 1});
end
fclose(fm); fclose(fh); fclose(fsw);

function f = opencsv(name, header)
f = fopen(fullfile('runs', name), 'a');
if ftell(f) == 0, fprintf(f, header); end
end
