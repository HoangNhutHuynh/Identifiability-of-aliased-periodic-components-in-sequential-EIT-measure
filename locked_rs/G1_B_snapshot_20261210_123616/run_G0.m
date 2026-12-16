% run_G0  Gate G0 audit (Reviewer 2, 2026-12-08): frequency provenance, physical duty, FTC rows.
% Metrics only, no figures. Writes, in runs/:
%   G0_<variant>.csv      long rows: tag, record, param, pvalue, component, method, metric, value
%                         (includes per-offset nu_hat, nu_ref, freq_err_rel, alias_ok, abstain)
%   G0_manifest.csv       inference provenance per variant, record, offset, target (no reference values)
%   G0_snapshot_<time>/   frozen copy of the code used, MATLAB/EIDORS versions, unit-test log
% Variants (one factor at a time, then cumulative; everything else as in Table III):
%   V0  legacy: full-rate frequencies, unconstrained duty, native FTC (reciprocity-completed rows)
%   V1  low-rate-only frequencies and noise weights            (frequency provenance only)
%   V2  duty <= 1/D inside the schedule fit                    (duty only)
%   V3a adapted FTC on the stored rows, FTC timing assumption  (reciprocal copies removed)
%   V3b adapted FTC on the stored rows, true timing (duty 1/D) (FTC timing corrected)
%   V4  oracle frequencies + duty bound + V3b FTC              (all corrections, oracle)
%   V5  low-rate frequencies + duty bound + V3b FTC            (all corrections, low-rate-only)
% Locked before running: bands in kt_r2_records (c.decim.low), abstention margin 3,
% alpha 0.03, NOSER, Hann, tol_factor 2, D = 2. Do not change them after seeing results.
% Approximate run time: 20-30 min per variant (9 records).
%
% Author: Hoang Nhut Huynh

cd(fileparts(mfilename('fullpath')));
kt_addpaths;
if ~exist('RUN', 'var'), RUN = {'V0', 'V1', 'V2', 'V3a', 'V3b', 'V4', 'V5'}; end   % e.g. RUN = {'V1'}; run_G0
if ~exist('runs', 'dir'), mkdir('runs'); end

base = kt_config();
base.save_figs = false; base.save_mat = false;
base.rec.eidors_temporal = {'time_prior'};
base.real.extra_search = {};
base.decim.low = struct();
base.decim.low.margin = 3;
kt_init_eidors(base);

% --- freeze: code snapshot, versions, unit tests (stop on failure)
snap = fullfile('runs', ['G0_snapshot_' datestr(now, 'yyyymmdd_HHMMSS')]);
mkdir(snap);
files = [dir('core/*.m'); dir('exp/*.m'); dir('eidors/*.m'); dir('*.m')];
for i = 1:numel(files), copyfile(fullfile(files(i).folder, files(i).name), snap); end
diary(fullfile(snap, 'unit_tests_and_versions.txt'));
v = ver; fprintf('%s %s\n', v(strcmp({v.Name}, 'MATLAB')).Name, version);
try, fprintf('EIDORS %s\n', eidors_obj('eidors_version')); catch, fprintf('EIDORS version: not reported\n'); end
fprintf('RUN = %s\n', strjoin(RUN, ' '));
ok = kt_test_g0();
diary off;
assert(ok, 'run_G0: unit tests failed, see %s', snap);

V = { 'V0',  'full', inf, 'native';
      'V1',  'low',  inf, 'native';
      'V2',  'full', 1,   'native';
      'V3a', 'full', inf, 'stored';
      'V3b', 'full', inf, 'truetime';
      'V4',  'full', 1,   'truetime';
      'V5',  'low',  1,   'truetime' };
R = kt_r2_records(base);
% FTC timing source (no hardware timestamps exist for these records)
ftc_src = struct('native', 'FTC uniform 208 slots over the analysed frame; model row order; reciprocal copies', ...
                 'stored', 'FTC uniform slots over the analysed frame; device order; stored rows', ...
                 'truetime', 'nominal device sequence over the original frame (duty 1/D); stored rows');
fm = fopen(fullfile('runs', 'G0_manifest.csv'), 'a');
if ftell(fm) == 0
    fprintf(fm, ['variant,record,subject,offset,target,f_source,nu_hat,beta,signed,alias_order,status,candidates,' ...
                 'margin,duty_x_D,schedule_source,shift,dir,weights_source,M_used,ftc_mode,Fd,duty_max,' ...
                 'candidate_objectives,ftc_timing_source\n']);
end
for k = 1:size(V, 1)
    if ~any(strcmp(RUN, V{k, 1})), continue; end
    fid = fopen(fullfile('runs', ['G0_' V{k, 1} '.csv']), 'a');
    for r = 1:numel(R)
        cfg = R(r).cfg;
        cfg.decim.low.margin = base.decim.low.margin;
        cfg.decim.freq_source = V{k, 2}; cfg.decim.duty_max = V{k, 3}; cfg.decim.ftc = V{k, 4};
        cfg.tag = ['G0_' V{k, 1} '_' R(r).name]; cfg.notes = ['G0 audit ' V{k, 1}];
        try
            out = kt_exp_decim(cfg);
        catch err                    % erratum G0-E1: release the CSV files so a failed run can be archived
            fclose(fid); fclose(fm);
            rethrow(err);
        end
        kt_write_rows(fid, cfg.tag, R(r).name, out.rows);
        for i = 1:size(out.manifest, 1)
            m = out.manifest(i, :);
            fprintf(fm, '%s,%s,%s,%d,%s,%s,%.6f,%.6f,%.6f,%d,%s,%s,%.4g,%.4f,%s,%g,%g,%s,%d,%s,%d,%g,%s,%s\n', ...
                V{k, 1}, R(r).name, cfg.subject, m{1}, m{2}, m{3}, m{4}, m{5}, m{6}, m{7}, m{8}, m{9}, ...
                m{10}, m{11}, m{12}, m{13}, m{14}, m{15}, m{16}, m{17}, m{18}, V{k, 3}, m{19}, ftc_src.(V{k, 4}));
        end
    end
    fclose(fid);
    fprintf('G0 %s done\n', V{k, 1});
end
fclose(fm);
