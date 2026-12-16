% run_G1_gate  G1 gates A0 / A0-H and T1 / T2 (Reviewer 2, 2026-12-09).
% Protocol: manuscript/R2/G1/G1_protocol_lock.md and G1_protocol_addendum_1.md (addendum wins).
% A0 / A0-H : STR and STR-H (exp/kt_str_solve.m) against kt_solve, random J (M 64, N 10) and
%             real J (c2c2, M 208, N 576). T1 / T2: mirror and same-sign families, random J
%             (M 208 = 16 x 13, N 20), per_stim and per_meas.
% Writes, in runs/: G1_gate_A0.csv, G1_gate_T.csv, G1_snapshot_<time>/ (code, sha256, console).
% Metrics only, no figures. A1-A5, G1-B, T3-T5 stay on HOLD until both gates pass.
% Approximate run time: 5-10 min (cond of the 3456 x 3456 real-J matrices, T grid search).
%
% Author: Hoang Nhut Huynh

cd(fileparts(mfilename('fullpath')));
kt_addpaths;
if ~exist('runs', 'dir'), mkdir('runs'); end
base = kt_config();
base.save_figs = false; base.save_mat = false;
kt_init_eidors(base);

snap = fullfile('runs', ['G1_snapshot_' datestr(now, 'yyyymmdd_HHMMSS')]);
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
ok0 = kt_test_g0();
if ~ok0, diary off; error('run_G1_gate: kt_test_g0 failed, see %s', snap); end

% --- A0 / A0-H
S = 16;
rng(3); stim = repelem((1:S)', 4); kidx = repmat((1:4)', S, 1);
[A1, okA1] = kt_test_g1A0(randn(S*4, 10), stim, kidx, 'random');
Mdl = kt_build_models(base, false);
[A2, okA2] = kt_test_g1A0(Mdl.inv.J, Mdl.inv.stim_idx, Mdl.inv.k_idx, 'c2c2');
kt_write_struct(fullfile('runs', 'G1_gate_A0.csv'), [A1, A2]);

% --- T1 / T2
rng(5); stim = repelem((1:S)', 13); kidx = repmat((1:13)', S, 1);
[T, okT] = kt_test_g1T(randn(S*13, 20), stim, kidx, 'random');
kt_write_struct(fullfile('runs', 'G1_gate_T.csv'), T);

fprintf('\nGATE A0 random J: %d | GATE A0 c2c2: %d | GATE T: %d\n', okA1, okA2, okT);
for f = {'G1_gate_A0.csv', 'G1_gate_T.csv'}
    h = fopen(fullfile('runs', f{1})); b = fread(h, inf, '*uint8'); fclose(h);
    fprintf('sha256 %s %s\n', kt_hash(b), f{1});
end
diary off;
if ~(okA1 && okA2 && okT), error('run_G1_gate: gate not passed, see %s', snap); end
