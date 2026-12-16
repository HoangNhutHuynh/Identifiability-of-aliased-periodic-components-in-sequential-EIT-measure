% run_export_fig_data  Export the plotted data of the manuscript image figures (Fig. 3 to 5)
% to plain .mat files, so the figures can be redrawn in a consistent IEEE style.
% Reads existing .fig files only; nothing is reconstructed again. About 1 min.
%
% Author: Hoang Nhut Huynh

cd(fileparts(mfilename('fullpath')));
kt_addpaths;
F = { 'runs/20261116_211012_E7decim_FINAL_E7_p1130122/fig_decim_error_main.fig';
      'runs/20261116_211012_E7decim_FINAL_E7_p1130122/fig_decim_main.fig';
      'runs/20261116_211419_E7decim_FINAL_E7_hfov/fig_decim_error.fig';
      'runs/20261116_211419_E7decim_FINAL_E7_hfov/fig_decim_aligned.fig';
      'runs/20261116_211516_E7decim_FINAL_E7_neonate/fig_decim_error.fig';
      'runs/20261116_211516_E7decim_FINAL_E7_neonate/fig_decim_aligned.fig';
      'runs/20261117_131204_E7decim_E10_fig_g10-c005/fig_decim_error.fig';
      'runs/20261117_131204_E7decim_E10_fig_g10-c005/fig_decim_aligned.fig' };
for i = 1:numel(F)
    kt_export_fig_data(fullfile(pwd, F{i}));
end
