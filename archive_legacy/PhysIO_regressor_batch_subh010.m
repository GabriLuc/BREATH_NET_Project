%-----------------------------------------------------------------------
% TAPAS PhysIO Single-Run Reference Script (Corrected & Parameterized)
% Originally generated via SPM26 Batch Editor on 16-Dec-2026
% Updated with sub-folder & run-specific outputs as the starting point
% for generalizing to all BreathNet subjects/runs.
%-----------------------------------------------------------------------
clear; close all; clc;

%% 1. CONFIGURATION (Single-run variables — ready to become loop variables)
if ispc
    projectRoot = 'P:\3024015.01';
else
    projectRoot = '/project/3024015.01';
end

subID  = 'sub-h010';
sesID  = 'ses-mri01';
runTag = 'run-2';
runID  = sprintf('%s_%s', subID, runTag);
nScans = 1063;  % Exact BOLD volumes for sub-h010 run-2

% Input folder (from BM_output) and subject/run-specific output subfolder
bmRunDir  = fullfile(projectRoot, 'derivatives', 'BM_output',  subID, runTag);
runOutDir = fullfile(projectRoot, 'derivatives', 'PhysIOBIDS', subID, runTag);
if ~exist(runOutDir, 'dir')
    mkdir(runOutDir);
end

% Input physiological files (1000 Hz, aligned to Volume 1 onset)
cardFile = fullfile(bmRunDir, sprintf('%s_PhysIO_Custom_Cardiac_1000Hz.txt', runID));
respFile = fullfile(bmRunDir, sprintf('%s_PhysIO_Custom_Volume_1000Hz.txt',  runID));

% Run-specific output filenames (inside runOutDir)
bidsPrefix = sprintf('%s_%s_task-BREATH_%s', subID, sesID, runTag);
regFile    = sprintf('%s_multiple_regressors.txt', runID);
matFile    = sprintf('%s_physio.mat',              runID);
figFile    = sprintf('%s_physio_qc.png',           runID);

%% 2. INITIALIZE SPM BATCH ENGINE
spm('defaults', 'FMRI');
spm_jobman('initcfg');

%% 3. BUILD TAPAS PHYSIO MATLABBATCH
matlabbatch{1}.spm.tools.physio.save_dir                                          = {runOutDir};
matlabbatch{1}.spm.tools.physio.write_bids.bids_step                              = 4;
matlabbatch{1}.spm.tools.physio.write_bids.bids_dir                               = {runOutDir};
matlabbatch{1}.spm.tools.physio.write_bids.bids_prefix                            = bidsPrefix;

matlabbatch{1}.spm.tools.physio.log_files.vendor                                  = 'Custom';
matlabbatch{1}.spm.tools.physio.log_files.cardiac                                 = {cardFile};
matlabbatch{1}.spm.tools.physio.log_files.respiration                             = {respFile};
matlabbatch{1}.spm.tools.physio.log_files.scan_timing                             = {''};
matlabbatch{1}.spm.tools.physio.log_files.sampling_interval                       = 0.001;
matlabbatch{1}.spm.tools.physio.log_files.relative_start_acquisition              = 0;
matlabbatch{1}.spm.tools.physio.log_files.align_scan                              = 'first';

matlabbatch{1}.spm.tools.physio.scan_timing.sqpar.Nslices                         = 72;
matlabbatch{1}.spm.tools.physio.scan_timing.sqpar.NslicesPerBeat                  = [];
matlabbatch{1}.spm.tools.physio.scan_timing.sqpar.TR                              = 1;
matlabbatch{1}.spm.tools.physio.scan_timing.sqpar.Ndummies                        = 0;
matlabbatch{1}.spm.tools.physio.scan_timing.sqpar.Nscans                          = nScans;
matlabbatch{1}.spm.tools.physio.scan_timing.sqpar.onset_slice                     = 36;
matlabbatch{1}.spm.tools.physio.scan_timing.sqpar.time_slice_to_slice             = [];   % Auto = TR / Nslices
matlabbatch{1}.spm.tools.physio.scan_timing.sqpar.Nprep                           = [];
matlabbatch{1}.spm.tools.physio.scan_timing.sync.nominal                          = struct([]);

matlabbatch{1}.spm.tools.physio.preproc.cardiac.modality                                             = 'PPU';
matlabbatch{1}.spm.tools.physio.preproc.cardiac.filter.yes.type                                      = 'cheby2';
matlabbatch{1}.spm.tools.physio.preproc.cardiac.filter.yes.passband                                  = [0.3 9];
matlabbatch{1}.spm.tools.physio.preproc.cardiac.filter.yes.stopband                                  = [];
matlabbatch{1}.spm.tools.physio.preproc.cardiac.initial_cpulse_select.auto_matched.min               = 0.4;
matlabbatch{1}.spm.tools.physio.preproc.cardiac.initial_cpulse_select.auto_matched.file              = 'initial_cpulse_kRpeakfile.mat';
matlabbatch{1}.spm.tools.physio.preproc.cardiac.initial_cpulse_select.auto_matched.max_heart_rate_bpm = 110;
matlabbatch{1}.spm.tools.physio.preproc.cardiac.posthoc_cpulse_select.off                            = struct([]);

matlabbatch{1}.spm.tools.physio.preproc.respiratory.filter.passband = [0.01 2];
matlabbatch{1}.spm.tools.physio.preproc.respiratory.despike         = false;

matlabbatch{1}.spm.tools.physio.model.output_multiple_regressors            = regFile;
matlabbatch{1}.spm.tools.physio.model.output_physio                         = matFile;
matlabbatch{1}.spm.tools.physio.model.orthogonalise                         = 'none';
matlabbatch{1}.spm.tools.physio.model.censor_unreliable_recording_intervals = false;
matlabbatch{1}.spm.tools.physio.model.retroicor.yes.order.c                 = 3;
matlabbatch{1}.spm.tools.physio.model.retroicor.yes.order.r                 = 4;
matlabbatch{1}.spm.tools.physio.model.retroicor.yes.order.cr                = 1;
matlabbatch{1}.spm.tools.physio.model.rvt.no                                = struct([]);
matlabbatch{1}.spm.tools.physio.model.hrv.no                                = struct([]);
matlabbatch{1}.spm.tools.physio.model.noise_rois.no                         = struct([]);
matlabbatch{1}.spm.tools.physio.model.movement.no                           = struct([]);
matlabbatch{1}.spm.tools.physio.model.other.no                              = struct([]);

matlabbatch{1}.spm.tools.physio.verbose.level           = 2;
matlabbatch{1}.spm.tools.physio.verbose.fig_output_file = figFile;
matlabbatch{1}.spm.tools.physio.verbose.use_tabs        = false;

%% 4. RUN BATCH
spm_jobman('run', matlabbatch);
fprintf('Done! Outputs saved in:\n  %s\n', runOutDir);
