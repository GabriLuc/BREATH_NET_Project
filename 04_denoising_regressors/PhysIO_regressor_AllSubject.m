% ----------------------------------------------------
% TAPAS PhysIO for all subjects
% Generated from a single subject batch script from SPM26 GUI
% ----------------------------------------------------

clear; close all; clc;

%% STEP1: CONFIGURE AND INITIALIZE THE FOLDERS PATH

%1A. ROOT PATHS & OPTIONAL SUBJECT FILTER
% Added the optional porjectRoot, so I can test the script locally first

if ispc 
    projectRoot    = 'P:\3024015.01';
    spmDirectory   = 'C:\Users\Z531210\BREATH_NET_toolkits\spm';
else
    projectRoot    = '/project/3024015.01'; % I include this because i will run diretly
    spmDir         = '/project/3024015.01/MATLAB/Gabri_Toolbox_Folder/spm'
end

addpath(spmDir)
fmriprepRoot   = fullfile(projectRoot, 'derivatives', 'fmriprep_fmap');
bmRoot         = fullfile(projectRoot, 'derivatives', 'BM_output');
outRoot        = fullfile(projectRoot, 'derivatives', 'PhysIOBIDS');
spmPath        = addpath('C:\Users\Z531210\BREATH_NET_toolkits\spm');

% Initialize SPM batch engine
spm('defaults', 'FMRI');
spm_jobman('initcfg');

qcLog = []; % Collects 1 summary row per run

sesID          = 'ses-mri01'; % this is always static for all the subject

% You can leave this empty when running for all the subject.
% Instead when running a single subject, ex. 'sub-h010' (note: 3 digits, 'sub-h010' not 'sub-h10')
subjectFilter = ''; 

% 1B. DISCOVER ALL SUBJECT/RUN FOLFERS

if isempty(subjectFilter)
    searchPattern = fullfile(bmRoot, '**', 'run-*'); % <-- FIX #2: dir() does NOT use regex! It only uses simple '*' wildcards -> use 'sub-*'
else
    searchPattern = fullfile(bmRoot, subjectFilter, 'run-*'); % <-- FIX #3: Putting quotes makes MATLAB look for a literal folder named "subjectFilter". Remove quotes so it uses the VARIABLE value!
end

runDirs = dir(searchPattern);
% ^^^ ANSWER: searchPattern is just a text string. dir(searchPattern) scans the disk
%     for every file/folder matching that pattern and returns a struct array where each
%     element runDirs(i) has fields: .name ('run-2'), .folder ('.../sub-h010'), .isdir (1 or 0).
%     (Also add ';' at the end to silence printout.)

runDirs = runDirs([runDirs.isdir]); % <-- FIX #4: isdir(searchPattern) tests the wildcard string itself (returns false!). Instead, extract the .isdir field from every struct element using square brackets: [runDirs.isdir]

% 1C. LOOP OVER EACH RUN & BUILD RUN-SPECIFIC PATHS 

for iRun = 1:numel(runDirs)
    runTag = runDirs(iRun).name; % <-- FIX #5: runDirs is the ENTIRE array of 78 folders! Index the current iteration with (iRun) and grab its .name field -> runDirs(iRun).name

    [~, subID] = fileparts(runDirs(iRun).folder);

    runID = sprintf('%s_%s', subID, runTag);
    bmRunDir = fullfile(runDirs(iRun).folder, runTag);
    runOutDir = fullfile(outRoot, subID, runTag); 

    fprintf('[%2d/%2d] %s --> %s\n', iRun, numel(runDirs), runID, runOutDir);


%% STEP 2: CAPTURE & CONTROL FILES NEEDED 

% 2A. Check for the physiological file output in BM_output folder

    respFile = fullfile(bmRunDir, sprintf('%s_PhysIO_Custom_Volume_1000Hz.txt', runID));  % Create in the loop the respiratory file
    cardFile = fullfile(bmRunDir, sprintf('%s_PhysIO_Custom_Cardiac_1000Hz.txt', runID)); % Create the cardiac file

    % Control for missing respiratory/cardiac files. 
    % The following subjects are missing the cardiac file on both runs: sub-h005 to sub-h008. 
    % sub-h019 only miss cardiac fle during run 1.

    hasResp = (exist(respFile, 'file') == 2);
    hasCard = (exist(cardFile, 'file') == 2);

    if ~hasCard && ~hasResp 
        fprintf('[SKIP] %s: both cardiac and respiratory files are missing.\n', runID)
        continue;
    elseif ~hasCard
        fprintf('[INFO] %s: cardiac missing --> will run respiratory-only RETROICOR.\n', runID);
    end

    % 2B. Auto detect the number of volumes from fmirPREP output

    fmriprepFuncDir = fullfile(fmriprepRoot, subID, sesID, 'func');

    confMatch = dir(fullfile(fmriprepFuncDir, sprintf('%s_%s_task-BREATH_*_%s_desc-confounds_timeseries.tsv', subID, sesID, runTag)));

    if isempty(confMatch)
        fprintf('[SKIP] %s: no fMRIPrep confounds TSV found in %s\n', runID, fmriprepFuncDir);
        continue;
    end

    confFile = fullfile(confMatch(1).folder, confMatch(1).name);
    lines    = readlines(confFile);
    nScans   = sum(strlength(strtrim(lines)) > 0) - 1; % Count the non-empty lines and rmeove the header. 
    % In this way you measure how many volumes each run has

    fprintf('[%2d/%2d] %-15s | nScans = %4d | Resp= %d | Card = %d\n', iRun, numel(runDirs), runID, nScans, hasResp, hasCard);

    %% STEP3: BUILD & RUN TAPAS PhysIO BATCH

    if ~exist(runOutDir, "dir")
        mkdir(runOutDir);
    end

    bidsPrefix = sprintf('%s_%s_task-BREATH_%s', subID, sesID, runTag);
    regFile    = sprintf('%s_multiple_regressors.txt', runID);
    matFile    = sprintf('%s_physio.mat', runID);
    figFile    = sprintf('%s_physio_qc.png', runID);

    clear matlabbatch;

    % 3A. MATLAB Batch commands

    matlabbatch{1}.spm.tools.physio.save_dir                                          = {runOutDir};
    matlabbatch{1}.spm.tools.physio.write_bids.bids_step                              = 4;
    matlabbatch{1}.spm.tools.physio.write_bids.bids_dir                               = {runOutDir};
    matlabbatch{1}.spm.tools.physio.write_bids.bids_prefix                            = bidsPrefix;

    matlabbatch{1}.spm.tools.physio.log_files.vendor                                  = 'Custom';

    % Write condition on whether the cardiac and respiratory file are present
    % In this way the batch will now how to act

    % 1) Respiratry input & order 

    if hasResp
         matlabbatch{1}.spm.tools.physio.log_files.respiration                             = {respFile};
         matlabbatch{1}.spm.tools.physio.model.retroicor.yes.order.r                       = 4;
    else
        matlabbatch{1}.spm.tools.physio.log_files.respiration                             = {''};
        matlabbatch{1}.spm.tools.physio.model.retroicor.yes.order.r                       = 0;
    end

    % 2) Cardiac input & order

    if hasCard
        matlabbatch{1}.spm.tools.physio.log_files.cardiac                                 = {cardFile};
        matlabbatch{1}.spm.tools.physio.model.retroicor.yes.order.c                       = 3;
        matlabbatch{1}.spm.tools.physio.model.retroicor.yes.order.cr                      = double(hasResp); % 1 if both, 0 if card-only
    else
        matlabbatch{1}.spm.tools.physio.log_files.cardiac                                 = {''};
        matlabbatch{1}.spm.tools.physio.model.retroicor.yes.order.c                       = 0;
        matlabbatch{1}.spm.tools.physio.model.retroicor.yes.order.cr                      = 0;
    end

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

    matlabbatch{1}.spm.tools.physio.model.rvt.no                                = struct([]);
    matlabbatch{1}.spm.tools.physio.model.hrv.no                                = struct([]);
    matlabbatch{1}.spm.tools.physio.model.noise_rois.no                         = struct([]);
    matlabbatch{1}.spm.tools.physio.model.movement.no                           = struct([]);
    matlabbatch{1}.spm.tools.physio.model.other.no                              = struct([]);

    matlabbatch{1}.spm.tools.physio.verbose.level                               = 2;
    matlabbatch{1}.spm.tools.physio.verbose.fig_output_file                     = figFile;
    matlabbatch{1}.spm.tools.physio.verbose.use_tabs                            = false;

    % Run inside try/catch so one bad run doesn't stop the rest of the cohort
    statusStr = "OK";
    errMsg    = "";
    nRegs     = NaN;
    try
        spm_jobman('run', matlabbatch);
        close all;   % Important: close QC figures each run so RAM doesn't fill up!

    % Verify output dimensions match nScans (18 cols if Card+Resp, 8 if Resp-only)
        R = load(fullfile(runOutDir, regFile));
        assert(size(R,1) == nScans, 'Row mismatch: got %d, expected %d', size(R,1), nScans);
        nRegs = size(R,2);
    catch ME
        close all;
        statusStr = "ERROR";
        errMsg = string(ME.message);
        fprintf(2, '[ERROR] %s: %s\n', runID, ME.message);
    end

    %% STEP 4: LOG QC & SAVE SUMMARY EXCEL

    row = struct('SubjectID', string(subID), 'Run', string(runTag), 'runID', string(runID), ...
        'nScans', nScans, 'hasResp', hasResp,'hasCard', hasCard, ...
        'N_Regressors', nRegs, 'Status', statusStr, 'Error', errMsg);
    qcLog = [qcLog; row]; %#ok<AGROW>
end

if ~isempty(qcLog)
    qcTbl = struct2table(qcLog);
    writetable(qcTbl, fullfile(outRoot, 'Master_PhysIO_QC.xlsx'));
    fprintf('\nALL DONE! Summary saved to %s\n', fullfile(outRoot, 'Master_PhysIO_QC.xlsx'));
end