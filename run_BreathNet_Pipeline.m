%% ========================================================================
%  MASTER LINKAGE RUNNER: BREATHNET PHYSIOLOGY & BREATHMETRICS PIPELINE
%  Study: Unravelling the Neural Network of Breathing (BreathNet / DM1)
%  ========================================================================
%  Runs all three scripts sequentially using ONE shared configuration so
%  every output for each subject & run lands in the exact same folder:
%
%    <derivativesDir>\<subjectID>\run-<X>\
%      - BIOPAC lag-aligned files & TAPAS PhysIO Volume/Flow (.txt & .mat)
%      - Siemens cardiac 1000 Hz aligned file (*_PhysIO_Custom_Cardiac_1000Hz.txt)
%      - Merged BIDS events (*_events_merged.tsv)
%      - BreathMetrics breath-by-breath timings, block/condition summaries & Figs 1-5
%
%    <derivativesDir>\
%      - Master_Part1_Lag_Trigger_QC.xlsx
%      - Master_Siemens_Cardiac_QC.xlsx
%      - Master_Statistics_Subject_Run_Condition.xlsx
%  ========================================================================

clear; close all; clc;

%% ========================================================================
%  STEP 1. SHARED PIPELINE CONFIGURATION (EDIT PATHS HERE ONCE)
%  ========================================================================

PIPELINE_CONFIG = struct();

% 1. Folder containing raw BIOPAC Biopac_sess*.mat files (parent of all subjects)
PIPELINE_CONFIG.rawBiopacDir        = pwd;

% 2. Root BIDS folder containing sub-*\ses-*\func\*_events.tsv and *_physio.tsv(.gz)
PIPELINE_CONFIG.bidsRootDir         = 'P:\3024015.01\bids_field_maps2';

% 3. Single shared derivatives folder where ALL outputs & Master Excels are saved
PIPELINE_CONFIG.derivativesDir      = 'P:\3024015.01\derivatives\BM_output';

% 4. BreathMetrics toolbox root directory
PIPELINE_CONFIG.breathmetricsDir    = 'C:\Users\Z531210\BREATH_NET_toolkits\breathmetrics';

% 5. Shared PhysIO sampling rate (1000 Hz for both BIOPAC Volume/Flow and Siemens Cardiac)
PIPELINE_CONFIG.physioTxtFs         = 1000;

% 6. Figure visibility during batch execution (false = faster, runs silently)
PIPELINE_CONFIG.showFiguresOnScreen = false;

% 7. Choose which pipeline stages to run
runStage1_LagAlign       = true; % Script 1: BIOPAC lag correction, MRI alignment & PhysIO Volume/Flow
runStage2_SiemensCardiac = true; % Script 2: Siemens BIDS PULS alignment at 1000 Hz for PhysIO
runStage3_BreathMetrics  = true; % Script 3: Event merging, BreathMetrics & final statistics Excel

%% ========================================================================
%  STEP 2. RUN STAGES SEQUENTIALLY
%  ========================================================================

scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir)
    scriptDir = pwd;
end

tStart = tic;
fprintf('========================================================================\n');
fprintf('STARTING BREATHNET MASTER PIPELINE\n');
fprintf('  Raw BIOPAC root : %s\n', PIPELINE_CONFIG.rawBiopacDir);
fprintf('  BIDS root       : %s\n', PIPELINE_CONFIG.bidsRootDir);
fprintf('  Outputs root    : %s\n', PIPELINE_CONFIG.derivativesDir);
fprintf('========================================================================\n');

if runStage1_LagAlign
    fprintf('\n>>> STAGE 1/3: Running lagEst_Align.m ...\n');
    runStageIsolated(fullfile(scriptDir, 'lagEst_Align.m'), PIPELINE_CONFIG);
end

if runStage2_SiemensCardiac
    fprintf('\n>>> STAGE 2/3: Running Siemens_Cardiac_PhysIO.m ...\n');
    runStageIsolated(fullfile(scriptDir, 'Siemens_Cardiac_PhysIO.m'), PIPELINE_CONFIG);
end

if runStage3_BreathMetrics
    fprintf('\n>>> STAGE 3/3: Running breathmetric_workfl.m ...\n');
    runStageIsolated(fullfile(scriptDir, 'breathmetric_workfl.m'), PIPELINE_CONFIG);
end

elapsedMin = toc(tStart) / 60;
fprintf('\n========================================================================\n');
fprintf('ALL SELECTED PIPELINE STAGES COMPLETE! (Total time: %.2f min)\n', elapsedMin);
fprintf('All per-run outputs and Master Excels are located in:\n  %s\n', PIPELINE_CONFIG.derivativesDir);
fprintf('========================================================================\n');

%% ========================================================================
%  LOCAL HELPER FUNCTION
%  ========================================================================

function runStageIsolated(scriptPath, PIPELINE_CONFIG) %#ok<INUSD>
%RUNSTAGEISOLATED Run a pipeline script in an isolated function workspace
%   so variables inside each stage cannot collide across stages while still
%   sharing PIPELINE_CONFIG.
    if ~exist(scriptPath, 'file')
        error('Pipeline script not found: %s', scriptPath);
    end
    run(scriptPath);
end
