%% ========================================================================
%  MASTER LINKAGE RUNNER: BREATHNET PHYSIOLOGY & BREATHMETRICS PIPELINE
%  Study: Unravelling the Neural Network of Breathing (BreathNet / DM1)
%  ========================================================================
%  Runs all three scripts sequentially using ONE shared configuration so
%  every output for each subject & run lands in the exact same folder:
%
%    <derivativesDir>\<subjectID>\run-<X>\
%      - BIOPAC aligned 10 kHz archive (*_Aligned_For_BM.mat) & PhysIO Volume (*_PhysIO_Custom_Volume_1000Hz.txt)
%      - Siemens cardiac 1000 Hz aligned file (*_PhysIO_Custom_Cardiac_1000Hz.txt)
%      - Merged BIDS events (*_events_merged.tsv)
%      - BreathMetrics breath-by-breath timings, block/condition summaries & Figs 1-5
%
%    <derivativesDir>\
%      - Master_BreathNet_QC.xlsx          (combined Part 1 lag/trigger + Part 2 BreathMetrics QC)
%      - Master_Siemens_Cardiac_QC.xlsx    (Siemens cardiac alignment QC)
%      - Master_Statistics_Subject_Run_Condition.xlsx
%  ========================================================================

clear; close all; clc;

%% ========================================================================
%  STEP 1. SHARED PIPELINE CONFIGURATION (EDIT PATHS HERE ONCE)
%  ========================================================================

PIPELINE_CONFIG = struct();

if ispc
    % Windows PC paths
    PIPELINE_CONFIG.rawBiopacDir     = 'P:\3024015.01\logs';
    PIPELINE_CONFIG.bidsRootDir      = 'P:\3024015.01\bids_field_maps2';
    PIPELINE_CONFIG.derivativesDir   = 'P:\3024015.01\derivatives\BM_output';
    PIPELINE_CONFIG.breathmetricsDir = 'C:\Users\Z531210\BREATH_NET_toolkits\breathmetrics';
else
    % Donders HPC (Linux) paths
    PIPELINE_CONFIG.rawBiopacDir     = '/project/3024015.01/logs';
    PIPELINE_CONFIG.bidsRootDir      = '/project/3024015.01/bids_field_maps2';
    PIPELINE_CONFIG.derivativesDir   = '/project/3024015.01/derivatives/BM_output';
    PIPELINE_CONFIG.breathmetricsDir = '/project/3024015.01/MATLAB/Gabri_Toolbox_Folder/breathmetrics';
end

% 5. Optional single-subject filter (auto-reads SUBJECT_FILTER env var for HPC Slurm arrays
%    or single-subject reruns; leave '' to process all subjects sequentially)
PIPELINE_CONFIG.subjectFilter       = strtrim(getenv('SUBJECT_FILTER'));
PIPELINE_CONFIG.writeMasterExcels   = isempty(PIPELINE_CONFIG.subjectFilter);

% 6. Shared PhysIO sampling rate (1000 Hz for both BIOPAC Volume/Flow and Siemens Cardiac)
PIPELINE_CONFIG.physioTxtFs         = 1000;

% 7. Figure visibility during batch execution (false = faster, runs silently)
PIPELINE_CONFIG.showFiguresOnScreen = false;

% 8. Choose which pipeline stages to run
runStage1_LagAlign       = true; % Script 1: BIOPAC lag correction, MRI alignment & PhysIO Volume
runStage2_SiemensCardiac = true; % Script 2: Siemens BIDS PULS alignment at 1000 Hz for PhysIO
runStage3_BreathMetrics  = true; % Script 3: Event merging, BreathMetrics & final statistics Excel

% 9. BIOPAC sess1/sess2 -> BIDS run-X mapping for the 5 subjects whose valid BIDS/fMRIPrep runs
%    include run-3 (verified against fMRIPrep READMEs, BOLD nVols, trigger counts & balloon/block sequences).
PIPELINE_CONFIG.biopacToBidsRunMap = containers.Map( ...
    {'sub-h010', 'sub-h019', 'sub-h030', 'sub-h031', 'sub-m011'}, ...
    {[2, 3],     [1, 3],     [2, 3],     [2, 3],     [2, 3]});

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
if isempty(PIPELINE_CONFIG.subjectFilter)
    fprintf('  Subject filter  : ALL subjects (Master Excels WILL be written)\n');
else
    fprintf('  Subject filter  : %s ONLY (run merge_BreathNet_MasterExcels.m after array)\n', ...
        PIPELINE_CONFIG.subjectFilter);
end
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
