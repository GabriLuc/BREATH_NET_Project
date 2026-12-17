%% ========================================================================
%  PETCO2 REGRESSOR EXTRACTION — ALL SUBJECTS (HPC-READY BATCH PIPELINE)
%  Study: Unravelling the Neural Network of Breathing (BreathNet / DM1)
%  ========================================================================
%  Outputs (per valid run):
%    derivatives/BM_output/<subID>/<runTag>/<runID>_PETCO2_regressor_SPM.mat
%    derivatives/BM_output/<subID>/<runTag>/<runID>_PETCO2_regressor_SPM.txt
%  Master QC summary:
%    derivatives/BM_output/Master_PETCO2_reg_QC.xlsx
%  ========================================================================

clear; close all; clc;

%% ========================================================================
%%  STEP 1: CONFIGURE PATHS, EXCLUSIONS & DISCOVER ALL RUNS
%% ========================================================================

% 1A. Cross-platform root & SPM paths (Windows PC vs Donders HPC) ---

if ispc
    projectRoot = 'P:\3024015.01';
    spmDir      = 'C:\Users\Z531210\BREATH_NET_toolkits\spm';
else
    projectRoot = '/project/3024015.01';
    spmDir      = '/project/3024015.01/MATLAB/Gabri_Toolbox_Folder/spm';
end

% Add spmDir to the MATLAB path (plain addpath ONLY — never genpath on SPM!)
addpath(spmDir);

bmRoot       = fullfile(projectRoot, 'derivatives', 'BM_output');
fmriprepRoot = fullfile(projectRoot, 'derivatives', 'fmriprep_fmap');
sesID        = 'ses-mri01';

% Subject filter:
%   - Locally: set to 'sub-h017' to test 1 subject, or '' for all subjects
%   - On HPC : strtrim(getenv('SUBJECT_FILTER')) auto-reads from sbatch --export
subjectFilter = strtrim(getenv('SUBJECT_FILTER'));

% Explicit exclusion list: sub-h015 has no reliable CO2/O2 signal
excludeSubs = {'sub-h015'};

% 1B. Fixed algorithm parameters
targetFs         = 100;       % Downsampled CO2 sampling rate (Hz)
minPeakDist_s    = 1.5;       % 1.5 s (safe for fast DM1 breathers ~23 bpm, e.g. sub-m009!)
minDroopFraction = 0.15;      % Vogt et al. (2011) incomplete-breath threshold (keep >= 85% local med)
maxUpperFactor   = 1.25;      % Reject spike artifacts > 125% local median
hrfType          = 'single';  % Single-gamma HRF (Domingos et al., 2025)
saveQCFigures    = false;     % Keep false on headless HPC; set true locally to spot-check 1 subject

% --- 1C. Discover all sub-*/run-* folders in BM_output ---
if isempty(subjectFilter)
    searchPattern = fullfile(bmRoot, '**', 'run-*');
else
    searchPattern = fullfile(bmRoot, subjectFilter, 'run-*');
end

runDirs = dir(searchPattern);
runDirs = runDirs([runDirs.isdir]);

fprintf('Discovered %d run folder(s) under %s\n\n', numel(runDirs), bmRoot);

% Initialize Master QC log (collects 1 struct row per processed/skipped run)
qcLog = [];

%% ========================================================================
%% MAIN BATCH LOOP (ONE ITERATION PER SUBJECT RUN)
%% ========================================================================

for iRun = 1:numel(runDirs)

    % 1D. Extract runTag, subID, runID, bmRunDir
    % Extract runTag ('run-2') and subID ('sub-h010') from runDirs(iRun)
    runTag     = runDirs(iRun).name;
    [~, subID] = fileparts(runDirs(iRun).folder);
    runID      = sprintf('%s_%s', subID, runTag);
    bmRunDir   = fullfile(runDirs(iRun).folder, runTag);

    % 1E. Exclusion check (sub-h015)
    if ismember(subID, excludeSubs)
        fprintf('[%2d/%2d] [SKIP] %s: in excludeSubs (no reliable CO2 signal).\n', ...
            iRun, numel(runDirs), runID);
        continue;
    end

    % 1F. Locate & safely load *_Aligned_For_BM.mat into a STRUCT
    % IMPORTANT: Never use bare load(file) inside a loop — it can overwrite your
    % loop variables (like runID, fs, TR)! Always assign to a struct: S = load(...).
    co2MatFile = fullfile(bmRunDir, sprintf('%s_Aligned_For_BM.mat', runID));

    if exist(co2MatFile, 'file') ~= 2
        fprintf('[%2d/%2d] [SKIP] %s: %s not found.\n', iRun, numel(runDirs), runID, co2MatFile);
        continue;
    end

    % Load ONLY 'alignedData', 'lagTriggerInfo', 'fs', 'TR' into struct S
    S = load(co2MatFile, 'alignedData', 'lagTriggerInfo', 'fs', 'TR');

    % Automatic data-driven guard: skip if Part 1 flagged an unreliable gas signal
    if S.lagTriggerInfo.Flag_WeakLagCorr
        fprintf('[%2d/%2d] [SKIP] %s: Flag_WeakLagCorr = 1 (unreliable CO2 signal).\n', ...
            iRun, numel(runDirs), runID);
        continue;
    end

    % 1G. Get exact nvols from fMRIPrep confounds TSV
    % Why fMRIPrep confounds instead of lagTriggerInfo.Number_Intervals?
    % Guarantees PETCO2, PhysIO, and fMRIPrep confounds have the EXACT same row count for SPM!
    fmriprepFuncDir = fullfile(fmriprepRoot, subID, sesID, 'func');

    confMatch = dir(fullfile(fmriprepFuncDir, ...
        sprintf('%s_%s_task-BREATH_*_%s_desc-confounds_timeseries.tsv', subID, sesID, runTag)));

    if isempty(confMatch)
        fprintf('[%2d/%2d] [SKIP] %s: no fMRIPrep confounds TSV found (e.g. excluded subject).\n', ...
            iRun, numel(runDirs), runID);
        continue;
    end

    confFile = fullfile(confMatch(1).folder, confMatch(1).name);
    % Count non-empty lines in confFile minus 1 (header row) to get nvols
    lines = readlines(confFile);
    nvols = sum(strlength(strtrim(lines)) > 0) - 1;

    fprintf('[%2d/%2d] %-15s | nvols=%4d | CO2_lag=%.2fs (r=%+.2f)\n', ...
        iRun, numel(runDirs), runID, nvols, S.lagTriggerInfo.CO2_lag_s, S.lagTriggerInfo.CO2_corr_r);

    %% ====================================================================
    %%  STEP 2: CORE PETCO2 EXTRACTION (INSIDE try/catch FOR BATCH SAFETY)
    %% ====================================================================
    %  Wrap the processing in try/catch so if 1 run ever hits an error,
    %  the error is logged into Master_PETCO2_reg_QC.xlsx and the loop continues!

    statusStr     = "OK";
    errMsg        = "";
    nRawPeaks     = NaN;
    nCleanPeaks   = NaN;
    pctRemoved    = NaN;
    medianBR_bpm  = NaN;

    try
        % 2A. Unpack signals from struct S & downsample to targetFs (100 Hz)
        time_s   = double(S.alignedData.Time_s(:));
        co2      = double(S.alignedData.CO2(:));
        fs       = double(S.fs);
        TR       = double(S.TR);

        dsfactor  = max(1, round(fs / targetFs));
        fs_ds     = fs / dsfactor;
        time_s_ds = time_s(1:dsfactor:end);
        co2_ds    = co2(1:dsfactor:end);

        % 2B. Remove trailing NaNs (from gas lag shift) & smooth (0.2 s moving average)
        validMask  = ~isnan(co2_ds);
        time_valid = time_s_ds(validMask);
        co2_valid  = co2_ds(validMask);
        windowSize = round(0.2 * fs_ds);
        co2_smooth = movmean(co2_valid, windowSize);

        % 2C. Detect end-tidal CO2 peaks
        % NOTE: Using minPeakDist_s = 1.5 s (not 2.0 s) so fast DM1 breathers aren't clipped.
        minPeakDistance = round(minPeakDist_s * fs_ds);
        sigRange        = prctile(co2_smooth, 95) - prctile(co2_smooth, 5);
        minPeakProm     = 0.25 * sigRange;

        [pkVals, pkIdx] = findpeaks(co2_smooth, 'MinPeakDistance', minPeakDistance, 'MinPeakProminence', minPeakProm);
        pkTime_s        = time_valid(pkIdx);

        % 2D. Remove incomplete / artifactual peaks (Vogt et al., 2011)
        localMed       = movmedian(pkVals, 7);
        isBadPeak      = (pkVals < (1 - minDroopFraction) * localMed) | (pkVals > maxUpperFactor * localMed);

        pkTime_s_clean = pkTime_s(~isBadPeak);
        pkVals_clean   = pkVals(~isBadPeak);

        assert(numel(pkVals_clean) >= 10, 'Too few clean CO2 peaks detected (%d).', numel(pkVals_clean));

        nRawPeaks    = numel(pkVals);
        nCleanPeaks  = numel(pkVals_clean);
        pctRemoved   = 100 * sum(isBadPeak) / max(nRawPeaks, 1);
        medianBR_bpm = 60 / median(diff(pkTime_s_clean));

        % 2E. Interpolate clean peaks onto exact MRI volume grid (t_vol)
        t_vol = (0:nvols-1)' * TR;

        petco2_pchip = interp1(pkTime_s_clean, pkVals_clean, t_vol, 'pchip', NaN);
        petco2_pchip = fillmissing(petco2_pchip, 'nearest');

        % 2F. Convolve with Single-Gamma HRF + Temporal Derivative + Z-score
        p1  = 6;                  % Time to peak (s)
        p3  = 1;                  % Dispersion (s)
        u   = (0:ceil(32/TR))';
        hrf = spm_Gpdf(u, p1 / p3, TR / p3);
        hrf = hrf / sum(hrf);

        % Demean before convolution so zero-padding before t=0 does not create a startup ramp
        petco2_dm      = petco2_pchip - mean(petco2_pchip, 'omitnan');
        petco2conv_hrf = conv(petco2_dm, hrf);
        petco2conv_hrf = petco2conv_hrf(1:nvols);

        % Temporal derivative (Murphy et al., 2011) to account for regional hemodynamic delay shifts
        petco2_td   = gradient(petco2conv_hrf, TR);
        z_petco2    = (petco2conv_hrf - mean(petco2conv_hrf, 'omitnan')) / std(petco2conv_hrf, 'omitnan');
        z_petco2_td = (petco2_td - mean(petco2_td, 'omitnan')) / std(petco2_td, 'omitnan');

        %% ================================================================
        %%  STEP 3: VERIFY, EXPORT & OPTIONAL SILENT QC PLOT
        %% ================================================================

        % 3A. Assemble, verify & export R matrix (.mat + .txt)
        R     = [z_petco2, z_petco2_td];
        names = {'PETCO2', 'PETCO2_td'};

        % Safety assertions (exact nvols rows, zero NaN/Inf)
        assert(size(R, 1) == nvols, 'Row count mismatch: got %d, expected %d.', size(R, 1), nvols);
        assert(~any(isnan(R(:))) && ~any(isinf(R(:))), 'R contains NaN or Inf values.');

        % Save inside bmRunDir (matches createDenoisingMatrix.m path convention)
        outMatFile = fullfile(bmRunDir, sprintf('%s_PETCO2_regressor_SPM.mat', runID));
        outTxtFile = fullfile(bmRunDir, sprintf('%s_PETCO2_regressor_SPM.txt', runID));

        save(outMatFile, 'R', 'names', 'petco2_pchip', 'hrf', 'hrfType');
        writematrix(R, outTxtFile, 'Delimiter', '\t');

        % 3B. Optional silent 2-panel QC figure (disabled on HPC via saveQCFigures = false)
        if saveQCFigures
            fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1400 650]);

            % Panel 1: Full run CO2 trace + clean/rejected end-tidal peaks + PCHIP envelope
            subplot(2, 1, 1);
            plot(time_valid, co2_valid, 'Color', [0.75 0.75 0.75]); hold on;
            plot(pkTime_s_clean, pkVals_clean, 'go', 'MarkerFaceColor', 'g', 'MarkerSize', 3);
            plot(pkTime_s(isBadPeak), pkVals(isBadPeak), 'rx', 'MarkerSize', 7, 'LineWidth', 1.5);
            plot(t_vol, petco2_pchip, 'r-', 'LineWidth', 1.2);
            xline(S.lagTriggerInfo.Last_valid_gas_time_s, 'k--', 'End valid CO_2');
            ylabel('CO_2 (%)');
            title(sprintf('%s — End-tidal CO_2 peaks (%d clean / %d raw, %.1f%% removed, BR=%.1f bpm)', ...
                runID, nCleanPeaks, nRawPeaks, pctRemoved, medianBR_bpm), 'Interpreter', 'none');
            grid on;

            % Panel 2: Zoomed 60 s window (peak detection check)
            subplot(2, 1, 2);
            plot(time_valid, co2_valid, 'Color', [0.75 0.75 0.75]); hold on;
            plot(pkTime_s_clean, pkVals_clean, 'go', 'MarkerFaceColor', 'g', 'MarkerSize', 5);
            plot(pkTime_s(isBadPeak), pkVals(isBadPeak), 'rx', 'MarkerSize', 9, 'LineWidth', 1.5);
            plot(t_vol, petco2_pchip, 'r-', 'LineWidth', 1.2);
            xlim([225 285]);
            xlabel('Time (s)'); ylabel('CO_2 (%)');
            title('Zoomed 60 s window (225-285 s)');
            grid on;

            figPath = fullfile(bmRunDir, sprintf('%s_PETCO2_QC.png', runID));
            exportgraphics(fig, figPath, 'Resolution', 200);
            close(fig);
        end

    catch ME
        close all;
        statusStr = "ERROR";
        errMsg    = string(ME.message);
        fprintf(2, '  [ERROR] %s: %s\n', runID, ME.message);
    end

    %% ====================================================================
    %%  STEP 4: APPEND QC ROW FOR THIS RUN
    %% ====================================================================
    row = struct( ...
        'SubjectID',        string(subID), ...
        'Run',              string(runTag), ...
        'RunID',            string(runID), ...
        'nVols',            nvols, ...
        'CO2_lag_s',        S.lagTriggerInfo.CO2_lag_s, ...
        'Missing_CO2_s',    S.lagTriggerInfo.Missing_CO2_s, ...
        'N_RawPeaks',       nRawPeaks, ...
        'N_CleanPeaks',     nCleanPeaks, ...
        'Pct_PeaksRemoved', pctRemoved, ...
        'Median_BR_bpm',    medianBR_bpm, ...
        'Status',           statusStr, ...
        'Error',            errMsg);
    qcLog = [qcLog; row]; %#ok<AGROW>
end

%% ========================================================================
%%  STEP 5: EXPORT MASTER PETCO2 QC EXCEL
%% ========================================================================
if ~isempty(qcLog)
    qcTbl = struct2table(qcLog);
    masterQcFile = fullfile(bmRoot, 'Master_PETCO2_reg_QC.xlsx');
    writetable(qcTbl, masterQcFile);
    fprintf('\nALL DONE! Master PETCO2 QC saved to:\n  %s\n', masterQcFile);
end
