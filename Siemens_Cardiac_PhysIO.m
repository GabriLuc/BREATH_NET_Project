%% ========================================================================
%  SCRIPT 1B: SIEMENS BIDS CARDIAC (PULS) ALIGNMENT FOR TAPAS PHYSIO
%  Study: Unravelling the Neural Network of Breathing (BreathNet / DM1)
%  ========================================================================
%  Prerequisites:
%    Run Script 1 (lagEst_Align.m) first so <derivativesDir>\<sub-*>\run-X\
%    contains *_Aligned_For_BM.mat (and *_PhysIO_Custom_Volume_1000Hz.txt).
%
%  What this script does automatically across all subjects & runs:
%    1. Discovers all processed runs (*_Aligned_For_BM.mat) in derivativesDir
%    2. Locates each run's Siemens BIDS *_physio.tsv (or .tsv.gz) + .json
%       under <bidsRootDir>\<subjectID>\**\func\
%    3. Reads SamplingFrequency, StartTime, and Columns from the .json and
%       extracts the PULS (pulse oximetry) channel
%    4. Aligns t = 0 s to Volume 1 onset using StartTime and resamples onto
%       the exact 1000 Hz scan grid matching BIOPAC Volume/Flow .txt files
%    5. Saves <runID>_PhysIO_Custom_Cardiac_1000Hz.txt (single column, no
%       header, ready for TAPAS PhysIO 'Custom' vendor with modality 'PPU')
%       in the SAME <derivativesDir>\<subjectID>\run-X\ folder
%    6. Saves a diagnostic figure and Master_Siemens_Cardiac_QC.xlsx
%  ========================================================================

if ~exist('PIPELINE_CONFIG', 'var')
    clear; close all; clc;
end

%% ========================================================================
%  STEP 1. USER SETTINGS & CONFIGURATION
%  ========================================================================

% Shared paths (inherited from run_BreathNet_Pipeline.m if present)
if exist('PIPELINE_CONFIG', 'var') && isstruct(PIPELINE_CONFIG)
    derivativesDir      = PIPELINE_CONFIG.derivativesDir;
    bidsRootDir         = PIPELINE_CONFIG.bidsRootDir;
    targetCardiacFs     = PIPELINE_CONFIG.physioTxtFs;
    showFiguresOnScreen = PIPELINE_CONFIG.showFiguresOnScreen;
    if isfield(PIPELINE_CONFIG, 'subjectFilter')
        subjectFilter   = char(string(PIPELINE_CONFIG.subjectFilter));
    else
        subjectFilter   = '';
    end
    if isfield(PIPELINE_CONFIG, 'writeMasterExcels')
        writeMasterExcels = logical(PIPELINE_CONFIG.writeMasterExcels);
    else
        writeMasterExcels = isempty(subjectFilter);
    end
else
    derivativesDir      = 'P:\3024015.01\derivatives\BM_output';
    bidsRootDir         = 'P:\3024015.01\bids_field_maps2';
    targetCardiacFs     = 1000;   % Match BIOPAC PhysIO Custom .txt (1000 Hz -> sampling_interval = 0.001)
    showFiguresOnScreen = false;
    subjectFilter       = '';
    writeMasterExcels   = true;
end

% Priority order for locating the cardiac column inside BIDS .json "Columns"
cardiacColumnPriority = {'PULS', 'cardiac', 'PPU', 'PPG', 'OXY'};

if showFiguresOnScreen
    figVisibility = 'on';
else
    figVisibility = 'off';
end

%% ========================================================================
%  STEP 2. DISCOVER PROCESSED RUNS FROM SCRIPT 1
%  ========================================================================

if ~exist(derivativesDir, 'dir')
    error('derivativesDir does not exist: %s', derivativesDir);
end

if isempty(subjectFilter)
    searchDerivDir = derivativesDir;
else
    searchDerivDir = fullfile(derivativesDir, subjectFilter);
end

alignedFiles = dir(fullfile(searchDerivDir, '**', '*_Aligned_For_BM.mat'));
if isempty(alignedFiles)
    error('No *_Aligned_For_BM.mat files found under %s. Run lagEst_Align.m first.', searchDerivDir);
end

fprintf('Found %d aligned run file(s) in:\n  %s\n', numel(alignedFiles), derivativesDir);
fprintf('BIDS Siemens physio root:\n  %s\n', bidsRootDir);

masterCardiacQC = table();

%% ========================================================================
%  STEP 3. BATCH LOOP OVER EVERY SUBJECT RUN
%  ========================================================================

for iFile = 1:numel(alignedFiles)

    close all;

    runOutputDir    = alignedFiles(iFile).folder; % <derivativesDir>/<subjectID>/run-X
    handoffFullPath = fullfile(runOutputDir, alignedFiles(iFile).name);

    loaded         = load(handoffFullPath, 'lagTriggerInfo', 'subjectID', 'groupLabel', 'runNumber', 'runID');
    lagTriggerInfo = loaded.lagTriggerInfo;
    subjectID      = char(string(loaded.subjectID));
    groupLabel     = loaded.groupLabel;
    runNumber      = loaded.runNumber;
    runID          = char(string(loaded.runID));

    fprintf('\n================================================================\n');
    fprintf('SIEMENS CARDIAC (%d/%d): %s  [Group: %s]\n', iFile, numel(alignedFiles), runID, string(groupLabel));
    fprintf('================================================================\n');

    try
        %% ----------------------------------------------------------------
        %  3.1 DETERMINE EXACT TARGET 1000 Hz GRID MATCHING BIOPAC EXPORT
        %  ----------------------------------------------------------------
        alignedDuration_s = lagTriggerInfo.Aligned_Duration_s;
        nTargetSamples    = round(alignedDuration_s * targetCardiacFs);

        % Match exact sample count of BIOPAC PhysIO Volume/Flow .txt if present
        refTxtCandidates = { ...
            fullfile(runOutputDir, sprintf('%s_PhysIO_Custom_Volume_%dHz.txt', runID, round(targetCardiacFs))), ...
            fullfile(runOutputDir, sprintf('%s_PhysIO_Custom_Flow_%dHz.txt',   runID, round(targetCardiacFs)))};
        for rIdx = 1:numel(refTxtCandidates)
            if exist(refTxtCandidates{rIdx}, 'file')
                refData        = readmatrix(refTxtCandidates{rIdx});
                nTargetSamples = numel(refData);
                break;
            end
        end

        % Target time vector: t = 0 s at Volume 1 onset, matching BIOPAC files
        t_target = (0 : nTargetSamples - 1)' / targetCardiacFs;

        %% ----------------------------------------------------------------
        %  3.2 LOCATE MATCHING SIEMENS BIDS *_physio.tsv(.gz) & .json
        %  ----------------------------------------------------------------
        physioCandidates = [ ...
            dir(fullfile(bidsRootDir, subjectID, '**', 'func', '*_physio.tsv')); ...
            dir(fullfile(bidsRootDir, subjectID, '**', 'func', '*_physio.tsv.gz'))];
        if isempty(physioCandidates)
            physioCandidates = [ ...
                dir(fullfile(bidsRootDir, subjectID, '**', '*_physio.tsv')); ...
                dir(fullfile(bidsRootDir, subjectID, '**', '*_physio.tsv.gz'))];
        end

        selectedPhysioPath = pickRunMatchedPhysio(physioCandidates, runNumber);
        if isempty(selectedPhysioPath)
            warning('No run-matched Siemens *_physio.tsv(.gz) found for %s under %s.', ...
                runID, fullfile(bidsRootDir, subjectID));
            qcRow = makeMissingCardiacQC(subjectID, groupLabel, runNumber, runID);
            writetable(struct2table(qcRow), fullfile(runOutputDir, sprintf('%s_Siemens_Cardiac_QC.csv', runID)));
            masterCardiacQC = [masterCardiacQC; struct2table(qcRow)]; %#ok<AGROW>
            continue;
        end

        jsonPath = regexprep(selectedPhysioPath, '\.tsv(\.gz)?$', '.json', 'ignorecase');
        if ~exist(jsonPath, 'file')
            error('Companion BIDS JSON not found for %s: expected %s', selectedPhysioPath, jsonPath);
        end

        fprintf('  Siemens TSV:  %s\n', selectedPhysioPath);
        fprintf('  Siemens JSON: %s\n', jsonPath);

        %% ----------------------------------------------------------------
        %  3.3 READ JSON METADATA & EXTRACT PULS COLUMN
        %  ----------------------------------------------------------------
        meta = jsondecode(fileread(jsonPath));
        if ~isfield(meta, 'SamplingFrequency') || ~isfield(meta, 'StartTime') || ~isfield(meta, 'Columns')
            error('JSON %s is missing SamplingFrequency, StartTime, or Columns.', jsonPath);
        end

        fs_siemens  = double(meta.SamplingFrequency);
        startTime_s = double(meta.StartTime);
        colNames    = string(meta.Columns(:));

        % Locate PULS (or fallback cardiac) column index from JSON
        cardiacColIdx  = [];
        cardiacColName = "";
        for cIdx = 1:numel(cardiacColumnPriority)
            matchIdx = find(strcmpi(colNames, cardiacColumnPriority{cIdx}), 1);
            if ~isempty(matchIdx)
                cardiacColIdx  = matchIdx;
                cardiacColName = colNames(matchIdx);
                break;
            end
        end
        if isempty(cardiacColIdx)
            error('No cardiac column (%s) found in %s.', strjoin(cardiacColumnPriority, '/'), jsonPath);
        end

        % Read TSV (transparently handles both .tsv and .tsv.gz)
        tsvToRead = selectedPhysioPath;
        tempDir   = '';
        if endsWith(lower(selectedPhysioPath), '.gz')
            tempDir   = tempname;
            mkdir(tempDir);
            cleanTmp  = onCleanup(@() rmdir(tempDir, 's')); %#ok<NASGU>
            unzipped  = gunzip(selectedPhysioPath, tempDir);
            tsvToRead = unzipped{1};
        end

        rawPhysMat = readmatrix(tsvToRead, 'FileType', 'text', 'Delimiter', '\t');
        if size(rawPhysMat, 2) < cardiacColIdx
            error('TSV %s has %d columns, but %s is column %d.', ...
                selectedPhysioPath, size(rawPhysMat, 2), cardiacColName, cardiacColIdx);
        end
        if ~isempty(tempDir)
            clear cleanTmp;
        end

        pulsRaw = double(rawPhysMat(:, cardiacColIdx));
        pulsRaw = pulsRaw(:);

        % Fill any isolated NaNs in raw Siemens trace
        nRawNaNs = sum(isnan(pulsRaw));
        if nRawNaNs > 0
            pulsRaw = fillmissing(pulsRaw, 'linear', 'EndValues', 'nearest');
        end

        %% ----------------------------------------------------------------
        %  3.4 ALIGN TO VOLUME 1 (t = 0) & INTERPOLATE TO 1000 Hz GRID
        %  ----------------------------------------------------------------
        % BIDS StartTime is relative to Volume 1 onset (e.g. -10.0775 s -> starts 10.0775 s before Vol 1)
        t_siemens = startTime_s + (0 : numel(pulsRaw) - 1)' / fs_siemens;

        preScanCoverage_s  = -t_siemens(1);                    % > 0 means log started before Vol 1
        postScanCoverage_s = t_siemens(end) - t_target(end);   % >= 0 means log covers full scan
        flag_ShortLog      = (t_siemens(1) > 0.05) || (t_siemens(end) < t_target(end) - 0.05);

        % Linear interpolation onto the exact 1000 Hz BIOPAC grid (matches TAPAS PhysIO custom reader;
        % zero overshoot on stepped PPU waveforms). Clamp edges only if log was slightly short.
        cardiac_1000Hz = interp1(t_siemens, pulsRaw, t_target, 'linear', NaN);
        nClampedEdge   = sum(isnan(cardiac_1000Hz));
        if nClampedEdge > 0
            cardiac_1000Hz = fillmissing(cardiac_1000Hz, 'nearest');
        end

        %% ----------------------------------------------------------------
        %  3.5 QUALITY CONTROL & DIAGNOSTIC FIGURE
        %  ----------------------------------------------------------------
        sigStd      = std(cardiac_1000Hz, 'omitnan');
        flag_Flat   = (sigStd < 1e-6) || all(cardiac_1000Hz == 0);

        % Quick heart-rate sanity check via smoothed pulse peaks
        estHR_bpm = NaN;
        if ~flag_Flat
            cDetrend = cardiac_1000Hz - movmean(cardiac_1000Hz, round(2 * targetCardiacFs));
            cSmooth  = movmean(cDetrend, round(0.05 * targetCardiacFs));
            [~, pkLocs] = findpeaks(cSmooth, ...
                'MinPeakDistance',   round(0.40 * targetCardiacFs), ...
                'MinPeakProminence', 0.40 * std(cSmooth, 'omitnan'));
            if numel(pkLocs) >= 5
                ibis_s    = diff(pkLocs) / targetCardiacFs;
                medIBI_s  = median(ibis_s, 'omitnan');
                if medIBI_s > 0
                    estHR_bpm = 60 / medIBI_s;
                end
            end
        end
        flag_AbnormalHR = isnan(estHR_bpm) || estHR_bpm < 40 || estHR_bpm > 130;

        % Save single-column .txt file directly in <derivativesDir>/<subjectID>/run-X/
        outTxtPath = fullfile(runOutputDir, sprintf('%s_PhysIO_Custom_Cardiac_%dHz.txt', ...
            runID, round(targetCardiacFs)));
        writematrix(cardiac_1000Hz, outTxtPath);

        % Diagnostic figure (plotted at 50/100 Hz so .fig files stay lightweight & fast to zoom)
        plotStepFull = max(1, round(targetCardiacFs / 50));
        plotStepZoom = max(1, round(targetCardiacFs / 100));

        figC = figure('Name', 'Siemens Cardiac Alignment QC', ...
            'Visible', figVisibility, 'Color', 'w', 'Position', [100 100 1400 560]);

        subplot(2, 1, 1);
        plot(t_target(1:plotStepFull:end), cardiac_1000Hz(1:plotStepFull:end), ...
            'Color', [0.8500 0.3250 0.0980], 'LineWidth', 0.6);
        xlabel('Time from first MRI trigger (s)');
        ylabel(sprintf('%s (a.u.)', char(cardiacColName)));
        title(sprintf('%s — Aligned Siemens %s at %d Hz (StartTime = %.4f s, Est HR = %.1f bpm)', ...
            runID, char(cardiacColName), round(targetCardiacFs), startTime_s, estHR_bpm), 'Interpreter', 'none');
        grid on;

        subplot(2, 1, 2);
        zStart = min(100, max(0, t_target(end) * 0.1));
        zEnd   = min(zStart + 30, t_target(end));
        zIdx   = find(t_target >= zStart & t_target <= zEnd);
        zIdx   = zIdx(1:plotStepZoom:end);
        plot(t_target(zIdx), cardiac_1000Hz(zIdx), 'Color', [0.8500 0.3250 0.0980], 'LineWidth', 1.0);
        xlabel('Time from first MRI trigger (s)');
        ylabel(sprintf('%s (a.u.)', char(cardiacColName)));
        title(sprintf('Zoomed 30 s pulse window (%.0f–%.0f s)', zStart, zEnd));
        grid on;

        figCPath = fullfile(runOutputDir, sprintf('%s_Fig_SiemensCardiac_%dHz', runID, round(targetCardiacFs)));
        exportgraphics(figC, [figCPath '.png'], 'Resolution', 300);
        set(figC, 'CreateFcn', 'set(gcbf, ''Visible'', ''on'')');
        savefig(figC, [figCPath '.fig']);

        %% ----------------------------------------------------------------
        %  3.6 RECORD QC METRICS
        %  ----------------------------------------------------------------
        needsCheck = flag_Flat || flag_ShortLog || flag_AbnormalHR;

        qcRow = struct();
        qcRow.SubjectID            = string(subjectID);
        qcRow.Group                = groupLabel;
        qcRow.Run                  = runNumber;
        qcRow.RunID                = string(runID);
        qcRow.Cardiac_Column       = cardiacColName;
        qcRow.Siemens_Fs_Hz        = fs_siemens;
        qcRow.Output_Fs_Hz         = targetCardiacFs;
        qcRow.StartTime_s          = startTime_s;
        qcRow.Output_Samples       = nTargetSamples;
        qcRow.Output_Duration_s    = nTargetSamples / targetCardiacFs;
        qcRow.PreScan_Coverage_s   = preScanCoverage_s;
        qcRow.PostScan_Coverage_s  = postScanCoverage_s;
        qcRow.Raw_NaNs_Filled      = nRawNaNs;
        qcRow.Edge_Samples_Clamped = nClampedEdge;
        qcRow.Est_HeartRate_bpm    = estHR_bpm;
        qcRow.Flag_MissingPhysio   = false;
        qcRow.Flag_FlatOrZero      = flag_Flat;
        qcRow.Flag_ShortLog        = flag_ShortLog;
        qcRow.Flag_AbnormalHR      = flag_AbnormalHR;
        qcRow.NEEDS_MANUAL_CHECK   = needsCheck;

        writetable(struct2table(qcRow), fullfile(runOutputDir, sprintf('%s_Siemens_Cardiac_QC.csv', runID)));
        masterCardiacQC = [masterCardiacQC; struct2table(qcRow)]; %#ok<AGROW>
        fprintf('SUCCESS: Saved %s (Est HR = %.1f bpm)\n', outTxtPath, estHR_bpm);

    catch ME
        fprintf(2, 'ERROR on %s: %s\n', runID, ME.message);
    end
end

%% ========================================================================
%  STEP 4. EXPORT MASTER SIEMENS CARDIAC QC EXCEL
%  ========================================================================

if writeMasterExcels && ~isempty(masterCardiacQC)
    qcExcelPath = fullfile(derivativesDir, 'Master_Siemens_Cardiac_QC.xlsx');
    if exist(qcExcelPath, 'file')
        delete(qcExcelPath);
    end
    writetable(masterCardiacQC, qcExcelPath, 'Sheet', 'Siemens_Cardiac_QC');
    fprintf('\n================================================================\n');
    fprintf('SIEMENS CARDIAC PREP COMPLETE! QC Excel saved to:\n  %s\n', qcExcelPath);
    fprintf('================================================================\n');
end

%% ========================================================================
%  LOCAL HELPER FUNCTIONS
%  ========================================================================

function selectedPath = pickRunMatchedPhysio(dirStruct, runNumber)
%PICKRUNMATCHEDPHYSIO Strictly match runNumber and prefer .tsv over .tsv.gz if both exist.
    selectedPath = '';
    if isempty(dirStruct)
        return;
    end

    allPaths = unique(arrayfun(@(f) fullfile(f.folder, f.name), dirStruct, 'UniformOutput', false), 'stable');
    runRegex = sprintf('(^|[^a-z0-9])(run[-_]?0*%d|sess[-_]?0*%d)([^0-9]|$)', runNumber, runNumber);

    matched = {};
    for idx = 1:numel(allPaths)
        [~, fName, ~] = fileparts(allPaths{idx});
        if ~isempty(regexp(lower(fName), runRegex, 'once'))
            matched{end+1} = allPaths{idx}; %#ok<AGROW>
        end
    end

    if ~isempty(matched)
        % Prefer uncompressed .tsv if both .tsv and .tsv.gz exist for the same run
        uncompressed = matched(endsWith(lower(matched), '.tsv'));
        if ~isempty(uncompressed)
            selectedPath = uncompressed{1};
        else
            selectedPath = matched{1};
        end
        return;
    end

    % Accept a single unmatched file only if it does not name another run
    if numel(allPaths) == 1
        [~, fName, ~] = fileparts(allPaths{1});
        otherRun = regexp(lower(fName), '(run[-_]?|sess[-_]?)(\d+)', 'tokens', 'once');
        if isempty(otherRun) || str2double(otherRun{2}) == runNumber
            selectedPath = allPaths{1};
        end
    end
end

function qcRow = makeMissingCardiacQC(subjectID, groupLabel, runNumber, runID)
%MAKEMISSINGCARDIACQC Populate a flagged QC row when Siemens physio file is missing.
    qcRow = struct( ...
        'SubjectID',            string(subjectID), ...
        'Group',                groupLabel, ...
        'Run',                  runNumber, ...
        'RunID',                string(runID), ...
        'Cardiac_Column',       "", ...
        'Siemens_Fs_Hz',        NaN, ...
        'Output_Fs_Hz',         NaN, ...
        'StartTime_s',          NaN, ...
        'Output_Samples',       0, ...
        'Output_Duration_s',    NaN, ...
        'PreScan_Coverage_s',   NaN, ...
        'PostScan_Coverage_s',  NaN, ...
        'Raw_NaNs_Filled',      NaN, ...
        'Edge_Samples_Clamped', NaN, ...
        'Est_HeartRate_bpm',    NaN, ...
        'Flag_MissingPhysio',   true, ...
        'Flag_FlatOrZero',      true, ...
        'Flag_ShortLog',        true, ...
        'Flag_AbnormalHR',      true, ...
        'NEEDS_MANUAL_CHECK',   true);
end
