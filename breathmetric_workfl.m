%% ========================================================================
%  SCRIPT 2: BREATHMETRICS & BLOCK/CONDITION EXTRACTION (GLM-READY)
%  Study: Unravelling the Neural Network of Breathing (BreathNet / DM1)
%  ========================================================================
%  Prerequisites:
%    Run Script 1 (lagEst_Align.m) first to generate *_Aligned_For_BM.mat
%    files inside derivativesDir.
%
%  Pipeline overview (automated across all subjects & runs):
%    1. Load aligned 10 kHz airway flow from Script 1 (derivativesDir)
%    2. Anti-aliased downsampling to 1 kHz & BreathMetrics (zScore = 0,
%       preserving calibrated physical units: L/s for flow, L for volume)
%    3. Extract clean breath-by-breath timings (in seconds, ready for SPM
%       event-related GLM) and core BreathMetrics features
%    4. Locate or auto-merge BIDS Presentation event files from
%       bidsEventsRootDir\sub-*\**\func\*_events.tsv into condition blocks
%    5. Assign breaths to REST / PACED / LOADED blocks, compute unbiased
%       breath counts & breathing rates, and build Block/Condition tables
%    6. Save diagnostic figures (Fig 4 & Fig 5), per-run CSV/.mat outputs,
%       and Master CSV / Excel summary workbooks
%  ========================================================================

if ~exist('PIPELINE_CONFIG', 'var')
    clear; close all; clc;
end

%% ========================================================================
%  STEP 1. USER SETTINGS & CONFIGURATION
%  ========================================================================

% --- 1A. Paths (inherited from run_BreathNet_Pipeline.m if present) ---
if exist('PIPELINE_CONFIG', 'var') && isstruct(PIPELINE_CONFIG)
    breathmetricsDir    = PIPELINE_CONFIG.breathmetricsDir;
    derivativesDir      = PIPELINE_CONFIG.derivativesDir;
    bidsEventsRootDir   = PIPELINE_CONFIG.bidsRootDir;
    showFiguresOnScreen = PIPELINE_CONFIG.showFiguresOnScreen;
else
    breathmetricsDir    = 'C:\Users\Z531210\BREATH_NET_toolkits\breathmetrics';
    derivativesDir      = 'P:\3024015.01\derivatives\BM_output';
    bidsEventsRootDir   = 'P:\3024015.01\bids_field_maps2';
    showFiguresOnScreen = false;
end

% Add BreathMetrics toolbox + breathmetrics_functions/ subfolder to MATLAB path
if exist(breathmetricsDir, 'dir')
    addpath(genpath(breathmetricsDir));
elseif ~isempty(which('breathmetrics'))
    addpath(genpath(fileparts(which('breathmetrics'))));
else
    error('BreathMetrics toolbox not found. Update breathmetricsDir in STEP 1.');
end

% --- 1B. Event merging options ---
forceRecomputeMergedEvents = false; % false = reuse existing *_events_merged.tsv if found
saveMergedCopyInBidsFunc   = false; % true  = also save merged TSV next to raw file in BIDS func/
                                    % (a merged copy is always saved inside bmOutputDir)

% --- 1C. Downsampling & BreathMetrics settings ---
targetFs                 = 1000;      % BreathMetrics requires <= 5000 Hz (1000 Hz recommended)
useAntiAliasing          = true;      % true = zero-phase FIR low-pass via resample() to block MRI gradient aliasing
zScore                   = 0;         % 0 = keep calibrated physical units (L/s and L) for group comparisons
baselineCorrectionMethod = 'sliding'; % 60 s sliding-window baseline drift removal
simplify                 = 1;         % Enforce matched inhale/exhale pairs
verbose                  = 0;

% --- 1D. Block assignment rule for breath morphology & GLM Condition labels ---
%   'onset_in_block'       : Inhale onset in [onset, end_time) — includes breaths starting
%                            inside the block even if exhalation finishes slightly after
%   'majority_overlap'     : >= 50% of breath [InhaleOnset, ExhaleOffset] lies inside block
%   'inspiration_in_block' : Complete inhale [InhaleOnset, InhaleOffset] lies inside block
%   'strict'               : Complete breath [InhaleOnset, ExhaleOffset] lies inside block
% NOTE: NumberOfBreaths and BreathingRate ALWAYS use onset-in-block [onset, end_time)
%       so counts and rates stay unbiased even if you change morphologyAssignmentRule.
morphologyAssignmentRule = 'onset_in_block';

% --- 1E. Figure visibility ---
if showFiguresOnScreen
    figVisibility = 'on';
else
    figVisibility = 'off';
end

% Core physical BreathMetrics features summarized across runs, blocks, and conditions
breathMetricVars = { ...
    'InhaleDuration_s', 'ExhaleDuration_s', ...
    'InhaleVolume_L', 'ExhaleVolume_L', ...
    'PeakInspiratoryFlow_Ls', 'TroughExpiratoryFlow_Ls'};

%% ========================================================================
%  STEP 2. DISCOVER ALIGNED RUN FILES FROM SCRIPT 1
%  ========================================================================

if ~exist(derivativesDir, 'dir')
    error('derivativesDir does not exist: %s', derivativesDir);
end

alignedFiles = dir(fullfile(derivativesDir, '**', '*_Aligned_For_BM.mat'));
if isempty(alignedFiles)
    error('No *_Aligned_For_BM.mat files found under %s. Run Script 1 (lagEst_Align.m) first.', derivativesDir);
end

fprintf('Found %d aligned run file(s) in:\n  %s\n', numel(alignedFiles), derivativesDir);
fprintf('BIDS events root:\n  %s\n', bidsEventsRootDir);

% Master tables accumulated across all subjects and runs
masterQCTable        = table();
masterBlockTable     = table(); % In-memory accumulator used to build pooled condition summary
masterConditionTable = table(); % 6 rows/subject (3 conditions x 2 runs) for final stats

%% ========================================================================
%  STEP 3. BATCH PROCESSING LOOP (ONE ITERATION PER SUBJECT RUN)
%  ========================================================================

for iFile = 1:numel(alignedFiles)

    close all;

    % Load aligned physiological data & metadata saved by Script 1
    handoffFullPath = fullfile(alignedFiles(iFile).folder, alignedFiles(iFile).name);
    subjectDerivDir = fileparts(alignedFiles(iFile).folder); % <derivativesDir>/<subjectID>

    loaded         = load(handoffFullPath);
    alignedData    = loaded.alignedData;
    lagTriggerInfo = loaded.lagTriggerInfo;
    fs             = loaded.fs;
    subjectID      = char(string(loaded.subjectID));
    groupLabel     = loaded.groupLabel;
    runNumber      = loaded.runNumber;
    runID          = char(string(loaded.runID));

    % Save BreathMetrics outputs in the SAME <derivativesDir>/<subjectID>/run-X folder as Scripts 1 & 2
    bmOutputDir = alignedFiles(iFile).folder;
    if ~exist(bmOutputDir, 'dir')
        mkdir(bmOutputDir);
    end

    fprintf('\n================================================================\n');
    fprintf('PART 2 (%d/%d): %s  [Group: %s]\n', iFile, numel(alignedFiles), runID, string(groupLabel));
    fprintf('================================================================\n');

    try
        %% ----------------------------------------------------------------
        %  3.1 ANTI-ALIASED DOWNSAMPLING & BREATHMETRICS (PHYSICAL UNITS)
        %  ----------------------------------------------------------------
        flow_aligned = double(alignedData.Flow(:));
        hadNaNFlow   = any(isnan(flow_aligned));

        if useAntiAliasing
            % Interpolate any isolated NaNs before FIR anti-aliasing via resample()
            if hadNaNFlow
                warning('Flow signal for %s has %d NaN sample(s); linearly interpolating before downsampling.', ...
                    runID, sum(isnan(flow_aligned)));
                flow_for_ds = fillmissing(flow_aligned, 'linear', 'EndValues', 'nearest');
            else
                flow_for_ds = flow_aligned;
            end
            [p, q]           = rat(targetFs / fs);
            flowSignal_small = resample(flow_for_ds, p, q);
            fs_small         = fs * (p / q);
        else
            downsampleFactor = round(fs / targetFs);
            fs_small         = fs / downsampleFactor;
            flowSignal_small = flow_aligned(1:downsampleFactor:end);
        end
        flowSignal_small = flowSignal_small(:);

        % Run BreathMetrics once with zScore = 0 (sliding baseline correction, native L/s & L)
        bmObj = breathmetrics(flowSignal_small, fs_small, 'humanAirflow');
        bmObj.estimateAllFeatures(zScore, baselineCorrectionMethod, simplify, verbose);

        % Spectral QC: ratio of high-frequency noise (2-50 Hz) to respiratory band (0.05-1 Hz)
        [pxx, fVec]  = periodogram(flowSignal_small - mean(flowSignal_small, 'omitnan'), [], [], fs_small);
        respPower    = sum(pxx(fVec >= 0.05 & fVec <= 1.0));
        hfNoisePow   = sum(pxx(fVec > 2.0  & fVec <= 50.0));
        hfNoiseRatio = hfNoisePow / max(respPower, eps);

        % Figure 4: Full-run BreathMetrics feature overview (downsample long trace to 50 Hz for lightweight .fig)
        figBM_Full = plotRespiratoryFeatures(bmObj, [], 36);
        set(figBM_Full, 'Visible', figVisibility, 'Color', 'w', 'Position', [100 100 1500 550]);
        title(sprintf('%s — BreathMetrics Respiratory Features (Physical Units: L/s)', runID), 'Interpreter', 'none');
        plotStepBM = max(1, round(fs_small / 50));
        hLines     = findall(figBM_Full, 'Type', 'line');
        for lIdx = 1:numel(hLines)
            if numel(hLines(lIdx).XData) > 100000
                hLines(lIdx).XData = hLines(lIdx).XData(1:plotStepBM:end);
                hLines(lIdx).YData = hLines(lIdx).YData(1:plotStepBM:end);
            end
        end

        fig4Path = fullfile(bmOutputDir, sprintf('%s_Fig4_BM_Features_FullRun', runID));
        exportgraphics(figBM_Full, [fig4Path '.png'], 'Resolution', 300);
        set(figBM_Full, 'CreateFcn', 'set(gcbf, ''Visible'', ''on'')');
        savefig(figBM_Full, [fig4Path '.fig']);

        %% ----------------------------------------------------------------
        %  3.2 BUILD CLEAN BREATH-BY-BREATH TABLE (TIMINGS IN SECONDS)
        %  ----------------------------------------------------------------
        % Ensure consistent length across all BreathMetrics feature vectors
        featureLengths = [
            numel(bmObj.inhaleOnsets);         numel(bmObj.exhaleOnsets);
            numel(bmObj.inhaleOffsets);        numel(bmObj.exhaleOffsets);
            numel(bmObj.inhalePeaks);          numel(bmObj.exhaleTroughs);
            numel(bmObj.inhaleDurations);      numel(bmObj.exhaleDurations);
            numel(bmObj.inhaleVolumes);        numel(bmObj.exhaleVolumes);
            numel(bmObj.peakInspiratoryFlows); numel(bmObj.troughExpiratoryFlows)
        ];

        nRawBreaths = min(featureLengths);
        if nRawBreaths == 0
            error('BreathMetrics did not detect any breaths.');
        end

        % Extract sample indices and remove incomplete/invalid breaths (e.g. cut off at scan end)
        rawInhaleOnsets  = reshape(bmObj.inhaleOnsets(1:nRawBreaths),  [], 1);
        rawExhaleOnsets  = reshape(bmObj.exhaleOnsets(1:nRawBreaths),  [], 1);
        rawInhaleOffsets = reshape(bmObj.inhaleOffsets(1:nRawBreaths), [], 1);
        rawExhaleOffsets = reshape(bmObj.exhaleOffsets(1:nRawBreaths), [], 1);
        nTimePts         = numel(bmObj.time);

        validMask = ...
            ~isnan(rawInhaleOnsets)  & rawInhaleOnsets  >= 1 & rawInhaleOnsets  <= nTimePts & ...
            ~isnan(rawExhaleOnsets)  & rawExhaleOnsets  >= 1 & rawExhaleOnsets  <= nTimePts & ...
            ~isnan(rawInhaleOffsets) & rawInhaleOffsets >= 1 & rawInhaleOffsets <= nTimePts & ...
            ~isnan(rawExhaleOffsets) & rawExhaleOffsets >= 1 & rawExhaleOffsets <= nTimePts & ...
            rawExhaleOffsets > rawInhaleOnsets;

        flag_LastBreathRemoved = ~validMask(end);
        nMidRunBreathsRemoved  = sum(~validMask(1:max(end-1, 0)));

        if flag_LastBreathRemoved
            fprintf('  --> [FLAG] Last breath (#%d) had NaN/invalid offset and was removed.\n', nRawBreaths);
        end
        if nMidRunBreathsRemoved > 0
            fprintf('  --> [FLAG] %d mid-run breath(s) had invalid onset/offset and were removed.\n', nMidRunBreathsRemoved);
        end

        rawBreathIndex   = find(validMask); % Preserves original sequence to detect gaps for IBI
        nCompleteBreaths = numel(rawBreathIndex);
        if nCompleteBreaths == 0
            error('No complete valid breaths remained after filtering.');
        end

        % Convert BreathMetrics sample indices to event times in seconds (t = 0 at 1st MRI trigger)
        inhaleOnsetTime_s  = samplesToTime(bmObj.inhaleOnsets(rawBreathIndex),  bmObj.time);
        inhalePeakTime_s   = samplesToTime(bmObj.inhalePeaks(rawBreathIndex),   bmObj.time);
        inhaleOffsetTime_s = samplesToTime(bmObj.inhaleOffsets(rawBreathIndex), bmObj.time);
        exhaleOnsetTime_s  = samplesToTime(bmObj.exhaleOnsets(rawBreathIndex),  bmObj.time);
        exhaleTroughTime_s = samplesToTime(bmObj.exhaleTroughs(rawBreathIndex), bmObj.time);
        exhaleOffsetTime_s = samplesToTime(bmObj.exhaleOffsets(rawBreathIndex), bmObj.time);

        % Assemble clean breath-by-breath table (timings in seconds + core physical features)
        breathTable = table( ...
            repmat(string(subjectID), nCompleteBreaths, 1), ...
            repmat(groupLabel, nCompleteBreaths, 1), ...
            repmat(runNumber, nCompleteBreaths, 1), ...
            (1:nCompleteBreaths)', ...
            rawBreathIndex, ...
            inhaleOnsetTime_s, inhalePeakTime_s, inhaleOffsetTime_s, ...
            exhaleOnsetTime_s, exhaleTroughTime_s, exhaleOffsetTime_s, ...
            reshape(bmObj.inhaleDurations(rawBreathIndex),       [], 1), ...
            reshape(bmObj.exhaleDurations(rawBreathIndex),       [], 1), ...
            reshape(bmObj.inhaleVolumes(rawBreathIndex),         [], 1), ...
            reshape(bmObj.exhaleVolumes(rawBreathIndex),         [], 1), ...
            reshape(bmObj.peakInspiratoryFlows(rawBreathIndex),  [], 1), ...
            reshape(bmObj.troughExpiratoryFlows(rawBreathIndex), [], 1), ...
            'VariableNames', { ...
            'SubjectID', 'Group', 'Run', 'BreathNumber', 'RawBreathIndex', ...
            'InhaleOnsetTime_s', 'InhalePeakTime_s', 'InhaleOffsetTime_s', ...
            'ExhaleOnsetTime_s', 'ExhaleTroughTime_s', 'ExhaleOffsetTime_s', ...
            'InhaleDuration_s', 'ExhaleDuration_s', ...
            'InhaleVolume_L', 'ExhaleVolume_L', ...
            'PeakInspiratoryFlow_Ls', 'TroughExpiratoryFlow_Ls'});

        %% ----------------------------------------------------------------
        %  3.3 LOAD/MERGE BIDS EVENTS, ASSIGN BREATHS & SUMMARIZE BLOCKS
        %  ----------------------------------------------------------------
        [events, selectedTsvPath] = loadOrMergeRunEvents( ...
            subjectID, runNumber, bidsEventsRootDir, subjectDerivDir, bmOutputDir, ...
            forceRecomputeMergedEvents, saveMergedCopyInBidsFunc);

        blockSummary       = table();
        conditionSummary   = table();
        flag_EventsMissing = isempty(events) || isempty(selectedTsvPath);

        if ~flag_EventsMissing
            events = sortrows(events, 'onset');
            events.trial_type = categorical(events.trial_type);
            events.block      = (1:height(events))';
            events.end_time   = events.onset + events.duration;
            nBlocks           = height(events);

            breathSpan = max(breathTable.ExhaleOffsetTime_s - breathTable.InhaleOnsetTime_s, eps);

            % Assign each breath to a block & condition (for both condition tables and GLM stratification)
            breathTable.Block_Onset     = nan(nCompleteBreaths, 1);
            breathTable.Block           = nan(nCompleteBreaths, 1);
            breathTable.Condition       = categorical(repmat("UNASSIGNED", nCompleteBreaths, 1));
            breathTable.CrossesBlockEnd = false(nCompleteBreaths, 1);

            for b = 1:nBlocks
                bStart = events.onset(b);
                bEnd   = events.end_time(b);

                % Unbiased onset-in-block rule [onset, end_time) used for breath counting & rate
                startsInBlock = breathTable.InhaleOnsetTime_s >= bStart & ...
                                breathTable.InhaleOnsetTime_s <  bEnd;
                breathTable.Block_Onset(startsInBlock) = events.block(b);

                % Configurable morphology/condition rule
                switch lower(morphologyAssignmentRule)
                    case 'onset_in_block'
                        inBlock = startsInBlock;
                    case 'majority_overlap'
                        overlap_s = max(0, min(bEnd, breathTable.ExhaleOffsetTime_s) - max(bStart, breathTable.InhaleOnsetTime_s));
                        inBlock   = ((overlap_s ./ breathSpan) >= 0.5) & isnan(breathTable.Block);
                    case 'inspiration_in_block'
                        inBlock = breathTable.InhaleOnsetTime_s  >= bStart & ...
                                  breathTable.InhaleOffsetTime_s <= bEnd;
                    case 'strict'
                        inBlock = breathTable.InhaleOnsetTime_s  >= bStart & ...
                                  breathTable.ExhaleOffsetTime_s <= bEnd;
                    otherwise
                        error('Unknown morphologyAssignmentRule: %s', morphologyAssignmentRule);
                end

                breathTable.Block(inBlock)           = events.block(b);
                breathTable.Condition(inBlock)       = events.trial_type(b);
                breathTable.CrossesBlockEnd(inBlock) = breathTable.ExhaleOffsetTime_s(inBlock) > bEnd;
            end

            breathTable_blocks = breathTable(~isnan(breathTable.Block), :);

            % --- Block-by-block breath counts & breathing rates ---
            nBreathsPerBlock = zeros(nBlocks, 1);
            meanIBI_s        = nan(nBlocks, 1);
            brIBI_bpm        = nan(nBlocks, 1);

            for b = 1:nBlocks
                idxOnset = find(breathTable.Block_Onset == events.block(b));
                nBreathsPerBlock(b) = numel(idxOnset);

                % Compute IBI only across consecutive breaths (skips gaps if a mid-run breath was dropped)
                if numel(idxOnset) >= 2
                    ibis     = diff(breathTable.InhaleOnsetTime_s(idxOnset));
                    isConsec = (diff(breathTable.RawBreathIndex(idxOnset)) == 1);
                    validIBI = ibis(isConsec);
                    if ~isempty(validIBI)
                        meanIBI_s(b) = mean(validIBI, 'omitnan');
                        brIBI_bpm(b) = 60 / meanIBI_s(b);
                    end
                end
            end

            blockBase = table( ...
                repmat(string(subjectID), nBlocks, 1), repmat(groupLabel, nBlocks, 1), ...
                repmat(runNumber, nBlocks, 1), repmat(string(runID), nBlocks, 1), ...
                events.block, events.trial_type, events.onset, events.duration, ...
                nBreathsPerBlock, brIBI_bpm, (nBreathsPerBlock ./ events.duration) * 60, meanIBI_s, ...
                'VariableNames', { ...
                'SubjectID', 'Group', 'Run', 'RunID', ...
                'Block', 'Condition', 'Onset_s', 'Duration_s', ...
                'NumberOfBreaths', 'BreathingRate_IBI_bpm', 'BreathingRate_count_bpm', 'MeanInterBreathInterval_s'});

            % Aggregate all core BreathMetrics features per block in one vectorized call
            if ~isempty(breathTable_blocks)
                blockMeans = groupsummary(breathTable_blocks, 'Block', 'mean', breathMetricVars);
                blockMeans.GroupCount = [];
                blockMeans.Properties.VariableNames = regexprep(blockMeans.Properties.VariableNames, '^mean_', 'Mean_');
                blockSummary = outerjoin(blockBase, blockMeans, 'Keys', 'Block', 'Type', 'left', 'MergeKeys', true);
            else
                blockSummary = blockBase;
                for vIdx = 1:numel(breathMetricVars)
                    blockSummary.(['Mean_' breathMetricVars{vIdx}]) = nan(nBlocks, 1);
                end
            end

            % Per-run Condition Summary (3 rows per run: REST, PACED, LOADED; mean & SD across blocks)
            blockMetricCols  = blockSummary.Properties.VariableNames(9:end);
            conditionSummary = groupsummary(blockSummary, {'SubjectID', 'Group', 'Run', 'RunID', 'Condition'}, ...
                {'mean', 'std'}, blockMetricCols);
            conditionSummary.Properties.VariableNames{'GroupCount'} = 'N_Blocks';

            writetable(blockSummary,     fullfile(bmOutputDir, sprintf('%s_Block_Summary.csv', runID)));
            writetable(conditionSummary, fullfile(bmOutputDir, sprintf('%s_Condition_Summary.csv', runID)));
            masterBlockTable     = [masterBlockTable;     blockSummary];     %#ok<AGROW>
            masterConditionTable = [masterConditionTable; conditionSummary]; %#ok<AGROW>

            % Figure 5: Visual inspection of breath-to-block assignment
            fig5Path = fullfile(bmOutputDir, sprintf('%s_Fig5_BM_BreathAssignment', runID));
            saveBreathAssignmentFigure(bmObj, breathTable, events, runID, morphologyAssignmentRule, figVisibility, fig5Path);
        else
            warning('No run-matched *_events.tsv or *_events_merged.tsv file found for %s under %s.', ...
                runID, fullfile(bidsEventsRootDir, subjectID));
        end

        % Save breath-by-breath table (timings + physical metrics + Block/Condition labels)
        writetable(breathTable, fullfile(bmOutputDir, sprintf('%s_BreathByBreath_Table.csv', runID)));

        %% ----------------------------------------------------------------
        %  3.4 MERGE PART 1 + PART 2 QC FLAGS & SAVE RUN WORKSPACE
        %  ----------------------------------------------------------------
        flag_NoisyFlowSignal = hfNoiseRatio > 0.15;
        needsManualReview    = flag_LastBreathRemoved || (nMidRunBreathsRemoved > 0) || ...
                               flag_NoisyFlowSignal || flag_EventsMissing || hadNaNFlow || ...
                               lagTriggerInfo.Flag_WeakLagCorr || lagTriggerInfo.Flag_TriggerIssue;

        processingInfo = lagTriggerInfo;
        processingInfo.Target_Fs_Hz           = fs_small;
        processingInfo.AntiAliasing_Applied   = useAntiAliasing;
        processingInfo.Morphology_Rule        = string(morphologyAssignmentRule);
        processingInfo.Raw_Breaths            = nRawBreaths;
        processingInfo.Complete_Breaths       = nCompleteBreaths;
        processingInfo.HF_Noise_Ratio         = hfNoiseRatio;
        processingInfo.Flag_NaNFlowInput      = hadNaNFlow;
        processingInfo.Flag_EventsMissing     = flag_EventsMissing;
        processingInfo.Flag_LastBreathRemoved = flag_LastBreathRemoved;
        processingInfo.Flag_MidRunRemoved     = nMidRunBreathsRemoved;
        processingInfo.Flag_NoisySignal       = flag_NoisyFlowSignal;
        processingInfo.NEEDS_MANUAL_CHECK     = needsManualReview;

        save(fullfile(bmOutputDir, sprintf('%s_BM_Workspace.mat', runID)), ...
            'bmObj', 'processingInfo', 'breathTable', ...
            'blockSummary', 'conditionSummary', '-v7.3');

        masterQCTable = [masterQCTable; struct2table(processingInfo)]; %#ok<AGROW>
        fprintf('SUCCESS: BreathMetrics outputs saved to %s\n', bmOutputDir);

    catch ME
        fprintf(2, 'ERROR on %s: %s\n', runID, ME.message);
    end
end

%% ========================================================================
%  STEP 4. EXPORT FINAL MASTER EXCEL FOR STATISTICS
%  ========================================================================

condOrder = {'REST', 'PACED', 'LOADED'};

% Sheet 1: Subject x Run x Condition (6 rows/subject: 3 conditions x 2 runs)
if ~isempty(masterConditionTable)
    presentCats = categories(masterConditionTable.Condition);
    orderedCats = [condOrder(ismember(condOrder, presentCats)), setdiff(presentCats', condOrder, 'stable')];
    masterConditionTable.Condition = reordercats(masterConditionTable.Condition, orderedCats);
    masterConditionTable = sortrows(masterConditionTable, {'SubjectID', 'Run', 'Condition'});
end

% Sheet 2: Subject x Condition Pooled across both runs (3 rows/subject)
subjectPooledCondTable = table();
if ~isempty(masterBlockTable)
    varsToAggregate = masterBlockTable.Properties.VariableNames(9:end);
    subjectPooledCondTable = groupsummary(masterBlockTable, ...
        {'SubjectID', 'Group', 'Condition'}, {'mean', 'std'}, varsToAggregate);
    subjectPooledCondTable.Properties.VariableNames{'GroupCount'} = 'N_Blocks';

    presentCats = categories(subjectPooledCondTable.Condition);
    orderedCats = [condOrder(ismember(condOrder, presentCats)), setdiff(presentCats', condOrder, 'stable')];
    subjectPooledCondTable.Condition = reordercats(subjectPooledCondTable.Condition, orderedCats);
    subjectPooledCondTable = sortrows(subjectPooledCondTable, {'SubjectID', 'Condition'});
end

% Write single Master Excel file ready for statistical software
masterStatsExcel = fullfile(derivativesDir, 'Master_Statistics_Subject_Run_Condition.xlsx');
if exist(masterStatsExcel, 'file')
    delete(masterStatsExcel);
end
if ~isempty(masterConditionTable)
    writetable(masterConditionTable, masterStatsExcel, 'Sheet', 'Subject_Run_Condition');
end
if ~isempty(subjectPooledCondTable)
    writetable(subjectPooledCondTable, masterStatsExcel, 'Sheet', 'Subject_Condition_Pooled');
end
if ~isempty(masterQCTable)
    writetable(masterQCTable, masterStatsExcel, 'Sheet', 'QC_Flags');
end

fprintf('\n================================================================\n');
fprintf('SCRIPT 2 COMPLETE! Final statistics Excel saved to:\n  %s\n', masterStatsExcel);
fprintf('================================================================\n');

%% ========================================================================
%  LOCAL HELPER FUNCTIONS
%  ========================================================================

function time_s = samplesToTime(sampleIdx, timeVec)
%SAMPLESTOTIME Convert BreathMetrics sample indices to seconds (NaN if invalid).
    sampleIdx = reshape(sampleIdx, [], 1);
    time_s    = nan(numel(sampleIdx), 1);
    isValid   = ~isnan(sampleIdx) & sampleIdx >= 1 & sampleIdx <= numel(timeVec);
    time_s(isValid) = timeVec(sampleIdx(isValid));
end

function [events, selectedTsvPath] = loadOrMergeRunEvents( ...
        subjectID, runNumber, bidsEventsRootDir, subjectDerivDir, bmOutputDir, ...
        forceRecompute, saveCopyInBids)
%LOADORMERGERUNEVENTS Find an existing merged TSV or auto-merge raw BIDS *_events.tsv.
    events          = table();
    selectedTsvPath = '';

    % 1. Reuse an existing merged events TSV if present (unless recomputation is forced)
    if ~forceRecompute
        existingMerged = [ ...
            dir(fullfile(bmOutputDir, '*events_merged*.tsv')); ...
            dir(fullfile(bidsEventsRootDir, subjectID, '**', 'func', '*events_merged*.tsv')); ...
            dir(fullfile(subjectDerivDir, '**', '*events_merged*.tsv'))];
        selectedTsvPath = pickRunMatchedTsv(existingMerged, runNumber);
    end

    if ~isempty(selectedTsvPath)
        fprintf('  Using existing merged events TSV: %s\n', selectedTsvPath);
        events = readtable(selectedTsvPath, 'FileType', 'text', 'Delimiter', '\t', 'TextType', 'string');
        return;
    end

    % 2. Otherwise locate raw Presentation *_events.tsv in <bidsEventsRootDir>\<subjectID>\**\func\
    rawCandidates = dir(fullfile(bidsEventsRootDir, subjectID, '**', 'func', '*_events.tsv'));
    if isempty(rawCandidates)
        rawCandidates = dir(fullfile(bidsEventsRootDir, subjectID, '**', '*_events.tsv'));
    end
    if ~isempty(rawCandidates)
        isMerged      = arrayfun(@(f) contains(lower(f.name), 'merged'), rawCandidates);
        rawCandidates = rawCandidates(~isMerged);
    end

    selectedRawTsv = pickRunMatchedTsv(rawCandidates, runNumber);
    if isempty(selectedRawTsv)
        return;
    end

    % 3. Merge into blocks and save copy in bmOutputDir (and optionally BIDS func/)
    [rawFolder, rawBase, ~] = fileparts(selectedRawTsv);
    mergedFileName          = [rawBase '_merged.tsv'];
    mergedDerivPath         = fullfile(bmOutputDir, mergedFileName);

    outPaths = {mergedDerivPath};
    if saveCopyInBids
        outPaths{end+1} = fullfile(rawFolder, mergedFileName);
    end

    fprintf('  Raw events TSV found: %s\n', selectedRawTsv);
    events          = mergePresentationEvents(selectedRawTsv, outPaths);
    selectedTsvPath = mergedDerivPath;
    fprintf('  Merged events saved:  %s (%d blocks)\n', mergedDerivPath, height(events));
end

function selectedPath = pickRunMatchedTsv(dirStruct, runNumber)
%PICKRUNMATCHEDTSV Deduplicate candidate TSVs and strictly match runNumber.
    selectedPath = '';
    if isempty(dirStruct)
        return;
    end

    tsvPaths = unique(arrayfun(@(f) fullfile(f.folder, f.name), dirStruct, 'UniformOutput', false), 'stable');
    runRegex = sprintf('(^|[^a-z0-9])(run[-_]?0*%d|sess[-_]?0*%d)([^0-9]|$)', runNumber, runNumber);

    for idx = 1:numel(tsvPaths)
        [~, tBase, ~] = fileparts(tsvPaths{idx});
        if ~isempty(regexp(lower(tBase), runRegex, 'once'))
            selectedPath = tsvPaths{idx};
            return;
        end
    end

    % Accept a single file only if its filename does not explicitly specify another run
    if numel(tsvPaths) == 1
        [~, tBase, ~] = fileparts(tsvPaths{1});
        otherRunMatch = regexp(lower(tBase), '(run[-_]?|sess[-_]?)(\d+)', 'tokens', 'once');
        if isempty(otherRunMatch) || str2double(otherRunMatch{2}) == runNumber
            selectedPath = tsvPaths{1};
        end
    end
end

function mergedEvents = mergePresentationEvents(rawTsvPath, outPaths)
%MERGEPRESENTATIONEVENTS Merge raw Presentation *_events.tsv into condition blocks.
%   Replicates Presentation_events_converter.py:
%     1. Trim & uppercase trial_type; drop BREAK rows
%     2. Strip IN_/OUT_ prefixes (IN_PACED/OUT_PACED -> PACED, etc.)
%     3. Group by Trial_nr: onset = min(onset), duration = max(end) - min(onset)
%     4. Sort chronologically by onset and write BIDS-compliant TSV(s)

    opts = detectImportOptions(rawTsvPath, 'FileType', 'text', 'Delimiter', '\t');
    opts.VariableNamingRule = 'preserve';
    opts = setvaropts(opts, opts.VariableNames, 'TreatAsMissing', {'n/a', 'N/A', 'NA'});
    rawTbl = readtable(rawTsvPath, opts);

    cleanNames = strtrim(rawTbl.Properties.VariableNames);
    rawTbl.Properties.VariableNames = cleanNames;

    onsetIdx = find(strcmpi(cleanNames, 'onset'), 1);
    durIdx   = find(strcmpi(cleanNames, 'duration'), 1);
    ttIdx    = find(strcmpi(cleanNames, 'trial_type'), 1);
    trialIdx = find(strcmpi(cleanNames, 'trial_nr'), 1);

    if isempty(onsetIdx) || isempty(durIdx) || isempty(ttIdx)
        error('Events file %s is missing required column(s): onset, duration, trial_type.', rawTsvPath);
    end

    onsetAll = toNumericCol(rawTbl{:, onsetIdx});
    durAll   = toNumericCol(rawTbl{:, durIdx});
    ttAll    = upper(strtrim(string(rawTbl{:, ttIdx})));

    % Drop BREAK rows and strip leading IN_/OUT_ cue prefixes
    keepMask  = ~startsWith(ttAll, "BREAK");
    onsetKept = onsetAll(keepMask);
    durKept   = durAll(keepMask);
    endKept   = onsetKept + durKept;
    ttKept    = regexprep(ttAll(keepMask), '^(IN_|OUT_)', '');

    if ~isempty(trialIdx)
        trialNrKept = rawTbl{keepMask, trialIdx};
        if isnumeric(trialNrKept)
            trialNrKept = double(trialNrKept);
            validTrial  = ~isnan(trialNrKept);
        else
            trialNrKept = string(trialNrKept);
            validTrial  = ~ismissing(trialNrKept) & strlength(strtrim(trialNrKept)) > 0;
        end

        onsetKept   = onsetKept(validTrial);
        endKept     = endKept(validTrial);
        ttKept      = ttKept(validTrial);
        trialNrKept = trialNrKept(validTrial);

        [uniqueTrials, ~, grpIdx] = unique(trialNrKept, 'stable');
        nGroups = numel(uniqueTrials);

        mOnset = nan(nGroups, 1);
        mDur   = nan(nGroups, 1);
        mType  = strings(nGroups, 1);

        for g = 1:nGroups
            rows      = (grpIdx == g);
            firstRow  = find(rows, 1, 'first');
            mOnset(g) = min(onsetKept(rows));
            mDur(g)   = max(endKept(rows)) - mOnset(g);
            mType(g)  = ttKept(firstRow);
        end

        mergedEvents = table(mOnset, mDur, mType, 'VariableNames', {'onset', 'duration', 'trial_type'});
    else
        warning('Column "Trial_nr" not found in %s; keeping filtered rows ungrouped.', rawTsvPath);
        mergedEvents = table(onsetKept, durKept, ttKept, 'VariableNames', {'onset', 'duration', 'trial_type'});
    end

    mergedEvents = sortrows(mergedEvents, 'onset');

    % Export tab-delimited BIDS TSV with 4-decimal timing precision
    if ischar(outPaths) || isstring(outPaths)
        outPaths = cellstr(outPaths);
    end
    for pIdx = 1:numel(outPaths)
        outFile = outPaths{pIdx};
        outDir  = fileparts(outFile);
        if ~isempty(outDir) && ~exist(outDir, 'dir')
            mkdir(outDir);
        end
        fid = fopen(outFile, 'w');
        if fid == -1
            warning('Could not write merged events TSV to %s.', outFile);
            continue;
        end
        cleaner = onCleanup(@() fclose(fid)); %#ok<NASGU>
        fprintf(fid, 'onset\tduration\ttrial_type\n');
        for r = 1:height(mergedEvents)
            fprintf(fid, '%.4f\t%.4f\t%s\n', ...
                mergedEvents.onset(r), mergedEvents.duration(r), char(mergedEvents.trial_type(r)));
        end
        clear cleaner;
    end
end

function colNum = toNumericCol(rawCol)
%TONUMERICCOL Safely convert a numeric or string/cell table column to double.
    if isnumeric(rawCol)
        colNum = double(rawCol);
    else
        colNum = str2double(string(rawCol));
    end
end

function saveBreathAssignmentFigure(bmObj, breathTable, events, runID, ruleName, figVisibility, outPathBase)
%SAVEBREATHASSIGNMENTFIGURE Save Fig 5 showing how breaths map onto condition blocks.
    respiratoryTrace = bmObj.whichResp(); respiratoryTrace = respiratoryTrace(:);
    respiratoryTime  = bmObj.time(:);
    nBreaths         = height(breathTable);
    nBlocks          = height(events);

    breakBreaths    = false(nBreaths, 1);
    boundaryBreaths = false(nBreaths, 1);

    for brk = 1:max(nBlocks - 1, 0)
        breakBreaths = breakBreaths | ...
            (breathTable.InhaleOnsetTime_s  >= events.end_time(brk) & ...
             breathTable.ExhaleOffsetTime_s <= events.onset(brk + 1));
    end
    for b = 1:nBlocks
        crossStart      = breathTable.InhaleOnsetTime_s < events.onset(b)    & breathTable.ExhaleOffsetTime_s > events.onset(b);
        crossEnd        = breathTable.InhaleOnsetTime_s < events.end_time(b) & breathTable.ExhaleOffsetTime_s > events.end_time(b);
        boundaryBreaths = boundaryBreaths | crossStart | crossEnd;
    end

    anyAssigned     = ~isnan(breathTable.Block);
    condFullyInside = anyAssigned & ~breathTable.CrossesBlockEnd;
    condCrossesEnd  = anyAssigned &  breathTable.CrossesBlockEnd;
    breakBreaths    = breakBreaths    & ~anyAssigned;
    boundaryBreaths = boundaryBreaths & ~anyAssigned & ~breakBreaths;
    outsideBreaths  = ~anyAssigned & ~breakBreaths & ~boundaryBreaths;

    breathTimes  = breathTable.InhaleOnsetTime_s;
    breathValues = interp1(respiratoryTime, respiratoryTrace, breathTimes, 'linear', NaN);

    % Downsample plotted trace to 50 Hz (keeps .fig lightweight while keeping exact marker times)
    plotStep5 = max(1, round(bmObj.srate / 50));

    fig5 = figure('Name', 'Breath Assignment Inspection', ...
        'Visible', figVisibility, 'Color', 'w', 'Position', [100 100 1500 600]);
    ax = axes(fig5); hold(ax, 'on');
    hResp = plot(ax, respiratoryTime(1:plotStep5:end), respiratoryTrace(1:plotStep5:end), ...
        'k-', 'LineWidth', 0.8, 'DisplayName', 'Airway flow (L/s)');
    hCond = scatter(ax, breathTimes(condFullyInside), breathValues(condFullyInside), 45, [0 0.4470 0.7410], 'filled', 'DisplayName', 'Assigned (fully inside block)');
    hCEnd = scatter(ax, breathTimes(condCrossesEnd),  breathValues(condCrossesEnd),  55, [0.3010 0.7450 0.9330], 'filled', 'MarkerEdgeColor', [0 0.25 0.5], 'LineWidth', 1.0, 'DisplayName', 'Assigned (crosses block end)');
    hBrk  = scatter(ax, breathTimes(breakBreaths),    breathValues(breakBreaths),    45, [0.4660 0.6740 0.1880], 'filled', 'DisplayName', 'Break breath');
    hBnd  = scatter(ax, breathTimes(boundaryBreaths), breathValues(boundaryBreaths), 45, [0.8500 0.3250 0.0980], 'filled', 'DisplayName', 'Unassigned boundary breath');
    hOut  = scatter(ax, breathTimes(outsideBreaths),  breathValues(outsideBreaths),  45, [0.5 0.5 0.5], 'filled', 'DisplayName', 'Outside-event breath');

    for b = 1:nBlocks
        sLine = xline(ax, events.onset(b), '--b', ...
            sprintf('%s %d', char(string(events.trial_type(b))), b), ...
            'LineWidth', 1, 'LabelVerticalAlignment', 'top', 'LabelOrientation', 'horizontal');
        sLine.HandleVisibility = 'off';
        eLine = xline(ax, events.end_time(b), ':k', 'LineWidth', 1);
        eLine.HandleVisibility = 'off';
    end

    xlabel(ax, 'Time from first MRI trigger (s)');
    ylabel(ax, 'Airway flow (L/s, baseline-corrected)');
    title(ax, sprintf('%s — Breath Assignment (Morphology: %s | Count: onset_in_block)', runID, ruleName), 'Interpreter', 'none');
    legend(ax, [hResp, hCond, hCEnd, hBrk, hBnd, hOut], 'Location', 'best');
    grid(ax, 'on'); box(ax, 'on'); hold(ax, 'off');

    exportgraphics(fig5, [outPathBase '.png'], 'Resolution', 300);
    set(fig5, 'CreateFcn', 'set(gcbf, ''Visible'', ''on'')');
    savefig(fig5, [outPathBase '.fig']);
end