%% ========================================================================
%  AUTOMATED BIOPAC LAG ESTIMATION, MRI ALIGNMENT & BREATHMETRICS PIPELINE
%  Study: Unravelling the Neural Network of Breathing (BreathNet / DM1)
%  ========================================================================
%  What this script does automatically across all subjects & runs:
%  1. Finds all Biopac_sess1_orig.mat & Biopac_sess2_orig.mat files
%  2. Estimates O2 & CO2 lag using the complete recording & shifts gas signals
%  3. Detects MRI triggers, crops to [firstTrigger : lastTrigger-1], saves plots
%  4. Runs BreathMetrics with zScore = 1 (and also extracts physical zScore = 0
%     volumes/flows so both normalized and physical L / L/s are available)
%  5. Automatically detects & removes incomplete final breaths (missing
%     exhaleOffset = NaN) so the pipeline never crashes, and flags the run
%  6. Calls plotRespiratoryFeatures(bmObj, ...) and saves full & zoomed plots
%  7. Extracts Entire-Run features, Block-by-Block features (15 blocks),
%     Condition-level features per run, AND Subject-Level Pooled Condition
%     features across Run 1 + Run 2 for the 2x3 Group x Condition ANOVA.
%  8. Saves all figures (.png & .fig), tables (.csv), and bmObj (.mat)
%     directly in the specified derivatives folder, plus a Master Excel file.
%  ========================================================================

clear; close all; clc;

%% ========================================================================
%  STEP 1. USER SETTINGS & CONFIGURATION
%  ========================================================================

% Root dataset folder containing your subject folders (sub-h*, sub-m*)
rootDataDir = pwd;

% Target directory for all pipeline outputs and master tables
outputBaseDir = 'P:\3024015.01\derivatives\BM_output';

% BIOPAC & MRI acquisition parameters
isi_ms   = 0.1;                 % BIOPAC sampling interval in ms (10,000 Hz)
dt       = isi_ms / 1000;       % Sampling interval in seconds
fs       = 1 / dt;              % 10,000 Hz
TR       = 1.0;                 % MRI repetition time in seconds (MB6, TR=1s)
targetFs = 1000;                % Downsampled frequency for Lag & BreathMetrics

% BIOPAC column numbers
flowColumn    = 1;
O2Column      = 2;
CO2Column     = 3;
triggerColumn = 5;

% Downsampling option:
% false = exact index slicing flow(1:10:end) as in your original scripts
% true  = moving-average anti-aliasing before slicing
useAntiAliasing = false;

% Gas lag estimation settings
minimumDelay_s    = 6;
maximumDelay_s    = 18;
useCommonGasDelay = false;      % false = separate O2 and CO2 delays

% BreathMetrics settings
zScore                   = 1;   % Set to 1 as requested for normalized comparison
baselineCorrectionMethod = 'sliding';
simplify                 = 1;
verbose                  = 0;

% Block boundary assignment rule for 60s blocks / 10s breaks:
% 'strict'               : InhaleOnset >= blockStart & ExhaleOffset <= blockEnd
% 'inspiration_in_block' : InhaleOnset >= blockStart & InhaleOffset <= blockEnd
%                          (includes the last breath of a block if its entire
%                           inspiration happened inside the 60s block, even if
%                           exhalation finishes during the 10s break)
blockAssignmentRule = 'strict';

% Keep figure windows hidden during batch run so they don't pop up on screen
showFiguresOnScreen = true;
if showFiguresOnScreen
    figVisibility = 'on';
else
    figVisibility = 'off';
end

%% ========================================================================
%  STEP 2. AUTOMATED FILE DISCOVERY & MISSING _orig FILE DERIVATION
%  ========================================================================
% Auto-discover all Biopac session files in the directory tree
allStandardMatFiles = dir(fullfile(rootDataDir, '**', 'Biopac_sess*.mat'));

if isempty(allStandardMatFiles)
    error('No Biopac_sess*.mat files found under: %s', rootDataDir);
end

fprintf('Inspecting %d BIOPAC session file(s) for missing _orig files...\n', numel(allStandardMatFiles));

% This loop scan through all the Biopac_sess*.mat files, and grab the
% directory pathe, the file name and the absolute path. 
% if '_orig' file already exist for such subject, it procees to the
% following file

for iFile = 1:numel(allStandardMatFiles)
    subjectFolder  = allStandardMatFiles(iFile).folder;
    matFileName    = allStandardMatFiles(iFile).name;
    matFullPath    = fullfile(subjectFolder, matFileName);
    
    % Skip if this file is already an _orig file
    if contains(matFileName, '_orig')
        continue;
    end
    
    % Define expected corresponding _orig filename
    [~, baseName, ~] = fileparts(matFileName); % e.g., Biopac_sess1
    origFileName = [baseName '_orig.mat'];      % e.g., Biopac_sess1_orig.mat
    origFullPath = fullfile(subjectFolder, origFileName);
    
    % If _orig file does NOT exist, derive and save it automatically
    % The _orig file is derived from the Biopac_sess1.mat
    if ~exist(origFullPath, 'file')
        fprintf('  [DERIVING MISSING _orig]: Generating %s from %s...\n', origFileName, matFileName);
        
        loadedStd = load(matFullPath);
        if ~isfield(loadedStd, 'data')
            warning('Variable "data" not found in %s. Skipping.', matFileName);
            continue;
        end
        
        stdData = loadedStd.data;
        
        % Map columns from standard file to _orig format:
        % Col 3 (Flow)    -> Col 1
        % Col 4 (O2)      -> Col 2
        % Col 5 (CO2)     -> Col 3
        % Col 6 (Balloon) -> Col 4
        % Col 7 (Trigger) -> Col 5
        if size(stdData, 2) >= 7
            data = stdData(:, [3, 4, 5, 6, 7]);
            
            % If channel labels (val) exist, map them as well
            if isfield(loadedStd, 'val') && numel(loadedStd.val) >= 7
                val = loadedStd.val([3, 4, 5, 6, 7]);
                save(origFullPath, 'data', 'val', '-v7.3');
            else
                save(origFullPath, 'data', '-v7.3');
            end
            fprintf('  --> Successfully created and saved: %s\n', origFileName);
        else
            warning('File %s has fewer than 7 columns. Cannot auto-derive _orig structure.', matFileName);
        end
    end
end


%% ========================================================================
%  STEP 3. GATHER ALL _orig FILES & INITIALIZE MASTER TABLES
%  ========================================================================
% Now that all missing _orig files have been generated, gather every valid _orig file
biopacFiles = dir(fullfile(rootDataDir, '**', '*_orig*.mat'));

if isempty(biopacFiles)
    error('No Biopac_sess*_orig.mat files could be found or generated under: %s', rootDataDir);
end

fprintf('Total _orig BIOPAC recording file(s) ready for analysis: %d\n', numel(biopacFiles));

% Initialize Master Accumulator Tables
masterQCTable        = table();
masterEntireRunTable = table();
masterBlockTable     = table();
masterCondRunTable   = table();
allAssignedBreaths   = table();

%% ========================================================================
%  STEP 4. BATCH LOOP OVER EVERY SUBJECT AND RUN
%  ========================================================================

for iFile = 1:numel(biopacFiles)
    
    close all;
    
    subjectFolder  = biopacFiles(iFile).folder;
    biopacMatName  = biopacFiles(iFile).name;
    biopacFullPath = fullfile(subjectFolder, biopacMatName);
    
    % Extract Subject ID (e.g., sub-h027 or sub-m007) from path or filename
    subMatch = regexp(biopacFullPath, 'sub[-_][a-zA-Z0-9]+', 'match');
    if ~isempty(subMatch)
        subjectID = strrep(subMatch{1}, '_', '-'); % Standardize to sub-h/m* structure
    else
        [~, subjectID] = fileparts(subjectFolder);
    end
    
    % Identify Group (Healthy Control vs DM1 Patient) from Subject ID
    if contains(lower(subjectID), 'sub-h')
        groupLabel = "Healthy Control";
    elseif contains(lower(subjectID), 'sub-m')
        groupLabel = "DM1_Patient";
    else
        groupLabel = "Unknown";
    end
    
    % Identify Run/Session number (1 or 2) from filename (e.g., sess1 vs sess2)
    if contains(lower(biopacMatName), 'sess1') || contains(lower(biopacMatName), 'run-1') || contains(lower(biopacMatName), 'run1')
        runNumber = 1;
    elseif contains(lower(biopacMatName), 'sess2') || contains(lower(biopacMatName), 'run-2') || contains(lower(biopacMatName), 'run2')
        runNumber = 2;
    else
        runNumber = iFile;
    end
    
    % runID will become the identifier for all images, CSV tables and
    % matfile for this run and subject
    runID = sprintf('%s_run-%d', subjectID, runNumber);
    
    % Save outputs directly in the designated derivatives folder, nested by subject
    subjectOutputDir = fullfile(outputBaseDir, subjectID, sprintf('run-%d', runNumber));
    if ~exist(subjectOutputDir, 'dir')
        mkdir(subjectOutputDir);
    end
    
    fprintf('\n================================================================\n');
    fprintf('PROCESSING (%d/%d): %s  [Group: %s]\n', iFile, numel(biopacFiles), runID, groupLabel);
    fprintf('File: %s\n', biopacFullPath);
    fprintf('================================================================\n');
    
    try
        %% ================================================================
        %  PART A: MRI TRIGGER ALIGNMENT & GAS LAG ESTIMATION
        %  ================================================================
        loadedData = load(biopacFullPath);
        if ~isfield(loadedData, 'data')
            error('Variable "data" not found in %s', biopacFullPath);
        end
        data = loadedData.data;
        
        flow    = double(data(:, flowColumn));    flow    = flow(:);
        O2      = double(data(:, O2Column));      O2      = O2(:);
        CO2     = double(data(:, CO2Column));     CO2     = CO2(:);
        trigger = double(data(:, triggerColumn)); trigger = trigger(:);
        
        if ~isequal(numel(flow), numel(O2), numel(CO2), numel(trigger))
            error('BIOPAC channels do not have the same number of samples.');
        end
        
        downsampleFactor = round(fs / targetFs);
        fs_small         = fs / downsampleFactor;
        
        % Downsample for lag estimation.Downsampling will make the lag 
        % estimation less computational intense. 
        % AntiAliasing is not necessarily needed for the signal. For now is
        % set as 'FALSE'
        if useAntiAliasing
            flow_small = movmean(flow, downsampleFactor, 'omitnan');
            O2_small   = movmean(O2,   downsampleFactor, 'omitnan');
            CO2_small  = movmean(CO2,  downsampleFactor, 'omitnan');
            flow_small = flow_small(1:downsampleFactor:end);
            O2_small   = O2_small(1:downsampleFactor:end);
            CO2_small  = CO2_small(1:downsampleFactor:end);
        else
            flow_small = flow(1:downsampleFactor:end);
            O2_small   = O2(1:downsampleFactor:end);
            CO2_small  = CO2(1:downsampleFactor:end);
        end
        
        % Standardize signals for cross-correlation
        % The cross-correlation will take correlation between every samaple
        % between 6s and 18s, and will extract the sampe which highest
        % correlation with the flow signal.
        flow_z = (flow_small - mean(flow_small, 'omitnan')) ./ std(flow_small, 'omitnan');
        O2_z   = (O2_small   - mean(O2_small,   'omitnan')) ./ std(O2_small,   'omitnan');
        CO2_z  = (CO2_small  - mean(CO2_small,  'omitnan')) ./ std(CO2_small,  'omitnan');
        
        candidateDelays_s = minimumDelay_s : (1 / fs_small) : maximumDelay_s; % ninimumDelay = 6 / maximumDelay = 18
        CO2correlation    = nan(size(candidateDelays_s));
        O2correlation     = nan(size(candidateDelays_s));
        
        for k = 1:numel(candidateDelays_s)
            delaySamples      = round(candidateDelays_s(k) * fs_small);
            flowPart          = flow_z(1:end-delaySamples);
            CO2part           = CO2_z(1+delaySamples:end);
            O2part            = O2_z(1+delaySamples:end);
            CO2correlation(k) = corr(flowPart, CO2part, 'Rows', 'complete');
            O2correlation(k)  = corr(flowPart, O2part,  'Rows', 'complete');
        end
        
        % Here we take the maximum absolute value of the correlation, to
        % find the estimate lag between the CO2/O2 signal and the flow
        % signal
        % The lag of O2 and CO2 is not the same. Sometimes, there is a
        % small difference of 0.012s-0.015s between the 2 signal recording. 
        
        [~, CO2index] = max(abs(CO2correlation));
        [~, O2index]  = max(abs(O2correlation));
        
        CO2delay_s         = candidateDelays_s(CO2index);
        O2delay_s          = candidateDelays_s(O2index);
        bestCO2Correlation = CO2correlation(CO2index);
        bestO2Correlation  = O2correlation(O2index);
        delayDifference_s  = abs(CO2delay_s - O2delay_s);
        meanGasDelay_s     = mean([CO2delay_s, O2delay_s]); % We repor the mean between the lag of O2 and CO2.
       
        
        if useCommonGasDelay
            appliedCO2delay_s = meanGasDelay_s;
            appliedO2delay_s  = meanGasDelay_s;
        else
            appliedCO2delay_s = CO2delay_s;
            appliedO2delay_s  = O2delay_s;
        end
        
        CO2delay_samples = round(appliedCO2delay_s * fs);
        O2delay_samples  = round(appliedO2delay_s  * fs);
        
        % Shift original 10,000 Hz gas signals earlier
        % This will necessary create some NaN at the end, due to the
        % shifting of the signal earlier in time.
        nSamples      = numel(flow);
        CO2_corrected = nan(nSamples, 1);
        O2_corrected  = nan(nSamples, 1);
        
        CO2_corrected(1:nSamples-CO2delay_samples) = CO2(1+CO2delay_samples:end);
        O2_corrected(1:nSamples-O2delay_samples)  = O2(1+O2delay_samples:end);
        
        % -----------------------------------------------------------------
        % SAVE MRI / LAG FIGURE 1: Cross-Correlation Curves (Figure 8)
        % -----------------------------------------------------------------
        fig8 = figure('Name', 'Cross-Correlation Curves', ...
            'Visible', figVisibility, 'Color', 'w', 'Position', [100 100 1400 500]);
        plot(candidateDelays_s, CO2correlation, 'Color', [0.4660 0.6740 0.1880], 'LineWidth', 1.5); hold on;
        plot(candidateDelays_s, O2correlation,  'Color', [0.8500 0.3250 0.0980], 'LineWidth', 1.5);
        plot(CO2delay_s, bestCO2Correlation, 'go', 'MarkerFaceColor', 'g', 'MarkerSize', 8);
        plot(O2delay_s,  bestO2Correlation,  'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 8);
        xline(meanGasDelay_s, '--k', sprintf('Mean delay = %.3f s', meanGasDelay_s), 'LineWidth', 1.2);
        yline(0, ':k');
        xlabel('Gas delay relative to flow (s)');
        ylabel('Signed correlation');
        title(sprintf('%s — Cross-correlation using complete airflow', runID), 'Interpreter', 'none');
        legend('CO_2', 'O_2', 'Selected CO_2 peak', 'Selected O_2 peak', 'Mean gas delay', 'Location', 'best');
        grid on;
        
        fig8Path = fullfile(subjectOutputDir, sprintf('%s_Fig1_LagCrossCorrelation', runID));
        exportgraphics(fig8, [fig8Path '.png'], 'Resolution', 300);
        savefig(fig8, [fig8Path '.fig']);
        
        % -----------------------------------------------------------------
        % SAVE MRI / LAG FIGURE 2: Candidate Delays Comparison (Figure 10)
        % -----------------------------------------------------------------
        combinedCorrelationStrength = mean([abs(CO2correlation); abs(O2correlation)], 1);
        minimumPeakDistance_samples = round(1 * fs_small);
        [peakStrengths, peakIndices] = findpeaks(combinedCorrelationStrength, ...
            'MinPeakDistance', minimumPeakDistance_samples);
        
        if isempty(peakIndices)
            [~, peakIndices] = max(combinedCorrelationStrength);
            peakStrengths    = combinedCorrelationStrength(peakIndices);
        end
        
        [~, rankingOrder]       = sort(peakStrengths, 'descend');
        peakIndicesRanked       = peakIndices(rankingOrder);
        candidatePeakDelays_s   = candidateDelays_s(peakIndicesRanked);
        numberOfCandidatesToPlot = min(3, numel(candidatePeakDelays_s));
        testDelays_s            = candidatePeakDelays_s(1:numberOfCandidatesToPlot);
        
        startTime_s   = min(500, max(0, (nSamples/fs) - 300));
        endTime_s     = min(startTime_s + 250, (nSamples - 1)/fs);
        startSample   = max(1, round(startTime_s * fs) + 1);
        endSample     = min(nSamples, round(endTime_s * fs) + 1);
        time_original = (0:nSamples-1)' / fs;
        
        fig10 = figure('Name', 'Candidate Delays Visual Comparison', ...
            'Visible', figVisibility, 'Color', 'w', ...
            'Position', [100 50 1500 280 * numberOfCandidatesToPlot]);
        
        for j = 1:numberOfCandidatesToPlot
            delaySamples = round(testDelays_s(j) * fs);
            CO2_test = nan(size(CO2));
            O2_test  = nan(size(O2));
            CO2_test(1:end-delaySamples) = CO2(1+delaySamples:end);
            O2_test(1:end-delaySamples)  = O2(1+delaySamples:end);
            
            flow_plot = zscore(flow(startSample:endSample));
            winCO2    = CO2_test(startSample:endSample);
            winO2     = O2_test(startSample:endSample);
            CO2_plot  = (winCO2 - mean(winCO2, 'omitnan')) ./ std(winCO2, 'omitnan');
            O2_plot   = (winO2  - mean(winO2,  'omitnan')) ./ std(winO2,  'omitnan');
            
            subplot(numberOfCandidatesToPlot, 1, j);
            plot(time_original(startSample:endSample), flow_plot, 'b', 'LineWidth', 1); hold on;
            plot(time_original(startSample:endSample), CO2_plot,  'g', 'LineWidth', 1);
            plot(time_original(startSample:endSample), O2_plot,   'Color', [0.8500 0.3250 0.0980], 'LineWidth', 1);
            title(sprintf('Candidate %d: gas signals shifted earlier by %.3f seconds', j, testDelays_s(j)));
            ylabel('Standardized amplitude');
            legend('Flow', 'CO_2', 'O_2', 'Location', 'best');
            grid on;
        end
        xlabel('Original BIOPAC time (s)');
        
        fig10Path = fullfile(subjectOutputDir, sprintf('%s_Fig2_CandidateDelays', runID));
        exportgraphics(fig10, [fig10Path '.png'], 'Resolution', 300);
        savefig(fig10, [fig10Path '.fig']);
        
        % -----------------------------------------------------------------
        % DETECT MRI TRIGGERS & CROP SIGNALS
        % -----------------------------------------------------------------
        
        % Here we define the trigger threshold, meaning when a MRI trigger
        % is considered strong enough to be counted as a real trigger.
        
        triggerThreshold = min(trigger) + 0.5 * (max(trigger) - min(trigger));
        triggerHigh      = trigger > triggerThreshold; % Indicate when the trigger is stronger then the threshold. Then we count it as a valid trigger
        triggerOnsets    = find(diff([false; triggerHigh]) == 1);
        
        if numel(triggerOnsets) < 2
            error('Fewer than two MRI trigger pulses were detected.');
        end
        
        numberOfTriggers         = numel(triggerOnsets); % Total number of triggers
        numberOfTriggerIntervals = numberOfTriggers - 1; % Total numebr of trigger intervals
        triggerIntervals_s       = diff(triggerOnsets) / fs;
        intervalTolerance        = 0.010; % Chosen after testing it on multiple subject
        validIntervals           = abs(triggerIntervals_s - TR) <= intervalTolerance;
        percentageValid          = 100 * mean(validIntervals);
        
        % Trigger features
        
        firstTriggerSample = triggerOnsets(1);
        endTriggerSample   = triggerOnsets(end);
        lastSample         = endTriggerSample - 1;
        
        % Here we align our signal using the trigger features extracted
        
        flow_aligned    = flow(firstTriggerSample:lastSample);
        O2_aligned      = O2_corrected(firstTriggerSample:lastSample);
        CO2_aligned     = CO2_corrected(firstTriggerSample:lastSample);
        trigger_aligned = trigger(firstTriggerSample:lastSample);
        
        numberOfSamples = numel(flow_aligned);
        time_aligned    = (0:numberOfSamples-1)' / fs;
        
        % Report the number of missing samples for CO2 and O2
        missingO2Samples  = sum(isnan(O2_aligned));
        missingCO2Samples = sum(isnan(CO2_aligned));
        
        validGasSamples    = ~isnan(O2_aligned) & ~isnan(CO2_aligned);
        lastValidGasSample = find(validGasSamples, 1, 'last');
        if ~isempty(lastValidGasSample)
            lastValidGasTime = time_aligned(lastValidGasSample);
        else
            lastValidGasTime = NaN;
        end
        
        alignedData = table(time_aligned, flow_aligned, O2_aligned, CO2_aligned, trigger_aligned, ...
            'VariableNames', {'Time_s', 'Flow', 'O2', 'CO2', 'MRI_Trigger'});
        
        % -----------------------------------------------------------------
        % SAVE MRI / LAG FIGURE 3: Aligned Signals & Trigger (Figure 11)
        % -----------------------------------------------------------------
        flow_overlay = (flow_aligned - mean(flow_aligned, 'omitnan')) ./ std(flow_aligned, 'omitnan');
        O2_overlay   = (O2_aligned   - mean(O2_aligned,   'omitnan')) ./ std(O2_aligned,   'omitnan');
        CO2_overlay  = (CO2_aligned  - mean(CO2_aligned,  'omitnan')) ./ std(CO2_aligned,  'omitnan');
        
        fig11 = figure('Name', 'Aligned Signals and MRI Trigger', ...
            'Visible', figVisibility, 'Color', 'w', 'Position', [100 100 1500 650]);
        ax1 = subplot(2,1,1);
        plot(time_aligned, flow_overlay, 'Color', [0 0.4470 0.7410], 'LineWidth', 1); hold on;
        plot(time_aligned, O2_overlay,   'Color', [0.8500 0.3250 0.0980], 'LineWidth', 1);
        plot(time_aligned, CO2_overlay,  'Color', [0.4660 0.6740 0.1880], 'LineWidth', 1);
        yline(0, ':k');
        ylabel('Standardized amplitude');
        title(sprintf('%s — Lag-corrected physiological signals aligned to first MRI trigger', runID), 'Interpreter', 'none');
        legend('Flow', 'O_2', 'CO_2', 'Location', 'best');
        grid on;
        
        ax2 = subplot(2,1,2);
        plot(time_aligned, trigger_aligned, 'Color', [0.4940 0.1840 0.5560], 'LineWidth', 1);
        ylabel('MRI trigger');
        xlabel('Time from first MRI trigger (s)');
        title('MRI trigger channel');
        grid on;
        linkaxes([ax1 ax2], 'x');
        xlim([min(100, time_aligned(end)*0.1), min(250, time_aligned(end))]);
        
        fig11Path = fullfile(subjectOutputDir, sprintf('%s_Fig3_AlignedSignalsAndTrigger', runID));
        exportgraphics(fig11, [fig11Path '.png'], 'Resolution', 300);
        savefig(fig11, [fig11Path '.fig']);
        
        %% ================================================================
        %  PART B: BREATHMETRICS FEATURE EXTRACTION (zScore = 1 & Raw)
        %  ================================================================
        
        % Here we start BM. To start BM, we need to downsample the flow
        % singnal, since the sample rate was 10000Hz. However, BM works
        % with signal sampled at max 5000Hz
    
        if useAntiAliasing
            flowSignal_small = movmean(flow_aligned, downsampleFactor, 'omitnan');
            flowSignal_small = flowSignal_small(1:downsampleFactor:end);
        else
            flowSignal_small = flow_aligned(1:downsampleFactor:end);
        end
        flowSignal_small = flowSignal_small(:);
        
        % Primary BreathMetrics object with zScore = 1 (as requested)
        bmObj = breathmetrics(flowSignal_small, fs_small, 'humanAirflow');
        bmObj.estimateAllFeatures(zScore, baselineCorrectionMethod, simplify, verbose);
        
        % Secondary unnormalized BreathMetrics object (zScore = 0) to also
        % preserve physical L and L/s volumes/flows for DM1 vs Control comparisons
        bmObj_raw = breathmetrics(flowSignal_small, fs_small, 'humanAirflow');
        bmObj_raw.estimateAllFeatures(0, baselineCorrectionMethod, simplify, 0);
        
        % Spectral noise metric to automatically flag noisy airflow signals
        % Some subject like sub-h027 and sub-m007 reported noisy flow
        % signal. This part was completely done with AI. 
        [pxx, fVec] = periodogram(flowSignal_small - mean(flowSignal_small, 'omitnan'), [], [], fs_small);
        % Previous research on the same dataset reported BPM of 11-to-15 breaths per minute (0.18-0.25 Hz). 
        % We take 0.05Hz and 1Hz as our extreme marin for true repiratory signal
        respPower   = sum(pxx(fVec >= 0.05 & fVec <= 1.0));
        % This define that frequency between this range is noise. So if a
        % signal is found with these frequency it is addressed as noise.
        hfNoisePow  = sum(pxx(fVec > 2.0 & fVec <= 50.0));
        hfNoiseRatio = hfNoisePow / max(respPower, eps);
        
        % -----------------------------------------------------------------
        % SAVE FIGURE 4: plotRespiratoryFeatures (Full Run & Zoomed Annotated)
        % -----------------------------------------------------------------
        % 4: Full run with all feature markers (no overlapping text clutter)
        figBM_Full = plotRespiratoryFeatures(bmObj, [], 36);
        set(figBM_Full, 'Visible', figVisibility, 'Color', 'w', 'Position', [100 100 1500 550]);
        title(sprintf('%s — Estimated Respiratory Features (zScore = %d, Full Run)', runID, zScore), 'Interpreter', 'none');
        
        fig4aPath = fullfile(subjectOutputDir, sprintf('%s_Fig4a_BM_Features_FullRun', runID));
        exportgraphics(figBM_Full, [fig4aPath '.png'], 'Resolution', 300);
        savefig(figBM_Full, [fig4aPath '.fig']);
        
        %% ================================================================
        %  PART C: BUILD BREATH TABLE & HANDLE MISSING LAST EXHALE OFFSET
        %  ================================================================
        
        % We extract features of interest from the breathmetrics object.
        
        featureLengths = [
            numel(bmObj.inhaleOnsets)
            numel(bmObj.exhaleOnsets)
            numel(bmObj.inhaleOffsets)
            numel(bmObj.exhaleOffsets)
            numel(bmObj.inhalePeaks)
            numel(bmObj.exhaleTroughs)
            numel(bmObj.inhaleDurations)
            numel(bmObj.exhaleDurations)
            numel(bmObj.inhaleVolumes)
            numel(bmObj.exhaleVolumes)
            numel(bmObj.peakInspiratoryFlows)
            numel(bmObj.troughExpiratoryFlows)
        ];
        
        % There could be a possibility that some values of the flow
        % features might be NaN. This was observed in individuals with
        % noisy signal. If that is the case the rule that I estabilished is
        % to remove the last breath with NaN, so that the features length
        % is the same, and the script does not crash.
        
        nRawBreaths = min(featureLengths);
        if nRawBreaths == 0
            error('BreathMetrics did not identify any breaths.');
        end
        
        % Here we initialize the following variables
        rawInhaleOnsets   = bmObj.inhaleOnsets(1:nRawBreaths)';
        rawExhaleOnsets   = bmObj.exhaleOnsets(1:nRawBreaths)';
        rawInhaleOffsets  = bmObj.inhaleOffsets(1:nRawBreaths)';
        rawExhaleOffsets  = bmObj.exhaleOffsets(1:nRawBreaths)';
        rawInhalePeaks    = bmObj.inhalePeaks(1:nRawBreaths)';
        rawExhaleTroughs  = bmObj.exhaleTroughs(1:nRawBreaths)';
        
        nTimePts = numel(bmObj.time);
        
        % Validity check: ensures NaN in the last exhaleOffset (like sub-h027)
        % is detected and removed BEFORE indexing bmObj.time!
        % A mask is made (validBreathMask) which count the amount of valid
        % breath. If NaN is present in the end, we rmeove the last breath.
        % if no NaN present the mask should refelct the lenght of the
        % counted  breath.
        validBreathMask = ...
            ~isnan(rawInhaleOnsets)  & rawInhaleOnsets  >= 1 & rawInhaleOnsets  <= nTimePts & ...
            ~isnan(rawExhaleOnsets)  & rawExhaleOnsets  >= 1 & rawExhaleOnsets  <= nTimePts & ...
            ~isnan(rawInhaleOffsets) & rawInhaleOffsets >= 1 & rawInhaleOffsets <= nTimePts & ...
            ~isnan(rawExhaleOffsets) & rawExhaleOffsets >= 1 & rawExhaleOffsets <= nTimePts;
        
        flag_LastBreathRemoved = ~validBreathMask(end);
        nMidRunBreathsRemoved  = sum(~validBreathMask(1:end-1));
        
        if flag_LastBreathRemoved
            fprintf('  --> [FLAG] Last breath (#%d) had missing/NaN offset and was automatically removed.\n', nRawBreaths);
        end
        
        % Keep only complete breaths with valid onsets & offsets
        inhaleOnsetSamples   = rawInhaleOnsets(validBreathMask);
        exhaleOnsetSamples   = rawExhaleOnsets(validBreathMask);
        inhaleOffsetSamples  = rawInhaleOffsets(validBreathMask);
        exhaleOffsetSamples  = rawExhaleOffsets(validBreathMask);
        inhalePeakSamples    = rawInhalePeaks(validBreathMask);
        exhaleTroughSamples  = rawExhaleTroughs(validBreathMask);
        
        inhaleOnsetTimes_s   = bmObj.time(inhaleOnsetSamples)';
        exhaleOnsetTimes_s   = bmObj.time(exhaleOnsetSamples)';
        inhaleOffsetTimes_s  = bmObj.time(inhaleOffsetSamples)';
        exhaleOffsetTimes_s  = bmObj.time(exhaleOffsetSamples)';
        inhalePeakTimes_s    = bmObj.time(inhalePeakSamples)';
        exhaleTroughTimes_s  = bmObj.time(exhaleTroughSamples)';
        
        inhaleDuration_s      = bmObj.inhaleDurations(validBreathMask)';
        exhaleDuration_s      = bmObj.exhaleDurations(validBreathMask)';
        totalBreathDuration_s = inhaleDuration_s + exhaleDuration_s;
        
        % zScore = 1 features. The values are standardized, to ease the
        % comprarison
        inhaleVolume        = bmObj.inhaleVolumes(validBreathMask)';
        exhaleVolume        = bmObj.exhaleVolumes(validBreathMask)';
        peakInspiratoryFlow = bmObj.peakInspiratoryFlows(validBreathMask)';
        peakExpiratoryFlow  = bmObj.troughExpiratoryFlows(validBreathMask)';
        
        % zScore = 0 features. Here we keep the unit measure of the
        % recorder variable
        inhaleVolume_PhysL        = bmObj_raw.inhaleVolumes(validBreathMask)';
        exhaleVolume_PhysL        = bmObj_raw.exhaleVolumes(validBreathMask)';
        peakInspiratoryFlow_Phys  = bmObj_raw.peakInspiratoryFlows(validBreathMask)';
        peakExpiratoryFlow_Phys   = bmObj_raw.troughExpiratoryFlows(validBreathMask)';
        
        nCompleteBreaths = numel(inhaleOnsetSamples);
        breathNumber     = (1:nCompleteBreaths)';
        
        % Lastly we create a table that report the features of interest.
        breathTable = table( ...
            repmat(string(subjectID), nCompleteBreaths, 1), ...
            repmat(groupLabel, nCompleteBreaths, 1), ...
            repmat(runNumber, nCompleteBreaths, 1), ...
            breathNumber, ...
            inhaleOnsetSamples, exhaleOnsetSamples, inhaleOffsetSamples, exhaleOffsetSamples, ...
            inhalePeakSamples, exhaleTroughSamples, ...
            inhaleOnsetTimes_s, exhaleOnsetTimes_s, inhaleOffsetTimes_s, exhaleOffsetTimes_s, ...
            inhalePeakTimes_s, exhaleTroughTimes_s, ...
            inhaleDuration_s, exhaleDuration_s, totalBreathDuration_s, ...
            inhaleVolume, exhaleVolume, peakInspiratoryFlow, peakExpiratoryFlow, ...
            inhaleVolume_PhysL, exhaleVolume_PhysL, peakInspiratoryFlow_Phys, peakExpiratoryFlow_Phys, ...
            'VariableNames', { ...
            'SubjectID', 'Group', 'Run', 'BreathNumber', ...
            'InhaleOnsetSample', 'ExhaleOnsetSample', 'InhaleOffsetSample', 'ExhaleOffsetSample', ...
            'InhalePeakSample', 'ExhaleTroughSample', ...
            'InhaleOnsetTime_s', 'ExhaleOnsetTime_s', 'InhaleOffsetTime_s', 'ExhaleOffsetTime_s', ...
            'InhalePeakTime_s', 'ExhaleTroughTime_s', ...
            'InhaleDuration_s', 'ExhaleDuration_s', 'TotalBreathDuration_s', ...
            'InhaleVolume_Z', 'ExhaleVolume_Z', 'PeakInspiratoryFlow_Z', 'PeakExpiratoryFlow_Z', ...
            'InhaleVolume_raw', 'ExhaleVolume_raw', 'PeakInspiratoryFlow_raw', 'PeakExpiratoryFlow_raw'});
        
        breathTable.BreathEndTime_s = breathTable.ExhaleOffsetTime_s;
        
        %% ================================================================
        %  PART D: ENTIRE-RUN RESPIRATORY SUMMARY
        %  ================================================================
        
        % Here we report and control the respiratory features and summary
        % of the entire run. We initialize and store the metadata
        entireRunStruct = struct();
        entireRunStruct.SubjectID           = string(subjectID);
        entireRunStruct.Group               = groupLabel;
        entireRunStruct.Run                 = runNumber;
        entireRunStruct.RunID               = string(runID);
        entireRunStruct.AlignedDuration_s   = numberOfSamples / fs;
        entireRunStruct.RawBreathsDetected  = nRawBreaths;
        entireRunStruct.CompleteBreathsUsed = nCompleteBreaths;
        entireRunStruct.LastBreathRemoved   = flag_LastBreathRemoved;
        
        % We unpack the bmObj secondary features
        
        if ~isempty(bmObj.secondaryFeatures)
            secKeys = bmObj.secondaryFeatures.keys();
            for kIdx = 1:numel(secKeys)
                keyStr   = secKeys{kIdx};
                cleanKey = matlab.lang.makeValidName(['BM_' keyStr]);
                val      = bmObj.secondaryFeatures(keyStr);
                if isscalar(val)
                    entireRunStruct.(cleanKey) = val;
                end
            end
        end
        
        % Here we measure the secondary features direclty from the
        % breathTable previously generated.
        entireRunStruct.Mean_InhaleDuration_s      = mean(breathTable.InhaleDuration_s, 'omitnan');
        entireRunStruct.Mean_ExhaleDuration_s      = mean(breathTable.ExhaleDuration_s, 'omitnan');
        entireRunStruct.Mean_TotalBreathDuration_s = mean(breathTable.TotalBreathDuration_s, 'omitnan');
        entireRunStruct.Mean_InhaleVolume_Z        = mean(breathTable.InhaleVolume_Z, 'omitnan');
        entireRunStruct.Mean_ExhaleVolume_Z        = mean(breathTable.ExhaleVolume_Z, 'omitnan');
        entireRunStruct.Mean_PeakInspFlow_Z        = mean(breathTable.PeakInspiratoryFlow_Z, 'omitnan');
        entireRunStruct.Mean_PeakExpFlow_Z         = mean(breathTable.PeakExpiratoryFlow_Z, 'omitnan');
        entireRunStruct.Mean_InhaleVolume_Phys     = mean(breathTable.InhaleVolume_Phys, 'omitnan');
        entireRunStruct.Mean_ExhaleVolume_Phys     = mean(breathTable.ExhaleVolume_Phys, 'omitnan');
        entireRunStruct.Mean_PeakInspFlow_Phys     = mean(breathTable.PeakInspiratoryFlow_Phys, 'omitnan');
        entireRunStruct.Mean_PeakExpFlow_Phys      = mean(breathTable.PeakExpiratoryFlow_Phys, 'omitnan');
        
        entireRunSummary = struct2table(entireRunStruct);
        writetable(entireRunSummary, fullfile(subjectOutputDir, sprintf('%s_EntireRun_Features.csv', runID)));
        masterEntireRunTable = [masterEntireRunTable; entireRunSummary]; %#ok<AGROW>
        
        %% ================================================================
        %  PART E: BLOCK & CONDITION SUMMARIES + FIGURE 5 (WITH AUTOMATED TSV MERGE)
        %  ================================================================
        % Search for matching RAW events .tsv in subjectFolder or parent/subfolders
        tsvFiles = dir(fullfile(subjectFolder, '**', '*_events.tsv'));
        if isempty(tsvFiles)
            % Also check parent folder if events are stored in a sibling folder
            parentDir = fileparts(subjectFolder);
            tsvFiles  = dir(fullfile(parentDir, '**', sprintf('*%s*_events.tsv', subjectID)));
        end
        
        % Filter out '_merged' files just in case they were captured
        tsvFiles = tsvFiles(~contains({tsvFiles.name}, '_merged', 'IgnoreCase', true));
        
        blockSummary     = table();
        conditionSummary = table();
        
        if ~isempty(tsvFiles)
            % Match run-1 with run-1 data and does the same for run-2
            selectedTsvPath = fullfile(tsvFiles(1).folder, tsvFiles(1).name);
            for tIdx = 1:numel(tsvFiles)
                tName = lower(tsvFiles(tIdx).name);
                if runNumber == 1 && (contains(tName, 'run-1') || contains(tName, 'run1') || contains(tName, 'sess1'))
                    selectedTsvPath = fullfile(tsvFiles(tIdx).folder, tsvFiles(tIdx).name);
                    break;
                elseif runNumber == 2 && (contains(tName, 'run-2') || contains(tName, 'run2') || contains(tName, 'sess2'))
                    selectedTsvPath = fullfile(tsvFiles(tIdx).folder, tsvFiles(tIdx).name);
                    break;
                end
            end
            
            fprintf('  [MERGING TSV]: Processing raw events from %s...\n', selectedTsvPath);
            
            % 1. Read TSV and clean column names
            eventsRaw = readtable(selectedTsvPath, 'FileType', 'text', 'Delimiter', '\t');
            eventsRaw.Properties.VariableNames = strtrim(eventsRaw.Properties.VariableNames);
            
            % 2. Find and standardize the trial-type column
            ttIdx = find(strcmpi(eventsRaw.Properties.VariableNames, 'trial_type'));
            if isempty(ttIdx)
                error('Column "trial_type" not found in %s', selectedTsvPath);
            end
            ttCol = eventsRaw.Properties.VariableNames{ttIdx};
            eventsRaw.(ttCol) = strtrim(upper(string(eventsRaw.(ttCol))));
            
            % 3. Remove BREAK events
            isBreak = startsWith(eventsRaw.(ttCol), 'BREAK');
            eventsFiltered = eventsRaw(~isBreak, :);
            
            % 4. Convert IN/OUT events to their main condition
            eventsFiltered.(ttCol) = regexprep(eventsFiltered.(ttCol), '^(IN_|OUT_)', '');
            
            % 5. Calculate the end of each original event
            eventsFiltered.event_end = eventsFiltered.onset + eventsFiltered.duration;
            
            % 6. Merge the rows belonging to the same experimental block
            if ismember('Trial_nr', eventsFiltered.Properties.VariableNames)
                uniqueTrials = unique(eventsFiltered.Trial_nr, 'stable');
                numTrials    = numel(uniqueTrials);
                
                m_onset    = nan(numTrials, 1);
                m_duration = nan(numTrials, 1);
                m_ttype    = strings(numTrials, 1);
                
                for tr = 1:numTrials
                    trRows = eventsFiltered(eventsFiltered.Trial_nr == uniqueTrials(tr), :);
                    m_onset(tr)    = min(trRows.onset);
                    m_end          = max(trRows.event_end);
                    m_duration(tr) = m_end - m_onset(tr);
                    m_ttype(tr)    = trRows.(ttCol)(1);
                end
                
                events = table(m_onset, m_duration, m_ttype, 'VariableNames', {'onset', 'duration', 'trial_type'});
            else
                warning('Column "Trial_nr" not found. Cannot merge blocks. Using raw filtered events.');
                events = eventsFiltered(:, {'onset', 'duration', ttCol});
                events.Properties.VariableNames{3} = 'trial_type';
            end
            
            % 7. Ensure chronological ordering
            events = sortrows(events, 'onset');
            
            % 8. Save the merged TSV file to disk
            [tsvDir, tsvName, ~] = fileparts(selectedTsvPath);
            mergedOutputName = strrep(tsvName, '_events', '_events_merged');
            if ~contains(mergedOutputName, '_merged') 
                mergedOutputName = [tsvName, '_events_merged'];
            end
            mergedOutputPath = fullfile(tsvDir, [mergedOutputName, '.tsv']);
            
            % Save to disk ensuring float format representation
            writetable(events, mergedOutputPath, 'FileType', 'text', 'Delimiter', '\t');
            fprintf('  --> Merged events file saved to: %s\n', mergedOutputPath);
            
            % 9. Prepare merged table for downstream BreathMetrics loop
            events.trial_type = categorical(events.trial_type);
            events.block      = (1:height(events))';
            events.end_time   = events.onset + events.duration; 
            
            breathTable.Block     = nan(nCompleteBreaths, 1);
            breathTable.Condition = categorical(repmat("UNASSIGNED", nCompleteBreaths, 1));
            
            for blockNumber = 1:height(events)
                bStart = events.onset(blockNumber);
                bEnd   = events.end_time(blockNumber);
                
                % Less biased option. Include breath that partially cross
                % the event boundaries.
            
                
                if strcmpi(blockAssignmentRule, 'inspiration_in_block')
                    % Includes a breath at the end of a 60s block if its entire
                    % inspiration occurred inside the block (even if exhalation
                    % finishes in the 10s break)
                    breathInsideBlock = ...
                        breathTable.InhaleOnsetTime_s  >= bStart & ...
                        breathTable.InhaleOffsetTime_s <= bEnd;
                else
                    % Strict: entire breath (inhale onset to exhale offset) inside block
                    % More strict rule, but the IBI should compensate for
                    % it. Atlough, other respiratory features might be
                    % affected by the strict boundaries.
                    breathInsideBlock = ...
                        breathTable.InhaleOnsetTime_s >= bStart & ...
                        breathTable.BreathEndTime_s   <= bEnd;
                end
                % We label each breath depending on which block and contion
                % they were. UNASSIGNED breath corrispond to breath occured
                % in the break. Whilw ASSIGNED breath correspond breath in
                % condition blocks.
                breathTable.Block(breathInsideBlock)     = events.block(blockNumber);
                breathTable.Condition(breathInsideBlock) = events.trial_type(blockNumber);
            end
            
            % Here we assign breath to the condition block.
            assignedBreaths    = ~isnan(breathTable.Block);
            breathTable_blocks = breathTable(assignedBreaths, :);
            allAssignedBreaths = [allAssignedBreaths; breathTable_blocks]; %#ok<AGROW>
            
            % Calculate Block-by-Block Summary (15 blocks per run)
            nBlocks = height(events);
            blockSummary = table();
            blockSummary.SubjectID  = repmat(string(subjectID), nBlocks, 1);
            blockSummary.Group      = repmat(groupLabel, nBlocks, 1);
            blockSummary.Run        = repmat(runNumber, nBlocks, 1);
            blockSummary.RunID      = repmat(string(runID), nBlocks, 1);
            blockSummary.Block      = events.block;
            blockSummary.Condition  = events.trial_type;
            blockSummary.Onset_s    = events.onset;
            blockSummary.Duration_s = events.duration;
            
            blockSummary.NumberOfBreaths              = nan(nBlocks, 1);
            blockSummary.BreathingRate_IBI_bpm        = nan(nBlocks, 1);
            blockSummary.BreathingRate_count_bpm      = nan(nBlocks, 1);
            blockSummary.MeanInterBreathInterval_s    = nan(nBlocks, 1);
            blockSummary.MeanInhaleDuration_s         = nan(nBlocks, 1);
            blockSummary.MeanExhaleDuration_s         = nan(nBlocks, 1);
            blockSummary.MeanBreathDuration_s         = nan(nBlocks, 1);
            blockSummary.MeanInhaleVolume_Z           = nan(nBlocks, 1);
            blockSummary.MeanExhaleVolume_Z           = nan(nBlocks, 1);
            blockSummary.MeanPeakInspiratoryFlow_Z    = nan(nBlocks, 1);
            blockSummary.MeanPeakExpiratoryFlow_Z     = nan(nBlocks, 1);
            blockSummary.MeanInhaleVolume_Phys        = nan(nBlocks, 1);
            blockSummary.MeanExhaleVolume_Phys        = nan(nBlocks, 1);
            blockSummary.MeanPeakInspiratoryFlow_Phys = nan(nBlocks, 1);
            blockSummary.MeanPeakExpiratoryFlow_Phys  = nan(nBlocks, 1);
            
            for blockNumber = 1:nBlocks
                currB = breathTable_blocks(breathTable_blocks.Block == blockNumber, :);
                nCurr = height(currB);
                
                blockSummary.NumberOfBreaths(blockNumber)         = nCurr;
                blockSummary.BreathingRate_count_bpm(blockNumber) = (nCurr / events.duration(blockNumber)) * 60;
                
                % Also include all inhale onsets occurring inside [bStart, bEnd] for IBI
                % so boundary-crossing breaths at the end of the 60s block are counted in IBI!
                bStart = events.onset(blockNumber);
                bEnd   = events.end_time(blockNumber);
                inhaleTimesInBlockWindow = breathTable.InhaleOnsetTime_s( ...
                    breathTable.InhaleOnsetTime_s >= bStart & breathTable.InhaleOnsetTime_s <= bEnd);
                
                if numel(inhaleTimesInBlockWindow) >= 2
                    ibis    = diff(inhaleTimesInBlockWindow);
                    meanIBI = mean(ibis, 'omitnan');
                    blockSummary.MeanInterBreathInterval_s(blockNumber) = meanIBI;
                    blockSummary.BreathingRate_IBI_bpm(blockNumber)     = 60 / meanIBI;
                end
                
                blockSummary.MeanInhaleDuration_s(blockNumber)         = mean(currB.InhaleDuration_s, 'omitnan');
                blockSummary.MeanExhaleDuration_s(blockNumber)         = mean(currB.ExhaleDuration_s, 'omitnan');
                blockSummary.MeanBreathDuration_s(blockNumber)         = mean(currB.TotalBreathDuration_s, 'omitnan');
                blockSummary.MeanInhaleVolume_Z(blockNumber)           = mean(currB.InhaleVolume_Z, 'omitnan');
                blockSummary.MeanExhaleVolume_Z(blockNumber)           = mean(currB.ExhaleVolume_Z, 'omitnan');
                blockSummary.MeanPeakInspiratoryFlow_Z(blockNumber)    = mean(currB.PeakInspiratoryFlow_Z, 'omitnan');
                blockSummary.MeanPeakExpiratoryFlow_Z(blockNumber)     = mean(currB.PeakExpiratoryFlow_Z, 'omitnan');
                blockSummary.MeanInhaleVolume_Phys(blockNumber)        = mean(currB.InhaleVolume_Phys, 'omitnan');
                blockSummary.MeanExhaleVolume_Phys(blockNumber)        = mean(currB.ExhaleVolume_Phys, 'omitnan');
                blockSummary.MeanPeakInspiratoryFlow_Phys(blockNumber) = mean(currB.PeakInspiratoryFlow_Phys, 'omitnan');
                blockSummary.MeanPeakExpiratoryFlow_Phys(blockNumber)  = mean(currB.PeakExpiratoryFlow_Phys, 'omitnan');
            end
            
            % Condition-Level Summary for this Run
            varsToSummarize = {
                'NumberOfBreaths', 'BreathingRate_IBI_bpm', 'BreathingRate_count_bpm', ...
                'MeanInterBreathInterval_s', 'MeanInhaleDuration_s', 'MeanExhaleDuration_s', ...
                'MeanBreathDuration_s', 'MeanInhaleVolume_Z', 'MeanExhaleVolume_Z', ...
                'MeanPeakInspiratoryFlow_Z', 'MeanPeakExpiratoryFlow_Z', ...
                'MeanInhaleVolume_Phys', 'MeanExhaleVolume_Phys', ...
                'MeanPeakInspiratoryFlow_Phys', 'MeanPeakExpiratoryFlow_Phys'};
            
            conditionSummary = groupsummary(blockSummary, 'Condition', {'mean', 'std'}, varsToSummarize);
            nCondRows = height(conditionSummary);
            conditionSummary = addvars(conditionSummary, ...
                repmat(string(subjectID), nCondRows, 1), ...
                repmat(groupLabel, nCondRows, 1), ...
                repmat(runNumber, nCondRows, 1), ...
                repmat(string(runID), nCondRows, 1), ...
                'Before', 1, 'NewVariableNames', {'SubjectID', 'Group', 'Run', 'RunID'});
            
            writetable(blockSummary,     fullfile(subjectOutputDir, sprintf('%s_Block_Summary.csv', runID)));
            writetable(conditionSummary, fullfile(subjectOutputDir, sprintf('%s_Condition_Summary.csv', runID)));
            
            masterBlockTable   = [masterBlockTable; blockSummary]; %#ok<AGROW>
            masterCondRunTable = [masterCondRunTable; conditionSummary]; %#ok<AGROW>
            
            % -------------------------------------------------------------
            % SAVE FIGURE 5: Visual Inspection of Breath Assignment
            % -------------------------------------------------------------
            respiratoryTrace = bmObj.whichResp(); respiratoryTrace = respiratoryTrace(:);
            respiratoryTime  = bmObj.time;        respiratoryTime  = respiratoryTime(:);
            
            nBreaks         = max(nBlocks - 1, 0);
            breakBreaths    = false(nCompleteBreaths, 1);
            boundaryBreaths = false(nCompleteBreaths, 1);
            
            for brk = 1:nBreaks
                bStart = events.end_time(brk);
                bEnd   = events.onset(brk + 1);
                breakBreaths = breakBreaths | ...
                    (breathTable.InhaleOnsetTime_s >= bStart & breathTable.BreathEndTime_s <= bEnd);
            end
            
            for blockNumber = 1:nBlocks
                bStart = events.onset(blockNumber);
                bEnd   = events.end_time(blockNumber);
                crossStart = breathTable.InhaleOnsetTime_s < bStart & breathTable.BreathEndTime_s > bStart;
                crossEnd   = breathTable.InhaleOnsetTime_s < bEnd   & breathTable.BreathEndTime_s > bEnd;
                boundaryBreaths = boundaryBreaths | crossStart | crossEnd;
            end
            
            conditionBreaths = ~isnan(breathTable.Block);
            breakBreaths     = breakBreaths    & ~conditionBreaths;
            boundaryBreaths  = boundaryBreaths & ~conditionBreaths & ~breakBreaths;
            outsideBreaths   = ~conditionBreaths & ~breakBreaths & ~boundaryBreaths;
            
            breathTimes  = breathTable.InhaleOnsetTime_s;
            breathValues = interp1(respiratoryTime, respiratoryTrace, breathTimes, 'linear', NaN);
            
            fig2 = figure('Name', 'Breath Assignment Inspection', ...
                'Visible', figVisibility, 'Color', 'w', 'Position', [100 100 1500 600]);
            ax = axes(fig2); hold(ax, 'on');
            
            hResp = plot(ax, respiratoryTime, respiratoryTrace, 'k-', 'LineWidth', 0.8, 'DisplayName', 'Respiratory trace');
            hCond = scatter(ax, breathTimes(conditionBreaths), breathValues(conditionBreaths), 45, [0 0.4470 0.7410], 'filled', 'DisplayName', 'Condition breath');
            hBrk  = scatter(ax, breathTimes(breakBreaths),     breathValues(breakBreaths),     45, [0.4660 0.6740 0.1880], 'filled', 'DisplayName', 'Break breath');
            hBnd  = scatter(ax, breathTimes(boundaryBreaths),  breathValues(boundaryBreaths),  45, [0.8500 0.3250 0.0980], 'filled', 'DisplayName', 'Boundary-crossing breath');
            hOut  = scatter(ax, breathTimes(outsideBreaths),   breathValues(outsideBreaths),   45, [0.5 0.5 0.5], 'filled', 'DisplayName', 'Outside-event breath');
            
            for blockNumber = 1:nBlocks
                sLine = xline(ax, events.onset(blockNumber), '--b', ...
                    sprintf('%s %d', char(string(events.trial_type(blockNumber))), blockNumber), ...
                    'LineWidth', 1, 'LabelVerticalAlignment', 'top', 'LabelOrientation', 'horizontal');
                sLine.HandleVisibility = 'off';
                eLine = xline(ax, events.end_time(blockNumber), ':k', 'LineWidth', 1);
                eLine.HandleVisibility = 'off';
            end
            
            xlabel(ax, 'Time (seconds)');
            ylabel(ax, 'Respiratory signal (z-scored)');
            title(ax, sprintf('%s — Visual Inspection of Breath Assignment (%s rule)', runID, blockAssignmentRule), 'Interpreter', 'none');
            legend(ax, [hResp, hCond, hBrk, hBnd, hOut], 'Location', 'best');
            grid(ax, 'on'); box(ax, 'on'); hold(ax, 'off');
            
            fig5Path = fullfile(subjectOutputDir, sprintf('%s_Fig5_BM_BreathAssignment', runID));
            exportgraphics(fig2, [fig5Path '.png'], 'Resolution', 300);
            savefig(fig2, [fig5Path '.fig']);
        else
            warning('No matching events .tsv file found for %s.', runID);
        end
        
        % Save Breath-by-Breath Table
        writetable(breathTable, fullfile(subjectOutputDir, sprintf('%s_BreathByBreath_Table.csv', runID)));
        
        %% ================================================================
        %  PART F: QC FLAGS & SAVE SUBJECT .MAT WORKSPACE
        %  ================================================================
        flag_NoisyFlowSignal = hfNoiseRatio > 0.15;
        flag_WeakGasLagCorr  = (abs(bestCO2Correlation) < 0.25) || (abs(bestO2Correlation) < 0.25) || (delayDifference_s > 0.50);
        flag_TriggerIssue    = percentageValid < 99.0;
        
        needsManualReview = flag_LastBreathRemoved || (nMidRunBreathsRemoved > 0) || ...
                            flag_NoisyFlowSignal || flag_WeakGasLagCorr || flag_TriggerIssue;
        
        processingInfo = struct();
        processingInfo.SubjectID             = string(subjectID);
        processingInfo.Group                 = groupLabel;
        processingInfo.Run                   = runNumber;
        processingInfo.RunID                 = string(runID);
        processingInfo.CO2_lag_s             = CO2delay_s;
        processingInfo.O2_lag_s              = O2delay_s;
        processingInfo.Mean_lag_s            = meanGasDelay_s;
        processingInfo.CO2_corr_r            = bestCO2Correlation;
        processingInfo.O2_corr_r             = bestO2Correlation;
        processingInfo.Number_triggers       = numberOfTriggers;
        processingInfo.Number_Intervals      = numberOfTriggerIntervals;
        processingInfo.First_Trigger_ms      = (firstTriggerSample - 1) / (fs / 1000);
        processingInfo.Missing_O2_s          = missingO2Samples / fs;
        processingInfo.Missing_CO2_s         = missingCO2Samples / fs;
        processingInfo.Last_valid_gas_time_s = lastValidGasTime;
        processingInfo.Raw_Breaths           = nRawBreaths;
        processingInfo.Complete_Breaths      = nCompleteBreaths;
        processingInfo.HF_Noise_Ratio        = hfNoiseRatio;
        processingInfo.Flag_LastBreathRemoved = flag_LastBreathRemoved;
        processingInfo.Flag_MidRunRemoved     = nMidRunBreathsRemoved;
        processingInfo.Flag_NoisySignal       = flag_NoisyFlowSignal;
        processingInfo.Flag_WeakLagCorr       = flag_WeakGasLagCorr;
        processingInfo.Flag_TriggerIssue      = flag_TriggerIssue;
        processingInfo.NEEDS_MANUAL_CHECK     = needsManualReview;
        
        % Save complete workspace for this run (including bmObj & bmObj_raw)
        matFilePath = fullfile(subjectOutputDir, sprintf('%s_BM_Workspace.mat', runID));
        save(matFilePath, ...
            'bmObj', 'bmObj_raw', 'alignedData', 'processingInfo', ...
            'breathTable', 'entireRunSummary', 'blockSummary', 'conditionSummary', '-v7.3');
        
        masterQCTable = [masterQCTable; struct2table(processingInfo)]; %#ok<AGROW>
        fprintf('SUCCESS: All outputs saved to %s\n', subjectOutputDir);
        
    catch ME
        fprintf(2, 'ERROR on %s: %s\n', runID, ME.message);
    end
end

%% ========================================================================
%  4. BUILD VERSATILE SUMMARY TABLES FOR DOWNSTREAM STATISTICAL ANALYSES
%  ========================================================================

% Initialize safe defaults in case the subject loop failed
subjectRunCondTable    = table();
subjectPooledCondTable = table();

if isempty(masterBlockTable)
    fprintf(2, '\n[WARNING] masterBlockTable is empty. No master files or pooled tables can be created.\n');
    fprintf(2, 'Check the command window above for any "ERROR on sub-..." messages during the loop.\n');
else
    try
        fprintf('\nBuilding pooled statistical tables...\n');
        
        % Metrics to aggregate
        varsToAggregate = { ...
            'NumberOfBreaths', 'BreathingRate_IBI_bpm', 'BreathingRate_count_bpm', ...
            'MeanInterBreathInterval_s', 'MeanInhaleDuration_s', 'MeanExhaleDuration_s', ...
            'MeanBreathDuration_s', 'MeanInhaleVolume_Z', 'MeanExhaleVolume_Z', ...
            'MeanPeakInspiratoryFlow_Z', 'MeanPeakExpiratoryFlow_Z', ...
            'MeanInhaleVolume_Phys', 'MeanExhaleVolume_Phys', ...
            'MeanPeakInspiratoryFlow_Phys', 'MeanPeakExpiratoryFlow_Phys'};
        
        % ---------------------------------------------------------------------
        % Table A: Subject x Run x Condition (Preserves Run 1 vs Run 2)
        % ---------------------------------------------------------------------
        subjectRunCondTable = groupsummary(masterBlockTable, ...
            {'SubjectID', 'Group', 'Run', 'Condition'}, 'mean', varsToAggregate);
        
        subjectRunCondTable.GroupCount = [];
        subjectRunCondTable.Properties.VariableNames = regexprep(subjectRunCondTable.Properties.VariableNames, '^mean_', '');

        % ---------------------------------------------------------------------
        % Table B: Subject x Condition (Pooled Across Both Runs)
        % ---------------------------------------------------------------------
        % Note: If this line crashes, your MATLAB version may not support multiple methods
        subjectPooledCondTable = groupsummary(masterBlockTable, ...
            {'SubjectID', 'Group', 'Condition'}, {'mean', 'std'}, varsToAggregate);
        subjectPooledCondTable.GroupCount = [];
        
        % ---------------------------------------------------------------------
        % Save standalone CSV files
        % ---------------------------------------------------------------------
        writetable(masterBlockTable,       fullfile(outputBaseDir, 'Master_BlockByBlock_LongFormat.csv'));
        writetable(subjectRunCondTable,    fullfile(outputBaseDir, 'Master_Subject_Run_Condition.csv'));
        writetable(subjectPooledCondTable, fullfile(outputBaseDir, 'Master_Subject_Condition_Pooled.csv'));
        writetable(allAssignedBreaths,     fullfile(outputBaseDir, 'Master_AllAssignedBreaths.csv'));
        
        fprintf('All master analytical CSVs successfully exported to: %s\n', outputBaseDir);
        
    catch poolErr
        fprintf(2, '\n[ERROR] Failed to pool summary tables: %s\n', poolErr.message);
    end
end

%% ========================================================================
%  5. SAVE MASTER EXCEL SUMMARY WORKBOOK
%  ========================================================================
masterExcelFile = fullfile(outputBaseDir, 'Master_BreathNet_Pipeline_Summary.xlsx');

try
    % 1. Run Quality Control, Triggers & Flags
    if ~isempty(masterQCTable)
        writetable(masterQCTable, masterExcelFile, 'Sheet', 'Lag_Trigger_and_QC_Flags');
    end

    % 2. Whole-Run Summary (Scalar Features)
    if ~isempty(masterEntireRunTable)
        writetable(masterEntireRunTable, masterExcelFile, 'Sheet', 'EntireRun_Features_All');
    end

    % 3. Granular Block-by-Block Time Series
    if ~isempty(masterBlockTable)
        writetable(masterBlockTable, masterExcelFile, 'Sheet', 'Block_By_Block_All');
    end

    % 4. Condition Summary per Run
    if ~isempty(subjectRunCondTable)
        writetable(subjectRunCondTable, masterExcelFile, 'Sheet', 'Subject_Run_Condition');
    elseif ~isempty(masterCondRunTable)
        writetable(masterCondRunTable, masterExcelFile, 'Sheet', 'Condition_PerRun_All');
    end

    % 5. Condition Summary Pooled Across Both Runs
    if ~isempty(subjectPooledCondTable)
        writetable(subjectPooledCondTable, masterExcelFile, 'Sheet', 'Subject_Condition_Pooled');
    end

    fprintf('\n================================================================\n');
    fprintf('ALL SUBJECTS PROCESSED SUCCESSFULLY!\n');
    fprintf('Master Excel file saved to:\n  %s\n', masterExcelFile);
    fprintf('================================================================\n');

catch excelErr
    fprintf(2, '\n[ERROR] Failed to write Master Excel file: %s\n', excelErr.message);
end