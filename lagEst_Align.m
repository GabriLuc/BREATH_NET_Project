%% ========================================================================
%  SCRIPT 1: BIOPAC LAG ESTIMATION, MRI ALIGNMENT & PHYSIO TOOLBOX EXPORT
%  Study: Unravelling the Neural Network of Breathing (BreathNet / DM1)
%  ========================================================================
%  Outputs per subject & run (in <outputBaseDir>/<subjectID>/run-X/):
%    1. <runID>_BiopacMat_PhysIO.mat   -> Ready for TAPAS PhysIO ('Biopac_Mat')
%    2. <runID>_PhysIO_Custom_*.txt    -> Ready for TAPAS PhysIO ('Custom')
%    3. <runID>_Aligned_For_BM.mat     -> Handoff input for Script 2
%    4. Diagnostic figures (Fig 1-3)   -> .png and .fig
%  ========================================================================

if ~exist('PIPELINE_CONFIG', 'var')
    clear; close all; clc;
end

%% ========================================================================
%  STEP 1. USER SETTINGS & CONFIGURATION
%  ========================================================================

% Shared paths (inherited from run_BreathNet_Pipeline.m if present)
if exist('PIPELINE_CONFIG', 'var') && isstruct(PIPELINE_CONFIG)
    rootDataDir         = PIPELINE_CONFIG.rawBiopacDir;
    outputBaseDir       = PIPELINE_CONFIG.derivativesDir;
    physioTxtFs         = PIPELINE_CONFIG.physioTxtFs;
    showFiguresOnScreen = PIPELINE_CONFIG.showFiguresOnScreen;
else
    rootDataDir         = pwd;
    outputBaseDir       = 'P:\3024015.01\derivatives\BM_output';
    physioTxtFs         = 1000;   % Sampling rate (Hz) for Custom .txt exports (set to fs for native 10 kHz)
    showFiguresOnScreen = false;
end

% BIOPAC & MRI acquisition parameters
isi_ms   = 0.1;                 % BIOPAC sampling interval in ms (10,000 Hz)
dt       = isi_ms / 1000;       % Sampling interval in seconds
fs       = 1 / dt;              % 10,000 Hz
TR       = 1.0;                 % MRI repetition time in seconds (MB6, TR=1s)
targetFs = 100;                 % Downsampled frequency (Hz) for fast gas lag estimation

% Dummy trigger handling:
% Compare Number_triggers in Master_Part1_Lag_Trigger_QC.xlsx against the
% number of volumes (nVols) in your BOLD NIfTI file. Keep 0 if they match;
% set to e.g. 5 ONLY if Siemens emitted extra triggers for dummy scans.
nDummyTriggersToSkip = 0;

% BIOPAC column numbers in *_orig.mat
flowColumn    = 1;
O2Column      = 2;
CO2Column     = 3;
balloonColumn = 4;              % Kept automatically if present (useful for PhysIO)
triggerColumn = 5;

% Downsampling option for lag estimation & PhysIO Custom .txt exports
useAntiAliasing = true;         % true = zero-phase FIR anti-aliasing via resample()

% Gas lag estimation settings
minimumDelay_s    = 6;
maximumDelay_s    = 18;
useCommonGasDelay = false;      % false = separate O2 and CO2 delays

% TAPAS PhysIO export settings
exportPhysioCustomTxt = true;   % Export single-column .txt files ('Custom' vendor: Flow, Volume, O2, CO2)
fillTrailingGasNaNs   = false;  % Set true if feeding O2/CO2 directly into PhysIO (replaces trailing lag NaNs)

% Figure visibility during batch run
if showFiguresOnScreen
    figVisibility = 'on';
else
    figVisibility = 'off';
end

%% ========================================================================
%  STEP 2. AUTOMATED FILE DISCOVERY & MISSING _orig FILE DERIVATION
%  ========================================================================

allStandardMatFiles = dir(fullfile(rootDataDir, '**', 'Biopac_sess*.mat'));

if isempty(allStandardMatFiles)
    error('No Biopac_sess*.mat files found under: %s', rootDataDir);
end

fprintf('Inspecting %d BIOPAC session file(s) for missing _orig files...\n', numel(allStandardMatFiles));

for iFile = 1:numel(allStandardMatFiles)
    subjectFolder = allStandardMatFiles(iFile).folder;
    matFileName   = allStandardMatFiles(iFile).name;
    matFullPath   = fullfile(subjectFolder, matFileName);

    if contains(matFileName, '_orig')
        continue;
    end

    [~, baseName, ~] = fileparts(matFileName);
    origFileName = [baseName '_orig.mat'];
    origFullPath = fullfile(subjectFolder, origFileName);

    if ~exist(origFullPath, 'file')
        fprintf('  [DERIVING MISSING _orig]: Generating %s from %s...\n', origFileName, matFileName);
        loadedStd = load(matFullPath);

        if ~isfield(loadedStd, 'data')
            warning('Variable "data" not found in %s. Skipping.', matFileName);
            continue;
        end

        stdData = loadedStd.data;
        if size(stdData, 2) >= 7
            % Col 3 (Flow), Col 4 (O2), Col 5 (CO2), Col 6 (Balloon), Col 7 (Trigger)
            data = stdData(:, [3, 4, 5, 6, 7]);
            if isfield(loadedStd, 'val') && numel(loadedStd.val) >= 7
                val = loadedStd.val([3, 4, 5, 6, 7]);
                save(origFullPath, 'data', 'val', '-v7.3');
            else
                save(origFullPath, 'data', '-v7.3');
            end
            fprintf('  --> Created: %s\n', origFileName);
        else
            warning('File %s has fewer than 7 columns. Cannot auto-derive _orig structure.', matFileName);
        end
    end
end

%% ========================================================================
%  STEP 3. GATHER ALL _orig FILES & RUN BATCH PROCESSING
%  ========================================================================

biopacFiles = dir(fullfile(rootDataDir, '**', '*_orig*.mat'));
if isempty(biopacFiles)
    error('No Biopac_sess*_orig.mat files found or generated under: %s', rootDataDir);
end

fprintf('Total _orig BIOPAC recording file(s) ready: %d\n', numel(biopacFiles));
masterLagTriggerQC = table();

for iFile = 1:numel(biopacFiles)

    close all;

    subjectFolder  = biopacFiles(iFile).folder;
    biopacMatName  = biopacFiles(iFile).name;
    biopacFullPath = fullfile(subjectFolder, biopacMatName);

    % Extract Subject ID
    subMatch = regexp(biopacFullPath, 'sub[-_][a-zA-Z0-9]+', 'match');
    if ~isempty(subMatch)
        subjectID = strrep(subMatch{1}, '_', '-');
    else
        [~, subjectID] = fileparts(subjectFolder);
    end

    % Identify Group
    if contains(lower(subjectID), 'sub-h')
        groupLabel = "Healthy Control";
    elseif contains(lower(subjectID), 'sub-m')
        groupLabel = "DM1_Patient";
    else
        groupLabel = "Unknown";
    end

    % Identify Run number
    if contains(lower(biopacMatName), 'sess1') || contains(lower(biopacMatName), 'run-1') || contains(lower(biopacMatName), 'run1')
        runNumber = 1;
    elseif contains(lower(biopacMatName), 'sess2') || contains(lower(biopacMatName), 'run-2') || contains(lower(biopacMatName), 'run2')
        runNumber = 2;
    else
        runNumber = iFile;
    end

    runID = sprintf('%s_run-%d', subjectID, runNumber);

    % Dedicated output directory for this subject and run
    physioOutputDir = fullfile(outputBaseDir, subjectID, sprintf('run-%d', runNumber));
    if ~exist(physioOutputDir, 'dir')
        mkdir(physioOutputDir);
    end

    fprintf('\n================================================================\n');
    fprintf('PART 1 (%d/%d): %s  [Group: %s]\n', iFile, numel(biopacFiles), runID, groupLabel);
    fprintf('File: %s\n', biopacFullPath);
    fprintf('================================================================\n');

    try
        %% ----------------------------------------------------------------
        %  1. LOAD CHANNELS & ESTIMATE GAS LAG
        %  ----------------------------------------------------------------
        loadedData = load(biopacFullPath);
        if ~isfield(loadedData, 'data')
            error('Variable "data" not found in %s', biopacFullPath);
        end
        rawMat = loadedData.data;

        flow    = double(rawMat(:, flowColumn));    flow    = flow(:);
        O2      = double(rawMat(:, O2Column));      O2      = O2(:);
        CO2     = double(rawMat(:, CO2Column));     CO2     = CO2(:);
        trigger = double(rawMat(:, triggerColumn)); trigger = trigger(:);

        hasBalloon = size(rawMat, 2) >= balloonColumn && balloonColumn ~= triggerColumn;
        if hasBalloon
            balloon = double(rawMat(:, balloonColumn)); balloon = balloon(:);
        end

        if ~isequal(numel(flow), numel(O2), numel(CO2), numel(trigger))
            error('BIOPAC channels do not have the same number of samples.');
        end

        % Downsample to targetFs (100 Hz) for fast, anti-aliased lag cross-correlation
        if useAntiAliasing
            [flow_small, fs_small] = safeResample(flow, fs, targetFs, false);
            [O2_small,   ~]        = safeResample(O2,   fs, targetFs, false);
            [CO2_small,  ~]        = safeResample(CO2,  fs, targetFs, false);
        else
            downsampleFactor = max(1, round(fs / targetFs));
            fs_small         = fs / downsampleFactor;
            flow_small       = flow(1:downsampleFactor:end);
            O2_small         = O2(1:downsampleFactor:end);
            CO2_small        = CO2(1:downsampleFactor:end);
        end

        flow_z = (flow_small - mean(flow_small, 'omitnan')) ./ std(flow_small, 'omitnan');
        O2_z   = (O2_small   - mean(O2_small,   'omitnan')) ./ std(O2_small,   'omitnan');
        CO2_z  = (CO2_small  - mean(CO2_small,  'omitnan')) ./ std(CO2_small,  'omitnan');

        candidateDelays_s = minimumDelay_s : (1 / fs_small) : maximumDelay_s;
        CO2correlation = nan(size(candidateDelays_s));
        O2correlation  = nan(size(candidateDelays_s));

        for k = 1:numel(candidateDelays_s)
            delaySamples = round(candidateDelays_s(k) * fs_small);
            flowPart = flow_z(1:end-delaySamples);
            CO2part  = CO2_z(1+delaySamples:end);
            O2part   = O2_z(1+delaySamples:end);
            CO2correlation(k) = corr(flowPart, CO2part, 'Rows', 'complete');
            O2correlation(k)  = corr(flowPart, O2part,  'Rows', 'complete');
        end

        % Estimate empirical inter-gas offset & detect flow polarity
        maxInterGasSearch_s = 5;
        interGasLags        = -round(maxInterGasSearch_s * fs_small) : round(maxInterGasSearch_s * fs_small);
        interGasCorr        = nan(size(interGasLags));

        for idx = 1:numel(interGasLags)
            d = interGasLags(idx);
            if d >= 0
                interGasCorr(idx) = corr(CO2_z(1:end-d), O2_z(1+d:end), 'Rows', 'complete');
            else
                interGasCorr(idx) = corr(CO2_z(1-d:end), O2_z(1:end+d), 'Rows', 'complete');
            end
        end

        [~, minInterIdx] = min(interGasCorr);
        interGasOffset_s = interGasLags(minInterIdx) / fs_small;

        O2corr_shifted = interp1(candidateDelays_s, O2correlation, ...
            candidateDelays_s + interGasOffset_s, 'linear', NaN);

        scoreNormalPolarity   = max(O2corr_shifted - CO2correlation, [], 'omitnan');
        scoreInvertedPolarity = max(CO2correlation - O2corr_shifted, [], 'omitnan');

        if scoreNormalPolarity >= scoreInvertedPolarity
            [~, CO2index] = min(CO2correlation);
            [~, O2index]  = max(O2correlation);
        else
            [~, CO2index] = max(CO2correlation);
            [~, O2index]  = min(O2correlation);
        end

        CO2delay_s         = candidateDelays_s(CO2index);
        O2delay_s          = candidateDelays_s(O2index);
        bestCO2Correlation = CO2correlation(CO2index);
        bestO2Correlation  = O2correlation(O2index);
        delayDifference_s  = abs(CO2delay_s - O2delay_s);
        meanGasDelay_s     = mean([CO2delay_s, O2delay_s]);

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
        nSamples      = numel(flow);
        CO2_corrected = nan(nSamples, 1);
        O2_corrected  = nan(nSamples, 1);
        CO2_corrected(1:nSamples-CO2delay_samples) = CO2(1+CO2delay_samples:end);
        O2_corrected(1:nSamples-O2delay_samples)   = O2(1+O2delay_samples:end);

        %% ----------------------------------------------------------------
        %  2. SAVE LAG DIAGNOSTIC FIGURES (FIGURES 1 & 2)
        %  ----------------------------------------------------------------
        fig1 = figure('Name', 'Cross-Correlation Curves', ...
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

        fig1Path = fullfile(physioOutputDir, sprintf('%s_Fig1_LagCrossCorrelation', runID));
        exportgraphics(fig1, [fig1Path '.png'], 'Resolution', 300);
        set(fig1, 'CreateFcn', 'set(gcbf, ''Visible'', ''on'')');
        savefig(fig1, [fig1Path '.fig']);

        combinedCorrelationStrength = mean([abs(CO2correlation); abs(O2correlation)], 1);
        [peakStrengths, peakIndices] = findpeaks(combinedCorrelationStrength, ...
            'MinPeakDistance', round(1 * fs_small));
        if isempty(peakIndices)
            [~, peakIndices] = max(combinedCorrelationStrength);
            peakStrengths    = combinedCorrelationStrength(peakIndices);
        end
        [~, rankingOrder]        = sort(peakStrengths, 'descend');
        candidatePeakDelays_s    = candidateDelays_s(peakIndices(rankingOrder));
        numberOfCandidatesToPlot = min(3, numel(candidatePeakDelays_s));
        testDelays_s             = candidatePeakDelays_s(1:numberOfCandidatesToPlot);

        startTime_s   = min(500, max(0, (nSamples/fs) - 300));
        endTime_s     = min(startTime_s + 250, (nSamples - 1)/fs);
        startSample   = max(1, round(startTime_s * fs) + 1);
        endSample     = min(nSamples, round(endTime_s * fs) + 1);
        % Downsample plotted traces to 50 Hz (keeps .fig files lightweight & fast to zoom)
        plotStep      = max(1, round(fs / 50));
        plotIdx_fig2  = startSample : plotStep : endSample;
        time_fig2     = (plotIdx_fig2 - 1)' / fs;

        fig2 = figure('Name', 'Candidate Delays Visual Comparison', ...
            'Visible', figVisibility, 'Color', 'w', ...
            'Position', [100 50 1500 280 * numberOfCandidatesToPlot]);

        for j = 1:numberOfCandidatesToPlot
            delaySamples = round(testDelays_s(j) * fs);
            CO2_test = nan(size(CO2));
            O2_test  = nan(size(O2));
            CO2_test(1:end-delaySamples) = CO2(1+delaySamples:end);
            O2_test(1:end-delaySamples)  = O2(1+delaySamples:end);

            flow_plot = zscore(flow(plotIdx_fig2));
            winCO2    = CO2_test(plotIdx_fig2);
            winO2     = O2_test(plotIdx_fig2);
            CO2_plot  = (winCO2 - mean(winCO2, 'omitnan')) ./ std(winCO2, 'omitnan');
            O2_plot   = (winO2  - mean(winO2,  'omitnan')) ./ std(winO2,  'omitnan');

            subplot(numberOfCandidatesToPlot, 1, j);
            plot(time_fig2, flow_plot, 'b', 'LineWidth', 1); hold on;
            plot(time_fig2, CO2_plot,  'g', 'LineWidth', 1);
            plot(time_fig2, O2_plot,   'Color', [0.8500 0.3250 0.0980], 'LineWidth', 1);
            title(sprintf('Candidate %d: gas signals shifted earlier by %.3f seconds', j, testDelays_s(j)));
            ylabel('Standardized amplitude');
            legend('Flow', 'CO_2', 'O_2', 'Location', 'best');
            grid on;
        end
        xlabel('Original BIOPAC time (s)');

        fig2Path = fullfile(physioOutputDir, sprintf('%s_Fig2_CandidateDelays', runID));
        exportgraphics(fig2, [fig2Path '.png'], 'Resolution', 300);
        set(fig2, 'CreateFcn', 'set(gcbf, ''Visible'', ''on'')');
        savefig(fig2, [fig2Path '.fig']);

        %% ----------------------------------------------------------------
        %  3. DETECT MRI TRIGGERS (WITH DEBOUNCE) & CROP TO SCAN WINDOW
        %  ----------------------------------------------------------------
        triggerThreshold = min(trigger) + 0.5 * (max(trigger) - min(trigger));
        triggerHigh      = trigger > triggerThreshold;
        rawTriggerOnsets = find(diff([false; triggerHigh]) == 1);

        % Debounce protection: ignore spurious rising edges < 0.5*TR after a valid trigger
        minTriggerSpacing_samples = round(0.5 * TR * fs);
        triggerOnsets = [];
        for tIdx = 1:numel(rawTriggerOnsets)
            if isempty(triggerOnsets) || (rawTriggerOnsets(tIdx) - triggerOnsets(end)) >= minTriggerSpacing_samples
                triggerOnsets(end+1, 1) = rawTriggerOnsets(tIdx); %#ok<AGROW>
            end
        end
        nDebouncedTriggers = numel(rawTriggerOnsets) - numel(triggerOnsets);
        if nDebouncedTriggers > 0
            fprintf('  --> [INFO] Debounced %d spurious trigger edge(s) (< %.2f s apart).\n', ...
                nDebouncedTriggers, 0.5 * TR);
        end

        % Optionally skip leading dummy-scan triggers (keep 0 if triggers start at Volume 1)
        if nDummyTriggersToSkip > 0
            if numel(triggerOnsets) <= nDummyTriggersToSkip + 1
                error('Not enough triggers (%d) to skip %d dummy triggers.', numel(triggerOnsets), nDummyTriggersToSkip);
            end
            triggerOnsets = triggerOnsets(1 + nDummyTriggersToSkip : end);
        end

        if numel(triggerOnsets) < 2
            error('Fewer than two MRI trigger pulses were detected.');
        end

        numberOfTriggers         = numel(triggerOnsets);
        numberOfTriggerIntervals = numberOfTriggers - 1;
        triggerIntervals_s       = diff(triggerOnsets) / fs;
        intervalTolerance        = 0.010;
        validIntervals           = abs(triggerIntervals_s - TR) <= intervalTolerance;
        percentageValid          = 100 * mean(validIntervals);

        firstTriggerSample = triggerOnsets(1);
        endTriggerSample   = triggerOnsets(end);
        lastSample         = min(numel(flow), endTriggerSample + round(TR * fs) - 1);

        flow_aligned    = flow(firstTriggerSample:lastSample);
        O2_aligned      = O2_corrected(firstTriggerSample:lastSample);
        CO2_aligned     = CO2_corrected(firstTriggerSample:lastSample);
        trigger_aligned = trigger(firstTriggerSample:lastSample);
        if hasBalloon
            balloon_aligned = balloon(firstTriggerSample:lastSample);
        end

        numberOfSamples = numel(flow_aligned);
        time_aligned    = (0:numberOfSamples-1)' / fs;

        missingO2Samples  = sum(isnan(O2_aligned));
        missingCO2Samples = sum(isnan(CO2_aligned));
        lastValidGasSample = find(~isnan(O2_aligned) & ~isnan(CO2_aligned), 1, 'last');
        if ~isempty(lastValidGasSample)
            lastValidGasTime = time_aligned(lastValidGasSample);
        else
            lastValidGasTime = NaN;
        end

        if hasBalloon
            alignedData = table(time_aligned, flow_aligned, O2_aligned, CO2_aligned, balloon_aligned, trigger_aligned, ...
                'VariableNames', {'Time_s', 'Flow', 'O2', 'CO2', 'Balloon', 'MRI_Trigger'});
        else
            alignedData = table(time_aligned, flow_aligned, O2_aligned, CO2_aligned, trigger_aligned, ...
                'VariableNames', {'Time_s', 'Flow', 'O2', 'CO2', 'MRI_Trigger'});
        end

        %% ----------------------------------------------------------------
        %  4. SAVE ALIGNED SIGNALS FIGURE (FIGURE 3 — 50 Hz PLOT FOR SMALL .fig)
        %  ----------------------------------------------------------------
        plotIdx_fig3 = 1 : plotStep : numberOfSamples;
        time_fig3    = time_aligned(plotIdx_fig3);
        fSub         = flow_aligned(plotIdx_fig3);
        oSub         = O2_aligned(plotIdx_fig3);
        cSub         = CO2_aligned(plotIdx_fig3);

        flow_overlay = (fSub - mean(fSub, 'omitnan')) ./ std(fSub, 'omitnan');
        O2_overlay   = (oSub - mean(oSub, 'omitnan')) ./ std(oSub, 'omitnan');
        CO2_overlay  = (cSub - mean(cSub, 'omitnan')) ./ std(cSub, 'omitnan');

        % Lightweight exact vertical ticks for every detected MRI trigger (avoids storing 10M points)
        trigTimes_s  = (triggerOnsets - firstTriggerSample)' / fs;
        trigPlotX    = [trigTimes_s; trigTimes_s; nan(size(trigTimes_s))];
        trigPlotY    = [zeros(size(trigTimes_s)); ones(size(trigTimes_s)); nan(size(trigTimes_s))];

        fig3 = figure('Name', 'Aligned Signals and MRI Trigger', ...
            'Visible', figVisibility, 'Color', 'w', 'Position', [100 100 1500 650]);
        ax1 = subplot(2,1,1);
        plot(time_fig3, flow_overlay, 'Color', [0 0.4470 0.7410], 'LineWidth', 1); hold on;
        plot(time_fig3, O2_overlay,   'Color', [0.8500 0.3250 0.0980], 'LineWidth', 1);
        plot(time_fig3, CO2_overlay,  'Color', [0.4660 0.6740 0.1880], 'LineWidth', 1);
        yline(0, ':k');
        ylabel('Standardized amplitude');
        title(sprintf('%s — Lag-corrected physiological signals aligned to first MRI trigger', runID), 'Interpreter', 'none');
        legend('Flow', 'O_2', 'CO_2', 'Location', 'best');
        grid on;

        ax2 = subplot(2,1,2);
        plot(trigPlotX(:), trigPlotY(:), 'Color', [0.4940 0.1840 0.5560], 'LineWidth', 0.8);
        ylim([-0.1 1.15]);
        ylabel('MRI trigger');
        xlabel('Time from first MRI trigger (s)');
        title(sprintf('Detected MRI triggers (%d pulses, TR = %.2f s)', numberOfTriggers, TR));
        grid on;
        linkaxes([ax1 ax2], 'x');
        xlim([min(100, time_aligned(end)*0.1), min(250, time_aligned(end))]);

        fig3Path = fullfile(physioOutputDir, sprintf('%s_Fig3_AlignedSignalsAndTrigger', runID));
        exportgraphics(fig3, [fig3Path '.png'], 'Resolution', 300);
        set(fig3, 'CreateFcn', 'set(gcbf, ''Visible'', ''on'')');
        savefig(fig3, [fig3Path '.fig']);

        %% ----------------------------------------------------------------
        %  5. EXPORT PHYSIO TOOLBOX READY FILES
        %  ----------------------------------------------------------------
        % Optional trailing NaN fill for gas channels in PhysIO exports only
        O2_physio  = O2_aligned;
        CO2_physio = CO2_aligned;
        if fillTrailingGasNaNs
            O2_physio  = fillmissing(O2_physio,  'nearest');
            CO2_physio = fillmissing(CO2_physio, 'nearest');
        end

        % (A) TAPAS PhysIO 'Biopac_Mat' format (.mat) at native 10,000 Hz
        %     Columns: 1=Flow, 2=O2, 3=CO2, [4=Balloon], last=MRI_Trigger
        if hasBalloon
            data   = [flow_aligned, O2_physio, CO2_physio, balloon_aligned, trigger_aligned];
            labels = char({'Flow', 'O2', 'CO2', 'Balloon', 'MRI_Trigger'});
            units  = char({'L/s', '%', '%', 'a.u.', 'V'});
        else
            data   = [flow_aligned, O2_physio, CO2_physio, trigger_aligned];
            labels = char({'Flow', 'O2', 'CO2', 'MRI_Trigger'});
            units  = char({'L/s', '%', '%', 'V'});
        end
        isi          = isi_ms;
        isi_units    = 'ms';
        start_sample = 0;

        biopacPhysioPath = fullfile(physioOutputDir, sprintf('%s_BiopacMat_PhysIO.mat', runID));
        save(biopacPhysioPath, 'data', 'isi', 'isi_units', 'labels', 'units', 'start_sample', '-v7.3');

        % (B) TAPAS PhysIO 'Custom' format (anti-aliased single-column .txt files)
        %     Note: For RETROICOR in TAPAS PhysIO, Volume (integrated, high-pass filtered
        %     airflow) matches the lung-expansion phase assumption better than raw airflow.
        if exportPhysioCustomTxt
            if useAntiAliasing
                [flow_txt, physioFs_actual] = safeResample(flow_aligned, fs, physioTxtFs, false);
                [O2_txt,   ~]               = safeResample(O2_physio,    fs, physioTxtFs, ~fillTrailingGasNaNs);
                [CO2_txt,  ~]               = safeResample(CO2_physio,   fs, physioTxtFs, ~fillTrailingGasNaNs);
                if hasBalloon
                    [balloon_txt, ~]        = safeResample(balloon_aligned, fs, physioTxtFs, false);
                end
            else
                dsPhysio        = max(1, round(fs / physioTxtFs));
                physioFs_actual = fs / dsPhysio;
                flow_txt        = flow_aligned(1:dsPhysio:end);
                O2_txt          = O2_physio(1:dsPhysio:end);
                CO2_txt         = CO2_physio(1:dsPhysio:end);
                if hasBalloon
                    balloon_txt = balloon_aligned(1:dsPhysio:end);
                end
            end

            % Derive drift-free respiratory volume curve (L) from airflow for RETROICOR
            flow_zm    = flow_txt - mean(flow_txt, 'omitnan');
            vol_raw    = cumtrapz(flow_zm) / physioFs_actual;
            dHP        = designfilt('highpassiir', 'FilterOrder', 2, ...
                            'HalfPowerFrequency', 0.03, 'SampleRate', physioFs_actual, ...
                            'DesignMethod', 'butter');
            volume_txt = filtfilt(dHP, vol_raw);

            physioFsLabel = round(physioFs_actual);
            writematrix(flow_txt,   fullfile(physioOutputDir, sprintf('%s_PhysIO_Custom_Flow_%dHz.txt',   runID, physioFsLabel)));
            writematrix(volume_txt, fullfile(physioOutputDir, sprintf('%s_PhysIO_Custom_Volume_%dHz.txt', runID, physioFsLabel)));
            writematrix(O2_txt,     fullfile(physioOutputDir, sprintf('%s_PhysIO_Custom_O2_%dHz.txt',     runID, physioFsLabel)));
            writematrix(CO2_txt,    fullfile(physioOutputDir, sprintf('%s_PhysIO_Custom_CO2_%dHz.txt',    runID, physioFsLabel)));
            if hasBalloon
                writematrix(balloon_txt, fullfile(physioOutputDir, sprintf('%s_PhysIO_Custom_Balloon_%dHz.txt', runID, physioFsLabel)));
            end
        end

        %% ----------------------------------------------------------------
        %  6. SAVE PART 1 QC & HANDOFF FILE FOR SCRIPT 2 (BREATHMETRICS)
        %  ----------------------------------------------------------------
        flag_WeakGasLagCorr = (abs(bestCO2Correlation) < 0.25) || (abs(bestO2Correlation) < 0.25) || (delayDifference_s > 0.50);
        flag_TriggerIssue   = percentageValid < 99.0;

        lagTriggerInfo = struct();
        lagTriggerInfo.SubjectID             = string(subjectID);
        lagTriggerInfo.Group                 = groupLabel;
        lagTriggerInfo.Run                   = runNumber;
        lagTriggerInfo.RunID                 = string(runID);
        lagTriggerInfo.CO2_lag_s             = CO2delay_s;
        lagTriggerInfo.O2_lag_s              = O2delay_s;
        lagTriggerInfo.Mean_lag_s            = meanGasDelay_s;
        lagTriggerInfo.CO2_corr_r            = bestCO2Correlation;
        lagTriggerInfo.O2_corr_r             = bestO2Correlation;
        lagTriggerInfo.Number_triggers       = numberOfTriggers;
        lagTriggerInfo.Debounced_triggers    = nDebouncedTriggers;
        lagTriggerInfo.Number_Intervals      = numberOfTriggerIntervals;
        lagTriggerInfo.Pct_Valid_Intervals   = percentageValid;
        lagTriggerInfo.First_Trigger_ms      = (firstTriggerSample - 1) / (fs / 1000);
        lagTriggerInfo.Aligned_Duration_s    = numberOfSamples / fs;
        lagTriggerInfo.Missing_O2_s          = missingO2Samples / fs;
        lagTriggerInfo.Missing_CO2_s         = missingCO2Samples / fs;
        lagTriggerInfo.Last_valid_gas_time_s = lastValidGasTime;
        lagTriggerInfo.Flag_WeakLagCorr      = flag_WeakGasLagCorr;
        lagTriggerInfo.Flag_TriggerIssue     = flag_TriggerIssue;

        % Handoff .mat file automatically discovered by Script 2
        handoffPath = fullfile(physioOutputDir, sprintf('%s_Aligned_For_BM.mat', runID));
        save(handoffPath, 'alignedData', 'lagTriggerInfo', 'fs', 'TR', ...
            'subjectID', 'groupLabel', 'runNumber', 'runID', '-v7.3');

        masterLagTriggerQC = [masterLagTriggerQC; struct2table(lagTriggerInfo)]; %#ok<AGROW>
        fprintf('SUCCESS: PhysIO & handoff outputs saved to %s\n', physioOutputDir);

    catch ME
        fprintf(2, 'ERROR on %s: %s\n', runID, ME.message);
    end
end

%% ========================================================================
%  STEP 4. EXPORT MASTER PART 1 QC TABLE (SINGLE EXCEL FILE)
%  ========================================================================
if ~isempty(masterLagTriggerQC)
    qcExcelPath = fullfile(outputBaseDir, 'Master_Part1_Lag_Trigger_QC.xlsx');
    if exist(qcExcelPath, 'file')
        delete(qcExcelPath);
    end
    writetable(masterLagTriggerQC, qcExcelPath, 'Sheet', 'Lag_Trigger_QC');
end

fprintf('\n================================================================\n');
fprintf('SCRIPT 1 COMPLETE: All PhysIO inputs & handoff files saved.\n');
fprintf('================================================================\n');

%% ========================================================================
%  LOCAL HELPER FUNCTIONS
%  ========================================================================

function [sigOut, fsOutActual] = safeResample(sigIn, fsIn, fsOut, preserveNaNs)
%SAFERESAMPLE Zero-phase FIR anti-aliased resampling with safe NaN handling.
    sigIn = double(sigIn(:));
    if abs(fsOut - fsIn) < 1e-9
        sigOut      = sigIn;
        fsOutActual = fsIn;
        return;
    end

    [p, q]      = rat(fsOut / fsIn);
    fsOutActual = fsIn * (p / q);
    nanMaskIn   = isnan(sigIn);

    if all(nanMaskIn)
        nOut   = ceil(numel(sigIn) * p / q);
        sigOut = nan(nOut, 1);
        return;
    end

    if any(nanMaskIn)
        sigFilled = fillmissing(sigIn, 'linear', 'EndValues', 'nearest');
    else
        sigFilled = sigIn;
    end

    sigOut = resample(sigFilled, p, q);
    sigOut = sigOut(:);

    % Optionally re-mask originally NaN regions (e.g., trailing shifted gas NaNs)
    if preserveNaNs && any(nanMaskIn)
        tIn  = (0:numel(sigIn)-1)' / fsIn;
        tOut = (0:numel(sigOut)-1)' / fsOutActual;
        nanMaskOut = interp1(tIn, double(nanMaskIn), tOut, 'nearest', 1) > 0.5;
        sigOut(nanMaskOut) = NaN;
    end
end