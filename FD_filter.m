%% LOW-PASS FILTERED FD QC & MODEL COMPARISON (see Gratton et al., 2020)
% Compare raw Fd from fMRIPrep vs low-pass filter FD as suggested from Gratton et al. 2020 & Fair et al., 2020
%   1) Censoring rates (Raw>0.9, Raw>0.5, LP>0.2)
%   2) High-frequency (>0.1 Hz) spectral power in trans_y (mot_FFT.m)
%   3) Per-run inspection plots (4-panel FD/DVARS/tmask + before/after PSD) for EVERY subject & run
%   4) Task-condition asymmetry & FD–LOADED correlation check

clear; close all; clc;

% Render all 74x3 QC figures silently in the background (auto-restores on exit/error)
set(0, 'DefaultFigureVisible', 'off');
cleanupFigVis = onCleanup(@() set(0, 'DefaultFigureVisible', 'on'));

%% PREPARE THE PATH NEEDED, THE FILTER AND INITAL INFORMATIONS

 fmriprepRoot = 'P:\3024015.01\derivatives\fmriprep_fmap';
 bidsRoot     = 'P:\3024015.01\bids_field_maps2';
 bmOutputRoot = 'P:\3024015.01\derivatives\BM_output';
 outputRoot   = 'P:\3024015.01\derivatives\FD_report';
 grattonDir   = 'C:\Users\Z531210\BREATH_NET_toolkits\Gratton2020';

 addpath(grattonDir);

% Prepare output Excels files

outRunsExcelPath  = fullfile(outputRoot, 'Motion_FD_LP02_QC.xlsx');
outGroupExcelPath = fullfile(outputRoot, 'Motion_FD_LP02_QC_Group_Summary.xlsx');
qcFigDir          = fullfile(outputRoot, 'FD_LP_QC_Figures');

if ~exist(qcFigDir, 'dir'), mkdir (qcFigDir); end

% Prepare the filter settings and the quality control setting 

TR           = 1.0;      % Nyquist = 0.5 Hz
lpCutoff_Hz  = 0.10;     % 0.10 Hz = 6 bpm (Gratton et al., 2020)
lpThresh     = 0.20;     % Filtered FD threshold (mm)
%  We need to understand what type of frequency we are in before applying the filter. 
% Now we try the filter specified by Gratton. 
% Otherwise we could try a top-notch filter as Fair et al., 2020. 

lpOrder        = 1;        % Since we are passing this filter forward and backwards, to remove the phase it acts as a 2nd order filter.
useMirrorPad   = true;     % true = MATLAB filtfilt reflection pad (no edge jump on drift); false = calls Gratton's exact filter_motion.m (100-frame zero pad)

% Design the LP filter

[bLP, aLP] = butter(lpOrder, lpCutoff_Hz / (0.5 / TR), 'low');

% Discover all the confounds file from the fMRIPrep output

conFiles = dir(fullfile(fmriprepRoot, 'sub-*', '**', 'func', '*task-BREATH*_desc-confounds_timeseries.tsv'));
assert(~isempty(conFiles), 'No task-BREATH confounds TSV file found under %s', fmriprepRoot)
fprintf('Found %d task-BREATH confounds files.\n', numel(conFiles));

% Initialize rows for QC report 

qcRows = [];

%% LOAD THE MOTION PARAMETERS

for iFile = 1:numel(conFiles)
    fName = conFiles(iFile).name;
    fPath = fullfile(conFiles(iFile).folder, fName);

    % 2A. Parse Subject ID, Group, and Run 

    subTok = regexp(fName, '(sub-[a-zA-Z0-9]+)', 'tokens', 'once');
    runTok = regexp(fName, 'run-0*(\d+)', 'tokens', 'once');
    subID  = subTok{1};
    runNum = str2double(runTok{1});

    if startsWith(lower(subID), 'sub-h')
        groupLabel = "Healthy Control";
    elseif startsWith(lower(subID), 'sub-m')
        groupLabel = "DM1_Patient";
    else 
        groupLabel = "Other";
    end

    % 2B. Load the raw FD, std_vars, and the 6 rigid-body motion parameters
    
    motCols                    = {'trans_x', 'trans_y', 'trans_z', 'rot_x', 'rot_y', 'rot_z'};
    opts                       = detectImportOptions(fPath, 'FileType', 'text', 'Delimiter', '\t', 'TreatAsMissing', {'n/a', 'NA'});
    opts.VariableNamingRule    = 'preserve';
    opts.SelectedVariableNames = [{'framewise_displacement', 'std_dvars'}, motCols];
    tbl                        = readtable(fPath, opts);

    nVols                      = height(tbl); 
    fd_raw                     = tbl.framewise_displacement; fd_raw(isnan(fd_raw)) = 0;
    dv                         = tbl.std_dvars;              dv(isnan(dv))         = 0;

    % Build nVols x 6 matrix in mm (transform radians to mm)

    mot6_mm = tbl{:, motCols};
    mot6_mm(isnan(mot6_mm)) = 0;
    mot6_mm(:, 4:6) = mot6_mm(:, 4:6) * 50; % transform radians to mm using 50mm sphere

    % Sanity check : recompute the raw FD. Must match the fMRIPrep FD
    fd_check = [0; sum(abs(diff(mot6_mm, 1, 1)), 2)];
    if max(abs(fd_check - fd_raw)) > 1e-3
        warning('%s run-%d: raw FD mismatch (max diff = %.4f mm)', ...
            subID, runNum, max(abs(fd_check - fd_raw)));
    end

    %% RUN GRATTON mot_FFT, APPLY LP FILTER AND RECOMPUTE FILTERED_FD

    % 3A. Spectral HF power (> 0.1 Hz) via Gratton's mot_FFT.m (multitaper pmtm)

    [pwr_high, pwr_high_rel, ~, ~, ~, ~, ~] = mot_FFT(mot6_mm, TR, 0);

    % 3B. Apply 0.10Hz Butterworth Low-Pass filter & recompute FD

    if useMirrorPad
        mot6_lp = filtfilt(bLP, aLP, double(mot6_mm));
        fd_lp   = [0; sum(abs(diff(mot6_lp, 1, 1)), 2)];
    else 
          [fd_lp, mot6_lp] = filter_motion(TR, mot6_mm);  % Gratton's exact function
    end

    % Create the censoring mask

    m_raw09 = fd_raw > 0.9;      % Current raw baseline (Siegel 2014)
    m_raw05 = fd_raw > 0.5;      % Raw at 0.5 mm
    m_lp02  = fd_lp  > lpThresh; % LP-filtered FD at 0.2 mm
    m_dv15  = dv     > 1.5;      % Independent BOLD-signal spike marker

    % Check: Percentage of volumes with BOTH Raw FD>0.9 AND std_dvars>1.5 (likely true abrupt jolts)
    % that are still caught by LP > 0.2 mm
    trueSpikeMask = m_raw09 & m_dv15;
    nTrueSpikes   = sum(trueSpikeMask);
    if nTrueSpikes > 0
        pctTrueCaught_LP02 = 100 * mean(m_lp02(trueSpikeMask));
    else
        pctTrueCaught_LP02 = NaN;
    end

    %% BREAKDOWN OF fFD PER CONDITION AND CHECK OF TASK CORRELATION

    evDir   = fullfile(bmOutputRoot, subID, sprintf('run-%d', runNum));
    evMatch = dir(fullfile(evDir, '*_events_merged.tsv'));
    if isempty(evMatch)
        evMatch = dir(fullfile(bidsRoot, subID, '**', 'func', ...
            sprintf('*task-BREATH*run-%d_events.tsv', runNum)));
    end

    condLabel = strings(nVols, 1);  % Always initialize so plotting works even if events are missing
    pctRaw09_REST     = NaN; pctRaw09_PACED = NaN; pctRaw09_LOADED = NaN;
    pctLP02_REST      = NaN; pctLP02_PACED  = NaN; pctLP02_LOADED  = NaN;
    rRaw_REST         = NaN; rRaw_PACED     = NaN; rRaw_LOADED     = NaN;
    rLP_REST          = NaN; rLP_PACED      = NaN; rLP_LOADED      = NaN;
    rMaskRaw09_LOADED = NaN; rMaskLP02_LOADED = NaN;

    hasEvents = ~isempty(evMatch);
    if hasEvents
        evTbl = readtable(fullfile(evMatch(1).folder, evMatch(1).name), ...
            'FileType', 'text', 'Delimiter', '\t');
        ttCol = evTbl.Properties.VariableNames{strcmpi(evTbl.Properties.VariableNames, 'trial_type')};
        t_vol = (0:nVols-1)' * TR;

        for b = 1:height(evTbl)
            cName = upper(strtrim(string(evTbl.(ttCol)(b))));
            if startsWith(cName, "BREAK"), continue; end
            cName = regexprep(cName, '^(IN_|OUT_)', '');
            inBlock = (t_vol >= evTbl.onset(b)) & (t_vol < evTbl.onset(b) + evTbl.duration(b));
            condLabel(inBlock) = cName;
        end

        % REST
        idx = (condLabel == "REST");
        if any(idx)
            pctRaw09_REST = 100 * mean(m_raw09(idx));
            pctLP02_REST  = 100 * mean(m_lp02(idx));
            rRaw_REST     = corr(fd_raw, double(idx));
            rLP_REST      = corr(fd_lp,  double(idx));
        end

        % PACED
        idx = (condLabel == "PACED");
        if any(idx)
            pctRaw09_PACED = 100 * mean(m_raw09(idx));
            pctLP02_PACED  = 100 * mean(m_lp02(idx));
            rRaw_PACED     = corr(fd_raw, double(idx));
            rLP_PACED      = corr(fd_lp,  double(idx));
        end

        % LOADED
        idx = (condLabel == "LOADED");
        if any(idx)
            pctRaw09_LOADED = 100 * mean(m_raw09(idx));
            pctLP02_LOADED  = 100 * mean(m_lp02(idx));
            rRaw_LOADED     = corr(fd_raw, double(idx));
            rLP_LOADED      = corr(fd_lp,  double(idx));

            % Binary spike-mask correlation with LOADED (0 when no spikes exist)
            if any(m_raw09) && ~all(m_raw09)
                rMaskRaw09_LOADED = corr(double(m_raw09), double(idx));
            else
                rMaskRaw09_LOADED = 0;
            end
            if any(m_lp02) && ~all(m_lp02)
                rMaskLP02_LOADED = corr(double(m_lp02), double(idx));
            else
                rMaskLP02_LOADED = 0;
            end
        end
    end

    %% STORE THE HIGH-MOVERS AND PLOT, AND RELATIVE METRICS

        % 5A. Collect per-run comparison row
    row = struct();
    row.SubjectID           = string(subID);
    row.Group               = groupLabel;
    row.Run                 = runNum;
    row.nVols               = nVols;

    % Spectral HF contamination (Gratton mot_FFT)
    row.HF_Pwr_Y            = pwr_high(2);       % Proportion of trans_y power > 0.1 Hz
    row.HF_PwrRel_Y         = pwr_high_rel(2);   % Relative log-power > 0.1 Hz in trans_y
    row.HF_Pwr_Sum          = sum(pwr_high);

    % Summary FD
    row.Mean_FD_Raw         = mean(fd_raw);
    row.Mean_FD_LP          = mean(fd_lp);
    row.Max_FD_Raw          = max(fd_raw);
    row.Max_FD_LP           = max(fd_lp);

    % Overall % flagged
    row.Pct_Raw09           = 100 * mean(m_raw09);
    row.Pct_Raw05           = 100 * mean(m_raw05);
    row.Pct_LP02            = 100 * mean(m_lp02);

    % True-spike capture (Raw FD>0.9 & DVARS>1.5)
    row.n_FD09_and_DV15     = nTrueSpikes;
    row.Pct_TrueSpk_LP02    = pctTrueCaught_LP02;

    % Per-condition % flagged
    row.Has_Events          = hasEvents;
    row.Pct_Raw09_REST      = pctRaw09_REST;
    row.Pct_Raw09_PACED     = pctRaw09_PACED;
    row.Pct_Raw09_LOADED    = pctRaw09_LOADED;
    row.Pct_LP02_REST       = pctLP02_REST;
    row.Pct_LP02_PACED      = pctLP02_PACED;
    row.Pct_LP02_LOADED     = pctLP02_LOADED;

    % FD–Condition correlations (Raw vs. LP) + binary spike-mask correlation with LOADED
    row.rRaw_REST           = rRaw_REST;
    row.rLP_REST            = rLP_REST;
    row.rRaw_PACED          = rRaw_PACED;
    row.rLP_PACED           = rLP_PACED;
    row.rRaw_LOADED         = rRaw_LOADED;
    row.rLP_LOADED          = rLP_LOADED;
    row.rMaskRaw09_LOADED   = rMaskRaw09_LOADED;
    row.rMaskLP02_LOADED    = rMaskLP02_LOADED;
    % < 0 means correlation dropped
    row.Delta_r_LOADED      = rLP_LOADED - rRaw_LOADED;
    row.Delta_r_PACED       = rLP_PACED - rRaw_PACED;
    row.Delta_r_REST        = rLP_REST - rRaw_REST;

    % High-mover flags (> 20% volumes censored)
    row.HighMover_Raw09     = row.Pct_Raw09 > 20;
    row.HighMover_LP02      = row.Pct_LP02  > 20;

    qcRows = [qcRows; row]; %#ok<AGROW>
    fprintf('  [%2d/%2d] %s run-%d (%s): Raw09=%.1f%% -> LP02=%.1f%% | HF_Y=%.2f | rMaskLoad: %+.2f->%+.2f\n', ...
        iFile, numel(conFiles), subID, runNum, groupLabel, ...
        row.Pct_Raw09, row.Pct_LP02, row.HF_Pwr_Y, row.rMaskRaw09_LOADED, row.rMaskLP02_LOADED);

    % 5B. Save Gratton-style diagnostic plots for EVERY subject & run in its own subfolder
    runFigDir = fullfile(qcFigDir, subID, sprintf('run-%d', runNum));
    if ~exist(runFigDir, 'dir'), mkdir(runFigDir); end
    runPrefix = fullfile(runFigDir, sprintf('%s_run-%d', subID, runNum));

    % Plot A: Gratton mot_FFT BEFORE filtering
    mot_FFT(mot6_mm, TR, 1);
    sgtitle(sprintf('%s run-%d (%s) — RAW Motion Spectrum', subID, runNum, groupLabel), 'Interpreter', 'none');
    exportgraphics(gcf, [runPrefix '_FFT_RAW.png'], 'Resolution', 180);
    close(gcf);

    % Plot B: Gratton mot_FFT AFTER LP filtering
    mot_FFT(mot6_lp, TR, 1);
    sgtitle(sprintf('%s run-%d (%s) — LP %.2f Hz Motion Spectrum', subID, runNum, groupLabel, lpCutoff_Hz), 'Interpreter', 'none');
    exportgraphics(gcf, [runPrefix '_FFT_LP.png'], 'Resolution', 180);
    close(gcf);

    % Plot C: 4-Panel grayplot_HFmotion-style confirmation plot (trans_y + FD/fFD + DVARS + tmask)
    figSub = figure('Color', 'w', 'Visible', 'off', 'Position', [50 50 1350 780]);
    t = 1:nVols;
    yMaxFD = min(2.5, max([fd_raw; 1.0]) * 1.1);

    subplot(4, 1, 1); hold on;
    plot(t, mot6_mm(:, 2), 'Color', [0.7 0.7 0.7], 'LineWidth', 1);
    plot(t, mot6_lp(:, 2), 'b', 'LineWidth', 1.4);
    ylabel('trans\_y (mm)');
    legend('Raw trans\_y (AP)', sprintf('LP %.2f Hz trans\\_y', lpCutoff_Hz), 'Location', 'northeast');
    title(sprintf('%s run-%d (%s) | Raw09=%.1f%% -> LP02=%.1f%% | rMaskLoad: %+.2f -> %+.2f', ...
        subID, runNum, groupLabel, row.Pct_Raw09, row.Pct_LP02, ...
        row.rMaskRaw09_LOADED, row.rMaskLP02_LOADED), 'Interpreter', 'none');
    xlim([1 nVols]); grid on;

    subplot(4, 1, 2); hold on;
    area(t, double(condLabel == "LOADED") * yMaxFD, 'FaceColor', [1 0.88 0.88], 'EdgeColor', 'none');
    plot(t, fd_raw, 'r', 'LineWidth', 1);
    plot(t, fd_lp,  'Color', [0.4 0 0.6], 'LineWidth', 1.5);
    yline(0.9,      'r--', 'Raw 0.9');
    yline(lpThresh, '--',  'Color', [0.4 0 0.6], 'Label', sprintf('LP %.2f', lpThresh));
    ylim([0 yMaxFD]); xlim([1 nVols]);
    ylabel('FD (mm)');
    legend('LOADED', 'Raw FD', 'LP fFD', 'Location', 'northeast');
    grid on;

    subplot(4, 1, 3); hold on;
    plot(t, dv, 'k', 'LineWidth', 1);
    yline(1.5, 'r--', 'DVARS 1.5');
    xlim([1 nVols]); ylabel('std DVARS'); grid on;

    subplot(4, 1, 4);
    tmask = [fd_raw' < 0.9; fd_lp' < lpThresh; dv' < 1.5];
    imagesc(tmask); colormap(gray);
    yticks(1:3); yticklabels({'Raw FD<0.9', sprintf('LP fFD<%.2f', lpThresh), 'DVARS<1.5'});
    xlabel('Volume (TR = 1 s)');
    title('tmask comparison (white = kept, black = flagged)');

    exportgraphics(figSub, [runPrefix '_FD_LP_tmask.png'], 'Resolution', 180);
    close(figSub);
end

%% PREPARE THE EXCEL FILE AND STATISTICAL CHECKS

T_runs = struct2table(qcRows);
T_runs = sortrows(T_runs, {'Group', 'SubjectID', 'Run'});

for c = 1:width(T_runs)
    colName = T_runs.Properties.VariableNames{c};
    if isfloat(T_runs{:, c}) && ~ismember(colName, {'Run', 'nVols', 'n_FD09_and_DV15'})
        T_runs{:, c} = round(T_runs{:, c}, 4);
    end
end

isHC  = T_runs.Group == "Healthy Control";
isDM1 = T_runs.Group == "DM1_Patient";

% 6A. High Movers Report
fprintf('\n=== HIGH MOVERS (Raw FD > 0.9 or LP FD > %.2f flagged > 20%% of volumes) ===\n', lpThresh);
hiMask = T_runs.HighMover_Raw09 | T_runs.HighMover_LP02;
if any(hiMask)
    disp(T_runs(hiMask, {'SubjectID', 'Group', 'Run', 'HF_Pwr_Y', ...
        'Mean_FD_Raw', 'Mean_FD_LP', 'Pct_Raw09', 'Pct_LP02', ...
        'Pct_Raw09_LOADED', 'Pct_LP02_LOADED', 'rMaskRaw09_LOADED', 'rMaskLP02_LOADED'}));
else
    fprintf('No runs > 20%% under Raw FD > 0.9 or LP FD > %.2f. Top 10 by Mean_FD_Raw:\n', lpThresh);
    T_top = sortrows(T_runs, 'Mean_FD_Raw', 'descend');
    disp(T_top(1:min(10, height(T_top)), {'SubjectID', 'Group', 'Run', 'HF_Pwr_Y', ...
        'Mean_FD_Raw', 'Mean_FD_LP', 'Pct_Raw09', 'Pct_LP02', ...
        'rMaskRaw09_LOADED', 'rMaskLP02_LOADED'}));
end

% 6C. Check 2: Do DM1 patients have more >0.1 Hz contamination in trans_y than HC? (Gratton check)
if sum(isHC) >= 2 && sum(isDM1) >= 2
    pHF = ranksum(T_runs.HF_Pwr_Y(isHC), T_runs.HF_Pwr_Y(isDM1));
    fprintf('\n=== CHECK 2: HIGH-FREQUENCY (>0.1 Hz) POWER IN trans_y (HC vs. DM1) ===\n');
    fprintf('  HC median = %.3f | DM1 median = %.3f (ranksum p = %.4g)\n', ...
        median(T_runs.HF_Pwr_Y(isHC), 'omitnan'), median(T_runs.HF_Pwr_Y(isDM1), 'omitnan'), pHF);
end

% 6D. Count runs > 20% flagged under each threshold
ruleCols = {'Pct_Raw09', 'Pct_Raw05', 'Pct_LP02'};
fprintf('\n=== RUNS WITH > 20%% VOLUMES FLAGGED (out of %d runs) ===\n', height(T_runs));
for k = 1:numel(ruleCols)
    nOver = sum(T_runs.(ruleCols{k}) > 20);
    fprintf('  %-10s : %2d / %d runs (%.1f%%)\n', ruleCols{k}, nOver, height(T_runs), 100 * nOver / height(T_runs));
end

% 6E. Build Group Summary table (same format as FD_MOTION_QC.m)
summaryVars = { ...
    'HF_Pwr_Y', 'Mean_FD_Raw', 'Mean_FD_LP', ...
    'Pct_Raw09', 'Pct_Raw05', 'Pct_LP02', ...
    'Pct_TrueSpk_LP02', ...
    'Pct_Raw09_REST', 'Pct_Raw09_PACED', 'Pct_Raw09_LOADED', ...
    'Pct_LP02_REST',  'Pct_LP02_PACED',  'Pct_LP02_LOADED', ...
    'rRaw_REST', 'rLP_REST', 'rRaw_PACED', 'rLP_PACED', 'rRaw_LOADED', 'rLP_LOADED', ...
    'rMaskRaw09_LOADED', 'rMaskLP02_LOADED', ...
    'Delta_r_LOADED', 'Delta_r_PACED', 'Delta_r_REST'};

nM = numel(summaryVars);
T_group = table();
T_group.Metric     = string(summaryVars(:));
T_group.HC_Mean    = zeros(nM, 1); T_group.HC_SD      = zeros(nM, 1);
T_group.HC_Median  = zeros(nM, 1); T_group.HC_Max     = zeros(nM, 1);
T_group.DM1_Mean   = zeros(nM, 1); T_group.DM1_SD     = zeros(nM, 1);
T_group.DM1_Median = zeros(nM, 1); T_group.DM1_Max    = zeros(nM, 1);

for k = 1:nM
    v = T_runs.(summaryVars{k});
    T_group.HC_Mean(k)    = round(mean(v(isHC),       'omitnan'), 4);
    T_group.HC_SD(k)      = round(std(v(isHC),     0, 'omitnan'), 4);
    T_group.HC_Median(k)  = round(median(v(isHC),     'omitnan'), 4);
    T_group.HC_Max(k)     = round(max(v(isHC),    [], 'omitnan'), 4);
    T_group.DM1_Mean(k)   = round(mean(v(isDM1),      'omitnan'), 4);
    T_group.DM1_SD(k)     = round(std(v(isDM1),    0, 'omitnan'), 4);
    T_group.DM1_Median(k) = round(median(v(isDM1),    'omitnan'), 4);
    T_group.DM1_Max(k)    = round(max(v(isDM1),   [], 'omitnan'), 4);
end

disp(T_group);

% Export Excel workbooks
if exist(outRunsExcelPath,  'file'), delete(outRunsExcelPath);  end
if exist(outGroupExcelPath, 'file'), delete(outGroupExcelPath); end
writetable(T_runs,  outRunsExcelPath,  'Sheet', 'Per_Run_LP_QC');
writetable(T_group, outGroupExcelPath, 'Sheet', 'Group_Summary');
fprintf('\nSaved Excel files & high-mover plots in:\n  %s\n', outputRoot);