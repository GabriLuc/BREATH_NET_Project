%% MOTION ARTIFACTS & FRAMEWISE DISPLACEMENT QUALITY CONTROL

%% STEP1: CONFIGURATION & DISCOVER ALL BREATH CONFOUNDS FILES

clear; close all; clc;

% 1A. Specify folder paths

% Path of the fMRIPrep folder
fmriprepRoot = 'P:\3024015.01\derivatives\fmriprep_fmap';

% Path to BIDS folder
bidsRoot = 'P:\3024015.01\bids_field_maps2';

% Path of output folders
bmOutputRoot = 'P:\3024015.01\derivatives\BM_output';

% Output Excel file paths (Group Summary saved separately so it is easy to skip/remove)
outRunsExcelPath   = fullfile(bmOutputRoot, 'Motion_FD_QC_PerRun.xlsx');
outGroupExcelPath  = fullfile(bmOutputRoot, 'Motion_FD_QC_GroupSummary.xlsx');
exportGroupSummary = true; % Set false to skip exporting the separate Group Summary Excel

TR = 1.0; % Repetition Time in seconds

% 1B. Find all the task-BREATH confounds files across all subjects and runs

conFiles = dir(fullfile(fmriprepRoot, 'sub-*', '**', 'func', '*task-BREATH*_desc-confounds_timeseries.tsv'));
assert(~isempty(conFiles), 'No task-BREATH confounds TSV file found under %s', fmriprepRoot);
fprintf('Found %d task-BREATH confounds files. \n', numel(conFiles));

qcRows = []; % Will collect one struct per subject-run

%% STEP 2 : CREATE THE LOOP FOR EVERY RUN ON EACH SUBJECT

for iFile = 1:numel(conFiles)
    fName = conFiles(iFile).name;
    fPath = fullfile(conFiles(iFile).folder, fName);

    % 2A. Extract Subject ID, Group and Run number from BIDS filename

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

    % 2B. Load ONLY framewise_displacement (fast across all runs)

    opts = detectImportOptions(fPath, 'FileType', 'text', 'Delimiter', '\t', 'TreatAsMissing', {'n/a', 'NA'});
    opts.VariableNamingRule = 'preserve';
    opts.SelectedVariableNames = {'framewise_displacement'};
    tbl = readtable(fPath, opts);

    nVols = height(tbl);
    fd    = tbl.framewise_displacement;
    fd(isnan(fd)) = 0;

    %% STEP 3: COMPUTE RUN-LEVEL FD METRICS

    % 3A. Boolean masks for candidate FD thresholds
    m_fd05 = fd > 0.5;   % Per-volume FD > 0.5 mm (fMRIPrep default / benchmark for filtered FD)
    m_fd09 = fd > 0.9;   % Per-volume FD > 0.9 mm (Siegel et al., 2014 task-fMRI threshold)

    %% STEP 4: PER-CONDITION BREAKDOWN (REST / PACED / LOADED) & STORE ROW

    evDir   = fullfile(bmOutputRoot, subID, sprintf('run-%d', runNum));
    evMatch = dir(fullfile(evDir, '*_events_merged.tsv'));

    if isempty(evMatch)
        evMatch = dir(fullfile(bidsRoot, subID, '**', 'func', sprintf('*task-BREATH*run-%d_events.tsv', runNum)));
    end

    pctFD05_REST = NaN; pctFD05_PACED = NaN; pctFD05_LOADED = NaN;
    pctFD09_REST = NaN; pctFD09_PACED = NaN; pctFD09_LOADED = NaN;
    rFD_REST     = NaN; rFD_PACED     = NaN; rFD_LOADED     = NaN;
    hasEvents    = ~isempty(evMatch);

    if hasEvents
        evTbl = readtable(fullfile(evMatch(1).folder, evMatch(1).name), ...
            'FileType', 'text', 'Delimiter', '\t');
        ttCol = evTbl.Properties.VariableNames{strcmpi(evTbl.Properties.VariableNames, 'trial_type')};
        t_vol = (0:nVols-1)' * TR;
        condLabel = strings(nVols, 1);

        for b = 1:height(evTbl)
            cName = upper(strtrim(string(evTbl.(ttCol)(b))));
            if startsWith(cName, "BREAK"), continue; end
            cName = regexprep(cName, '^(IN_|OUT_)', '');
            inBlock = (t_vol >= evTbl.onset(b)) & (t_vol < evTbl.onset(b) + evTbl.duration(b));
            condLabel(inBlock) = cName;
        end

        if any(condLabel == "REST")
            pctFD05_REST = 100 * mean(m_fd05(condLabel == "REST"));
            pctFD09_REST = 100 * mean(m_fd09(condLabel == "REST"));
            rFD_REST     = corr(fd, double(condLabel == "REST"));
        end
        if any(condLabel == "PACED")
            pctFD05_PACED = 100 * mean(m_fd05(condLabel == "PACED"));
            pctFD09_PACED = 100 * mean(m_fd09(condLabel == "PACED"));
            rFD_PACED     = corr(fd, double(condLabel == "PACED"));
        end
        if any(condLabel == "LOADED")
            pctFD05_LOADED = 100 * mean(m_fd05(condLabel == "LOADED"));
            pctFD09_LOADED = 100 * mean(m_fd09(condLabel == "LOADED"));
            rFD_LOADED     = corr(fd, double(condLabel == "LOADED"));
        end
    end

    % 4B. Collect one clean FD-only row for this subject-run
    row = struct();
    row.SubjectID         = string(subID);
    row.Group             = groupLabel;
    row.Run               = runNum;
    row.nVols             = nVols;

    % Descriptive FD statistics
    row.Mean_FD_mm        = mean(fd);
    row.Max_FD_mm         = max(fd);
    row.Std_FD_mm         = std(fd);

    % Overall % volumes flagged
    row.Pct_FD05          = 100 * mean(m_fd05);
    row.Pct_FD09          = 100 * mean(m_fd09);

    % Per-condition % flagged & FD-task correlation (kept for future filtered-FD comparison)
    row.Has_Events        = hasEvents;
    row.Pct_FD05_REST     = pctFD05_REST;
    row.Pct_FD05_PACED    = pctFD05_PACED;
    row.Pct_FD05_LOADED   = pctFD05_LOADED;
    row.Pct_FD09_REST     = pctFD09_REST;
    row.Pct_FD09_PACED    = pctFD09_PACED;
    row.Pct_FD09_LOADED   = pctFD09_LOADED;
    row.rFD_REST          = rFD_REST;
    row.rFD_PACED         = rFD_PACED;
    row.rFD_LOADED        = rFD_LOADED;

    % Quick Excel flags (> 20% flagged)
    row.Flag_FD05_gt20pct = row.Pct_FD05 > 20;
    row.Flag_FD09_gt20pct = row.Pct_FD09 > 20;

    qcRows = [qcRows; row]; %#ok<AGROW>
    fprintf('  [%2d/%2d] %s run-%d (%s): FD05=%.1f%% | FD09=%.1f%% | FD09(R/P/L)=%.1f/%.1f/%.1f%% | rLoad=%+.2f\n', ...
        iFile, numel(conFiles), subID, runNum, groupLabel, ...
        row.Pct_FD05, row.Pct_FD09, row.Pct_FD09_REST, row.Pct_FD09_PACED, row.Pct_FD09_LOADED, row.rFD_LOADED);
end

%% STEP 5: BUILD THE MASTER TABLE & CLEAN VERTICAL GROUP SUMMARY

T_runs = struct2table(qcRows);
T_runs = sortrows(T_runs, {'Group', 'SubjectID', 'Run'});

% Round all decimal columns in Per_Run_QC to 4 decimal places (keep Run & nVols as integers)
for c = 1:width(T_runs)
    colName = T_runs.Properties.VariableNames{c};
    if isfloat(T_runs{:, c}) && ~ismember(colName, {'Run', 'nVols'})
        T_runs{:, c} = round(T_runs{:, c}, 4);
    end
end

% Metrics to include in Group_Summary (only per-run averages, % flagged, and correlations)
summaryVars = { ...
    'Mean_FD_mm', ...
    'Pct_FD05', 'Pct_FD09', ...
    'Pct_FD05_REST', 'Pct_FD05_PACED', 'Pct_FD05_LOADED', ...
    'Pct_FD09_REST', 'Pct_FD09_PACED', 'Pct_FD09_LOADED', ...
    'rFD_REST', 'rFD_PACED', 'rFD_LOADED'};

isHC  = T_runs.Group == "Healthy Control";
isDM1 = T_runs.Group == "DM1_Patient";

nM = numel(summaryVars);
T_group = table();
T_group.Metric     = string(summaryVars(:));
T_group.HC_Mean    = zeros(nM, 1);
T_group.HC_SD      = zeros(nM, 1);
T_group.HC_Median  = zeros(nM, 1);
T_group.HC_Max     = zeros(nM, 1);
T_group.DM1_Mean   = zeros(nM, 1);
T_group.DM1_SD     = zeros(nM, 1);
T_group.DM1_Median = zeros(nM, 1);
T_group.DM1_Max    = zeros(nM, 1);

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

fprintf('\n=== GROUP SUMMARY (HC: n = %d runs | DM1: n = %d runs) ===\n', sum(isHC), sum(isDM1));
disp(T_group);

% Count of how many runs exceed 20% flagged under each FD threshold
ruleCols = {'Pct_FD05', 'Pct_FD09'};
fprintf('\n=== NUMBER OF RUNS WITH > 20%% VOLUMES FLAGGED (out of %d runs) ===\n', height(T_runs));
for k = 1:numel(ruleCols)
    nOver = sum(T_runs.(ruleCols{k}) > 20);
    fprintf('  %-12s : %2d / %d runs (%.1f%%)\n', ...
        ruleCols{k}, nOver, height(T_runs), 100 * nOver / height(T_runs));
end

%% STEP 6: EXPORT EXCEL WORKBOOKS & DIAGNOSTIC FIGURE

% Save main Per-Run FD QC Excel (single clean sheet)
if exist(outRunsExcelPath, 'file'), delete(outRunsExcelPath); end
writetable(T_runs, outRunsExcelPath, 'Sheet', 'Per_Run_QC');
fprintf('\nSaved Per-Run FD QC Excel to:\n  %s\n', outRunsExcelPath);

% Save Group Summary into a separate Excel file (optional)
if exportGroupSummary
    if exist(outGroupExcelPath, 'file'), delete(outGroupExcelPath); end
    writetable(T_group, outGroupExcelPath, 'Sheet', 'Group_Summary');
    fprintf('Saved Group Summary Excel to:\n  %s\n', outGroupExcelPath);
end

% Visual overview comparing FD > 0.5 mm vs FD > 0.9 mm (overall & by condition)
figQC = figure('Color', 'w', 'Position', [60 80 1450 540]);

% Panel 1: Overall % flagged across all runs (FD > 0.5 vs FD > 0.9)
subplot(1, 2, 1);
rulesMat = [T_runs.Pct_FD05, T_runs.Pct_FD09];
boxplot(rulesMat, 'Labels', {'FD > 0.5 mm', 'FD > 0.9 mm'});
yline(20, 'r--', '20% guideline', 'LineWidth', 1.2);
ylabel('% of volumes flagged');
title(sprintf('Cohort censoring rate: FD > 0.5 vs FD > 0.9 (N = %d runs)', height(T_runs)));
grid on;

% Panel 2: Per-condition asymmetry (REST vs PACED vs LOADED) for FD > 0.5 vs FD > 0.9
subplot(1, 2, 2);
condMat = [ ...
    T_runs.Pct_FD05_REST, T_runs.Pct_FD05_PACED, T_runs.Pct_FD05_LOADED, ...
    T_runs.Pct_FD09_REST, T_runs.Pct_FD09_PACED, T_runs.Pct_FD09_LOADED];
boxplot(condMat, 'Labels', {'FD05:REST', 'FD05:PACED', 'FD05:LOAD', 'FD09:REST', 'FD09:PACED', 'FD09:LOAD'});
yline(20, 'r--', '20% guideline', 'LineWidth', 1.2);
ylabel('% of condition volumes flagged');
title('Condition asymmetry: FD > 0.5 mm vs FD > 0.9 mm');
grid on;

% Save figure next to the Excel files
figPath = fullfile(bmOutputRoot, 'Motion_FD_QC_Overview.png');
exportgraphics(figQC, figPath, 'Resolution', 300);
fprintf('Saved QC overview figure to:\n  %s\n', figPath);