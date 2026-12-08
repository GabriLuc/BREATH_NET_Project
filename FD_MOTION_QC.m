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

% Name of the excel output file
outExcelPath = fullfile(bmOutputRoot, 'Motion_FD_DVARS_QC.xlsx');

TR = 1.0; % Repetition Time in seconds

% 1B. Find all the task-BREATH confounds fule across all subjects and run

conFiles = dir(fullfile(fmriprepRoot, 'sub-*', '**', 'func', '*task-BREATH*_desc-confounds_timeseries.tsv'));
assert(~isempty(conFiles), 'No task-BREATH confounds TSV file found under %s', fmriprepRoot);
fprintf('Found %d task-BREATH confounds files. \n', numel(conFiles));

qcRows = []; % WIll collect one struct per subject-run

%% STEP 2 : CREATE THE LOOP FOR EVERY RUN ON EACH SUBJECT

for iFile = 1:numel(conFiles)
    fName = conFiles(iFile).name;
    fPath = fullfile(conFiles(iFile).folder, fName);

    %2A. Extract Subject ID, Group and Run number from BIDS filename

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

    % 2B. Load only the columns we need 

    opts = detectImportOptions(fPath, 'FileType', 'text', 'Delimiter', '\t', 'TreatAsMissing', {'n/a', 'NA'});
    opts.VariableNamingRule = 'preserve';
    allCols = opts.VariableNames;
    moCols  = allCols(startsWith(allCols, 'motion_outlier'));
    opts.SelectedVariableNames = [{'framewise_displacement', 'std_dvars'}, moCols];
    tbl = readtable(fPath, opts);

    nVols = height(tbl);
    fd    = tbl.framewise_displacement; fd(isnan(fd)) = 0;
    dv    = tbl.std_dvars;              dv(isnan(dv)) = 0;

    % Check fMRIPrep's precomputed motion_outlier* mask (if present)
    if ~isempty(moCols)
        moMask = sum(tbl{:, moCols}, 2) > 0;
    else
        moMask = false(nVols, 1);
    end

    %% STEP 3: COMPUTE RUN-LEVEL FD AND DVARS METRICS

    % 3A. Boolean masks for each candidate rule
    m_fd05  = fd > 0.5;         % FD of 0.5mm
    m_fd09  = fd > 0.9;         % FD of 0.9mm --> threshold chosen in fmriprep from Siegel et al., 2014 
    m_dv15  = dv > 1.5;         % DVARS of 1.5mm


    m_outlier_or_Comb09    = m_fd09 | m_dv15;  % Motion outliers when FD > 0.9 or DVARS > 1.5
    m_outlier_and_Comb09   = m_fd09 & m_dv15;  % Motion outliers when FD > 0.9 and DVARS > 1.5
    m_outlier_or_Comb05    = m_fd05 | m_dv15;  % Motion outliers when FD > 0.5 or DVARS > 1.5
    m_outlier_and_Comb05   = m_fd05 & m_dv15;  % Motion outliers when FD > 0.5 and DVARS > 1.5

    %% STEP 4: PER-CONDITION BREAKDOWN (REST / PACED / LOADED) & STORE ROW

    evDir = fullfile(bmOutputRoot, subID, sprintf('run-%d', runNum));
    evMatch = dir(fullfile(evDir, '*_events_merged.tsv'));

    if isempty(evMatch)
        evMatch = dir(fullfile(bidsRoot, subID, '**', 'func', sprintf('*task-BREATH*run-%d_events.tsv', runNum)));
    end

    pctFD09_REST = NaN; pctFD09_PACED = NaN; pctFD09_LOADED = NaN;
    pctOR09_REST = NaN; pctOR09_PACED = NaN; pctOR09_LOADED = NaN;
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
            pctFD09_REST = 100 * mean(m_fd09(condLabel == "REST"));
            pctOR09_REST = 100 * mean(m_outlier_or_Comb09(condLabel == "REST"));
            rFD_REST     = corr(fd, double(condLabel == "REST"));
        end
        if any(condLabel == "PACED")
            pctFD09_PACED = 100 * mean(m_fd09(condLabel == "PACED"));
            pctOR09_PACED = 100 * mean(m_outlier_or_Comb09(condLabel == "PACED"));
            rFD_PACED     = corr(fd, double(condLabel == "PACED"));
        end
        if any(condLabel == "LOADED")
            pctFD09_LOADED = 100 * mean(m_fd09(condLabel == "LOADED"));
            pctOR09_LOADED = 100 * mean(m_outlier_or_Comb09(condLabel == "LOADED"));
            rFD_LOADED     = corr(fd, (double(condLabel == "LOADED")));
        end
    end

    % 4B. Collect one row for this subject-run
    row = struct();
    row.SubjectID          = string(subID);
    row.Group              = groupLabel;
    row.Run                = runNum;
    row.nVols              = nVols;

    % Descriptive statistic
    row.Mean_FD_mm         = mean(fd);
    row.Max_FD_mm          = max(fd);
    row.Std_FD_mm          = std(fd);
    row.mean_DVARS         = mean(dv);
    row.Max_DVARS          = max(dv);
    row.Std_DVARS          = std(dv);

    % Candidate rules the masks created previously
    row.Pct_FD05           = 100 * mean(m_fd05);
    row.Pct_FD09           = 100 * mean(m_fd09);
    row.Pct_Comb09         = 100 * mean(m_outlier_or_Comb09);
    row.Pct_Comb05         = 100 * mean(m_outlier_or_Comb05);

    % Per-condition % flagged
    row.Has_Events         = hasEvents;
    row.Pct_FD09_REST      = pctFD09_REST;
    row.Pct_FD09_PACED     = pctFD09_PACED;
    row.Pct_FD09_LOADED    = pctFD09_LOADED;
    row.Pct_Comb09_REST    = pctOR09_REST;
    row.Pct_Comb09_PACED   = pctOR09_PACED;
    row.Pct_Comb09_LOADED  = pctOR09_LOADED;
    row.rFD_REST           = rFD_REST;
    row.rFD_PACED          = rFD_PACED;
    row.rFD_LOADED         = rFD_LOADED;

    % Quick Excel flags
    row.Flag_FD09_gt20pct  = row.Pct_FD09 > 20;

    qcRows = [qcRows; row]; %#ok<AGROW>
    fprintf('  [%2d/%2d] %s run-%d (%s): FD09=%.1f%% | Comb09=%.1f%% | REST=%.1f%% | PACED=%.1f%% | LOADED=%.1f%%\n', ...
        iFile, numel(conFiles), subID, runNum, groupLabel, ...
        row.Pct_FD09, row.Pct_Comb09, row.Pct_FD09_REST, row.Pct_FD09_PACED, row.Pct_FD09_LOADED);
end

%% STEP 5: BUILD THE MASTER TABLE & CLEAN VERTICAL GROUP SUMMARY

T_runs = struct2table(qcRows);
T_runs = sortrows(T_runs, {'Group', 'SubjectID', 'Run'});

% Round all decimal columns in Per_Run_QC to 2 decimal places (keep Run & nVols as integers)
for c = 1:width(T_runs)
    colName = T_runs.Properties.VariableNames{c};
    if isfloat(T_runs{:, c}) && ~ismember(colName, {'Run', 'nVols'})
        T_runs{:, c} = round(T_runs{:, c}, 4);
    end
end

% Metrics to include in Group_Summary (only per-run averages & % flagged;
% within-run Max/Std stay on Per_Run_QC)
summaryVars = { ...
    'Mean_FD_mm', 'mean_DVARS', ...
    'Pct_FD05', 'Pct_FD09', 'Pct_Comb05', 'Pct_Comb09', ...
    'Pct_FD09_REST', 'Pct_FD09_PACED', 'Pct_FD09_LOADED', ...
    'Pct_Comb09_REST', 'Pct_Comb09_PACED', 'Pct_Comb09_LOADED' ...
    'rFD_REST', 'rFD_PACED', 'rFD_LOADED' };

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

% Count of how many runs exceed 20% flagged under each candidate rule
ruleCols = {'Pct_FD05', 'Pct_FD09', 'Pct_Comb05', 'Pct_Comb09'};
fprintf('\n=== NUMBER OF RUNS WITH > 20%% VOLUMES FLAGGED (out of %d runs) ===\n', height(T_runs));
for k = 1:numel(ruleCols)
    nOver = sum(T_runs.(ruleCols{k}) > 20);
    fprintf('  %-12s : %2d / %d runs (%.1f%%)\n', ...
        ruleCols{k}, nOver, height(T_runs), 100 * nOver / height(T_runs));
end

%% STEP 6: EXPORT EXCEL WORKBOOK & DIAGNOSTIC FIGURE

% Create the excel file to use for QC report
if exist(outExcelPath, 'file'), delete(outExcelPath); end
writetable(T_runs,  outExcelPath, 'Sheet', 'Per_Run_QC');
writetable(T_group, outExcelPath, 'Sheet', 'Group_Summary');
fprintf('\nSaved cohort motion QC Excel to:\n  %s\n', outExcelPath);

% Visual overview to compare all rules & condition bias
figQC = figure('Color', 'w', 'Position', [60 80 1450 540]);

% Panel 1: Candidate censoring rules across all runs
subplot(1, 2, 1);
rulesMat = [T_runs.Pct_FD05, T_runs.Pct_FD09, T_runs.Pct_Comb05, T_runs.Pct_Comb09];
boxplot(rulesMat, 'Labels', {'FD>0.5', 'FD>0.9', 'Comb05 (OR)', 'Comb09 (OR)'});
yline(20, 'r--', '20% guideline', 'LineWidth', 1.2);
ylabel('% of volumes flagged');
title(sprintf('Cohort censoring rate by rule (N = %d runs)', height(T_runs)));
grid on;

% Panel 2: Condition asymmetry (REST vs PACED vs LOADED) for FD>0.9 vs Comb09
subplot(1, 2, 2);
condMat = [ ...
    T_runs.Pct_FD09_REST,   T_runs.Pct_FD09_PACED,   T_runs.Pct_FD09_LOADED, ...
    T_runs.Pct_Comb09_REST, T_runs.Pct_Comb09_PACED, T_runs.Pct_Comb09_LOADED];
boxplot(condMat, 'Labels', {'FD09:REST', 'FD09:PACED', 'FD09:LOAD', 'Comb09:REST', 'Comb09:PACED', 'Comb09:LOAD'});
yline(20, 'r--', '20% guideline', 'LineWidth', 1.2);
ylabel('% of condition volumes flagged');
title('Condition asymmetry: FD>0.9 only vs Comb09 (FD>0.9 | DVARS>1.5)');
grid on;

% Save figure next to the Excel file
figPath = fullfile(bmOutputRoot, 'Motion_FD_DVARS_QC_Overview.png');
exportgraphics(figQC, figPath, 'Resolution', 300);
fprintf('Saved QC overview figure to:\n  %s\n', figPath);