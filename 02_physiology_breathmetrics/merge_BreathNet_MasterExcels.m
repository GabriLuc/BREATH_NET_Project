%% ========================================================================
%  MERGE ALL PER-RUN BREATHNET OUTPUTS INTO MASTER EXCEL WORKBOOKS
%  ========================================================================
%  Run after a parallel HPC Slurm array OR after adding/re-running a single
%  subject. Scans every sub-*/run-* folder under BM_output and rebuilds all
%  three Master Excel files cleanly in sorted order (zero duplicates):
%
%    1. Master_Statistics_Subject_Run_Condition.xlsx  (Subject_Run_Condition)
%    2. Master_BreathNet_QC.xlsx                      (QC_Flags)
%    3. Master_Siemens_Cardiac_QC.xlsx                (Siemens_Cardiac_QC)
%  ========================================================================

clear; clc;

if ispc
    derivativesDir = 'P:\3024015.01\derivatives\BM_output';
else
    derivativesDir = '/project/3024015.01/derivatives/BM_output';
end

assert(exist(derivativesDir, 'dir') == 7, 'derivativesDir not found: %s', derivativesDir);
fprintf('========================================================================\n');
fprintf('MERGING BREATHNET MASTER EXCELS FROM:\n  %s\n', derivativesDir);
fprintf('========================================================================\n');

condOrder = {'REST', 'PACED', 'LOADED'};

%% 1. MASTER STATISTICS (Subject x Run x Condition)
condFiles = dir(fullfile(derivativesDir, 'sub-*', '**', '*_Condition_Summary.csv'));
fprintf('\n[1/3] Found %d per-run *_Condition_Summary.csv file(s).\n', numel(condFiles));

if ~isempty(condFiles)
    T_cond = stackCsvFiles(condFiles, {'SubjectID', 'Group', 'RunID', 'Condition'});
    T_cond.Condition = categorical(T_cond.Condition);
    presentCats = categories(T_cond.Condition);
    orderedCats = [condOrder(ismember(condOrder, presentCats)), setdiff(presentCats', condOrder, 'stable')];
    T_cond.Condition = reordercats(T_cond.Condition, orderedCats);
    T_cond = sortrows(T_cond, {'SubjectID', 'Run', 'Condition'});

    outStats = fullfile(derivativesDir, 'Master_Statistics_Subject_Run_Condition.xlsx');
    if exist(outStats, 'file'), delete(outStats); end
    writetable(T_cond, outStats, 'Sheet', 'Subject_Run_Condition');
    fprintf('  --> Saved %d rows (%d unique subjects) to:\n      %s\n', ...
        height(T_cond), numel(unique(T_cond.SubjectID)), outStats);
else
    warning('No *_Condition_Summary.csv files found to merge.');
end

%% 2. MASTER BREATHNET QC (Combined Part 1 Lag/Trigger + Part 2 BreathMetrics)
bmQcFiles = dir(fullfile(derivativesDir, 'sub-*', '**', '*_BreathNet_QC.csv'));
fprintf('\n[2/3] Found %d per-run *_BreathNet_QC.csv file(s).\n', numel(bmQcFiles));

if ~isempty(bmQcFiles)
    T_bmQC = stackCsvFiles(bmQcFiles, {'SubjectID', 'Group', 'RunID', 'Morphology_Rule'});
    T_bmQC = sortrows(T_bmQC, {'SubjectID', 'Run'});

    outBmQC = fullfile(derivativesDir, 'Master_BreathNet_QC.xlsx');
    if exist(outBmQC, 'file'), delete(outBmQC); end
    writetable(T_bmQC, outBmQC, 'Sheet', 'QC_Flags');
    nFlag = sum(logical(T_bmQC.NEEDS_MANUAL_CHECK));
    fprintf('  --> Saved %d runs (%d flagged NEEDS_MANUAL_CHECK) to:\n      %s\n', ...
        height(T_bmQC), nFlag, outBmQC);
else
    warning('No *_BreathNet_QC.csv files found to merge.');
end

%% 3. MASTER SIEMENS CARDIAC QC
cardQcFiles = dir(fullfile(derivativesDir, 'sub-*', '**', '*_Siemens_Cardiac_QC.csv'));
fprintf('\n[3/3] Found %d per-run *_Siemens_Cardiac_QC.csv file(s).\n', numel(cardQcFiles));

if ~isempty(cardQcFiles)
    T_cardQC = stackCsvFiles(cardQcFiles, {'SubjectID', 'Group', 'RunID', 'Cardiac_Column'});
    T_cardQC = sortrows(T_cardQC, {'SubjectID', 'Run'});

    outCardQC = fullfile(derivativesDir, 'Master_Siemens_Cardiac_QC.xlsx');
    if exist(outCardQC, 'file'), delete(outCardQC); end
    writetable(T_cardQC, outCardQC, 'Sheet', 'Siemens_Cardiac_QC');
    nFlagC = sum(logical(T_cardQC.NEEDS_MANUAL_CHECK));
    fprintf('  --> Saved %d runs (%d flagged NEEDS_MANUAL_CHECK) to:\n      %s\n', ...
        height(T_cardQC), nFlagC, outCardQC);
else
    warning('No *_Siemens_Cardiac_QC.csv files found to merge.');
end

fprintf('\n========================================================================\n');
fprintf('MERGE COMPLETE!\n');
fprintf('========================================================================\n');

%% ========================================================================
%  LOCAL HELPER FUNCTION
%  ========================================================================
function T_all = stackCsvFiles(fileList, stringCols)
%STACKCSVFILES Safely read and vertically concatenate per-run CSVs with consistent text types.
    tables = cell(numel(fileList), 1);
    for k = 1:numel(fileList)
        fPath = fullfile(fileList(k).folder, fileList(k).name);
        opts  = detectImportOptions(fPath, 'TextType', 'string');
        opts.VariableNamingRule = 'preserve';
        for s = 1:numel(stringCols)
            if any(strcmp(opts.VariableNames, stringCols{s}))
                opts = setvartype(opts, stringCols{s}, 'string');
            end
        end
        tables{k} = readtable(fPath, opts);
    end
    T_all = vertcat(tables{:});
end
