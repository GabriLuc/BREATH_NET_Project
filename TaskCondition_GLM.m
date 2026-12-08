%% CREATE SPM MULTIPLE CONDITIONS (.mat) FILES FOR 1ST-LEVEL GLM
%  Converts *_events_merged.tsv into SPM-compatible Multiple Conditions
%  files containing cell arrays: names, onsets, durations.
%  Fixed condition order across all runs: 1 = REST, 2 = PACED, 3 = LOADED.

clear; clc;

%% STEP 1: CONFIGURATION
subID = 'sub-h017';
sesID = 'ses-mri01';
runs  = [1, 2];

bmSubDir   = fullfile('P:\3024015.01\derivatives\BM_output', subID);
glmOutRoot = 'P:\3024015.01\derivatives\first_level_analysis_test_subh017';

% Fixed condition order across all sessions (makes SPM contrasts consistent)
names = {'REST', 'PACED', 'LOADED'};

%% STEP 2: BUILD & SAVE SPM CONDITIONS .mat FOR EACH RUN
for rIdx = 1:numel(runs)
    runNum = runs(rIdx);
    runTag = sprintf('run-%d', runNum);

    evFile = fullfile(bmSubDir, runTag, ...
        sprintf('%s_%s_task-BREATH_%s_events_merged.tsv', subID, sesID, runTag));
    assert(exist(evFile, 'file') == 2, 'Events file not found: %s', evFile);

    T = readtable(evFile, 'FileType', 'text', 'Delimiter', '\t');

    onsets    = cell(1, numel(names));
    durations = cell(1, numel(names));

    fprintf('\n=== %s %s (%s) ===\n', subID, runTag, evFile);
    for c = 1:numel(names)
        idx = strcmpi(strtrim(string(T.trial_type)), names{c});
        assert(any(idx), 'Condition "%s" not found in %s!', names{c}, evFile);

        onsets{c}    = double(T.onset(idx))';
        durations{c} = double(T.duration(idx))';

        assert(~any(isnan(onsets{c})) && ~any(isnan(durations{c})), ...
            'NaN detected in onsets/durations for %s %s!', runTag, names{c});

        fprintf('  %d) %-7s : %d blocks | onsets = [%s] s | mean dur = %.2f s\n', ...
            c, names{c}, numel(onsets{c}), ...
            strjoin(arrayfun(@(x) sprintf('%.1f', x), onsets{c}, 'UniformOutput', false), ', '), ...
            mean(durations{c}));
    end

    outDir  = fullfile(glmOutRoot, runTag);
    if ~exist(outDir, 'dir'), mkdir(outDir); end
    outFile = fullfile(outDir, sprintf('%s_%s_conditions_SPM.mat', subID, runTag));

    save(outFile, 'names', 'onsets', 'durations');
    fprintf('  --> Saved: %s\n', outFile);
end
