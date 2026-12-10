%% SCRIPT TO BUILD SPM DENOINSING MATRIX FOR 1ST-LEVEL GLM
% Test on sub-h017 (run-1 and run-2)

%% STEP1: CONFIGURATION & SETTING
clear; close all; clc;

subID = 'sub-h017';
sesID = 'ses-mri01';
runs  = [1,2];
TR    = 1.0;

% --- Prepare input/output folder ---

if ispc
    projectRoot = 'P:\3024015.01';
else
    projectRoot = '/project/3024015.01';
end
fmriprepFuncDir = fullfile(projectRoot, 'derivatives', 'fmriprep_fmap', subID, sesID, 'func');
physioDir       = fullfile(projectRoot, 'derivatives', 'PhysIOBIDS');
bmSubDir        = fullfile(projectRoot, 'derivatives', 'BM_output', subID);
glmOutRoot      = fullfile(projectRoot, 'derivatives', 'first_level_analysis_test_subh017');

% --- Denosing Model Setting ---

nACompCor = 6;          % Frist 6 combined mask (a_comp_cor00..05)
includeCosines = false; % False = let SPM applu the high-pass filter 

% FD comparison switcher:
%   'fd_raw'  -> GLM 1: spike regressors from raw fMRIPrep FD > fdThresh (0.9 mm)
%   'fd_filt' -> GLM 2: spike regressors from 0.15-0.42 Hz notch-filtered FD > fdThresh (0.5 mm)
%   'none'    -> No scrubbing spikes (Friston-24 + aCompCor + PhysIO + PETCO2 only)

censorMode = 'fd_raw';
fdThresh   = 0.9;         % Use 0.9 for 'fd_raw'; switch to 0.5 (or test 0.9) for 'fd_filt'
notchBand  = [0.15 0.42]; % Only used when censorMode == 'fd_filt'

%% STEP 2: LOOP OVER RUNS & EXTRACT fMRIPREP REGRESSORS

for rIdx = 1:numel(runs)
    runNum = runs(rIdx);
    runTag = sprintf('run-%d', runNum);
    fprintf('\n================================================================\n');
    fprintf('BUILDING SPM R MATRIX: %s %s  [mode: %s, FD > %.2f mm]\n', ...
        subID, runTag, censorMode, fdThresh);
    fprintf('================================================================\n');

    % Locate files for this run
    confMatch = dir(fullfile(fmriprepFuncDir, ...
        sprintf('%s_%s_task-BREATH_*_%s_desc-confounds_timeseries.tsv', subID, sesID, runTag)));
    assert(numel(confMatch) == 1, 'Expected 1 confounds TSV for %s, found %d.', runTag, numel(confMatch));
    confFile      = fullfile(confMatch(1).folder, confMatch(1).name);
    physioTxtFile = fullfile(physioDir, sprintf('multiple_regressors_%s.txt', runTag));
    physioMatFile = fullfile(physioDir, sprintf('output_physio_%s.mat', runTag));
    petco2MatFile = fullfile(bmSubDir, runTag, sprintf('%s_%s_PETCO2_regressor_SPM.mat', subID, runTag));
    eventFile     = fullfile(bmSubDir, runTag, sprintf('%s_%s_task-BREATH_%s_events_merged.tsv', subID, sesID, runTag));

    % Load fMRIPrep confounds TSV ('n/a' -> NaN)
    opts = detectImportOptions(confFile, 'FileType', 'text', 'Delimiter', '\t', ...
        'TreatAsMissing', {'n/a', 'NA'});
    opts.VariableNamingRule = 'preserve';
    confTbl  = readtable(confFile, opts);
    nVols    = height(confTbl);
    allNames = confTbl.Properties.VariableNames;

    % --- 2A. Friston-24 Head Motion Parameters (ALWAYS unfiltered) ---
    baseMot  = {'trans_x', 'trans_y', 'trans_z', 'rot_x', 'rot_y', 'rot_z'};
    suffixes = {'', '_derivative1', '_power2', '_derivative1_power2'};
    motionNames = {};
    for i = 1:numel(baseMot)
        for s = 1:numel(suffixes)
            motionNames{end+1} = [baseMot{i}, suffixes{s}]; %#ok<SAGROW>
        end
    end
    R_motion = confTbl{:, motionNames};
    nNanMot  = sum(isnan(R_motion(:)));
    R_motion(isnan(R_motion)) = 0;   % Replace Row-1 derivative NaNs with 0
    fprintf('  [1/5] Friston-24 motion : %2d cols (replaced %d Row-1 NaNs -> 0)\n', size(R_motion, 2), nNanMot);

    % --- 2B. FD Spike Regressors (Raw vs. Filtered A/B switch) ---
    switch lower(censorMode)
        case 'fd_raw'
            fd_use = confTbl.framewise_displacement;
            fd_use(isnan(fd_use)) = 0;
        case 'fd_filt'
            mot6 = confTbl{:, baseMot};
            mot6(:, 4:6) = mot6(:, 4:6) * 50;  % rad -> mm on 50 mm sphere
            [bFilt, aFilt] = butter(2, notchBand / (0.5 / TR), 'stop');
            mot6_flt = filtfilt(bFilt, aFilt, mot6);
            fd_use   = [0; sum(abs(diff(mot6_flt, 1, 1)), 2)];
        case 'none'
            fd_use = zeros(nVols, 1);
        otherwise
            error('Unknown censorMode: %s', censorMode);
    end

    if strcmpi(censorMode, 'none')
        badVols = [];
    else
        badVols = find(fd_use > fdThresh);
    end

    R_spikes   = zeros(nVols, numel(badVols));
    spikeNames = cell(1, numel(badVols));
    for k = 1:numel(badVols)
        R_spikes(badVols(k), k) = 1;
        spikeNames{k} = sprintf('fd_spike_%03d_vol%d', k, badVols(k));
    end
    fprintf('  [2/5] Motion spikes     : %2d cols (%.1f%% of %d vols, %s > %.2f mm)\n', ...
        numel(badVols), 100 * numel(badVols) / nVols, nVols, censorMode, fdThresh);

    % --- 2C. First 6 aCompCor Components (0-indexed: 00..05) ---
    acompNames = arrayfun(@(k) sprintf('a_comp_cor_%02d', k), 0:(nACompCor - 1), 'UniformOutput', false);
    assert(all(ismember(acompNames, allNames)), 'Missing a_comp_cor columns!');
    R_acomp = confTbl{:, acompNames};
    fprintf('  [3/5] aCompCor          : %2d cols (%s .. %s)\n', size(R_acomp, 2), acompNames{1}, acompNames{end});

    % --- 2D. Cosine DCT Drift Regressors (optional; OFF when using SPM hpf = 500 s) ---
    if includeCosines
        cosineNames = allNames(startsWith(allNames, 'cosine'));
        R_cosine    = confTbl{:, cosineNames};
        fprintf('  [4/5] Cosine DCT drift  : %2d cols (%s .. %s)\n', size(R_cosine, 2), cosineNames{1}, cosineNames{end});
    else
        cosineNames = {};
        R_cosine    = zeros(nVols, 0);
        fprintf('  [4/5] Cosine DCT drift  :  0 cols (delegated to SPM hpf = 500 s)\n');
    end
    %% --- STEP 3A. Load TAPAS PhysIO Regressors ---
    R_physio = readmatrix(physioTxtFile);
    assert(size(R_physio, 1) == nVols, ...
        'PhysIO rows (%d) != fMRIPrep volumes (%d)!', size(R_physio, 1), nVols);
    R_physio = R_physio(:, 1:18);

    nPhys = size(R_physio, 2);
    physioNames = arrayfun(@(k) sprintf('PhysIO_%02d', k), 1:nPhys, 'UniformOutput', false);
    if exist(physioMatFile, 'file')
        tmpP = load(physioMatFile, 'physio');
        if isfield(tmpP, 'physio') && isfield(tmpP.physio, 'model') && ...
                isfield(tmpP.physio.model, 'R_column_names') && ...
                numel(tmpP.physio.model.R_column_names) == nPhys
            physioNames = cellstr(tmpP.physio.model.R_column_names(:)');
        end
    end
    fprintf('  [5a ] TAPAS PhysIO      : %2d cols\n', nPhys);

    %% --- STEP 3B. Load PETCO2 Regressors (PETCO2 + PETCO2_td) ---
    co2Data     = load(petco2MatFile, 'R', 'names');
    R_petco2    = co2Data.R;
    petco2Names = cellstr(co2Data.names(:)');

    if size(R_petco2, 1) == nVols + 1
        warning('%s PETCO2 has %d rows (+1 trailing trigger vs %d BOLD vols). Trimming last row.', ...
            runTag, size(R_petco2, 1), nVols);
        R_petco2 = R_petco2(1:nVols, :);
    end
    assert(size(R_petco2, 1) == nVols, ...
        'PETCO2 rows (%d) != fMRIPrep volumes (%d)!', size(R_petco2, 1), nVols);
    fprintf('  [5b ] PETCO2            : %2d cols (%s)\n', size(R_petco2, 2), strjoin(petco2Names, ', '));

    if isempty(R_cosine)
        R_cosine_z = zeros(nVols, 0);
    else
        R_cosine_z = zscore(R_cosine, 0, 1);
    end

    %% --- STEP 4. Assemble R & Verify Matrix Health ---

       % Standardize continuous blocks (mean = 0, SD = 1); keep binary 0/1 spikes untouched!
    R_motion_z = zscore(R_motion, 0, 1);
    R_acomp_z  = zscore(R_acomp,  0, 1);
    R_physio_z = zscore(R_physio, 0, 1);
    R_petco2_z = zscore(R_petco2, 0, 1);

    R     = [R_motion_z, R_spikes, R_acomp_z, R_cosine_z, R_physio_z, R_petco2_z];
    names = [motionNames, spikeNames, acompNames, cosineNames, physioNames, petco2Names];

    % Hard SPM safety assertions
    assert(size(R, 1) == nVols,        'Row count mismatch!');
    assert(size(R, 2) == numel(names), 'Column count != names count!');
    assert(~any(isnan(R(:))),          'R contains NaN values!');
    assert(~any(isinf(R(:))),          'R contains Inf values!');

    % Guard against any constant / all-zero column (SPM adds the intercept itself)
    zeroCols = find(std(R, 0, 1) < 1e-12);
    if ~isempty(zeroCols)
        warning('Removing %d constant column(s): %s', numel(zeroCols), strjoin(names(zeroCols), ', '));
        R(:, zeroCols)  = [];
        names(zeroCols) = [];
    end

    matRank = rank(R);
    dofLeft = nVols - matRank - 1;  % -1 for SPM session constant
    fprintf('\n  >>> FINAL R (%s): %d vols x %d cols | rank = %d/%d | DoF left ~ %d\n', ...
        runTag, size(R, 1), size(R, 2), matRank, size(R, 2), dofLeft);

%% --- STEP 5: COLLINEARITY QUALITY CHECK ---

    % --- STEP 5. Collinearity QC (Nuisance-Nuisance & Task VIF) ---
    % 5A. High correlations among continuous nuisance regressors (ignore 0/1 spikes)
    isCont   = ~startsWith(names, 'fd_spike_');
    R_cont   = R(:, isCont);
    contNames = names(isCont);
    corrCont = corr(R_cont);
    [rI, cI] = find(triu(abs(corrCont), 1) > 0.80);
    fprintf('  Continuous nuisance pairs with |r| > 0.80: %d\n', numel(rI));
    for k = 1:numel(rI)
        fprintf('    %s  <-->  %s : r = %+.3f\n', contNames{rI(k)}, contNames{cI(k)}, corrCont(rI(k), cI(k)));
    end

    % 5B. Task Variance Inflation Factor (VIF) against full R (requires SPM on path)
    if exist(eventFile, 'file') && ~isempty(which('spm_hrf'))
        evTbl   = readtable(eventFile, 'FileType', 'text', 'Delimiter', '\t');
        hrfTask = spm_hrf(TR);
        t_vol   = (0:nVols-1)' * TR;
        conds   = {'REST', 'PACED', 'LOADED'};
        X_task  = zeros(nVols, numel(conds));
        for c = 1:numel(conds)
            box = zeros(nVols, 1);
            cRows = strcmpi(evTbl.trial_type, conds{c});
            ons = evTbl.onset(cRows); dur = evTbl.duration(cRows);
            for b = 1:numel(ons)
                box(t_vol >= ons(b) & t_vol < ons(b) + dur(b)) = 1;
            end
            cb = conv(box, hrfTask);
            X_task(:, c) = cb(1:nVols);
        end

        % VIF_c = 1 / (1 - R^2) when regressing task column c on [other task cols + R + intercept]
        fprintf('  Task regressor VIFs (with full R matrix):\n');
        for c = 1:numel(conds)
            otherTask = X_task(:, setdiff(1:numel(conds), c));
            Z = [otherTask, R, ones(nVols, 1)];
            y = X_task(:, c);
            beta = Z \ y;
            yHat = Z * beta;
            R2   = 1 - sum((y - yHat).^2) / sum((y - mean(y)).^2);
            vif  = 1 / max(1 - R2, 1e-12);
            fprintf('    %-7s : R^2 explained by rest of design = %.3f | VIF = %.2f\n', conds{c}, R2, vif);
        end
    end
    %% --- STEP 6. Visual QC & Export SPM Multiple Regressors (.mat + .txt) ---

    outDir = fullfile(glmOutRoot, runTag);
    if ~exist(outDir, 'dir'), mkdir(outDir); end

    cosTag = '';
    if ~includeCosines, cosTag = '_noCos'; end
    tagStr = sprintf('%s_%03d%s', lower(censorMode), round(fdThresh * 100), cosTag);
    outMat = fullfile(outDir, sprintf('%s_%s_R_SPM_%s.mat', subID, runTag, tagStr));
    outTxt = fullfile(outDir, sprintf('%s_%s_R_%s.txt',     subID, runTag, tagStr));
    outPng = fullfile(outDir, sprintf('%s_%s_R_QC_%s.png',  subID, runTag, tagStr));

    save(outMat, 'R', 'names', 'censorMode', 'fdThresh', 'notchBand', 'badVols');
    writematrix(R, outTxt, 'Delimiter', '\t');

    % Quick visual sanity plot (scaled columns + continuous correlation heatmap)
    R_vis = R ./ max(abs(R), [], 1);
    figR = figure('Color', 'w', 'Position', [80 80 1400 520]);
    subplot(1, 2, 1);
    imagesc(R_vis); colormap(gca, gray); colorbar;
    xlabel('Regressor index'); ylabel('Volume (TR = 1 s)');
    title(sprintf('%s %s — R (%d x %d, %s)', subID, runTag, size(R,1), size(R,2), tagStr), 'Interpreter', 'none');

    subplot(1, 2, 2);
    imagesc(corrCont, [-1 1]); axis square; colorbar;
    title(sprintf('Continuous nuisance corr (%d cols)', size(R_cont, 2)));
    xlabel('Continuous regressor #'); ylabel('Continuous regressor #');

    exportgraphics(figR, outPng, 'Resolution', 200);
    fprintf('  Saved SPM .mat : %s\n', outMat);
    if includeCosines
        fprintf('  REMINDER FOR SPM 1st-LEVEL BATCH: Set High-Pass Filter (sess.hpf) = Inf!\n');
    else
        fprintf('  REMINDER FOR SPM 1st-LEVEL BATCH: Set High-Pass Filter (sess.hpf) = 500!\n');
    end
end