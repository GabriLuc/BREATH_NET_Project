%% ========================================================================
%  BUILD SPM DENOISING MATRICES (R) — ALL SUBJECTS (IN-CODE TUTORIAL)
%  Study: Unravelling the Neural Network of Breathing (BreathNet / DM1)
%  ========================================================================
%  Goal:
%    Upgrade your single-subject createDenoisingMatrix.m into an HPC-ready,
%    cohort-wide pipeline that generates TWO denoising matrices per run in
%    a single clean pass so you can compare them directly in the 1st-level GLM:
%      Model 1 -> fd_raw_090 : Raw fMRIPrep FD > 0.90 mm (Siegel et al., 2014)
%      Model 2 -> fd_lp_020  : 0.10 Hz LP-filtered FD > 0.20 mm (Gratton et al., 2020)
%
%  Cohort edge cases handled automatically:
%    - sub-h029          : Not in fmriprep_fmap -> naturally excluded by discovery
%    - Run-3 subjects    : sub-h010/h030/h031/m011 (run-2,3) & sub-h019 (run-1,3)
%    - Missing cardiac   : sub-h005..h008 & sub-h019_run-1 -> 8-col PhysIO (not 18!)
%    - Missing PETCO2    : sub-h015 -> graceful fallback (0 PETCO2 cols, logged in QC)
%
%  How to work through this tutorial:
%    - Fill in each "TODO" line (replace the ___ placeholders).
%    - Recommended: Test on ONE subject first by temporarily setting
%        subjectFilter = 'sub-h017';   (then test 'sub-h005', 'sub-h015', 'sub-h019'!)
%    - Ask me to double-check whenever you finish a step!
%  ========================================================================

clear; close all; clc;

%% ========================================================================
%  STEP 1: CONFIGURE PATHS, 2-MODEL SPECS & AUTO-DISCOVER ALL RUNS
%  ========================================================================

% --- 1A. Cross-platform paths (Windows PC vs Donders HPC) ---
% TODO 1.1: Set projectRoot & spmDir for Windows (ispc) vs Linux HPC,
%           then addpath(spmDir) (plain addpath ONLY — never genpath on SPM!).
if ispc
    projectRoot = ___;
    spmDir      = ___;
else
    projectRoot = ___;
    spmDir      = ___;
end
addpath(___);

fmriprepRoot = fullfile(projectRoot, 'derivatives', 'fmriprep_fmap');
physioRoot   = fullfile(projectRoot, 'derivatives', 'PhysIOBIDS');
bmRoot       = fullfile(projectRoot, 'derivatives', 'BM_output');
outRoot      = fullfile(projectRoot, 'derivatives', 'Denoising_Matrices');

if ~exist(outRoot, 'dir'), mkdir(outRoot); end

% Subject filter:
%   - Locally: set to 'sub-h017' (or 'sub-h005' / 'sub-h015') to test 1 subject, or '' for all
%   - On HPC : strtrim(getenv('SUBJECT_FILTER')) auto-reads from sbatch --export
subjectFilter = strtrim(getenv('SUBJECT_FILTER'));

% --- 1B. Shared Denoising & Filter Parameters ---
TR            = 1.0;        % Repetition time (s); Nyquist = 0.5 Hz
nACompCor     = 6;          % First 6 combined-mask aCompCor components (00..05)
lpCutoff_Hz   = 0.10;       % 0.10 Hz LP cutoff (Gratton et al., 2020 — same as FD_filter.m!)
lpOrder       = 1;          % 1st-order butter + filtfilt = 2nd-order zero-phase LP
condNames     = {'REST', 'PACED', 'LOADED'};
saveQCFigures = false;      % Keep false on headless HPC; flip true locally to inspect 1 subject

% TODO 1.2: Design the Butterworth low-pass filter [bLP, aLP] using butter()
%           (Hint: identical to FD_filter.m line 46 -> cutoff / (0.5 / TR), 'low')
[bLP, aLP] = ___;

% Define BOTH censoring models in a struct array (so Step 3 loops over both cleanly!)
% Model 1: Raw FD > 0.90 mm  |  Model 2: LP-filtered FD > 0.20 mm
modelSpecs = [ ...
    struct('mode', 'fd_raw', 'thresh', 0.90, 'tag', 'fd_raw_090'); ...
    struct('mode', 'fd_lp',  'thresh', 0.20, 'tag', 'fd_lp_020') ...
];

% --- 1C. Auto-discover all task-BREATH fMRIPrep confounds TSVs ---
% Why discover from fmriprep_fmap?
%   1) Automatically skips sub-h029 (excluded from fmriprep_fmap)
%   2) Automatically finds true BIDS run tags (run-1, run-2, run-3) — never hardcoded!
% TODO 1.3: Build searchPattern for '*task-BREATH*_desc-confounds_timeseries.tsv'
%           using 'sub-*' when subjectFilter is empty, or subjectFilter when testing 1 subject.
if isempty(subjectFilter)
    searchPattern = fullfile(fmriprepRoot, ___, '**', 'func', '*task-BREATH*_desc-confounds_timeseries.tsv');
else
    searchPattern = fullfile(fmriprepRoot, ___, '**', 'func', '*task-BREATH*_desc-confounds_timeseries.tsv');
end

confFiles = dir(searchPattern);
assert(~isempty(confFiles), 'No task-BREATH confounds TSV files found for pattern: %s', searchPattern);
fprintf('Discovered %d fMRIPrep confounds file(s) under %s\n\n', numel(confFiles), fmriprepRoot);

% Initialize Master QC log (collects 1 row per run x model = 2 rows per run)
qcLog = [];

%% ========================================================================
%  MAIN BATCH LOOP (ONE ITERATION PER SUBJECT RUN)
%  ========================================================================

for iFile = 1:numel(confFiles)

    confName = confFiles(iFile).name;
    confFile = fullfile(confFiles(iFile).folder, confName);

    % --- 1D. Parse subID, sesID, runTag dynamically from filename ---
    % TODO 1.4: Extract subID ('sub-h010') and runNum (integer) using regexp()
    %           (Hint: exact same pattern as FD_filter.m lines 66-69!)
    subTok = regexp(confName, '(sub-[a-zA-Z0-9]+)', 'tokens', 'once');
    runTok = regexp(confName, 'run-0*(\d+)',        'tokens', 'once');
    subID  = ___;
    runTag = sprintf('run-%d', str2double(___));
    runID  = sprintf('%s_%s', subID, runTag);

    % Group label (for easy HC vs DM1 filtering in Master QC Excel)
    if startsWith(lower(subID), 'sub-h')
        groupLabel = "Healthy Control";
    elseif startsWith(lower(subID), 'sub-m')
        groupLabel = "DM1_Patient";
    else
        groupLabel = "Other";
    end

    fprintf('\n====================================================================\n');
    fprintf('[%2d/%2d] %s (%s)\n', iFile, numel(confFiles), runID, groupLabel);
    fprintf('====================================================================\n');

    % Locate companion files for this run (PhysIO, PETCO2, Merged Events)
    physioRunDir  = fullfile(physioRoot, subID, runTag);
    bmRunDir      = fullfile(bmRoot,     subID, runTag);

    physioTxtFile = fullfile(physioRunDir, sprintf('%s_multiple_regressors.txt', runID));
    physioMatFile = fullfile(physioRunDir, sprintf('%s_physio.mat', runID));
    petco2MatFile = fullfile(bmRunDir,     sprintf('%s_PETCO2_regressor_SPM.mat', runID));
    evMatch       = dir(fullfile(bmRunDir, '*_events_merged.tsv'));

    %% ====================================================================
    %  STEP 2: LOAD SHARED CONTINUOUS BLOCKS & COMPUTE BOTH FD TRACES ONCE
    %  ====================================================================
    %  Why do this BEFORE the model loop?
    %  Friston-24, aCompCor, Cosine, PhysIO, and PETCO2 are IDENTICAL across
    %  fd_raw_090 and fd_lp_020 — only the binary FD spike columns change!

    try
        % --- 2A. Read fMRIPrep confounds TSV ('n/a' -> NaN) ---
        opts = detectImportOptions(confFile, 'FileType', 'text', 'Delimiter', '\t', ...
            'TreatAsMissing', {'n/a', 'NA'});
        opts.VariableNamingRule = 'preserve';
        confTbl  = readtable(confFile, opts);
        nVols    = height(confTbl);
        allNames = confTbl.Properties.VariableNames;

        % --- 2B. Friston-24 Head Motion Parameters (ALWAYS unfiltered!) ---
        baseMot     = {'trans_x', 'trans_y', 'trans_z', 'rot_x', 'rot_y', 'rot_z'};
        suffixes    = {'', '_derivative1', '_power2', '_derivative1_power2'};
        motionNames = {};
        for i = 1:numel(baseMot)
            for s = 1:numel(suffixes)
                motionNames{end+1} = [baseMot{i}, suffixes{s}]; %#ok<SAGROW>
            end
        end
        R_motion = confTbl{:, motionNames};
        % TODO 2.1: Replace Row-1 derivative NaNs in R_motion with 0
        ___;

        % --- 2C. First 6 aCompCor Components (a_comp_cor_00 .. 05) ---
        acompNames = arrayfun(@(k) sprintf('a_comp_cor_%02d', k), 0:(nACompCor - 1), 'UniformOutput', false);
        assert(all(ismember(acompNames, allNames)), 'Missing a_comp_cor columns in %s!', confName);
        R_acomp = confTbl{:, acompNames};

        % --- 2D. All Cosine DCT Drift Regressors (required when using aCompCor!) ---
        % TODO 2.2: Find all column names in allNames starting with 'cosine'
        %           and extract R_cosine from confTbl
        cosineNames = ___;
        R_cosine    = ___;

        % --- 2E. Load TAPAS PhysIO Regressors (DYNAMIC: 18 cols Card+Resp OR 8 cols Resp-only!) ---
        assert(exist(physioTxtFile, 'file') == 2, 'PhysIO file missing: %s', physioTxtFile);
        R_physio = readmatrix(physioTxtFile);
        assert(size(R_physio, 1) == nVols, ...
            'PhysIO rows (%d) != fMRIPrep volumes (%d)!', size(R_physio, 1), nVols);

        % CRITICAL: Do NOT hardcode R_physio(:, 1:18)!
        % sub-h005..h008 and sub-h019_run-1 only have 8 respiratory RETROICOR columns!
        % TODO 2.3: Get nPhys dynamically from size(R_physio, 2) and build default physioNames
        nPhys       = ___;
        physioNames = arrayfun(@(k) sprintf('PhysIO_%02d', k), 1:nPhys, 'UniformOutput', false);

        if exist(physioMatFile, 'file') == 2
            tmpP = load(physioMatFile, 'physio');
            if isfield(tmpP, 'physio') && isfield(tmpP.physio, 'model') && ...
                    isfield(tmpP.physio.model, 'R_column_names') && ...
                    numel(tmpP.physio.model.R_column_names) == nPhys
                physioNames = cellstr(tmpP.physio.model.R_column_names(:)');
            end
        end

        % --- 2F. Load PETCO2 Regressors CONDITIONALLY (gracefully handles sub-h015!) ---
        % TODO 2.4: Check if petco2MatFile exists (exist(..., 'file') == 2).
        %           If YES -> load 'R' and 'names' into co2Data, verify size(R_petco2,1) == nVols,
        %                     and set hasPETCO2 = true.
        %           If NO  -> set R_petco2 = zeros(nVols, 0), petco2Names = {}, hasPETCO2 = false,
        %                     and print an [INFO] message!
        if ___
            co2Data     = load(petco2MatFile, 'R', 'names');
            R_petco2    = co2Data.R;
            petco2Names = cellstr(co2Data.names(:)');
            assert(size(R_petco2, 1) == nVols, ...
                'PETCO2 rows (%d) != fMRIPrep volumes (%d)!', size(R_petco2, 1), nVols);
            hasPETCO2   = true;
        else
            fprintf('  [INFO] %s: no PETCO2 file found (e.g., sub-h015) -> continuing without PETCO2.\n', runID);
            R_petco2    = ___;
            petco2Names = ___;
            hasPETCO2   = false;
        end

        % --- 2G. Z-score all continuous blocks ONCE (mean = 0, SD = 1) ---
        R_motion_z = zscore(R_motion, 0, 1);
        R_acomp_z  = zscore(R_acomp,  0, 1);
        R_cosine_z = zscore(R_cosine, 0, 1);
        R_physio_z = zscore(R_physio, 0, 1);
        if hasPETCO2
            R_petco2_z = zscore(R_petco2, 0, 1);
        else
            R_petco2_z = R_petco2;   % Empty nVols x 0
        end

        % Combine all shared continuous nuisance blocks into R_base_z
        R_base_z  = [R_motion_z, R_acomp_z, R_cosine_z, R_physio_z, R_petco2_z];
        baseNames = [motionNames, acompNames, cosineNames, physioNames, petco2Names];

        fprintf('  Shared base blocks: Motion=%d | aCompCor=%d | Cosine=%d | PhysIO=%d | PETCO2=%d\n', ...
            size(R_motion_z,2), size(R_acomp_z,2), size(R_cosine_z,2), nPhys, size(R_petco2_z,2));

        % --- 2H. Compute BOTH Raw FD and 0.10 Hz LP-Filtered FD (Gratton et al., 2020) ---
        fd_raw = confTbl.framewise_displacement;
        fd_raw(isnan(fd_raw)) = 0;

        % Convert 6 rigid-body params to mm (rotations * 50 mm sphere), apply zero-phase LP filter
        mot6_mm         = confTbl{:, baseMot};
        mot6_mm(isnan(mot6_mm)) = 0;
        mot6_mm(:, 4:6) = mot6_mm(:, 4:6) * 50;

        % TODO 2.5: Apply filtfilt(bLP, aLP, double(mot6_mm)) and compute fd_lp
        %           (Hint: exact same 2 lines as FD_filter.m lines 113-114!)
        mot6_lp = ___;
        fd_lp   = ___;

        % --- 2I. Build Task Design Matrix ONCE (for Full-Design VIF + PETCO2 collinearity QC) ---
        hasEvents = ~isempty(evMatch) && ~isempty(which('spm_hrf'));
        X_task    = [];
        rPET_task = nan(1, numel(condNames));   % [r_REST, r_PACED, r_LOADED]

        if hasEvents
            eventFile = fullfile(evMatch(1).folder, evMatch(1).name);
            evTbl     = readtable(eventFile, 'FileType', 'text', 'Delimiter', '\t');
            hrfTask   = spm_hrf(TR);
            t_vol     = (0:nVols-1)' * TR;
            X_task    = zeros(nVols, numel(condNames));

            for c = 1:numel(condNames)
                box   = zeros(nVols, 1);
                cRows = strcmpi(strtrim(string(evTbl.trial_type)), condNames{c});
                ons   = evTbl.onset(cRows);
                dur   = evTbl.duration(cRows);
                for b = 1:numel(ons)
                    box(t_vol >= ons(b) & t_vol < ons(b) + dur(b)) = 1;
                end
                cb = conv(box, hrfTask);
                X_task(:, c) = cb(1:nVols);
            end

            % Pairwise correlation of PETCO2 (col 1) with REST / PACED / LOADED (moved here from PETCO2 script!)
            if hasPETCO2
                rPET_task = corr(R_petco2_z(:, 1), X_task);
            end
        end

        % Continuous nuisance-nuisance correlation (identical across both scrubbing models!)
        corrCont       = corr(R_base_z);
        [rI, cI]       = find(triu(abs(corrCont), 1) > 0.80);
        nHighCorrPairs = numel(rI);

    catch ME
        % If loading shared inputs fails, log an ERROR row and move to next run
        fprintf(2, '  [ERROR] %s (shared load failed): %s\n', runID, ME.message);
        row = struct( ...
            'SubjectID', string(subID), 'Group', groupLabel, 'Run', string(runTag), 'RunID', string(runID), ...
            'Model', "LOAD_FAILED", 'nVols', NaN, 'N_PhysIO', NaN, 'Has_PETCO2', false, ...
            'N_Spikes', NaN, 'Pct_Censored', NaN, 'Total_Cols', NaN, 'Rank', NaN, 'DoF_Left', NaN, ...
            'N_HighCorrPairs', NaN, 'VIF_REST', NaN, 'VIF_PACED', NaN, 'VIF_LOADED', NaN, ...
            'r_PETCO2_REST', NaN, 'r_PETCO2_PACED', NaN, 'r_PETCO2_LOADED', NaN, ...
            'Status', "ERROR", 'Error', string(ME.message));
        qcLog = [qcLog; row]; %#ok<AGROW>
        continue;
    end

    %% ====================================================================
    %  STEP 3: INNER LOOP — BUILD, QC & EXPORT BOTH MODELS (fd_raw_090 & fd_lp_020)
    %  ====================================================================

    runOutDir = fullfile(outRoot, subID, runTag);
    if ~exist(runOutDir, 'dir'), mkdir(runOutDir); end

    for m = 1:numel(modelSpecs)

        censorMode = modelSpecs(m).mode;
        fdThresh   = modelSpecs(m).thresh;
        tagStr     = modelSpecs(m).tag;

        statusStr = "OK";
        errMsg    = "";
        nSpikes   = NaN;
        pctCens   = NaN;
        totalCols = NaN;
        matRank   = NaN;
        dofLeft   = NaN;
        vifs      = nan(1, numel(condNames));   % [VIF_REST, VIF_PACED, VIF_LOADED]

        try
            % --- 3A. Select FD trace & create binary 0/1 spike regressors ---
            % TODO 3.1: Choose fd_use = fd_raw when censorMode is 'fd_raw',
            %           or fd_use = fd_lp when censorMode is 'fd_lp',
            %           then find badVols = find(fd_use > fdThresh).
            switch censorMode
                case 'fd_raw'
                    fd_use = ___;
                case 'fd_lp'
                    fd_use = ___;
                otherwise
                    error('Unknown censorMode: %s', censorMode);
            end

            badVols    = ___;
            nSpikes    = numel(badVols);
            pctCens    = 100 * nSpikes / nVols;

            % Build nVols x nSpikes binary indicator matrix (NEVER z-score binary spikes!)
            R_spikes   = zeros(nVols, nSpikes);
            spikeNames = cell(1, nSpikes);
            for k = 1:nSpikes
                R_spikes(badVols(k), k) = 1;
                spikeNames{k} = sprintf('fd_spike_%03d_vol%d', k, badVols(k));
            end

            % --- 3B. Assemble full R & run hard SPM safety assertions ---
            % TODO 3.2: Concatenate R_base_z and R_spikes horizontally into R,
            %           and baseNames and spikeNames into names!
            R     = ___;
            names = ___;

            assert(size(R, 1) == nVols,        'Row count mismatch!');
            assert(size(R, 2) == numel(names), 'Column count != names count!');
            assert(~any(isnan(R(:))),          'R contains NaN values!');
            assert(~any(isinf(R(:))),          'R contains Inf values!');

            % Remove any constant / all-zero column (SPM adds the session intercept itself)
            zeroCols = find(std(R, 0, 1) < 1e-12);
            if ~isempty(zeroCols)
                warning('%s [%s]: Removing %d constant column(s): %s', ...
                    runID, tagStr, numel(zeroCols), strjoin(names(zeroCols), ', '));
                R(:, zeroCols)  = [];
                names(zeroCols) = [];
            end

            totalCols = size(R, 2);
            matRank   = rank(R);
            dofLeft   = nVols - matRank - 1;   % -1 for SPM session constant

            % --- 3C. Full-Design Task VIF Check (Task + full R + intercept) ---
            % VIF_c = 1 / (1 - R^2) when regressing task col c on [other task cols + R + 1]
            if hasEvents
                for c = 1:numel(condNames)
                    otherTask = X_task(:, setdiff(1:numel(condNames), c));
                    Z         = [otherTask, R, ones(nVols, 1)];
                    y         = X_task(:, c);
                    beta      = Z \ y;
                    yHat      = Z * beta;
                    R2        = 1 - sum((y - yHat).^2) / sum((y - mean(y)).^2);
                    vifs(c)   = 1 / max(1 - R2, 1e-12);
                end
            end

            fprintf('  [%-10s] Spikes=%3d (%4.1f%%) | R=%dx%d (rank %d, DoF~%d) | VIF: R=%.2f P=%.2f L=%.2f\n', ...
                tagStr, nSpikes, pctCens, nVols, totalCols, matRank, dofLeft, vifs(1), vifs(2), vifs(3));

            % --- 3D. Save SPM Multiple Regressors (.mat + .txt) ---
            % TODO 3.3: Build outMat (<runID>_R_SPM_<tagStr>.mat) and outTxt (<runID>_R_<tagStr>.txt)
            %           inside runOutDir, then save() and writematrix()!
            outMat = ___;
            outTxt = ___;

            save(outMat, 'R', 'names', 'censorMode', 'fdThresh', 'lpCutoff_Hz', ...
                'badVols', 'nPhys', 'hasPETCO2', 'vifs', 'rPET_task');
            writematrix(R, outTxt, 'Delimiter', '\t');

            % --- 3E. Optional silent QC figure (disabled on HPC via saveQCFigures = false) ---
            if saveQCFigures
                outPng = fullfile(runOutDir, sprintf('%s_R_QC_%s.png', runID, tagStr));
                R_vis  = R ./ max(abs(R), [], 1);
                figR   = figure('Visible', 'off', 'Color', 'w', 'Position', [80 80 1400 520]);

                subplot(1, 2, 1);
                imagesc(R_vis); colormap(gca, gray); colorbar;
                xlabel('Regressor index'); ylabel('Volume (TR = 1 s)');
                title(sprintf('%s — R (%d x %d, %s)', runID, size(R,1), size(R,2), tagStr), 'Interpreter', 'none');

                subplot(1, 2, 2);
                imagesc(corrCont, [-1 1]); axis square; colorbar;
                title(sprintf('Continuous nuisance corr (%d cols, %d pairs |r|>0.80)', size(R_base_z,2), nHighCorrPairs));
                xlabel('Continuous regressor #'); ylabel('Continuous regressor #');

                exportgraphics(figR, outPng, 'Resolution', 200);
                close(figR);
            end

        catch ME
            close all;
            statusStr = "ERROR";
            errMsg    = string(ME.message);
            fprintf(2, '  [ERROR] %s [%s]: %s\n', runID, tagStr, ME.message);
        end

        %% ================================================================
        %  STEP 4: APPEND QC ROW FOR THIS (RUN x MODEL)
        %  ================================================================
        row = struct( ...
            'SubjectID',       string(subID), ...
            'Group',           groupLabel, ...
            'Run',             string(runTag), ...
            'RunID',           string(runID), ...
            'Model',           string(tagStr), ...
            'nVols',           nVols, ...
            'N_PhysIO',        nPhys, ...
            'Has_PETCO2',      hasPETCO2, ...
            'N_Spikes',        nSpikes, ...
            'Pct_Censored',    pctCens, ...
            'Total_Cols',      totalCols, ...
            'Rank',            matRank, ...
            'DoF_Left',        dofLeft, ...
            'N_HighCorrPairs', nHighCorrPairs, ...
            'VIF_REST',        vifs(1), ...
            'VIF_PACED',       vifs(2), ...
            'VIF_LOADED',      vifs(3), ...
            'r_PETCO2_REST',   rPET_task(1), ...
            'r_PETCO2_PACED',  rPET_task(2), ...
            'r_PETCO2_LOADED', rPET_task(3), ...
            'Status',          statusStr, ...
            'Error',           errMsg);
        qcLog = [qcLog; row]; %#ok<AGROW>

    end % end modelSpecs loop
end % end confFiles loop

%% ========================================================================
%  STEP 5: EXPORT MASTER DENOISING MATRIX QC EXCEL
%  ========================================================================
% TODO 4.1: If qcLog is not empty, convert to table with struct2table(),
%           save to fullfile(outRoot, 'Master_DenoisingMatrix_QC.xlsx'),
%           and print a short confirmation message!
if ___
    qcTbl        = ___;
    masterQcFile = fullfile(outRoot, 'Master_DenoisingMatrix_QC.xlsx');
    ___;
    fprintf('\nALL DONE! Saved %d matrix QC rows to:\n  %s\n', height(qcTbl), masterQcFile);
    fprintf('REMINDER FOR SPM 1st-LEVEL BATCH: Set High-Pass Filter (sess.hpf) = Inf!\n');
end
