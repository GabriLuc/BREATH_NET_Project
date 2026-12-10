%-----------------------------------------------------------------------
% Job saved on 08-Dec-2026 17:11:24 by cfg_util (rev $Rev: 8183 $)
% spm SPM - SPM26 (26.10.01)
% Updated to expand all 4D frames, estimate the GLM, and run via spm_jobman
%-----------------------------------------------------------------------
clear matlabbatch;

% Initialize SPM batch engine (works even without opening the SPM GUI first)
spm('defaults', 'FMRI');
spm_jobman('initcfg');

if ispc
    projectRoot = 'P:\3024015.01';
else
    projectRoot = '/project/3024015.01';
end
baseDir = fullfile(projectRoot, 'derivatives', 'first_level_analysis_test_subh017');
glmDir  = fullfile(baseDir, 'GLM_fdRaw09_hpf500');
if ~exist(glmDir, 'dir'), mkdir(glmDir); end

% Expand ALL 4D frames for Run 1 (1062 vols) and Run 2 (1063 vols)
boldRun1 = fullfile(baseDir, 's6sub-h017_ses-mri01_task-BREATH_acq-MB6fMRI20isoTR1000TE34_dir-AP_run-1_space-MNI152NLin6Asym_res-2_desc-preproc_bold.nii');
boldRun2 = fullfile(baseDir, 's6sub-h017_ses-mri01_task-BREATH_acq-MB6fMRI20isoTR1000TE34_dir-AP_run-2_space-MNI152NLin6Asym_res-2_desc-preproc_bold.nii');
scansRun1 = cellstr(spm_select('expand', boldRun1));
scansRun2 = cellstr(spm_select('expand', boldRun2));
fprintf('Expanded BOLD frames -> Run 1: %d scans | Run 2: %d scans\n', numel(scansRun1), numel(scansRun2));
assert(numel(scansRun1) > 1 && numel(scansRun2) > 1, 'Failed to expand 4D BOLD frames!');

%% 1. fMRI MODEL SPECIFICATION
matlabbatch{1}.spm.stats.fmri_spec.dir = {glmDir};
matlabbatch{1}.spm.stats.fmri_spec.timing.units = 'secs';
matlabbatch{1}.spm.stats.fmri_spec.timing.RT = 1;
matlabbatch{1}.spm.stats.fmri_spec.timing.fmri_t = 16;
matlabbatch{1}.spm.stats.fmri_spec.timing.fmri_t0 = 8;

% Session 1 (Run 1)
matlabbatch{1}.spm.stats.fmri_spec.sess(1).scans = scansRun1;
matlabbatch{1}.spm.stats.fmri_spec.sess(1).cond = struct('name', {}, 'onset', {}, 'duration', {}, 'tmod', {}, 'pmod', {}, 'orth', {});
matlabbatch{1}.spm.stats.fmri_spec.sess(1).multi = {fullfile(baseDir, 'run-1', 'sub-h017_run-1_conditions_SPM.mat')};
matlabbatch{1}.spm.stats.fmri_spec.sess(1).regress = struct('name', {}, 'val', {});
matlabbatch{1}.spm.stats.fmri_spec.sess(1).multi_reg = {fullfile(baseDir, 'run-1', 'sub-h017_run-1_R_SPM_fd_raw_090_noCos.mat')};
matlabbatch{1}.spm.stats.fmri_spec.sess(1).hpf = 500;

% Session 2 (Run 2)
matlabbatch{1}.spm.stats.fmri_spec.sess(2).scans = scansRun2;
matlabbatch{1}.spm.stats.fmri_spec.sess(2).cond = struct('name', {}, 'onset', {}, 'duration', {}, 'tmod', {}, 'pmod', {}, 'orth', {});
matlabbatch{1}.spm.stats.fmri_spec.sess(2).multi = {fullfile(baseDir, 'run-2', 'sub-h017_run-2_conditions_SPM.mat')};
matlabbatch{1}.spm.stats.fmri_spec.sess(2).regress = struct('name', {}, 'val', {});
matlabbatch{1}.spm.stats.fmri_spec.sess(2).multi_reg = {fullfile(baseDir, 'run-2', 'sub-h017_run-2_R_SPM_fd_raw_090_noCos.mat')};
matlabbatch{1}.spm.stats.fmri_spec.sess(2).hpf = 500;

% Design & Estimation Options
matlabbatch{1}.spm.stats.fmri_spec.fact = struct('name', {}, 'levels', {});
matlabbatch{1}.spm.stats.fmri_spec.bases.hrf.derivs = [0 0];
matlabbatch{1}.spm.stats.fmri_spec.volt = 1;
matlabbatch{1}.spm.stats.fmri_spec.global = 'None';
matlabbatch{1}.spm.stats.fmri_spec.mthresh = -Inf;
matlabbatch{1}.spm.stats.fmri_spec.mask = {fullfile(baseDir, 'sub-h017_MNI_brain_mask_combined.nii,1')};
matlabbatch{1}.spm.stats.fmri_spec.cvi = 'FAST';

fprintf('Running Step 1/2: fMRI model specification...\n');
spm_jobman('run', matlabbatch);

%% 2. MODEL ESTIMATION (Classical)
estBatch{1}.spm.stats.fmri_est.spmmat = {fullfile(glmDir, 'SPM.mat')};
estBatch{1}.spm.stats.fmri_est.write_residuals = 0;
estBatch{1}.spm.stats.fmri_est.method.Classical = 1;

fprintf('Running Step 2/2: Model estimation (this may take a few minutes over P:\\)...\n');
spm_jobman('run', estBatch);

fprintf('\nDONE! Estimated SPM.mat saved in:\n  %s\n', fullfile(glmDir, 'SPM.mat'));

%% 3. CONTRASTS
conBatch{1}.spm.stats.con.spmmat = {fullfile(glmDir, 'SPM.mat')};
conSpecs = { ...
    'PACED > REST',   [-1  1  0]; ...
    'LOADED > PACED', [ 0 -1  1]; ...
    'PACED > LOADED', [ 0  1 -1]; ...
    'LOADED > REST',  [-1  0  1]; ...
    'REST > LOADED',  [ 1  0 -1]; ...
    'REST > PACED',   [ 1 -1  0]};
for k = 1:size(conSpecs, 1)
    conBatch{1}.spm.stats.con.consess{k}.tcon.name    = conSpecs{k, 1};
    conBatch{1}.spm.stats.con.consess{k}.tcon.weights = conSpecs{k, 2};
    conBatch{1}.spm.stats.con.consess{k}.tcon.sessrep = 'replsc';
end
conBatch{1}.spm.stats.con.delete = 1;
spm_jobman('run', conBatch);