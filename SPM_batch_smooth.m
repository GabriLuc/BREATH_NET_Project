%-----------------------------------------------------------------------
% Job saved on 08-Dec-2026 16:49:33 by cfg_util (rev $Rev: 8183 $)
% spm SPM - SPM26 (26.10.01)
% Updated to expand ALL 4D frames (1062 + 1063) and run via spm_jobman
%-----------------------------------------------------------------------
clear matlabbatch;

spm('defaults', 'FMRI');
spm_jobman('initcfg');

if ispc
    projectRoot = 'P:\3024015.01';
else
    projectRoot = '/project/3024015.01';
end
baseDir  = fullfile(projectRoot, 'derivatives', 'first_level_analysis_test_subh017');
boldRun1 = fullfile(baseDir, 'sub-h017_ses-mri01_task-BREATH_acq-MB6fMRI20isoTR1000TE34_dir-AP_run-1_space-MNI152NLin6Asym_res-2_desc-preproc_bold.nii');
boldRun2 = fullfile(baseDir, 'sub-h017_ses-mri01_task-BREATH_acq-MB6fMRI20isoTR1000TE34_dir-AP_run-2_space-MNI152NLin6Asym_res-2_desc-preproc_bold.nii');

assert(exist(boldRun1, 'file') == 2, 'Run 1 BOLD file not found: %s', boldRun1);
assert(exist(boldRun2, 'file') == 2, 'Run 2 BOLD file not found: %s', boldRun2);

fwhm   = [6 6 6];
prefix = 's6';

[~, name1, ext1] = fileparts(boldRun1);
[~, name2, ext2] = fileparts(boldRun2);
outS1 = fullfile(baseDir, [prefix, name1, ext1]);
outS2 = fullfile(baseDir, [prefix, name2, ext2]);

% Expand ALL 4D frames for both runs
framesRun1 = cellstr(spm_select('expand', boldRun1));
framesRun2 = cellstr(spm_select('expand', boldRun2));
allFrames  = [framesRun1; framesRun2];
fprintf('Smoothing %d + %d = %d total 3D volumes (FWHM = [%d %d %d] mm)...\n', ...
    numel(framesRun1), numel(framesRun2), numel(allFrames), fwhm);
assert(numel(framesRun1) > 1 && numel(framesRun2) > 1, 'Failed to expand 4D BOLD frames!');

matlabbatch{1}.spm.spatial.smooth.data   = allFrames;
matlabbatch{1}.spm.spatial.smooth.fwhm   = fwhm;
matlabbatch{1}.spm.spatial.smooth.dtype  = 0;
matlabbatch{1}.spm.spatial.smooth.im     = 0;
matlabbatch{1}.spm.spatial.smooth.prefix = prefix;

spm_jobman('run', matlabbatch);

% Verify output 4D frame counts
v1 = spm_vol(outS1);
v2 = spm_vol(outS2);
fprintf('\nDONE! Verified smoothed 4D NIfTIs:\n  Run 1: %d vols (%s)\n  Run 2: %d vols (%s)\n', ...
    numel(v1), outS1, numel(v2), outS2);
