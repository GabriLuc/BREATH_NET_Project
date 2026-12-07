%% SCRIPT FOR PETCO2 REGRESSOR 



origDir = "P:\3024015.01\derivatives\BM_output\sub-h017\run-2\";

CO2data = fullfile(origDir, 'sub-h017_run-2_Aligned_For_BM.mat');

load(CO2data);


time_s =  alignedData.Time_s;
co2 = alignedData.CO2;
nvols = lagTriggerInfo.Number_triggers_intervals; % We choose number of trigger intervals because it is the correct lentgh

fs = 10000; % Sampling frequency of the CO2 data
TR = 1; % Sampling frequency of the fMRI data in seconds
targetFs = 100;
dsfactor = round(fs / targetFs); % Downsampling factor to match the fMRI sampling frequency
fs_ds = fs / dsfactor; % Downsampled sampling frequency

time_s_ds = time_s(1:dsfactor:end); % Downsampled time vector
co2_ds = co2(1:dsfactor:end); % Downsampled CO2 data

% Visualization of the downsampled CO2 data



fprintf("the number of volumes is %d \n", nvols);
fprintf("The duration of the CO2 lag is %.2f \n", lagTriggerInfo.CO2_lag_s);
fprintf("The lenght of the missing CO2 data is %.2f \n", lagTriggerInfo.Missing_CO2_s);

fprintf('CO2 stats -> min: %.3f | median: %.3f | max: %.3f\n', ...
    min(co2_ds, [], 'omitnan'), median(co2_ds, 'omitnan'), max(co2_ds, [], 'omitnan'));

subplot(2, 1, 1);
plot(time_s_ds, co2_ds, 'b');
xline(lagTriggerInfo.Last_valid_gas_time_s, 'r--', 'End of valid CO2', 'LineWidth', 1.5);
subplot(2, 1, 2);
plot(time_s_ds, co2_ds);
xlabel('Time (s) [1 s = 1 TR]');
ylabel('CO2 (mmHg)');
xlim([100,160]);
grid on;


%% STEP 2: Peak detection

% 2A. Create a mask for valid (non-NaN) CO2 data
validMask = ~isnan(co2_ds); % Create a mask for valid (non-NaN) CO2 data
time_valid = time_s_ds(validMask); % Time vector for valid CO2 data
co2_valid = co2_ds(validMask); % CO2 data for valid time points

% 2B. Apply moving average filter to smooth the CO2 data
windowSize = round(0.2 * fs_ds); % Size of the moving average window
co2_smooth = movmean(co2_valid, windowSize);

% 2C. Find peaks in the smoothed CO2 data
minPeakDistance = round(2.0 * fs_ds); % Minimum distance between peaks in samples as Vogt et al. (2011)
sigRange = prctile(co2_smooth, 95) - prctile(co2_smooth, 5); % Calculate the 5th and 95th percentiles of the smoothed CO2 date
minPeakProm = 0.25 * sigRange; % Minimum peak prominence. This is a heuristic value, and it is used to compenaste for inter-subject variability in CO2 levels.
[pkVals, pkIdx] = findpeaks(co2_smooth, 'MinPeakDistance', minPeakDistance, 'MinPeakProminence', minPeakProm);
pkTime_s = time_valid(pkIdx); % Convert peak indices to time values

% 2D. Flag & remoev incomplete/mid-tidal breaths (Vogt et al., 2011)

localMed = movmedian(pkVals, 7); % Local median of the smoothed CO2 data
minDroopFraction = 0.15; % Minimum droop fraction to identify down outliers

isDownOutlier = pkVals < (1 - minDroopFraction) * localMed; % Identify down outliers
isBadPeak = (pkVals < 0.85 * localMed) | pkVals > (1.25 * localMed); % Identify bad peaks based on local median

% keep only the clean peaks (non-outliers)
pkTime_s_clean = pkTime_s(~isDownOutlier & ~isBadPeak); % Time of clean peaks
pkVals_clean = pkVals(~isDownOutlier & ~isBadPeak); % Values of clean peaks

% 2E. Quality check: Plot the detected peaks and the clean peaks

fprintf("Number of detected peaks: %d\n", numel(pkVals));
fprintf("Number of clean peaks: %d\n", numel(pkVals_clean));
fprintf("Number of removed peaks: %d\n", sum(isDownOutlier));
fprintf("Median breathing rate: %.2f breaths/min\n", 60 / median(diff(pkTime_s_clean)));

% Panel 1 (top): Full run
subplot(2, 1, 1);
plot(time_valid, co2_valid, 'Color', [0.7, 0.7, 0.7]); hold on;
plot(pkTime_s_clean, pkVals_clean, 'go', 'MarkerFaceColor', 'g', 'MarkerSize', 4);
plot(pkTime_s(isDownOutlier), pkVals(isDownOutlier), 'rx', 'MarkerSize', 10, 'LineWidth', 2);
ylabel('CO_2 (%)');
title('Full run — detected end-tidal peaks');

% Panel 2 (bottom): Zoomed 60 s window
subplot(2, 1, 2);
plot(time_valid, co2_valid, 'Color', [0.7, 0.7, 0.7]); hold on;
plot(pkTime_s_clean, pkVals_clean, 'go', 'MarkerFaceColor', 'g', 'MarkerSize', 4);
plot(pkTime_s(isDownOutlier), pkVals(isDownOutlier), 'rx', 'MarkerSize', 10, 'LineWidth', 2);
xlim([225, 285]);
xlabel('Time (s)'); ylabel('CO_2 (%)');
title('Zoomed 60 s window');

%% STEP 3: INTERPOLATE THE CLEAN PEAKS TO MRI TR 

% 3A. Create a time vector for the MRI TRs
t_vol = (0:nvols-1)' * TR; % Time vector for MRI volumes --> it should be 0 to 1062 for this subject at least.

%3B. Interpolate the clean peaks to the MRI TRs --> Murphy et al., 2011
petco2_pchip = interp1(pkTime_s_clean, pkVals_clean, t_vol, 'pchip', NaN); % Interpolate the clean peaks to the MRI TRs using piecewise cubic Hermite interpolating polynomial (pchip)
petco2_pchip = fillmissing(petco2_pchip, 'nearest'); % Fill missing values using linear interpolation

% Optional check for comparison with Domingos et al, 2025
 petco2_linear = interp1(pkTime_s_clean, pkVals_clean, t_vol, 'linear', NaN); % Interpolate the clean peaks to the MRI TRs using linear interpolation
 petco2_linear = fillmissing(petco2_linear, 'nearest'); % Fill missing values using linear interpolation

 %3C. Sanity check
fprintf("length of the PETCO2 regressor is %d \n", length(petco2_pchip));
fprintf("number of NaN values in the PETCO2 regressor is %d \n", sum(isnan(petco2_pchip)));
fprintf("correlation between pchip and linear interpolation is %.3f \n", corr(petco2_pchip, petco2_linear));
fprintf("range of the PETCO2 regressor is %.3f \n", min(petco2_pchip, [], 'omitnan'), max(petco2_pchip, [], 'omitnan'));

%3D. Plot the raw CO2 data, the clean peaks, and the interpolated PETCO2 regressor

figure;
subplot(2, 1, 1);
plot(time_valid, co2_valid, 'Color', [0.7, 0.7, 0.7]); 
hold on;
plot(t_vol, petco2_pchip, 'r-', 'LineWidth', 1.5);
subplot(2,1,2);
plot(t_vol, petco2_pchip, 'r-', 'LineWidth', 1.5);

%% STEP 4: CONVOLVE THE PETCO2 REGRESSOR WITH A HEMODYNAMIC RESPONSE FUNCTION (HRF)

% 4A. Define the HRF parameters and generate the HRF

hrfType = 'single'; % proceed with single gamma HRF for now, but can be changed to double gamma if needed
% Murphy et al., 2011 used double gamma HRF, but Domingos et al., 2025 reported that single gamma was better than double gamma

p1 = 6; % Time to peak of the response (in seconds)
p3 = 1; % Dispersion of the response (in seconds)
u = (0:ceil(32/TR))'; % Time vector for the HRF (in seconds)
hrf = spm_Gpdf(u, p1 /p3, TR / p3); % Generate the HRF using the SPM gamma probability density function
hrf = hrf / sum(hrf); % Normalize the HRF to have unit area

t_hrf = (0:numel(hrf)-1)' * TR; % Time vector for the HRF (in seconds)

% 4B. Demean & Convolve the PETCO2 regressor with the HRF

petco2_dm = petco2_pchip - mean(petco2_pchip, 'omitnan'); % Demean the PETCO2 regressor
petco2conv_hrf = conv(petco2_dm, hrf); % Convolve the demeaned PETCO2 regressor with the HRF
petco2conv_hrf = petco2conv_hrf(1:nvols); % Truncate the convolved signal to match the original length

% 4C. Create a temporal derivative of the convolved PETCO2 regressor (Murphy et al., 2011) / z-score the convolved PETCO2 regressors
% The temporal derivatevs is included to accoun the for the hemodynamic delay between the PETCO2 regressor and the BOLD signal. 

petco2_td = gradient(petco2conv_hrf, TR); % Compute the temporal derivative of the convolved PETCO2 regressor
z_petco2 = (petco2conv_hrf - mean(petco2conv_hrf, 'omitnan')) / std(petco2conv_hrf, 'omitnan'); % Z-score the convolved PETCO2 regressor
z_petco2_td = (petco2_td - mean(petco2_td, 'omitnan')) / std(petco2_td, 'omitnan'); % Z-score the temporal derivative of the convolved PETCO2 regressor

% Visual Check: Plot the HRF, the convolved PETCO2 regressor, and its temporal derivative
figure;
subplot(3, 1, 2);
plot(t_vol, petco2_dm / std(petco2_dm), 'Color', [0.7 0.7 0.7], 'LineWidth', 1); hold on;
plot(t_vol, z_petco2, 'b-', 'LineWidth', 1.5);
xlim([0 300]);  % Zoom first 5 min so you can clearly see the ~6 s HRF shift!
legend('Raw PETCO2 (z)', 'Convolved PETCO2 (z)');

subplot(3, 1, 3);
plot(t_vol, z_petco2,    'b-', 'LineWidth', 1.5); hold on;
plot(t_vol, z_petco2_td, 'r-', 'LineWidth', 1.0);
xlim([0 300]);
legend('Convolved PETCO2 (z)', 'Temporal derivative (z)');
xlabel('Time (s)');

%% STEP 5: CCOLLINEARITY CHECK WITH TASK BLOCKS

% 5A. Load the task block design file (merged events file)
% Load the *_merged.tsv file representing the block design of the task.
% This file should contain the onset times and durations of the task blocks in seconds.
% One file per run is expected for each subject. 

eventFile = fullfile(origDir, 'sub-h017_ses-mri01_task-BREATH_run-2_events_merged.tsv');
events = readtable(eventFile, 'FileType', 'text', 'Delimiter', '\t');

% 5B. Create a task block regressor convolved with the HRF like in SPM. 
% This is done to check for collinearity between the PETCO2 regressor and the task blocks.

hrfTask = spm_hrf(TR); % double gamma HRF for the task blocks

condNames = {'REST', 'PACED', 'LOADED'}; 
X_task = zeros(nvols, numel(condNames)); % Initialize the task design matrix

for  c = 1:numel(condNames)
    box = zeros(nvols, 1); % Initialize the boxcar regressor for the current condition
    cRows = strcmpi(events.trial_type, condNames{c}); % Find the rows corresponding to the current condition
    onsets = events.onset(cRows); % Get the onset times for the current condition
    durations = events.duration(cRows); % Get the durations for the current condition
    for b = 1:numel(onsets)
        box(t_vol >= onsets(b) & t_vol < onsets(b) + durations(b)) = 1; % Create the boxcar regressor for the current condition
    end
    convBox = conv(box, hrfTask); % Convolve the boxcar regressor with the HRF
    X_task(:, c) = convBox(1:nvols); % Store the convolved regressor in the design matrix
end

% 5C. Check for collinearity between the PETCO2 regressor and the task blocks
% Compute the correlation between the PETCO2 regressor and each task block regressor

R_petco2 = [z_petco2, z_petco2_td]; % Combine the PETCO2 regressor and its temporal derivative
corrMAt = corr(R_petco2, X_task); % Compute the correlation matrix between the PETCO2 regressors and the task block regressors

fprintf('Correlation between PETCO2 regressor and task blocks:\n');
for c = 1:numel(condNames)
    fprintf('  %-7s | r(PETCO2) = %+.3f | r(PETCO2_td) = %+.3f\n', ...
    condNames{c}, corrMAt(1, c), corrMAt(2, c));
end

% 5D. Visualize the PETCO2 regressor and the task blocks
figure; hold on;
yl = [-3.5, 3.5];
condColors = struct('REST', [0.90 0.90 0.90], 'PACED', [0.80 0.90 1.00], 'LOADED', [1.00 0.88 0.75]);

for b = 1:height(events)
    cName = upper(strtrim(char(events.trial_type(b))));
    if isfield(condColors, cName)
        x0 = events.onset(b);
        x1 = x0 + events.duration(b);
        patch([x0 x1 x1 x0], [yl(1) yl(1) yl(2) yl(2)], condColors.(cName), ...
            'EdgeColor', 'none', 'FaceAlpha', 0.6);
    end
end

plot(t_vol, z_petco2, 'k-', 'LineWidth', 1.5);
ylim(yl); xlim([0 t_vol(end)]);
xlabel('Time (s)'); ylabel('Convolved PETCO_2 (z-score)');
title('Convolved PETCO_2 overlaid on REST (gray), PACED (blue), LOADED (orange)');
grid on;

    
%% STEP 6: SAVE AND EXPORT THE PETCO2 REGRESSORS

% 6A. Create the regressor matrix

R = [z_petco2, z_petco2_td]; % matrix (exact nvols rows, 0 NaN)
names = {'PETCO2', 'PETCO2_td'};

% 6B. Safety check to scan for non-correct regresor (different lenghts / NaN)

assert(size(R,1) == nvols, 'Row count of R (%d) does not match the nvols (%d)!', size (R,1), nvols);
assert(~any(isnan(R(:))) && ~any(isinf(R(:))), 'R contains NaN or Inf values')

% 6C. Save both .mat file and .txt file
% .txt file is easy to combine with the PhysIO regressor. 
% Main idea is to creat for the GLM a unique .txt file to convert into R matrix for matlab

outMatFile = fullfile (origDir, sprintf('%s_PETCO2_regressor_SPM.mat', runID));
outTxtFile = fullfile (origDir, sprintf('%s_PETCO2_regressor_.txt', runID));

save(outMatFile, 'R', 'names', 'petco2_pchip', 'hrf', 'hrfType', 'corrMAt', 'condNames');
writematrix(R, outTxtFile, 'Delimiter', '\t');

fprintf('\nSaved SPM regressors (%d vols x %d cols):\n  %s\n  %s\n', ...
    size(R, 1), size(R, 2), outMatFile, outTxtFile);
