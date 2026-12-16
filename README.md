# BREATH_NET_Project

Repository for scripts of the **BREATH-NET** project: *Unravelling the Neural Network of Breathing (Healthy Controls & DM1)*.

## Repository Structure

BREATH_NET_scripts/
├── 01_data_conversion/             # Raw BIOPAC (.acq -> .mat) & Presentation event converters
│   ├── convert_biopac_acq_to_mat.py
│   └── Presentation_events_converter.py
├── 02_physiology_breathmetrics/    # Main 3-stage HPC physiology & BreathMetrics pipeline
│   ├── run_BreathNet_Pipeline.m
│   ├── lagEst_Align.m
│   ├── Siemens_Cardiac_PhysIO.m
│   ├── breathmetric_workfl.m
│   ├── merge_BreathNet_MasterExcels.m
│   └── submit_BM_array.sh
├── 03_motion_qc/                   # Framewise displacement QC & respiratory notch filtering
│   ├── FD_MOTION_QC.m
│   └── FD_filter.m
├── 04_denoising_regressors/        # Physiological & nuisance regressors (PhysIO, PETCO2, denoising R matrix)
│   ├── PETCO2_regressor.m
│   └── createDenoisingMatrix.m
├── 05_SPM_1st_level_GLM/                     # SPM smoothing, task conditions, 1st-level GLM & t-contrasts
│   ├── TaskCondition_GLM.m
│   ├── SPM_batch_smooth.m
│   ├── SPM_batch_GLM_sub_h017_FD09.m
│   └── SPM_tContrast.m
└── archive_legacy/                 # Earlier standalone BreathMetrics / lag prototypes
    ├── BM_Workflow_final.m
    ├── BM_Workflow_O2_CO2_lag.m
    └── CO2_O2_lag_MRI_Trigger_BM_Workflow.m
```

## Running the Physiology & BreathMetrics Pipeline (Donders HPC)

```bash
cd /project/3024015.01/Script/PrePro_Den_Scripts/BREATH_NET_Project/02_physiology_breathmetrics

# Run all subjects (max 8 concurrent) + auto-merge Master Excels
bash submit_BM_array.sh

# Or run one or more specific subjects + refresh Master Excels
bash submit_BM_array.sh sub-h010 sub-h019
```
