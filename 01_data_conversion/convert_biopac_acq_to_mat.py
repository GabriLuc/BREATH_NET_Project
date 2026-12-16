"""
===============================================================================
TUTORIAL & CONVERTER: BIOPAC AcqKnowledge (.acq) -> BreathNet MATLAB (.mat)
Study: Unravelling the Neural Network of Breathing (BreathNet / DM1)
===============================================================================

WHY THIS SCRIPT EXISTS
----------------------
In P:\\3024015.01\\logs\\sub-*, each subject's BIOPAC functional runs are stored
as MATLAB 5.0 (.mat) files named:
  - Biopac_sess1_orig.mat  (and Biopac_sess2_orig.mat)
  - Biopac_sess1.mat       (and Biopac_sess2.mat)

For DM1 patients recorded WITHOUT EMG (sub-m001 .. sub-m012), the raw BIOPAC
.acq file (AcqKnowledge 5.x, format v133) contains 5 channels at 10,000 Hz:
  Col 1 : Flow - TSD117 - Medium-flow Pneumotach  (Liters/sec)
  Col 2 : O2 - O2100C                             (%O2)
  Col 3 : CO2 - CO2100C                           (%CO2)
  Col 4 : Balloon                                 (cm H20)
  Col 5 : Trigger MRI                             (Volts)

How the two .mat files in P:\\3024015.01\\logs\\sub-m* relate to each other:
  1. Biopac_sessX_orig.mat  -> Direct 5-column export [N x 5 double]
     Used directly by lagEst_Align.m (and BM_Workflow_final.m), which reads:
       col 1 = Flow, col 2 = O2, col 3 = CO2, col 4 = Balloon, col 5 = Trigger.
  2. Biopac_sessX.mat       -> 7-column padded version [N x 7 double]
     Cols 1-2 are zeros (placeholders for the 2 EMG channels recorded in
     healthy controls), and Cols 3-7 are [Flow, O2, CO2, Balloon, Trigger].
     This matches sub-m001 .. sub-m011 on P:\\3024015.01\\logs so both legacy
     scripts (expecting cols 3:7) and lagEst_Align.m work without changes.

If you run this script on a Healthy Control .acq file (11 channels WITH EMG,
where cols 3:7 are Flow..Trigger), it automatically detects that and saves:
  - Biopac_sessX.mat       -> Full 11-column matrix [N x 11 double]
  - Biopac_sessX_orig.mat  -> Extracted 5-column matrix [N x 5 double] (cols 3:7)

MATLAB VARIABLES WRITTEN (identical to AcqKnowledge MATLAB export)
------------------------------------------------------------------
  data         : [N x C double]  Physiological time series (float64)
  isi          : [1 x 1 double]  Inter-sample interval = 0.1 (for 10,000 Hz)
  isi_units    : [1 x 2 char]    'ms'
  labels       : [K x L char]    Channel names (2D space-padded char matrix)
  units        : [K x U char]    Channel units (2D space-padded char matrix)
  start_sample : [1 x 1 double]  0

HOW TO RUN THIS SCRIPT
----------------------
Option A (Recommended, zero setup using uv):
  uv run --with bioread --with scipy python convert_biopac_acq_to_mat.py

Option B (Using your project .venv after installing dependencies once):
  pip install bioread scipy numpy
  python convert_biopac_acq_to_mat.py

Option C (Command-line arguments for any future subject):
  uv run --with bioread --with scipy python convert_biopac_acq_to_mat.py ^
      --input-dir "C:\\Users\\Z531210\\BIOPAC_sub-m012" ^
      --output-dir "P:\\3024015.01\\logs\\sub-m012" ^
      --sess1 "BreathNet_P13_sess10.acq" ^
      --sess2 "BreathNet_P13_sess20.acq"
===============================================================================
"""

from __future__ import annotations

import argparse
from pathlib import Path

import bioread
import numpy as np
import scipy.io as sio


# =============================================================================
# STEP 1. DEFAULT CONFIGURATION (EDIT HERE FOR INTERACTIVE / DOUBLE-CLICK USE)
# =============================================================================

# Folder containing the raw BIOPAC .acq files
DEFAULT_INPUT_DIR = Path(r"C:\Users\Z531210\BIOPAC_files\BIOPAC_sub-h030\H32_BIOPAC")

# Output folder for the converted Biopac_sess*.mat files.
# Tip: Once verified, copy the .mat files into P:\3024015.01\logs\sub-m012\
# (or set DEFAULT_OUTPUT_DIR directly to that folder).
DEFAULT_OUTPUT_DIR = Path(r"C:\Users\Z531210\BIOPAC_files\BIOPAC_sub-h030\H32_BIOPAC")

# Map each functional session name to its corresponding .acq filename.
# Note: BreathNet_P13_struct.acq is the structural T1 scan (no fMRI triggers)
# and is intentionally NOT included in the functional run conversion.
DEFAULT_SESSION_FILES = {
    "sess1": "BreathNet_H32_sess10.acq",
    "sess2": "BreathNet_H32_sess20.acq",
}

# Compression setting for MATLAB 5.0 (.mat) output files:
#   - True  : Compact (~80 MB per file, MATLAB save -v7 default)
#   - False : Uncompressed (~430 MB for 5-ch, slightly faster to load in MATLAB)
# Note: In P:\3024015.01\logs\sub-m*, Biopac_sessX.mat is compressed (~80 MB)
# while Biopac_sessX_orig.mat is uncompressed (~435 MB). MATLAB load() reads
# both identically.
COMPRESS_STANDARD_MAT = True
COMPRESS_ORIG_MAT = True


# =============================================================================
# STEP 2. HELPER FUNCTIONS FOR ACQ PARSING, QC & MATLAB FORMATTING
# =============================================================================

def to_matlab_char_matrix(strings: list[str]) -> np.ndarray:
    """
    Convert a list of Python strings into a 1D fixed-width Unicode array
    (dtype '<U<max_len>').

    When passed to scipy.io.savemat(), a 1D '<U<max_len>' array is stored as a
    2D MATLAB char matrix of size [num_strings x max_len] right-padded with
    spaces — matching AcqKnowledge's native 'labels' and 'units' variables.
    """
    cleaned = [s.rstrip("\x00") for s in strings]
    max_len = max((len(s) for s in cleaned), default=1)
    padded = [s.ljust(max_len) for s in cleaned]
    return np.array(padded, dtype=f"<U{max_len}")


def print_channel_qc(
    acq_path: Path,
    acq_data: bioread.Datafile,
    trigger_col_idx: int,
    expected_tr_s: float = 1.0,
) -> None:
    """
    Print a quality-control summary of all channels and MRI trigger pulses
    (using the exact same midpoint threshold logic as lagEst_Align.m).
    """
    fs = float(acq_data.samples_per_second)
    n_samples = len(acq_data.channels[0].data)
    duration_s = n_samples / fs

    print(f"\n--- QC Summary: {acq_path.name} ---")
    print(f"  Sampling rate : {fs:.1f} Hz (isi = {1000.0 / fs:.4g} ms)")
    print(f"  Samples       : {n_samples:,} ({duration_s:.2f} s / {duration_s / 60:.2f} min)")
    print(f"  Channels ({len(acq_data.channels)}):")

    for idx, ch in enumerate(acq_data.channels, start=1):
        vals = np.asarray(ch.data, dtype=np.float64)
        n_nans = int(np.isnan(vals).sum())
        print(
            f"    Col {idx:2d}: {ch.name:<42s} [{ch.units:<10s}] "
            f"min={np.nanmin(vals):8.4f}, max={np.nanmax(vals):8.4f}, NaNs={n_nans}"
        )

    # Check MRI trigger pulses (mirrors lagEst_Align.m trigger detection)
    trig = np.asarray(acq_data.channels[trigger_col_idx].data, dtype=np.float64)
    trig_range = float(np.nanmax(trig) - np.nanmin(trig))
    if trig_range < 1.0:
        print(
            f"  [WARNING] Trigger channel range is only {trig_range:.4f} V — "
            "this may be a structural scan or missing MRI triggers!"
        )
        return

    threshold = float(np.nanmin(trig)) + 0.5 * trig_range
    high = trig > threshold
    rising_edges = np.where(np.diff(np.concatenate(([False], high)).astype(np.int8)) == 1)[0]

    if len(rising_edges) >= 2:
        intervals_s = np.diff(rising_edges) / fs
        valid_pct = 100.0 * float(np.mean(np.abs(intervals_s - expected_tr_s) <= 0.010))
        print(
            f"  MRI Triggers  : {len(rising_edges)} pulses "
            f"({len(rising_edges) - 1} intervals, median TR={np.median(intervals_s):.4f} s, "
            f"{valid_pct:.1f}% within {expected_tr_s:.1f} s +/- 10 ms)"
        )
    else:
        print(f"  [WARNING] Fewer than 2 MRI trigger pulses detected ({len(rising_edges)}).")


def build_mat_dict(
    data_matrix: np.ndarray,
    channel_names: list[str],
    channel_units: list[str],
    fs_hz: float,
) -> dict[str, object]:
    """
    Assemble the exact dictionary of MATLAB variables produced by AcqKnowledge
    and stored in P:\\3024015.01\\logs\\sub-*\\Biopac_sess*.mat.
    """
    isi_ms = 1000.0 / float(fs_hz)  # 0.1 ms for 10,000 Hz
    return {
        "data": np.ascontiguousarray(data_matrix, dtype=np.float64),
        "isi": np.array([[isi_ms]], dtype=np.float64),
        "isi_units": "ms",
        "labels": to_matlab_char_matrix(channel_names),
        "start_sample": np.array([[0.0]], dtype=np.float64),
        "units": to_matlab_char_matrix(channel_units),
    }


def convert_single_session(
    acq_path: Path,
    output_dir: Path,
    session_tag: str,
    compress_standard: bool = COMPRESS_STANDARD_MAT,
    compress_orig: bool = COMPRESS_ORIG_MAT,
) -> tuple[Path, Path]:
    """
    Read one BIOPAC .acq file and write both:
      1. Biopac_<session_tag>_orig.mat  (5-column [Flow, O2, CO2, Balloon, Trigger])
      2. Biopac_<session_tag>.mat       (7-column zero-padded for 5-ch DM1 files,
                                         or full 11-column for 11-ch HC files)
    """
    if not acq_path.exists():
        raise FileNotFoundError(f"BIOPAC .acq file not found: {acq_path}")

    print(f"\n======================================================================")
    print(f"Reading {acq_path} ...")
    acq = bioread.read_file(str(acq_path))

    fs_hz = float(acq.samples_per_second)
    n_channels = len(acq.channels)
    sample_counts = [len(ch.data) for ch in acq.channels]

    if len(set(sample_counts)) != 1:
        raise ValueError(
            f"Channels in {acq_path.name} have mismatched sample counts: {sample_counts}"
        )

    n_samples = sample_counts[0]
    raw_names = [ch.name for ch in acq.channels]
    raw_units = [ch.units for ch in acq.channels]

    # Stack all channels into a [n_samples x n_channels] float64 matrix
    raw_matrix = np.column_stack([np.asarray(ch.data, dtype=np.float64) for ch in acq.channels])

    # Determine channel layout (5-ch DM1 without EMG vs 11-ch HC with EMG)
    if n_channels == 5:
        # DM1 recording (e.g., sub-m001 .. sub-m012):
        #   raw cols 0..4 are already [Flow, O2, CO2, Balloon, Trigger MRI]
        trigger_idx = 4

        # File 1: Biopac_sessX_orig.mat -> exact 5-column matrix [N x 5]
        orig_matrix = raw_matrix
        orig_names = raw_names
        orig_units = raw_units

        # File 2: Biopac_sessX.mat -> 7-column matrix [N x 7] with 2 leading
        # zero columns (matching sub-m001 .. sub-m011 in P:\3024015.01\logs)
        zero_emg_cols = np.zeros((n_samples, 2), dtype=np.float64)
        std_matrix = np.hstack([zero_emg_cols, raw_matrix])
        std_names = raw_names   # Matches sub-m001..sub-m011 (5xK char array)
        std_units = raw_units

    elif n_channels >= 7:
        # Healthy Control recording (11 channels with EMG in cols 1-2):
        #   raw cols 2..6 (1-based 3..7) are [Flow, O2, CO2, Balloon, Trigger MRI]
        trigger_idx = 6

        # File 1: Biopac_sessX_orig.mat -> extracted 5-column matrix [N x 5]
        core_cols = [2, 3, 4, 5, 6]
        orig_matrix = raw_matrix[:, core_cols]
        orig_names = [raw_names[i] for i in core_cols]
        orig_units = [raw_units[i] for i in core_cols]

        # File 2: Biopac_sessX.mat -> full original channel matrix
        std_matrix = raw_matrix
        std_names = raw_names
        std_units = raw_units

    else:
        raise ValueError(
            f"Unexpected channel count ({n_channels}) in {acq_path.name}. "
            "Expected 5 channels (no EMG) or >= 7 channels (with EMG)."
        )

    # Print signal & MRI trigger QC
    print_channel_qc(acq_path, acq, trigger_col_idx=trigger_idx)

    # Ensure output directory exists
    output_dir.mkdir(parents=True, exist_ok=True)

    orig_out_path = output_dir / f"Biopac_{session_tag}_orig.mat"
    std_out_path = output_dir / f"Biopac_{session_tag}.mat"

    # Save Biopac_sessX_orig.mat (5 columns -> used by lagEst_Align.m)
    print(f"  Saving {orig_out_path.name} (shape={orig_matrix.shape}, compressed={compress_orig}) ...")
    orig_dict = build_mat_dict(orig_matrix, orig_names, orig_units, fs_hz)
    sio.savemat(str(orig_out_path), orig_dict, format="5", do_compression=compress_orig)

    # Save Biopac_sessX.mat (7 columns for DM1 / full columns for HC)
    print(f"  Saving {std_out_path.name} (shape={std_matrix.shape}, compressed={compress_standard}) ...")
    std_dict = build_mat_dict(std_matrix, std_names, std_units, fs_hz)
    sio.savemat(str(std_out_path), std_dict, format="5", do_compression=compress_standard)

    print(
        f"  [OK] Wrote:\n"
        f"    - {orig_out_path} ({orig_out_path.stat().st_size / 1e6:.1f} MB)\n"
        f"    - {std_out_path} ({std_out_path.stat().st_size / 1e6:.1f} MB)"
    )
    return orig_out_path, std_out_path


# =============================================================================
# STEP 3. COMMAND-LINE INTERFACE & MAIN EXECUTION
# =============================================================================

def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Convert BIOPAC .acq files into BreathNet logs .mat format."
    )
    parser.add_argument(
        "--input-dir",
        type=Path,
        default=DEFAULT_INPUT_DIR,
        help="Directory containing the .acq files.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUTPUT_DIR,
        help="Directory where Biopac_sess*.mat files will be written.",
    )
    parser.add_argument(
        "--sess1",
        type=str,
        default=DEFAULT_SESSION_FILES["sess1"],
        help="Filename (or path) of Session 1 .acq file.",
    )
    parser.add_argument(
        "--sess2",
        type=str,
        default=DEFAULT_SESSION_FILES["sess2"],
        help="Filename (or path) of Session 2 .acq file.",
    )
    parser.add_argument(
        "--uncompressed-orig",
        action="store_true",
        help="Save Biopac_sess*_orig.mat uncompressed (~435 MB, exact byte-size match to AcqKnowledge export).",
    )
    return parser.parse_args()


def resolve_input_file(input_dir: Path, file_arg: str) -> Path:
    candidate = Path(file_arg)
    return candidate if candidate.is_absolute() else input_dir / candidate


def main() -> None:
    args = parse_args()

    sessions = {
        "sess1": resolve_input_file(args.input_dir, args.sess1),
        "sess2": resolve_input_file(args.input_dir, args.sess2),
    }

    compress_orig = not args.uncompressed_orig

    print("======================================================================")
    print("BREATHNET BIOPAC .ACQ -> .MAT CONVERTER")
    print(f"  Input directory  : {args.input_dir}")
    print(f"  Output directory : {args.output_dir}")
    print("======================================================================")

    for session_tag, acq_path in sessions.items():
        convert_single_session(
            acq_path=acq_path,
            output_dir=args.output_dir,
            session_tag=session_tag,
            compress_standard=COMPRESS_STANDARD_MAT,
            compress_orig=compress_orig,
        )

    print("\n======================================================================")
    print("ALL SESSIONS CONVERTED SUCCESSFULLY!")
    print("Next steps:")
    print("  1. Copy the generated Biopac_sess*.mat files to P:\\3024015.01\\logs\\sub-h030\\")
    print("  2. Run lagEst_Align.m (or run_BreathNet_Pipeline.m with SUBJECT_FILTER=sub-h030)")
    print("======================================================================")


if __name__ == "__main__":
    main()
