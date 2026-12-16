from pathlib import Path
import pandas as pd


# ============================================================
# FILE PATHS
# ============================================================

# Folder containing this Python script
script_folder = Path(__file__).resolve().parent

# Input TSV in the same folder as the Python script
input_file = (
    script_folder
    / "sub-h014_ses-mri01_task-BREATH_run-2_events.tsv"
)

# Output will also be saved in the same folder
output_file = (
    script_folder
    / "sub-h014_ses-mri01_task-BREATH_run-2_events_merged.tsv"
)

print(f"Reading input file:\n{input_file}")

# Stop with a clear message if the file is not found
if not input_file.exists():
    raise FileNotFoundError(
        f"Input TSV file not found:\n{input_file}\n\n"
        f"Files currently present in the script folder:\n"
        + "\n".join(file.name for file in script_folder.iterdir())
    )

events = pd.read_csv(input_file, sep="\t")


# ============================================================
# LOAD THE ORIGINAL TSV FILE
# ============================================================

events = pd.read_csv(input_file, sep="\t")

# Remove accidental spaces from column names.
events.columns = [
    column.strip()
    for column in events.columns
]


# ============================================================
# FIND AND STANDARDIZE THE TRIAL-TYPE COLUMN
# ============================================================

trial_type_column = next(
    column
    for column in events.columns
    if column.lower() == "trial_type"
)

events[trial_type_column] = (
    events[trial_type_column]
    .astype(str)
    .str.strip()
    .str.upper()
)


# ============================================================
# REMOVE BREAK EVENTS
# ============================================================

is_break = (
    events[trial_type_column]
    .str.startswith("BREAK")
)

events_without_breaks = (
    events.loc[~is_break]
    .copy()
)


# ============================================================
# CONVERT IN/OUT EVENTS TO THEIR MAIN CONDITION
# ============================================================
#
# IN_PACED  and OUT_PACED  become PACED.
# IN_LOADED and OUT_LOADED become LOADED.
# REST remains REST.
# ============================================================

events_without_breaks["trial_type"] = (
    events_without_breaks[trial_type_column]
    .str.replace(
        r"^(IN_|OUT_)",
        "",
        regex=True
    )
)


# ============================================================
# CALCULATE THE END OF EACH ORIGINAL EVENT
# ============================================================

events_without_breaks["event_end"] = (
    events_without_breaks["onset"]
    + events_without_breaks["duration"]
)


# ============================================================
# MERGE THE ROWS BELONGING TO THE SAME EXPERIMENTAL BLOCK
# ============================================================
#
# Trial_nr identifies the original experimental block.
#
# For each Trial_nr:
#   onset    = onset of the first row
#   endpoint = endpoint of the last row
#   condition = PACED, LOADED, or REST
# ============================================================

merged_events = (
    events_without_breaks
    .groupby(
        "Trial_nr",
        sort=False,
        as_index=False
    )
    .agg(
        onset=("onset", "min"),
        event_end=("event_end", "max"),
        trial_type=("trial_type", "first")
    )
)


# ============================================================
# CALCULATE THE MERGED BLOCK DURATION
# ============================================================

merged_events["duration"] = (
    merged_events["event_end"]
    - merged_events["onset"]
)


# ============================================================
# KEEP ONLY THE FINAL BIDS COLUMNS
# ============================================================

merged_events = merged_events[
    [
        "onset",
        "duration",
        "trial_type"
    ]
]


# Ensure chronological ordering.
merged_events = (
    merged_events
    .sort_values("onset")
    .reset_index(drop=True)
)


# ============================================================
# SAVE THE MERGED TSV FILE
# ============================================================

merged_events.to_csv(
    output_file,
    sep="\t",
    index=False,
    float_format="%.4f"
)


# ============================================================
# DISPLAY THE RESULT
# ============================================================

print(merged_events)

print(
    f"\nMerged events file saved to:\n"
    f"{output_file.resolve()}"
)