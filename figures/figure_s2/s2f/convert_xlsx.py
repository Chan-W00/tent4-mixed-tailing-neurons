"""Read the EthoVision open-field exports (read-only, DATA_ROOT/inputs/F/Export Files) into one parquet table."""
import glob, os, re
import pandas as pd

SRC = "DATA_ROOT/inputs/F/Export Files"   # EthoVision XT export (read-only); archive copy: Desktop/TENT4_raw_data_claude/Figure_MEA_behaviour_mEPSC_2026-09-26/raw/ethovision
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "tracks.parquet"); os.makedirs(os.path.dirname(OUT), exist_ok=True)
frames = []
for f in sorted(glob.glob(os.path.join(SRC, "Raw data-open field-Trial*.xlsx"))):
    trial = int(re.search(r"Trial\s+(\d+)", f).group(1))
    sheets = pd.read_excel(f, sheet_name=None, header=None, skiprows=34, engine="openpyxl")
    for name, d in sheets.items():
        arena = int(re.search(r"Arena (\d+)", name).group(1))
        d = d.iloc[:, :14]
        d.columns = ["trial_time", "rec_time", "x", "y", "area", "areachange", "elong", "dist", "vel", "z_arena", "z1", "z2", "z3", "z4"]
        d = d.iloc[1:]  # units row
        d = d.apply(pd.to_numeric, errors="coerce")
        d["trial"], d["arena"] = trial, arena
        frames.append(d)
        print(trial, arena, len(d), d.x.isna().sum(), flush=True)
pd.concat(frames).to_parquet(OUT)
