"""vM35 rebuild (2026-10-15) of mixtail_reads_92genes.parquet from the co-author's same-strand subset
(DRS_vM35_2026-10-15/mt_downreg_subset/tails/<sample>.parquet). Same schema as the old file; checked field by field on
the shared reads: tail_length, tail_start = pa[1], tail_end = pa[2], spike_start = sk, spike_length = sl,
spike_orientation = so all identical. Reads: tail_status == "valid" (the old file held only valid reads), cortex and
hippocampus.   Writes mixtail_reads_vM35.parquet."""
from pathlib import Path
import polars as pl
# SUBSET / OUT env (2026-10-19): the 83-gene build; default = the 10-15 73-gene build
import os
T = Path(os.environ.get("SUBSET", str(Path.home() / "Desktop" / "DRS_vM35_2026-10-15" / "mt_downreg_subset"))) / "tails"
OUTN = os.environ.get("OUT", "mixtail_reads_vM35.parquet")
out = []
for f in sorted(T.glob("*.parquet")):
    s = f.stem; tissue, rest = s.split("_"); geno, rep = rest[:-1], int(rest[-1])
    d = pl.read_parquet(f).filter((pl.col("tail_status") == "valid") & pl.col("gene_name").is_not_null())   # gene_id/name null = reads the gene table does not count
    out.append(d.select("sample", "read_id", "gene_name", "tail_length",
                        tail_start=pl.col("pa").list.get(1), tail_end=pl.col("pa").list.get(2),
                        spike_start=pl.col("sk"), spike_length=pl.col("sl"), spike_orientation=pl.col("so").cast(pl.List(pl.Int32)))
                .with_columns(tissue=pl.lit(tissue), condition=pl.lit(geno), replicate=pl.lit(rep, pl.Int8),
                              genotype=pl.lit({"FL": "WT", "KO": "dCKO"}.get(geno, geno))))
d = pl.concat(out); d.write_parquet(Path(__file__).resolve().parent / OUTN)
print(dict(d.group_by("sample").len().sort("sample").iter_rows()), "genes", d["gene_name"].n_unique())
