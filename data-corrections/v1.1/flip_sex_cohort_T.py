"""
Purpose : Swap sex coding (1 <-> 2) for contributor_code = T
File    : ClinicalV1.1_anonymized.csv
Location: /mnt/vm-shared-storage/GNPC-HDS/gnpc-harmonized-v1.1
Reason  : Sex was coded in reverse for cohort T
Notes   : Values other than 1/2 (-1, blank, etc.) are left unchanged.
          The original is backed up before editing. Run only once:
          a second run swaps the values back.
"""
import hashlib
import shutil
from datetime import datetime
from pathlib import Path

import pandas as pd

# Everything is read from and written to the folder this script is saved in
FOLDER = Path(__file__).resolve().parent
FILE = FOLDER / "ClinicalV1.1_anonymized.csv"
COHORT = "T"
SEX_COL = "sex"
SEX_LABELS = {"1": "Male", "2": "Female"}   # check against the data dictionary


def md5(path):
    return hashlib.md5(path.read_bytes()).hexdigest()


def sex_counts(series):
    s = series.str.strip()
    out = {label: int((s == code).sum()) for code, label in SEX_LABELS.items()}
    out["Other/missing"] = int((~s.isin(SEX_LABELS.keys())).sum())
    out["Total"] = len(s)
    return out


def fmt(title, counts):
    return f"{title:<28}" + "  ".join(f"{k}: {v}" for k, v in counts.items())


if not FILE.exists():
    raise SystemExit(f"Can't find {FILE}. Is this script saved in the same folder as the CSV?")

stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
backup = FOLDER / f"{FILE.stem}_backup_{stamp}.csv"
shutil.copy2(FILE, backup)
md5_before = md5(FILE)

df = pd.read_csv(FILE, dtype=str, keep_default_na=False)
original = df.copy()
mask = df["contributor_code"].str.strip() == COHORT

all_before = sex_counts(df[SEX_COL])
t_before = sex_counts(df.loc[mask, SEX_COL])

# Simultaneous swap
sex = df[SEX_COL].str.strip()
df.loc[mask, SEX_COL] = sex[mask].map({"1": "2", "2": "1"}).fillna(df.loc[mask, SEX_COL])

all_after = sex_counts(df[SEX_COL])
t_after = sex_counts(df.loc[mask, SEX_COL])

# ---- Checks (script stops before saving if any fail) ----
m, f = SEX_LABELS["1"], SEX_LABELS["2"]
assert t_before[m] == t_after[f] and t_before[f] == t_after[m], "Cohort T counts did not swap exactly"
assert t_before["Other/missing"] == t_after["Other/missing"], "Cohort T other/missing changed"
assert all_before[m] + all_before[f] == all_after[m] + all_after[f], "Dataset male+female total changed"
assert all_after[m] - all_before[m] == t_after[m] - t_before[m], "Changes found outside cohort T"
assert df.loc[~mask].equals(original.loc[~mask]), "Rows outside cohort T were modified"
assert len(df) == len(original), "Row count changed"

df.to_csv(FILE, index=False)

summary = "\n".join([
    fmt("ALL rows  - before:", all_before),
    fmt("ALL rows  - after:", all_after),
    fmt(f"Cohort {COHORT}  - before:", t_before),
    fmt(f"Cohort {COHORT}  - after:", t_after),
])

log = f"""Run: {datetime.now():%Y-%m-%d %H:%M:%S}
Script: {Path(__file__).name}
File: {FILE}
Backup: {backup}
Change: {SEX_COL} 1<->2 where contributor_code = {COHORT}
Rows in cohort {COHORT}: {int(mask.sum())} of {len(df)}

{summary}

All checks passed.
MD5 before: {md5_before}
MD5 after:  {md5(FILE)}
"""
(FOLDER / f"flip_sex_cohort_T_log_{stamp}.txt").write_text(log)
print(log)
