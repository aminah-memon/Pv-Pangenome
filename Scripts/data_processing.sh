#!/usr/bin/env bash

# =================================================================================
# Description: Downloads and processes the Pv global isolates for mapping to PvPan
# - Using the Pv4 MalariaGen dataset (data in /mnt/storage9/amemon/vivax/Pv4_MalariaGen_Dataset)
# 1) Fws filter of sample IDs from MalariaGen metadata
# 2) Downloading the filtered fastqs from ENA using aspera
# 3) Trimming the fastqs with fastp
# 4) Remove host contamination with hostile
# =================================================================================

# ------------------------------------------------------------------------------
# 1. Fws filter of sample IDs from MalariaGen metadata
# ------------------------------------------------------------------------------

#Step 1.
#--------

DIR="/mnt/storage9/amemon/vivax/Pv4_MalariaGen_Dataset/data_info"

awk '
  NR==FNR { valid[$1]=1; next }
  ($1 in valid) && ($2 + 0 > 0.95) { print $1 }
' "$DIR/Pv4_Samples.txt" "$DIR/Pv4_fws.txt" > "$DIR/0.95_Fws.txt"

# Verify count and preview
wc -l "$DIR/0.95_Fws.txt"
head -n 5 "$DIR/0.95_Fws.txt"

#Step 2.
#--------

python3 - << 'EOF'
import pandas as pd

base = "/mnt/storage9/amemon/vivax/Pv4_MalariaGen_Dataset/data_info"
samples_file = f"{base}/0.95_Fws_Samples.txt"
meta_file    = f"{base}/Pv4_metadata.xlsx"
out_file     = f"{base}/0.95_Fws_Samples_with_ENA.tsv"

# Load filtered samples
samples = pd.read_csv(samples_file, header=None, names=["Sample"])["Sample"].astype(str).str.strip()

# Load metadata (col 1 = Sample, col 9 = ENA)
meta = pd.read_excel(meta_file)
meta_sub = meta.iloc[:, [0, 8]].copy()
meta_sub.columns = ["Sample", "ENA"]
meta_sub["Sample"] = meta_sub["Sample"].astype(str).str.strip()
meta_sub["ENA"]    = meta_sub["ENA"].fillna("NA").astype(str).str.strip()

# Collapse multiple rows per sample into comma-separated ENA runs if needed
meta_grouped = (
    meta_sub.groupby("Sample", as_index=False)["ENA"]
    .agg(lambda x: ",".join(dict.fromkeys(v for v in x if v not in ("", "NA", "nan"))))
)

# Merge preserving sample order
merged = pd.DataFrame({"Sample": samples}).merge(meta_grouped, on="Sample", how="left")
merged["ENA"] = merged["ENA"].replace("", pd.NA).fillna("NA")

merged.to_csv(out_file, sep="\t", index=False, header=False)
matched = (merged["ENA"] != "NA").sum()
print(f"Wrote {len(merged)} samples ({matched} matched) to {out_file}")
EOF

# ------------------------------------------------------------------------------
# 2. Downloading the filtered fastqs from ENA using get)ena
# ------------------------------------------------------------------------------

#Step 1: Generate Sample-Level Batchs & ENA Run Lists
#--------------------------------------------------------------
# - splitting the sample list (>0.95 Fws) into batches as not enough storage is available, will do it in batches of ~100

python3 - << 'EOF'
import os
import pandas as pd

base = "/mnt/storage9/amemon/vivax/Pv4_MalariaGen_Dataset/data_info"
samples_tsv = f"{base}/0.95_Fws_Samples_with_ENA.tsv"
batch_dir   = f"{base}/batches"
os.makedirs(batch_dir, exist_ok=True)

df = pd.read_csv(samples_tsv, sep="\t", header=None, names=["Sample", "ENA"])
df = df[df["ENA"].notna() & (df["ENA"] != "NA")].reset_index(drop=True)

batch_size = 100
for start in range(0, len(df), batch_size):
    end = min(start + batch_size, len(df))
    batch_name = f"batch_{start}-{end}"
    sub = df.iloc[start:end]

    # 1. Sample-to-ENA mapping for this batch (used for fastp, hostile, and @RG mapping)
    sub.to_csv(f"{batch_dir}/{batch_name}_samples.tsv", sep="\t", index=False, header=False)

    # 2. Flat list of all ENA run accessions for this batch (1 per line for get_ena)
    runs = (
        sub["ENA"].str.split(",")
        .explode()
        .str.strip()
        .loc[lambda s: s != ""]
        .drop_duplicates()
    )
    runs.to_csv(f"{batch_dir}/{batch_name}_ena.txt", index=False, header=False)
    print(f"{batch_name}: {len(sub)} samples -> {len(runs)} ENA runs")
EOF

#Step 2: Parameterised Batch Processing Script
#--------------------------------------------------------------

# screen -r ena

cd /mnt/storage12/amemon/PvPan_Vivax_Samples/fastqs
get_ena /mnt/storage12/amemon/PvPan_Vivax_Samples/SAMPLE_IDS.txt

#------------------------------

# 1. Identify missing, tiny (<10KB), or gzip-corrupted raw FASTQs
python3 - << 'EOF'
import os

ACC_FILE = "/mnt/storage12/amemon/PvPan_Vivax_Samples/accessions.txt"
FASTQ_DIR = "/mnt/storage12/amemon/PvPan_Vivax_Samples/fastqs"

with open(ACC_FILE, "r") as f:
    accessions = [line.strip().split()[0] for line in f if line.strip() and not line.lower().startswith("run")]

accessions = list(dict.fromkeys(accessions))

complete = []
missing_both = []
missing_r1 = []
missing_r2 = []
empty_or_tiny = []
expected_files = set()

for acc in accessions:
    r1 = os.path.join(FASTQ_DIR, f"{acc}_1.fastq.gz")
    r2 = os.path.join(FASTQ_DIR, f"{acc}_2.fastq.gz")
    expected_files.update([f"{acc}_1.fastq.gz", f"{acc}_2.fastq.gz"])

    has_r1 = os.path.isfile(r1)
    has_r2 = os.path.isfile(r2)

    if not has_r1 and not has_r2:
        missing_both.append(acc)
    elif not has_r1:
        missing_r1.append(acc)
    elif not has_r2:
        missing_r2.append(acc)
    else:
        if os.path.getsize(r1) < 1024 or os.path.getsize(r2) < 1024:
            empty_or_tiny.append(acc)
        else:
            complete.append(acc)

all_dir_files = {fn for fn in os.listdir(FASTQ_DIR) if fn.endswith(".fastq.gz")}
extra_files = sorted(all_dir_files - expected_files)

print(f"Total unique accessions in list : {len(accessions)}")
print(f"Complete valid pairs (_1 & _2)  : {len(complete)}")
print(f"Missing BOTH _1 and _2          : {len(missing_both)}")
print(f"Missing ONLY _1                 : {len(missing_r1)}")
print(f"Missing ONLY _2                 : {len(missing_r2)}")
print(f"Empty / <1KB truncated pairs    : {len(empty_or_tiny)}")
print(f"Extra .fastq.gz not in list     : {len(extra_files)}")

if missing_both:
    print("\nSample missing both:", missing_both[:10])
if missing_r1:
    print("Missing _1:", missing_r1)
if missing_r2:
    print("Missing _2:", missing_r2)
if empty_or_tiny:
    print("Empty/tiny:", empty_or_tiny)

incomplete = missing_both + missing_r1 + missing_r2 + empty_or_tiny
if incomplete:
    out_missing = "/mnt/storage12/amemon/PvPan_Vivax_Samples/missing_accessions.txt"
    with open(out_missing, "w") as out:
        out.write("\n".join(incomplete) + "\n")
    print(f"\nSaved {len(incomplete)} incomplete/missing accessions -> {out_missing}")
EOF

# ------------------------------------------------------------------------------
# 3. Trimming the fastqs with fastp
# ------------------------------------------------------------------------------

DIR="/mnt/storage12/amemon/PvPan_Vivax_Samples/fastqs"
mkdir -p "/mnt/storage12/amemon/PvPan_Vivax_Samples/trimmed" "/mnt/storage12/amemon/PvPan_Vivax_Samples/logs"

ls "$DIR"/*_1.fastq.gz | xargs -n 1 basename | sed 's/_1\.fastq\.gz$//' | xargs -I {} -P 4 bash -c '
  DIR="/mnt/storage12/amemon/PvPan_Vivax_Samples/fastqs"
  OUT_DIR="/mnt/storage12/amemon/PvPan_Vivax_Samples/trimmed"
  LOG_DIR="/mnt/storage12/amemon/PvPan_Vivax_Samples/logs"

  [ -f "$LOG_DIR/{}.done" ] && exit 0
  echo "[START] {}"
  timeout 45m fastp \
    -i "$DIR/{}_1.fastq.gz" \
    -I "$DIR/{}_2.fastq.gz" \
    -o "$OUT_DIR/{}_1.trimmed.fastq.gz" \
    -O "$OUT_DIR/{}_2.trimmed.fastq.gz" \
    -h /dev/null \
    -j /dev/null \
    --detect_adapter_for_pe \
    --thread 4 > "$LOG_DIR/{}.log" 2>&1 \
    && touch "$LOG_DIR/{}.done" \
    && echo "[DONE]  {}" \
    || { rm -f "$OUT_DIR/{}_1.trimmed.fastq.gz" "$OUT_DIR/{}_2.trimmed.fastq.gz"; echo "[FAIL]  {}"; }
'

#check all trimmed files are done

DIR="/mnt/storage9/amemon/vivax/Pv4_MalariaGen_Dataset/data_info/batches/batch_0-100_ena.txt"
OUT_DIR="/mnt/storage9/amemon/vivax/Pv4_MalariaGen_Dataset/fastq/batch_0-100"

echo "Raw R1 count:     $(ls "$DIR"/*_1.fastq.gz | wc -l)"
echo "Trimmed R1 count: $(ls "$OUT_DIR"/*_1.trimmed.fastq.gz | wc -l)"
echo "Trimmed R2 count: $(ls "$OUT_DIR"/*_2.trimmed.fastq.gz | wc -l)"

# ------------------------------------------------------------------------------
# 4. Remove host contamination with hostile
# ------------------------------------------------------------------------------

#conda activate hostile

DIR="/mnt/storage12/amemon/PvPan_Vivax_Samples"
mkdir -p "$DIR/hostile" "$DIR/hostile_logs"

cd "$DIR/hostile"

cat "$DIR/accessions.txt" | tr -d '\r' | xargs -I {} -P 4 bash -c '
  DIR="/mnt/storage12/amemon/PvPan_Vivax_Samples"
  [ -f "$DIR/hostile_logs/{}.done" ] && exit 0

  echo "[START] {}"
  hostile clean \
    --fastq1 "$DIR/trimmed/{}_1.trimmed.fastq.gz" \
    --fastq2 "$DIR/trimmed/{}_2.trimmed.fastq.gz" \
    --output "$DIR/hostile" \
    --threads 4 > "$DIR/hostile_logs/{}.log" 2>&1 \
    && touch "$DIR/hostile_logs/{}.done" \
    && echo "[DONE]  {}" \
    || echo "[FAIL]  {}"
'

#check all hostile files are done

SAMPLES_FILE="/mnt/storage9/amemon/vivax/Pv4_MalariaGen_Dataset/data_info/batches/batch_0-100_ena.txt"
OUT_DIR="/mnt/storage9/amemon/vivax/Pv4_MalariaGen_Dataset/fastq/batch_0-100"

total=0
ok=0
missing_r1=0
missing_r2=0
missing_both=0

while IFS= read -r sample || [ -n "$sample" ]; do
    # Strip trailing \r (in case of Windows line endings) and skip blank/comment lines
    sample="${sample//$'\r'/}"
    sample="$(echo "$sample" | xargs)"
    [[ -z "$sample" || "$sample" == \#* ]] && continue

    ((total++))
    r1="${OUT_DIR}/${sample}_1.trimmed.clean_1.fastq.gz"
    r2="${OUT_DIR}/${sample}_2.trimmed.clean_2.fastq.gz"

    if [[ -s "$r1" && -s "$r2" ]]; then
        ((ok++))
    elif [[ ! -s "$r1" && ! -s "$r2" ]]; then
        ((missing_both++))
        echo "MISSING BOTH: $sample"
    elif [[ ! -s "$r1" ]]; then
        ((missing_r1++))
        echo "MISSING R1:   $sample"
    else
        ((missing_r2++))
        echo "MISSING R2:   $sample"
    fi
done < "$SAMPLES_FILE"

echo "----------------------------------------"
echo "Total samples in list: $total"
echo "Complete (R1 + R2):    $ok"
echo "Missing R1 only:       $missing_r1"
echo "Missing R2 only:       $missing_r2"
echo "Missing both:          $missing_both"