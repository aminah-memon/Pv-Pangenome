#!/usr/bin/env bash
set -euo pipefail

BAM_DIR="/mnt/storage9/amemon/Pvivax_Pangenome/Mapping_benchmarking/personalised/bams"
OUT_TSV="${BAM_DIR}/bam_qc_summary.tsv"
export TMP_DIR="${BAM_DIR}/tmp_bamstats"

mkdir -p "${TMP_DIR}"

echo "==> Running bamstats (-c 2) across all *.sorted.bam..."
find "${BAM_DIR}" -maxdepth 1 -name "*.sorted.bam" -size +0c | sort | xargs -n 1 -P 8 bash -c '
    bam="$1"
    sample=$(basename "${bam}" .sorted.bam)
    if ! bamstats -i "${bam}" -c 2 -o "${TMP_DIR}/${sample}.json"; then
        echo "WARNING: bamstats failed on ${sample}" >&2
    fi
' _

echo "==> Summarizing into ${OUT_TSV}..."
python3 - "${TMP_DIR}" "${OUT_TSV}" << 'PY'
import glob, json, os, sys

tmp_dir = sys.argv[1]
out_tsv = sys.argv[2]

def hist_stats(hist):
    """Compute weighted mean and median from a {bin_str: count} histogram dict."""
    if not isinstance(hist, dict) or not hist:
        return 0.0, 0
    items = sorted((int(k), v) for k, v in hist.items() if isinstance(v, (int, float)) and v > 0)
    total = sum(v for _, v in items)
    if total == 0:
        return 0.0, 0
    mean = sum(k * v for k, v in items) / total
    cum, med = 0, 0
    for k, v in items:
        cum += v
        if cum >= total / 2:
            med = k
            break
    return round(mean, 1), med

def extract_scalars(d, parent="", out=None):
    """Extract scalar metrics while skipping per-base histogram maps."""
    if out is None:
        out = {}
    skip_hist = {"insert_sizes", "lengths", "qualities", "mapq", "base_qualities", "mismatches", "deletions", "insertions", "clipping"}
    for k, v in d.items():
        key = f"{parent}.{k}" if parent else k
        if k in skip_hist:
            continue
        if isinstance(v, dict):
            if v and all(str(subk).isdigit() for subk in v.keys()):
                out[f"{key}_sum"] = sum(val for val in v.values() if isinstance(val, (int, float)))
            else:
                extract_scalars(v, key, out)
        elif isinstance(v, (int, float, str, bool)):
            out[key] = round(v, 4) if isinstance(v, float) else v
    return out

rows, all_keys, seen = [], [], set()

for path in sorted(glob.glob(os.path.join(tmp_dir, "*.json"))):
    sample = os.path.basename(path)[:-5]
    with open(path) as f:
        data = json.load(f)

    gen = data.get("general", {})
    reads = gen.get("reads", {})
    pairs = gen.get("pairs", {})

    tot_r = reads.get("total", 0)
    map_r = sum(reads.get("mapped", {}).values()) if isinstance(reads.get("mapped"), dict) else 0
    tot_p = pairs.get("total", 0)
    map_p = sum(pairs.get("mapped", {}).values()) if isinstance(pairs.get("mapped"), dict) else 0
    ins_mean, ins_med = hist_stats(pairs.get("insert_sizes", {}))

    row = {
        "Reads_Total": tot_r,
        "Reads_Mapped": map_r,
        "Reads_Mapped_Pct": round(map_r / tot_r * 100, 2) if tot_r else 0.0,
        "Pairs_Total": tot_p,
        "Pairs_Mapped": map_p,
        "Pairs_Mapped_Pct": round(map_p / tot_p * 100, 2) if tot_p else 0.0,
        "Insert_Size_Mean": ins_mean,
        "Insert_Size_Median": ins_med,
    }
    row.update(extract_scalars(data))

    for k in row:
        if k not in seen:
            seen.add(k)
            all_keys.append(k)
    rows.append((sample, row))

with open(out_tsv, "w") as out:
    out.write("\t".join(["Sample"] + all_keys) + "\n")
    for sample, row in rows:
        out.write("\t".join([sample] + [str(row.get(k, "NA")) for k in all_keys]) + "\n")

print(f"==> Wrote {len(rows)} samples x {len(all_keys)} summary columns to {out_tsv}")
PY

rm -rf "${TMP_DIR}"

