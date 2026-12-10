#!/usr/bin/env bash
# Run RSeQC geneBody_coverage.py for each configured project and transcript size class.
# Usage: ./run_gene_body_subsets.sh [--config FILE] [output_dir]
# Environment: ANALYSES overrides the configured root; BED_SUFFIX (default: combined),
# JOBS (default: 4), and IMAGE (overrides [rseqc] image of the configuration file).
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
explicit_config=""
if [[ "${1:-}" == "--config" ]]; then
  [[ $# -ge 2 ]] || { echo "Missing argument for --config" >&2; exit 1; }
  explicit_config="$2"
  shift 2
fi
worker=false
if [[ "${1:-}" == "--run-one" ]]; then
  [[ $# -eq 3 ]] || { echo "Invalid worker arguments" >&2; exit 1; }
  worker=true
elif [[ $# -gt 1 || "${1:-}" == --* ]]; then
  echo "Usage: $0 [--config FILE] [output_dir]" >&2; exit 1
fi

config=""
for candidate in "$explicit_config" "${CDNA_CONFIG:-}" "config.ini" "$script_dir/config.ini"; do
  if [[ -n "$candidate" && -f "$candidate" ]]; then config="$candidate"; break; fi
done
[[ -n "$config" ]] || { echo "No configuration file found. Copy config.example.ini to config.ini, or use --config / CDNA_CONFIG." >&2; exit 1; }
config="$(cd "$(dirname "$config")" && pwd)/$(basename "$config")"

# Read section entries without changing the case of project labels.
ini_entries() {
  awk -v target="$1" '
    function trim(s) { sub(/^[[:space:]]+/, "", s); sub(/[[:space:]]+$/, "", s); return s }
    /^[[:space:]]*[#;]/ || /^[[:space:]]*$/ { next }
    /^[[:space:]]*\[/ { section = $0; sub(/^[[:space:]]*\[/, "", section); sub(/\].*$/, "", section); next }
    section == target {
      pos = match($0, /[=:]/)
      if (pos) print trim(substr($0, 1, pos - 1)) "\t" trim(substr($0, pos + 1))
    }
  ' "$config"
}
ini_value() {
  ini_entries "$1" | awk -F '\t' -v key="$2" '$1 == key { print substr($0, length($1) + 2); exit }'
}

configured_analyses="$(ini_value paths analyses_dir)"
ANALYSES="${ANALYSES:-${CDNA_ANALYSES_DIR:-$configured_analyses}}"
if [[ -d "$ANALYSES" ]]; then ANALYSES="$(cd "$ANALYSES" && pwd)"; fi
reference_project="$(ini_value reference project)"
BED_STEM="$(ini_value reference bed_stem)"
bam_subdir="$(ini_value layout bam_dir)"
configured_image="$(ini_value rseqc image)"
bam_pattern="$(ini_value files bam)"
[[ -n "$ANALYSES" && -n "$reference_project" && -n "$BED_STEM" && -n "$bam_subdir" && -n "$configured_image" && -n "$bam_pattern" ]] \
  || { echo "Missing required [paths], [reference], [layout], [files] or [rseqc] entry in $config" >&2; exit 1; }
project_labels=()
project_dirs=()
while IFS=$'\t' read -r label directory; do
  [[ -n "$label" && -n "$directory" ]] || { echo "Invalid project entry in $config" >&2; exit 1; }
  project_labels+=("$label")
  project_dirs+=("$directory")
done < <(ini_entries projects)
[[ ${#project_labels[@]} -gt 0 ]] || { echo "No projects found in $config" >&2; exit 1; }
bam_dir() {
  local index
  for ((index=0; index<${#project_labels[@]}; index++)); do
    if [[ "${project_labels[index]}" == "$1" ]]; then
      printf '%s/%s/%s\n' "$ANALYSES" "${project_dirs[index]}" "$bam_subdir"
      return 0
    fi
  done
  echo "Project '$1' is not listed in [projects] of $config" >&2
  return 1
}
BED_DIR="$(bam_dir "$reference_project")"
BED_SUFFIX="${BED_SUFFIX:-combined}"
JOBS="${JOBS:-4}"
IMAGE="${IMAGE:-$configured_image}"
classes=(small medium large very_large)
samples=()
while IFS=$'\t' read -r _ sample_id; do
  [[ -n "$sample_id" ]] && samples+=("$sample_id")
done < <(ini_entries samples)
[[ ${#samples[@]} -gt 0 ]] || { echo "Missing [samples] in $config" >&2; exit 1; }
if [[ "$worker" == false ]]; then
  mkdir -p "${1:-gene_body_subsets_${BED_SUFFIX}}"
  OUTDIR="$(cd "${1:-gene_body_subsets_${BED_SUFFIX}}" && pwd)"
else
  : "${OUTDIR:?Worker requires OUTDIR}"
fi

command -v docker >/dev/null || { echo "docker not found" >&2; exit 1; }
docker image inspect "$IMAGE" >/dev/null 2>&1 || { echo "Docker image not available locally: $IMAGE" >&2; exit 1; }

# Check all inputs before starting any jobs.
for class in "${classes[@]}"; do
  [[ -s "$BED_DIR/${BED_STEM}.multiexonic_${class}.${BED_SUFFIX}.bed" ]] \
    || { echo "Missing or empty BED: $class" >&2; exit 1; }
done
for project in "${project_labels[@]}"; do
  for sample in "${samples[@]}"; do
    bam="$(bam_dir "$project")/${bam_pattern//\{id\}/$sample}"
    [[ -s "$bam" && -s "${bam%.bam}.bai" ]] || { echo "Missing BAM or index: $bam" >&2; exit 1; }
  done
done
mkdir -p "$OUTDIR/logs"

run_one() {
  local project="$1" class="$2"
  local bed="$BED_DIR/${BED_STEM}.multiexonic_${class}.${BED_SUFFIX}.bed"
  local prefix="$OUTDIR/${project}_${class}"
  local log="$OUTDIR/logs/${project}_${class}.log"
  if [[ -s "${prefix}.geneBodyCoverage.txt" ]]; then
    echo "[$(date +%T)] Already complete, skipping: ${project} ${class}"
    return 0
  fi
  echo "[$(date +%T)] Starting: ${project} ${class}"
  # RSeQC writes log.txt in its working directory, so each job needs its own directory.
  # -i points to the BAM directory; RSeQC processes every BAM there.
  local work="$OUTDIR/work_${project}_${class}"
  rm -rf "$work"; mkdir -p "$work"
  if docker run --rm --user "$(id -u):$(id -g)" -w /work \
      -v "$(bam_dir "$project"):/bam:ro" -v "$bed:/ref/ref.bed:ro" -v "$work:/work" \
      "$IMAGE" geneBody_coverage.py -r /ref/ref.bed -i /bam -o "/work/${project}_${class}" \
      >"$log" 2>&1 && [[ -s "$work/${project}_${class}.geneBodyCoverage.txt" ]]; then
    mv "$work/${project}_${class}".geneBodyCoverage.* "$OUTDIR/"
    [[ -f "$work/log.txt" ]] && mv "$work/log.txt" "$OUTDIR/logs/${project}_${class}.rseqc_log.txt"
    rmdir "$work" 2>/dev/null || true
    echo "[$(date +%T)] Finished: ${project} ${class}"
  else
    echo "[$(date +%T)] FAILED: ${project} ${class} (see $log and $work)" >&2
    return 1
  fi
}

if [[ "$worker" == true ]]; then run_one "$2" "$3"; exit $?; fi

# Pass the resolved configuration to xargs workers, independent of the original lookup.
CDNA_CONFIG="$config"
export ANALYSES BED_SUFFIX JOBS IMAGE OUTDIR CDNA_CONFIG
for project in "${project_labels[@]}"; do
  for class in "${classes[@]}"; do printf '%s\0%s\0' "$project" "$class"; done
done | xargs -0 -P "$JOBS" -n 2 bash "$0" --run-one \
  || { echo "At least one run failed." >&2; exit 1; }
echo "Finished. Results in $OUTDIR (prefix <project>_<class>.geneBodyCoverage.txt)"
