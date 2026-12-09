#!/usr/bin/env bash
set -euo pipefail

example_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
repo_dir=$(cd -- "$example_dir/.." && pwd)

for program in cdhit-preprocess cdhit-mpi; do
    if [[ ! -x "$repo_dir/$program" ]]; then
        echo "Build $program first; see $repo_dir/README.md." >&2
        exit 1
    fi
done
for program in python3 mpirun; do
    if ! command -v "$program" >/dev/null 2>&1; then
        echo "Required command not found: $program" >&2
        exit 1
    fi
done

# Keep each run's temporary files and results in a separate directory.
mkdir -p "$example_dir/output"
run_dir=$(mktemp -d "$example_dir/output/run.XXXXXX")
cd -- "$run_dir"
echo "Example output directory: $run_dir"

# Use a small single-node configuration: two MPI ranks with one thread each.
"$repo_dir/cdhit-preprocess" \
    -i "$example_dir/proteins.fa" -N 1 -NT 2 -T 1 \
    -tmp "$run_dir/tmp_runs" -pre_out "$run_dir/preprocessed"

# Always take the clustering configuration from the preprocessing metadata.
mpi_config=$(python3 -c '
import json, sys
with open(sys.argv[1]) as handle:
    info = json.load(handle)["info"]
print(info["total_mpi_num"], info["threads_per_rank"])
' "$run_dir/preprocessed/info.json")
read -r mpi_ranks mpi_threads <<< "$mpi_config"

mpirun -np "$mpi_ranks" "$repo_dir/cdhit-mpi" \
    -i "$run_dir/preprocessed" -o "$run_dir/clusters" \
    -T "$mpi_threads" -c 0.9 -g 1 -fo 1

printf '\nRepresentative sequences: %s\n' "$run_dir/clusters.txt"
printf 'Cluster membership: %s\n\n' "$run_dir/clusters.clstr"
cat "$run_dir/clusters.clstr"
