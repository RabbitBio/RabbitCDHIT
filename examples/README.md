# Small protein clustering example

This example runs preprocessing and clustering on seven synthetic protein
sequences at 90% identity. It demonstrates exact duplicates, similar sequences,
and a singleton. The sequences are artificial and have no biological annotations.

## Run

Build `cdhit-preprocess` and `cdhit-mpi` using the [build instructions](../README.md#2-build).
The example also requires Bash, Python 3, and `mpirun` from the MPI implementation
used to build the binaries. MPI must support `MPI_THREAD_MULTIPLE`.

For example, with `mpicxx` and an installed oneAPI TBB:

```bash
make -j2 CC=mpicxx CXXFLAGS=-O2 tbb=yes TBB_ROOT=/opt/intel/oneapi/tbb/latest
```

Adjust `TBB_ROOT` to your installation. The bundled sorting headers currently
include TBB headers even when TBB is disabled; if compilation reports a missing
`tbb/concurrent_queue.h`, the command above supplies the required headers and
libraries.

From the repository root, run:

```bash
bash examples/run.sh
```

The script uses `-N 1 -NT 2 -T 1` for preprocessing, then reads the MPI process
count and thread count from `info.json`. For this input, clustering uses two MPI
processes with one thread each. It runs with `-c 0.9 -g 1 -fo 1`, using accurate
mode and strict input order for equal-length sequences. Default streaming mode
is retained.

Each invocation creates a new `examples/output/run.XXXXXX/` directory and prints
its full path. No input download or external dataset is needed.

## Expected result

The seven input sequences should produce three clusters:

| Representative | Members | Description |
| --- | --- | --- |
| `a_ref` | `a_ref`, `a_duplicate`, `a_variant` | 160 aa; one exact duplicate and one variant with 5 substitutions |
| `b_ref` | `b_ref`, `b_duplicate`, `b_variant` | 140 aa; one exact duplicate and one variant with 4 substitutions |
| `c_ref` | `c_ref` | 120 aa; singleton |

The script prints the cluster membership file so you can check these groups.
Each input ID should appear once, with one representative marked `*` per cluster.

| File inside the run directory | Contents |
| --- | --- |
| `clusters.txt` | Three representative sequences in FASTA format |
| `clusters.clstr` | Membership and identity information for all seven sequences |
| `preprocessed/info.json` | Preprocessing metadata and MPI configuration |
| `preprocessed/_proc*.fa` | Sorted sequence partitions used by the MPI stage |

This is a usage example, not a performance or biological-quality benchmark.
Generated files stay in the printed run directory, which can be removed after
inspection.
