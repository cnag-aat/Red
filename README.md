# Red
Red: an intelligent, rapid, accurate tool for detecting repeats de-novo on the genomic scale. 

This branch (`threads`) adds multi-threading of a single genome FASTA file, a
few new options and some bug fixes to Red 2.0. See
[Changes from Red 2.0](#changes-from-red-20).

## Compiling

Requirement: a C++14 compiler with OpenMP (GNU gcc 8.2 or higher, or clang
with libomp). The Makefile uses `g++`; give another compiler, and extra
flags, on the command line.

The following commands, run in `src_2.0`, make the required directories and
then the binary, which is located under the `bin` directory:

    make bin
    make

    # another compiler, more jobs
    make CXX=g++-13 -j8

`CXXFLAGS` (default `-O3 -g -Wall ...`), `CPPFLAGS` and `LDFLAGS` can be
overridden; `-std=c++14 -fopenmp` are always added. On a cluster with
modules, load a GCC module first (for example `module load GCC/14.3.0`).

## Usage

    Red -gnm genome.fa -msk masked_dir -rpt repeats_dir -frm 2 -cor 16

`-gnm` takes a directory of `.fa` files or a single FASTA file. Each input
file gives one output file per output directory, named after it
(`masked_dir/genome.msk`, `repeats_dir/genome.bed`). Run `Red` without
arguments for the full list of options.

### New and changed options

| Option | Values | Default | Meaning |
|---|---|---|---|
| `-gnm` | directory or file | required | A single FASTA file (any extension) is accepted as well as a directory of `.fa` files. |
| `-cor` | integer ≥ 1 | cores − 1 | Number of threads. Used as given: Red 2.0 ignored values ≥ the number of cores. |
| `-msk`, `-rpt`, `-sco`, `-cnd` | directory | — | Output directories (with `-gnm`) are created, with their parents, if they do not exist. |
| `-hrd` | `0` or `1` | `0` | `0`: soft-mask (repeats in lower case, the rest in upper case). `1`: hard-mask (repeats replaced by `N`). |
| `-ksm` | `0` or `1` | `0` | `1`: keep the case of the input in the masked sequences, so existing soft-masking (e.g. from RepeatMasker) is kept and Red's repeats are added to it. `0`: the sequences are written in upper case apart from Red's repeats, as in Red 2.0. |

`-ksm` only changes the masked sequences: repeats are always detected on
the upper-cased sequence, so the repeat locations do not depend on the case
of the input. With `-hrd 1 -ksm 1`, Red's repeats become `N` and the input's
lower case is kept elsewhere.

Examples:

    # soft-masked genome, keeping the masking already in the input
    Red -gnm genome.fa -msk out -cor 16 -ksm 1

    # hard-masked genome and BED file of the repeats
    Red -gnm genome.fa -msk out -rpt out -frm 2 -hrd 1 -cor 16

### Threads and memory

A single multi-FASTA file is processed in parallel: sequences are processed
largest first, and the 1-Mb segments of each sequence are split over the
threads too. There is no need to split the genome into one file per
sequence (as `Red2Ensembl.py` does). The output does not depend on the
number of threads.

On one test genome (a 256-core node), the run took 801 s on 1 thread,
153 s on 8 and 96 s on 16 threads, with no further gain at 32 or 64. Peak
memory grew from 6 GB to 24 GB at 16 threads. Red 2.0 on the same genome
split into one file per sequence took 273 s and 52 GB with 64 threads.
About 16 threads is a good choice.

`bench/bench_threads.sh genome.fa outdir "1 8 16"` builds Red 2.0 and this
version, runs both and reports wall time, peak memory, whether all thread
counts give the same output, and the base-pair overlap with Red 2.0.

## Changes from Red 2.0

- **Threads:** per-sequence and per-segment parallelism (see above), an
  exact two-state Viterbi decoder instead of the full matrix, and faster
  k-mer counting and output.
- **Thread-dependent k-mer table (output change):** Red 2.0 computed the
  expected counts of most k-mers that start with T from the wrong k-mer, and
  how many of them depended on `-cor`, so its output changed with the number
  of threads. This is fixed. The output is therefore not identical to Red
  2.0: on human chr19-22, 35.26% of the genome is masked instead of 36.24%,
  and 95.7% of the masked bases are shared (Jaccard).
- **Race condition:** the genome length used for the expected k-mer counts
  could lose updates when several files were counted at once.
- **Robustness** (adapted from
  [glennhickey/red](https://github.com/glennhickey/red)):
  - a failed write (full disk, quota, permissions) is an error with a
    non-zero exit status instead of a silently truncated file;
  - errors during the run exit with a non-zero status instead of aborting;
  - an all-N genome or sequence, empty lines and text before the first
    header no longer crash Red;
  - guards against division by zero and NaN in the HMM and the Gaussian
    mask.

## Citation

Please cite the following paper:

Girgis, H.Z. (2015) Red: an intelligent, rapid, accurate tool for
detecting repeats de-novo on the genomic scale. BMC Bioinformatics,
16, 227.
