# goose-perbase

An experimental Goose port of [Perbase](https://github.com/sstadick/perbase),
implementing **`base-depth`, `only-depth`, and `merge-adjacent`**. Depth commands
convert indexed BAM/CRAM to plain or BGZF TSV; merge-adjacent streams TSV intervals. Base-depth uses
[goose-seqair](https://github.com/sstadick/goose-seqair)'s indexed region slabs
and raw column iterator, rather than an HTSlib pileup wrapper. The application
and aggregation are Goose; BGZF decompression and base unpacking use the native
kernels supplied by its dependencies. No Rust or HTSlib runtime is needed.

**[Usage guide](https://sstadick.github.io/gooseverse/goose-perbase/) · [API reference](https://sstadick.github.io/gooseverse/goose-perbase/api/)**

**[Benchmarks and reproduction](bench/README.md)** · **[Aggregation API](API.md)**

## Build and run

Requires Goose, Python 3.11+, Clang, and CMake 3.20+. Tested with Goose
[`052dc6ff`](https://github.com/aardappel/goose/commit/052dc6ff8d749decc0346ee1bb73dc2772385115)
and Clang 18.1.3 on Linux x86-64. Runtime imports pin goose-seqair v0.4.0
(CRAI-indexed CRAM), goose-bio v0.4.2 (plain/BGZF indexed FASTA), goose-bgzf
v0.1.2, goose-io v0.3.0 and goose-bitvec v0.1.0. Goose downloads these dependencies automatically;
no sibling library checkout is needed. CI checks Linux x86-64 and ARM64 against
Rust Perbase v1.4.1, including bounds checks and ASan/UBSan.

```sh
python3 scripts/build.py
build/goose-perbase base-depth reads.bam -o depth.tsv
build/goose-perbase base-depth reads.bam -F 3848 -q 20 -Q 20 -o filtered.tsv
build/goose-perbase base-depth reads.bam -r reference.fa -o with-reference.tsv
build/goose-perbase base-depth reads.cram -r reference.fa.gz -o cram-depth.tsv
build/goose-perbase base-depth reads.bam -t 8 -m -b targets.bed -o targets.tsv
build/goose-perbase base-depth reads.bam -t 8 -Z -T 4 -L 2 -o depth.tsv.gz
build/goose-perbase base-depth --help
build/goose-perbase only-depth reads.bam -t 8 -o depth-runs.tsv
build/goose-perbase only-depth reads.bam -m --bed-format -z -o depth.bed
build/goose-perbase only-depth reads.bam -n -k -o every-base.tsv
build/goose-perbase only-depth --help
```

The build compiles generated C, native adapters, and libdeflate using
**Clang `-O3 -march=native`**. Goose's `--standalone -O2` is its source-level
inlining setting, not the native compiler's optimization level. Native binaries
target the build machine's CPU; rebuild on a different machine.

Input must be coordinate-sorted and indexed: BAM uses `reads.bam.bai`,
`reads.bam.csi`, or `reads.bai`; CRAM 3.0/3.1 uses `reads.cram.crai` or
`reads.crai` (plain or gzip/BGZF). Format detection uses file bytes, not suffix.
A reference is optional for BAM and embedded/reference-free CRAM. External-
reference CRAM requires `-r`; no reference downloading or URI fallback occurs.
FASTA requires `.fai`; BGZF FASTA additionally requires `.gzi`. Ordinary gzip
FASTA is unsupported. Output defaults to stdout; `-o -` also
selects stdout. Compression requires `-Z`, not a filename suffix. Errors exit
nonzero; a failure after processing begins may leave partial output, which must
be discarded.

## Compatibility and current limits

The compatibility target is **Perbase v1.4.1**, revision
[`213e774`](https://github.com/sstadick/perbase/commit/213e77439b2c216662528c5eebfff2d18492d025).
All its `base-depth` processing option names are accepted for indexed BAM and
CRAM 3.x. SAM/stdin alignment input, CRAM 2.x and ordinary-gzip reference FASTA
are not supported. `merge-adjacent` accepts stdin text.

BGZF reference FASTA is an extension beyond Rust v1.4.1's base-depth annotation
reader, which uses plain-file offsets even for compressed input. Its output can
be incorrect or its workers can panic. Differential tests compare Goose's
compressed references against Rust with the equivalent plain FASTA.

| Options | Behavior/defaults |
| --- | --- |
| `-o`, `--output` | File or stdout (`-`) |
| `-t`, `--threads` | Available CPUs; clamp request to available CPUs, then use `max(threads - 2, 1)` pileup workers |
| `-c`, `--chunksize` | 1,000,000 bases |
| `-C`, `--channel-size-modifier` | 0.15; approximate output-buffer GB per worker |
| `-f`, `--include-flags`; `-F`, `--exclude-flags` | Both 0 |
| `-q`, `--min-mapq`; `-Q`, `--min-base-quality-score` | No quality filtering by default |
| `-m`, `--mate-fix`; `--mate-resolution-strategy` | Off; strategy `Original` |
| `-b`, `--bed-file`; `-B`, `--bcf-file` | Union of BED intervals and VCF/BCF positions |
| `-M`, `--skip-merging-intervals` | Off; preserve duplicate rows when enabled |
| `-r`, `--ref-fasta`; `--ref-cache-size` | Optional reference; 10 cached windows per worker |
| `-k`, `--keep-zeros`; `-z`, `--zero-base` | Both off |
| `-D`, `--max-depth` | 100,000; admission before filtering, not a per-position clamp |
| `--max-region-bytes` | Goose extension: retained payload bytes per region; default and maximum 4,294,967,295 (4 GiB − 1); minimum 1 |
| `-Z`, `--bgzip`; `-T`, `--compression-threads`; `-L`, `--compression-level` | Off; 4 compression workers; level 2 (0–9 accepted) |

Mate strategies are case-insensitive: `Original`, `N`, `IUPAC`,
`BaseQualMapQualFirstInPair`, `BaseQualMapQualN`, `BaseQualMapQualIUPAC`,
`MapQualBaseQualFirstInPair`, `MapQualBaseQualN`, and `MapQualBaseQualIUPAC`.
Grouping uses query names, including secondary and unpaired alignments, rather
than only primary-pair links. `-M` is exclusively the interval-merging option.

TSV uses the corrected `COUNT_OF_MATE_RESOLUTIONS` spelling. Excluded reads
contribute to `FAIL` rather than disappearing during BAM loading. Deletions
count toward depth; reference skips do not. Insertions count events, not inserted bases. Low-quality
bases, missing SEQ, and input IUPAC ambiguity codes count as N. Reference bases
are included for synthesized zero rows too. An empty BAM produces no
header unless zero rows are requested. Without mate fixing, the mate-resolution
counter and ambiguity-resolution columns remain zero.

Intervals sort by BAM reference order, start, then end. Touching intervals merge
by default; VCF/BCF records contribute POS only, ignoring REF length/INFO END.
BED/VCF text and BCF 2.2 support plain or BGZF input, not ordinary gzip streams.
Without merging, output preserves interval concatenation within each Perbase
superchunk (`chunksize × workers`), so positions can repeat or move backward.

The depth cap applies to whole reads before read filters and mate resolution.
The first read at a later start can bypass the cap; depth may therefore exceed
`-D`. Admission restarts per fetch, so changing chunk boundaries can change
capped results. `-D 0` is not unlimited.

Zero-reference-span alignments remain available for admission but produce no
columns. Perbase's mate comparator is not a total ordering for some
multi-alignment groups; matching small-group insertion order does not guarantee identical results for arbitrary
large groups. Missing-SEQ overlapping mates are handled safely here, whereas
some upstream strategies index absent sequence/qualities.

`--max-region-bytes` limits the sum of retained names, decoded bases, qualities,
and CIGAR bytes in each worker's loaded BAM/CRAM region. Counting does not retain
auxiliary tags or build Seqair's unused primary-mate links. It defaults
to 4 GiB minus one byte, the aggregate ceiling protecting `u32` slab offsets.
Buffers grow on demand: this does not preallocate 4 GiB or cap total RAM. Metadata,
spare capacity, decoding buffers and concurrent workers add memory beyond it.
For example, `--max-region-bytes 1073741824` sets a 1 GiB payload budget. Values
are integer bytes; zero and values above the ceiling are rejected. Exceeding the
budget fails rather than silently truncating reads. This check precedes `-D`
admission, and neither setting changes the other's limit.

Reduce `-c` if a smaller region is needed, noting that chunk boundaries can affect
depth-capped results. Restricted intervals may span an entire superchunk rather
than one chunk. BAM/index consistency and sorting in skipped regions are not
exhaustively validated.

## Only-depth

All Perbase v1.4.1 `only-depth` option names are supported for indexed BAM/CRAM.
The shared input, interval, flag/MAPQ, coordinate, worker and output options
above apply. This command has **no** base-quality filter, maximum-depth cap,
mate-resolution strategy, reference-cache-size or `--max-region-bytes` option;
it does not retain a pileup region store. `-r` validates a
supplied indexed FASTA and supplies CRAM decoding, but does not add a reference-base output column.

| Additional/different options | Behavior/defaults |
| --- | --- |
| `--bed-format` | Headerless `REF START END <empty> DEPTH`; use `-z` for BED coordinates |
| `-x`, `--fast-mode` | Count entire reference spans, including `N`; conflicts with `-m` |
| `-n`, `--no-merge` | One row per position rather than equal-depth runs |
| `-m`, `--mate-fix` | Union same-QNAME blocks eligible under Perbase's mate-overlap heuristic |
| `-C`, `--channel-size-modifier` | Default 0.001; scheduling hint, not an exact memory limit |

Default TSV columns are `REF POS END DEPTH`. End is exclusive; both endpoints
are shifted by one unless `-z` is supplied. Normal mode counts `M`, `=`, `X`
and `D`, but skips `N`. Fast mode also counts zero-reference-span records as
one base, matching HTSlib's reference-end convention.

Compatibility includes two upstream surprises: **merged output includes zero
runs even without `-k`**, and runs merge only within each fetched region.
`-n` omits zero-depth positions unless `-k` is set. Mate interval merging retains
the first interval's clipping flag, matching Perbase/rust-lapper even where it
drops the final base of a later clipped mate. Tests compare these boundaries
against Rust; this is compatibility behavior, not a corrected coverage policy.

Each worker reuses an indexed alignment reader, a signed 64-bit difference counter
and a packed transition mask. It consumes packed records directly, without
allocating a region's unpacked sequences or walking pileup columns. The bit
vector marks changed counter positions; it does not represent depth counts.
Between fetches, workers clear only marked counters before resizing, rather
than zeroing the whole array. This avoids repeated full-region writes when
processing sparse BAMs with large reference dictionaries.
Counter storage is approximately 8.125 bytes/base, plus BAM buffers, mate blocks
and serialized output. With mate fixing, eligible blocks are grouped by exact
QNAME and sorted/unioned before counting.

CRAM currently reconstructs full selected slices before counting, including
sequence/qualities; it does not yet skip unused data series for only-depth.
CRAI queries retain nested overlapping slice spans and decode each selected
slice once per fetch, in file order. Adjacent fetches reuse compressed containers
and codec storage, but can reconstruct the same slice again across boundaries.

Workers share the base-depth ordered streaming scheduler and BGZF output pool.
For only-depth, `-C` budgets one 64 KiB scheduling unit per concurrent job;
the default permits all workers. A job can produce substantially more output,
especially with `-n`, but sends it in bounded pieces rather than retaining it.
Reduce `-c` to bound per-region counters. Restricted regions can
span a superchunk (`chunksize × workers`).

## Merge-adjacent

`build/goose-perbase only-depth reads.bam | build/goose-perbase merge-adjacent`
merges equal-depth runs across fetch boundaries. Input must already be sorted;
the command does not sort. It accepts a file, `-`, or omitted input for stdin.
Named `.gz`, `.gzip`, and `.bgzf` files use BGZF decoding, matching Perbase.

Header names are `REF`/`chrom`, `POS`/`chromStart`, optional `END`/`chromEnd`,
and `DEPTH`/`COV`, in any order; extra columns are ignored. Without END, each
position spans one base. `-n`/`--no-header` requires four ordered columns
`REF POS END DEPTH`; an empty END means POS + 1. TSV quoting supports tabs,
escaped quotes and multiline fields. Output has `REF POS END DEPTH` headers
unless input contains no data. Coordinates are preserved without conversion.

Touching or overlapping intervals merge only when reference and depth match.
Like upstream, a merged interval takes the latest end rather than the maximum;
nested intervals can therefore shorten it. `-o`, `-Z`, `-T`, and `-L` use the
shared output writer. Compression defaults to the available CPU count and
level 2. Plain processing is single-threaded and streaming, with memory bounded
by the largest record plus output buffers; BGZF output uses compression workers.

## Parallel execution and memory

Persistent Goose `thread_fn` workers each open and reuse their own BAM/CRAM reader,
parsed index, region store, reference handle/cache, and output buffers. No file
descriptor or borrowed view crosses a thread boundary. Jobs contain owned values
copied through typed queues. Each outstanding job has a bounded native mailbox;
its worker can count and format ahead until that mailbox fills. Base-depth allows
up to one estimated region of TSV per mailbox, limited by its share of the `-C`
budget, with a minimum of 64 KiB. Only-depth keeps a 64 KiB mailbox. The
main thread drains mailboxes in region order. These POSIX mutex/condition-
variable mailboxes supply region-specific waits that Goose's typed queues do
not provide. No pointer into a Goose buffer is retained by native code.
Compression uses a separate
persistent worker pool and writes completed BGZF blocks in submission order.

Workers format rows into a reusable buffer, flushing after approximately 64 KiB.
A single large row may exceed this threshold, but messages never do. The
main thread uses one 64 KiB receiving buffer instead of collecting a whole batch
of TSV. It submits the next job as soon as a region's output is written, without
waiting for all jobs in a batch. A slow earliest region can still stall later
workers; that is the tradeoff for bounded memory and deterministic output.

`-C` controls concurrency and output-buffer capacity based on estimated row size;
it is **not a total-memory limit**. Mailbox storage is allocated on first use
and retained for subsequent jobs. Region boundaries and maximum-depth admission are unchanged.
BAM stores, reference buffers and retained allocation capacities still add memory;
this change does not trim allocator pages. Compression queues hold at most four
blocks per compression worker.
`--ref-cache-size` bounds reference windows per worker, unlike upstream's shared
full-contig cache; the tuning knob has different memory/performance semantics.

## Validate

The differential suite requires a separately built Rust Perbase v1.4.1 binary;
see the benchmark instructions for its exact revision and native build flags.
Python/pysam creates fixtures and supplies an independent CIGAR-counting oracle;
it is not used by the executable or timed benchmark commands.

```sh
python3 -m venv .ci/venv
.ci/venv/bin/pip install -r tests/requirements.txt
.ci/venv/bin/python tests/run.py --perbase /path/to/perbase
python3 scripts/build.py --check
.ci/venv/bin/python tests/run.py --perbase /path/to/perbase --goose build/goose-perbase-check
```

The checked build enables Goose bounds checks and ASan/UBSan. Both commands are
checked against Rust; only-depth also has an independent dense coverage oracle.
Cases cover worker
counts, all mate strategies, BED/VCF/BCF union/duplicates, superchunk boundaries,
CIGAR operations, flags/qualities, missing SEQ, BAI/CSI, FASTA/zero rows, depth
admission, quoted names, reader boundaries, empty input, and output failures.
CRAM checks include 3.0/3.1, multi-reference and multi-slice containers, CRAI,
external/embedded/reference-free decoding, and plain/BGZF FASTA with FAI/GZI.
BGZF output is decompressed independently. Real-data benchmarks additionally
compare every timed TSV byte-for-byte by SHA-256.

API documentation follows Gooseverse's goose-doc conventions. With goose-doc
checked out next door (or `GOOSE_DOC` pointing to its `main.goose`):

```sh
CC=clang CXX=clang++ GOOSE_CC=clang scripts/docs.sh --check
CC=clang CXX=clang++ GOOSE_CC=clang scripts/doctest.sh
```

MIT licensed; counting semantics and CLI names follow the original Perbase.
