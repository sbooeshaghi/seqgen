# seqgen

seqgen generates FASTQ reads from a seqspec and a simulation profile. It constructs
source molecules, applies a known edit, and records the resulting reads and truth.
It is a separate Rust library and CLI; it does not run seqcheck or infer error causes.

- **seqspec** describes the expected design.
- **seqgen** generates reads with known changes to that design or its readout.
- **seqcheck** measures agreement between observed reads and the design.

## Use

Install the development version:

```sh
cargo install --git https://github.com/sbooeshaghi/seqgen --branch devel --locked
```

Or clone and build from this directory. Cargo fetches the pinned seqspec revision;
a sibling seqspec checkout is not required.

```sh
cargo build --locked
target/debug/seqgen generate tests/fixtures/assay.json --profile perfect --out runs/perfect
target/debug/seqgen generate tests/fixtures/assay.json --profile known-errors \
  --records 1000 --fraction 0.1 --seed 503 --out runs/known
target/debug/seqgen generate tests/fixtures/assay.json --profile tests/fixtures/errors.yaml \
  --records 1000 --seed 503 --out runs/custom
target/debug/seqgen errors
```

`--out` must be a new directory. Existing outputs are never resumed, removed, or
overwritten. Failed runs remain available for inspection and do not receive a
completed `manifest.json`.

## Profiles

There are three choices:

| Profile | Output |
| --- | --- |
| `perfect` | Reads from the declared design, without injected errors |
| `known-errors` | A perfect baseline and one independent scenario for each applicable error type |
| A YAML or JSON file | A perfect baseline and one independent scenario for each listed case |

Each scenario contains `--records` source tuples. A tuple has one source molecule
per modality and one record per declared read. Reads in the same modality share
that molecule, including barcode and random-region sequences. They are not sampled
independently from the specification.

Errors are **not combined** in v0.1. Every scenario starts from the same seeded
baseline. A case selects tuples with probability `fraction`, then applies one
error. Actual selected and sequence-changed counts are reported separately. This
is Bernoulli sampling, not an exact edited-read count. A molecule edit can affect
several reads in a tuple; a readout error affects only the named read.

```yaml
errors:
  - read: R1
    fraction: 0.1
    error:
      type: insertion
      region: L1
      offset: 2
      base: A
  - read: R1
    fraction: 0.1
    error:
      type: multi-base-deletion
      region: BC1
  - read: R1
    fraction: 1.0
    error:
      type: alternate-primer
      primer: Palt
```

Unknown fields, invalid fractions, unknown targets, and unavailable sequence
context fail validation before output is created. `known-errors` searches reads
and regions in declaration order for one valid target per family and records
unavailable families with reasons in both `inputs.json` and `manifest.json`.
This profile is a small test panel, not exhaustive enumeration of every target.

## Error Types

These cover the 14 existing simulation families plus alternate-primer selection.
`seqgen errors` reports their existing `ERR:operator:*` IDs. User-facing names
describe the specific edit; the stable IDs retain the broader catalogue names.

| Type | Required parameters | Operation |
| --- | --- | --- |
| `substitution` | `region`, `offset` | Change one base to a different base (A to C to G to T to A) |
| `incorrect-barcode` | `region` | Replace an onlist region with the first lexicographic sequence absent from its list |
| `insertion` | `region`, `offset`, `base` | Insert one base before the specified base |
| `deletion` | `region`, `offset` | Delete one base |
| `multi-base-insertion` | `before`, `sequence` | Insert at least two bases before a region |
| `multi-base-deletion` | `region` | Delete a complete region of at least two bases |
| `region-swap` | `first`, `second` | Swap adjacent regions given in molecule order |
| `region-reverse-complement` | `region` | Reverse-complement one region in place |
| `region-duplication` | `region` | Insert a copy immediately after a region |
| `read-reverse-complement` | None | Reverse-complement the same sequenced window |
| `start-shift` | `bases` | Move the read start in sequencing direction; positive advances, negative retreats |
| `truncation` | `length` | Emit a shorter prefix of the read |
| `chimera` | `junction` | Join a recipient prefix to a same-assay donor suffix |
| `foreign-read` | None | Replace the read with independently sampled uniform DNA |
| `alternate-primer` | `primer` | Sequence from another declared primer on the same source molecule and strand |

Region IDs identify leaves in the target read's modality. Target regions must be
fully covered by that read. `offset` is zero-based **within the molecule-oriented
region**, even for a negative-strand read. `junction` and `length` are read-oriented.
All intervals in truth records are zero-based and half-open.

The first nine types edit the molecule before sequencing. All reads from that
molecule retain their physical primers and cycle counts. Primer coordinates move
when an edit occurs before them. Insertions can clip terminal read bases; deletions
can expose downstream sequence. Edits overlapping a primer used by a declared
read are rejected. These are not insertions/deletions into an already called FASTQ.

Alternate-primer selection uses the other primer's actual interval, retaining the
read length and sequencing strand. It is not a same-window reverse complement.
The built-in `known-errors` profile considers only primers used by another
declared read in the same modality. A primer sequence retained in a read is
not necessarily a sequencing start. A custom profile can also name a fixed
primer region explicitly. Alternate targets must be concrete fixed leaves.
The nominal primer can also be a joined region made of fixed leaves.

The built-in profile uses one-base edits, an eight-base `ACGTACGT` insertion,
whole-region deletion, a one-base start advance, one-base truncation, and a
mid-read chimera junction. Its fully resolved cases are saved. These are new
scenarios, not byte-for-byte replays of the manuscript experiments.

## Generation Assumptions

seqgen loads local specs with the same seqspec compatibility reader as seqcheck.
For example, it accepts legacy YAML tags and a string such as
`sequence_protocol: Illumina`. It keeps the original input unchanged.

seqgen checks the structure of the input with seqspec before generating reads.
It does not repair annotations. Fixed sequences must be concrete uppercase
A/C/G/T. Regions and reads must have a positive length for simulation.

### Lengths

When a spec gives a range, seqgen chooses one length per region and read for the
whole run. By default it uses the maximum length for a random region, the length
of the literal sequence for a fixed region, and the longest entry for an onlist.
Joined regions take the sum of their children. Each read uses the longest
declared length that fits after its primer and any skipped bases on its strand.

For a nonzero `offset`, use file version `0.6.0`. SeqGen skips that many bases
past the primer in sequencing order before taking the retained read. For
example, `offset: 2` on a negative read skips the two bases immediately to
the left of the primer. A missing offset means zero. Synthetic flanks cannot
make a nominal read fit. The truth record stores the declared offset separately
from a simulated `start_shift`, which moves the retained window.

Use `--region-length REGION=N` for a leaf region and `--read-length READ=N` for a
read. Both flags are repeatable. Setting an insert length does not set a read
length. For example, the seqspec documentation example for 10x RNA v3 allows
1 to 50 bases for both cDNA and R2. To simulate 32 bases of each:

```sh
seqgen generate ../seqspec/docs/examples/assays/10x_rna_v3.spec.yaml \
  --onlist-dir /data/lists \
  --region-length rna-cDNA=32 --read-length rna-R2.fastq.gz=32 \
  --records 128 --seed 503 --out runs/10x-v3
```

This example specifically declares `737K-august-2016.txt` and
`index7_onlist_RNA-ATAC.txt`. The matching files are in the
[IGVF example resources](https://github.com/IGVF/seqspec/tree/7f7c7d6264a39910c69902e056621b1d22895636/specs/10x_rna_atac_multi).
Omit both length flags to use 50 bases for each. An explicit length outside the
declared range, absent from a list, or beyond the molecule is an error.

### Onlists

Random bases are independent and uniform over A/C/G/T. Onlist sampling is uniform
over unique entries of the selected length. All entries must be within the
declared range. SeqSpec reads one A/C/G/T sequence per line or a CSV or TSV
table with one unambiguous sequence column for the region. Plain text and gzip
are supported.

An explicit `--onlist REGION=PATH` takes precedence. Otherwise seqgen uses the
local path relative to the spec. For a missing or remote resource, it looks
for the declared filename directly in `--onlist-dir`, if provided. It does not
search other directories, download files, or replace a file that failed a
checksum. For a differently named list, supply the path explicitly:

```sh
seqgen generate assay.yaml --profile perfect \
  --onlist BC1=/data/barcodes.txt.gz --out run01
```

Declared nonempty MD5 checksums must match the uncompressed bytes or, for
older gzip lists, the stored bytes. This also applies to local overrides.
Each used resource is also recorded with SHA256. Lists are limited to 256 MiB
compressed and decompressed; read lengths to 1 million bases; constructed
molecule cores to 10 million bases.

No unknown flanking sequence is invented by default. If a scenario needs sequence
outside the molecule, supply an explicit `--flank-length N` to synthesize N uniform
bases at **each** end. These flanks are recorded as an assumption; they are not
properties of the assay. The input design itself must still pass seqspec's
structural checks. The same synthetic flanks are used across scenarios.

All calls have Phred Q40 by default (`--quality 0..93`). Sequence edits do not
automatically receive lower quality. `perfect` means no injected errors under
these assumptions, not that FastQC must pass all modules.
Constant Q40 characters are ambiguous to FastQC 0.12.1's encoding detector,
which interprets them as Phred+64. For comparisons with unmodified FastQC, use
`--quality 30`: its Phred+33 character is unambiguous and retains high-quality
calls. Always check the encoding reported by the downstream tool.

Per-tuple length distributions, IUPAC fixed sequences, zero-length primer anchors, remote
resource downloads, error mixtures, empirical quality models, and declaration
errors are not implemented in this first version. Unsupported inputs fail
explicitly. No plugins, rule engine, or separate planning command are required.

## Outputs and Reproducibility

```text
run01/
  input.seqspec.yaml          # original bytes, unchanged
  input.profile.yaml         # original profile bytes, when supplied
  inputs.json                # settings, resolved cases, skipped families, input hashes
  perfect/
    seqspec.yaml             # original design with generated FASTQ paths
    resolved.seqspec.yaml    # only for ranges: design with the chosen lengths
    read-001.fastq
    read-002.fastq
    truth.jsonl
  01-substitution/
    ...
  manifest.json              # written only after all outputs succeed
```

Per-scenario seqspecs preserve the original design, even when the reads violate it.
Only file bindings and local onlist URLs change. The original input is never edited.
Numeric FASTQ filenames avoid treating region/read IDs as filesystem paths.

For ranged inputs, use `resolved.seqspec.yaml` to check the simulated reads
against the chosen lengths. It points to the same FASTQs as `seqspec.yaml`.
For a variable-length onlist, the resolved spec uses a new checksummed list of
the eligible entries, shared across scenarios. `inputs.json` records the source
lists, selected region lengths, read geometry, and explicit length choices.

Each truth line records the source tuple, realized baseline molecules, selection,
operator ID, molecule splice (if any), baseline and emitted sequences, read
geometry, sequence-change flags, and source intervals. Chimeras include the donor
molecules and a distinct donor identity. Start shifts retain the physical primer
and record a separate read-oriented displacement. Same-window reverse complements
are identified separately from the primer-based projection.

The final manifest records selected tuples, changed tuples, changed records per
read, and hashes of FASTQs, truth, generated specifications, and input snapshots.
It does not equate selection, changed sequence, and detectable QC failure.
Chimeras can satisfy all regional constraints; a foreign sequence can match a
constraint by chance. Mechanical edits are not diagnoses of biological causes.

The implementation uses one worker and streams tuples to FASTQ and JSONL.
Use `--gzip` to losslessly compress both streams with deterministic gzip headers.
Generated file bindings include the MD5 of the actual FASTQ bytes, including
compression when requested; the manifest also records SHA256.
Truth includes complete molecule sequences, so start with small runs before
generating large datasets. Memory holds resources and the current tuple, not all
generated reads. Seeded, domain-separated ChaCha8 streams keep baseline generation
independent of error selection. Same inputs, seed, profile, and version produce
identical output bytes in this implementation. `Cargo.lock` pins dependencies.

## Development

The code is split into four small modules: `model` loads and realizes the design,
`profile` defines typed cases, `simulate` applies them, and `lib` handles the CLI
and output. `seqspec` remains the shared declaration library. seqcheck is not a
runtime dependency or the sole validation oracle.

```sh
cargo fmt --check
cargo test --locked
cargo clippy --locked --all-targets --all-features -- -D warnings
```

Tests independently construct expected sequences on both strands, check physical
primer shifts, shared-source reads, alternate primers, source provenance,
undetectable chimeras, resource checksums, deterministic generation, FASTQ/truth
agreement, manifest hashes, invalid profiles, and overwrite protection.

## Optional construction controls

Use `seqgen generate library.yaml --relations plan.json --config NAME --fault-at R2:107 --fraction 0.1 -o controls`
with `seqmake relations` v0.2.0 JSON and the matching exported SeqSpec.
Omit `--config` for a single configuration. Leave out `--fault-at` to
generate just the baseline. This mode uses the named projection and
disallows length overrides.

Seqgen applies the selected product's `same_symbol` relations to the molecule
before projecting reads. For example, the two scSPRITE DPM barcodes share
one draw even when R2 ends before the second copy. Cell and complex barcodes
remain independent even if they use the same onlist.

When a copy is outside the reads, v0.2 does not give its orientation.
Seqgen requires complete onlists that agree in exactly one direction
(direct or reverse complement). It stops rather than guessing when neither
or both directions fit. Plan-only JSON without molecular relations still
links only projected cycles. The selected molecular inputs are recorded
in `inputs.json` separately from the read-plan digest.

The target is a retained one-based cycle at a junction or in an equality.
Two scenarios use the same selected tuples and substitutions. The
`molecule` scenario edits the final strand before projection. The `read`
scenario changes only the specified observation. The `relation_fault`
field in truth records gives the plan digest, target, one-based check
numbers and layer. Check `selected` for each tuple. In a region seen by
only one read the two edits can be observationally identical.
These are controlled sequence changes. They cannot establish which
chemical mechanism produced an experimental discrepancy.
