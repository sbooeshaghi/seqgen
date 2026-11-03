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
The alternate target must be a concrete fixed leaf identified as a primer by its
region type or used as a primer by a declared read.

The built-in profile uses one-base edits, an eight-base `ACGTACGT` insertion,
whole-region deletion, a one-base start advance, one-base truncation, and a
mid-read chimera junction. Its fully resolved cases are saved. These are new
scenarios, not byte-for-byte replays of the manuscript experiments.

## Generation Assumptions

v0.1 supports positive fixed-length regions and reads, concrete uppercase A/C/G/T
fixed sequences, random regions, and local onlists. Nested regions are flattened
in molecule order. seqspec's structural validator runs before compilation; there
is no annotation repair or automatic update of the input specification.

Random bases are independent and uniform over A/C/G/T. Onlist sampling is uniform
over unique entries, not inferred barcode frequencies. Lists must contain one
sequence per line without a header; plain text and gzip are supported. Resource
paths resolve relative to the seqspec. Remote lists must be supplied locally:

```sh
seqgen generate assay.yaml --profile perfect \
  --onlist BC1=/data/barcodes.txt.gz --out run01
```

Declared nonempty MD5 checksums are enforced, including for local overrides.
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

Variable lengths, IUPAC fixed sequences, zero-length primer anchors, remote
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
