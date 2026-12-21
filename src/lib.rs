mod design;
pub mod model;
mod onlist;
pub mod profile;
mod relation_plan;
mod relations;
pub mod simulate;

use anyhow::{ensure, Context, Result};
use clap::{Args, Parser, Subcommand};
use flate2::{write::GzEncoder, Compression};
use model::{Layout, LayoutOptions};
use profile::{Case, Profile, Skipped};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use serde::Serialize;
use serde_json::json;
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::str::FromStr;

#[derive(Debug, Parser)]
#[command(
    version,
    about = "Generate FASTQ reads and typed error scenarios from seqspec"
)]
pub struct Cli {
    #[command(subcommand)]
    pub command: Commands,
}

#[derive(Debug, Subcommand)]
pub enum Commands {
    /// Generate a perfect baseline and independent error scenarios.
    Generate(Box<GenerateArgs>),
    /// List supported error types and stable operator IDs as JSON.
    Errors,
}

#[derive(Debug, Args)]
pub struct GenerateArgs {
    /// Local seqspec YAML or JSON file.
    pub spec: PathBuf,
    /// SeqMake relations JSON. Share repeated symbolic draws in the baseline.
    #[arg(long)]
    pub relations: Option<PathBuf>,
    /// Configuration when the document includes several plans.
    #[arg(long, requires = "relations")]
    pub config: Option<String>,
    /// Paired molecule and read substitutions at a relation cycle, e.g. R2:107.
    #[arg(long, requires = "relations", value_name = "READ:CYCLE")]
    pub fault_at: Option<String>,
    /// perfect, known-errors, or a YAML/JSON profile file.
    #[arg(long, default_value = "perfect")]
    pub profile: String,
    /// Number of source tuples per scenario (not number of FASTQ records).
    #[arg(short = 'n', long, default_value_t = 1000)]
    pub records: u64,
    /// Seed for the versioned ChaCha8 random streams.
    #[arg(long, default_value_t = 42)]
    pub seed: u64,
    /// Selection probability for each known-errors scenario; custom cases carry their own fraction.
    #[arg(long, default_value_t = 0.1)]
    pub fraction: f64,
    /// Constant Phred score; sequence edits do not imply low quality.
    #[arg(long, default_value_t = 40)]
    pub quality: u8,
    /// Losslessly gzip FASTQ and truth streams with deterministic headers.
    #[arg(long)]
    pub gzip: bool,
    /// Explicitly synthesize this many uniform A/C/G/T bases at BOTH molecule ends.
    #[arg(long, default_value_t = 0)]
    pub flank_length: usize,
    /// Set a leaf region length for this run (repeatable; default: longest supported).
    #[arg(long, value_name = "REGION=N")]
    pub region_length: Vec<String>,
    /// Set a read length for this run (repeatable; default: longest that fits).
    #[arg(long, value_name = "READ=N")]
    pub read_length: Vec<String>,
    /// Look for missing onlists by their declared filename in this directory.
    #[arg(long, value_name = "DIR")]
    pub onlist_dir: Option<PathBuf>,
    /// Use a local barcode list for a region (repeatable); declared MD5 is still checked.
    #[arg(long, value_name = "REGION=PATH")]
    pub onlist: Vec<String>,
    /// New output directory; existing paths are never overwritten.
    #[arg(short, long)]
    pub out: PathBuf,
}

pub fn digest(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}

/// Length-delimited domains isolate baseline, donor, selection, and edit randomness.
pub fn rng(seed: u64, domain: &str, ordinal: u64) -> ChaCha8Rng {
    let mut hash = Sha256::new();
    hash.update(b"seqgen-rng-v1");
    hash.update(seed.to_le_bytes());
    hash.update((domain.len() as u64).to_le_bytes());
    hash.update(domain.as_bytes());
    hash.update(ordinal.to_le_bytes());
    ChaCha8Rng::from_seed(hash.finalize().into())
}

pub fn run(cli: Cli) -> Result<()> {
    match cli.command {
        Commands::Generate(args) => generate(&args),
        Commands::Errors => {
            let entries: Vec<_> = profile::KINDS
                .iter()
                .zip(profile::IDS)
                .map(
                    |(kind, id)| json!({"type": kind, "operator_id": format!("ERR:operator:{id}")}),
                )
                .collect();
            println!("{}", serde_json::to_string_pretty(&entries)?);
            Ok(())
        }
    }
}

#[derive(Debug, Serialize)]
struct Artifact {
    path: String,
    sha256: String,
    bytes: u64,
}

fn artifact(root: &Path, path: &Path) -> Result<Artifact> {
    let mut file = File::open(path)?;
    let mut hash = Sha256::new();
    let mut buffer = [0u8; 65536];
    loop {
        let n = file.read(&mut buffer)?;
        if n == 0 {
            break;
        }
        hash.update(&buffer[..n]);
    }
    Ok(Artifact {
        path: path.strip_prefix(root)?.to_string_lossy().into(),
        sha256: format!("{:x}", hash.finalize()),
        bytes: file.metadata()?.len(),
    })
}

fn file_md5(path: &Path) -> Result<String> {
    let mut file = File::open(path)?;
    let mut hash = md5::Context::new();
    let mut buffer = [0u8; 65536];
    loop {
        let n = file.read(&mut buffer)?;
        if n == 0 {
            break;
        }
        hash.consume(&buffer[..n]);
    }
    Ok(format!("{:x}", hash.finalize()))
}

#[derive(Debug, Serialize)]
struct Scenario {
    name: String,
    case: Option<Case>,
    operator_id: Option<String>,
    tuples: u64,
    selected_tuples: u64,
    changed_tuples: u64,
    changed_reads: BTreeMap<String, u64>,
    fastq_files: BTreeMap<String, String>,
    artifacts: Vec<Artifact>,
}

enum StreamWriter {
    Plain(BufWriter<File>),
    Gzip(BufWriter<GzEncoder<BufWriter<File>>>),
}

impl StreamWriter {
    fn new(path: &Path, gzip: bool) -> Result<Self> {
        let file = BufWriter::new(File::create_new(path)?);
        Ok(if gzip {
            Self::Gzip(BufWriter::new(GzEncoder::new(file, Compression::fast())))
        } else {
            Self::Plain(file)
        })
    }

    fn finish(self) -> Result<()> {
        let mut file = match self {
            Self::Plain(file) => file,
            Self::Gzip(writer) => writer.into_inner().map_err(|e| e.into_error())?.finish()?,
        };
        file.flush()?;
        Ok(())
    }
}

impl Write for StreamWriter {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        match self {
            Self::Plain(writer) => writer.write(bytes),
            Self::Gzip(writer) => writer.write(bytes),
        }
    }
    fn flush(&mut self) -> std::io::Result<()> {
        match self {
            Self::Plain(writer) => writer.flush(),
            Self::Gzip(writer) => writer.flush(),
        }
    }
}

fn write_json(path: &Path, value: &impl Serialize) -> Result<()> {
    let mut file = BufWriter::new(File::create_new(path)?);
    serde_json::to_writer_pretty(&mut file, value)?;
    writeln!(file)?;
    file.flush()?;
    Ok(())
}

fn assignments<T: FromStr>(values: &[String], option: &str) -> Result<BTreeMap<String, T>> {
    let mut result = BTreeMap::new();
    for item in values {
        let (id, value) = item
            .split_once('=')
            .filter(|(id, value)| !id.is_empty() && !value.is_empty())
            .with_context(|| format!("--{option} expects ID=VALUE"))?;
        let parsed = value
            .parse()
            .map_err(|_| anyhow::anyhow!("invalid --{option} value for {id}: {value}"))?;
        ensure!(
            result.insert(id.to_owned(), parsed).is_none(),
            "duplicate --{option} for {id}"
        );
    }
    Ok(result)
}

pub fn generate(args: &GenerateArgs) -> Result<()> {
    ensure!(
        fs::symlink_metadata(&args.out).is_err(),
        "output already exists: {}",
        args.out.display()
    );
    ensure!(args.records > 0, "records must be positive");
    ensure!(args.quality <= 93, "Phred quality must be in 0..=93");
    ensure!(
        args.fraction.is_finite() && args.fraction > 0.0 && args.fraction <= 1.0,
        "fraction must be in (0, 1]"
    );
    ensure!(
        args.profile == "known-errors" || args.fault_at.is_some() || args.fraction == 0.1,
        "--fraction is only used by known-errors or --fault-at, set fraction in each custom case"
    );
    let source = fs::read(&args.spec)?;
    let options = LayoutOptions {
        onlists: assignments(&args.onlist, "onlist")?,
        onlist_dir: args.onlist_dir.clone(),
        region_lengths: assignments(&args.region_length, "region-length")?,
        read_lengths: assignments(&args.read_length, "read-length")?,
    };
    let layout = Layout::load_with_options(&args.spec, args.flank_length, options)?;
    let simulation = relations::Simulation::prepare(args, &layout)?;
    let mut profile_source = None;
    let (cases, skipped): (Vec<Case>, Vec<Skipped>) = match args.profile.as_str() {
        "perfect" => (vec![], vec![]),
        "known-errors" => profile::known_errors(&layout, args.fraction),
        path => {
            let bytes = fs::read(path)
                .context("profile must be perfect, known-errors, or a local profile file")?;
            let profile: Profile =
                serde_yaml::from_slice(&bytes).context("invalid error profile")?;
            ensure!(
                !profile.errors.is_empty(),
                "profile has no errors; use perfect for a baseline only"
            );
            for (i, case) in profile.errors.iter().enumerate() {
                profile::validate_case(&layout, case)
                    .with_context(|| format!("profile error {} ({})", i + 1, case.error.kind()))?;
            }
            profile_source = Some((PathBuf::from(path).canonicalize()?, bytes));
            (profile.errors, vec![])
        }
    };
    let region_lengths: BTreeMap<_, _> = layout
        .segments
        .values()
        .flatten()
        .map(|s| (&s.id, s.stop - s.start))
        .collect();
    let mut inputs = json!({
        "schema_version": 1, "seqgen_version": env!("CARGO_PKG_VERSION"),
        "spec": {"path": args.spec.canonicalize()?, "sha256": digest(&source)},
        "profile": args.profile, "profile_source": profile_source.as_ref().map(|(p,b)| json!({"path":p,"sha256":digest(b)})),
        "onlists": layout.resources, "cases": cases, "skipped": skipped,
        "records_per_scenario": args.records, "seed": args.seed, "rng": "seqgen-rng-v1 / rand_chacha 0.9 ChaCha8",
        "quality_phred": args.quality, "flank_length_each_end": args.flank_length,
        "gzip": args.gzip,
        "sampling": "Independent Bernoulli selection per tuple and scenario; actual selected and changed counts are reported.",
        "sequence_model": "Fixed concrete DNA; uniform independent random bases; uniform sampling over unique onlist entries of the selected length.",
        "lengths": {
            "policy": "One layout per run. Longest supported leaf length and longest fitting read unless overridden.",
            "regions": region_lengths,
            "region_overrides": args.region_length,
            "read_overrides": args.read_length,
        },
        "coordinates": "0-based half-open molecule coordinates, including explicit synthetic flanks; offsets are molecule-oriented. Start shifts are read-oriented.",
        "reads": layout.reads,
        "scope": "Independent scenarios, one error per selected tuple. A known edit need not produce a detectable discrepancy. No biological cause is inferred."
    });
    if let Some(sim) = &simulation {
        inputs["relations"] = json!(sim);
        if args.fault_at.is_some() {
            inputs["fault_fraction"] = json!(args.fraction);
            inputs["sampling"]=json!("The molecule and read scenarios select the same tuples. Other scenarios select independently.");
        }
        inputs["sequence_model"]=json!("Draw segments from SeqSpec and enforce observable repeated symbols from the checked plan.");
    }
    fs::create_dir(&args.out)
        .with_context(|| format!("cannot create new output {}", args.out.display()))?;
    fs::write(args.out.join("input.seqspec.yaml"), &source)?;
    if let Some((_, bytes)) = &profile_source {
        fs::write(args.out.join("input.profile.yaml"), bytes)?;
    }
    write_json(&args.out.join("inputs.json"), &inputs)?;
    let mut artifacts = vec![
        artifact(&args.out, &args.out.join("inputs.json"))?,
        artifact(&args.out, &args.out.join("input.seqspec.yaml"))?,
    ];
    if profile_source.is_some() {
        artifacts.push(artifact(&args.out, &args.out.join("input.profile.yaml"))?);
    }
    let designs = design::prepare(&layout, &args.out, &mut artifacts)?;
    let mut scenarios = Vec::new();
    scenarios.push(write_scenario(
        args,
        &layout,
        &designs,
        "perfect",
        None,
        0,
        simulation.as_ref(),
    )?);
    for (i, case) in cases.iter().enumerate() {
        let name = format!("{:02}-{}", i + 1, case.error.kind());
        eprintln!("generating {name}");
        scenarios.push(write_scenario(
            args,
            &layout,
            &designs,
            &name,
            Some(case),
            i as u64 + 1,
            simulation.as_ref(),
        )?);
    }
    if args.fault_at.is_some() {
        for layer in ["molecule", "read"] {
            scenarios.push(write_scenario(
                args,
                &layout,
                &designs,
                layer,
                None,
                cases.len() as u64 + 1,
                simulation.as_ref(),
            )?);
        }
    }
    ensure!(
        digest(&fs::read(&args.spec)?) == digest(&source),
        "input seqspec changed during generation"
    );
    for resource in &layout.resources {
        ensure!(
            digest(&fs::read(&resource.path)?) == resource.sha256,
            "onlist changed during generation"
        );
    }
    if let Some((path, bytes)) = &profile_source {
        ensure!(
            digest(&fs::read(path)?) == digest(bytes),
            "profile changed during generation"
        );
    }
    write_json(
        &args.out.join("manifest.json"),
        &json!({
            "schema_version": 1, "status": "complete", "scenarios": scenarios, "skipped": skipped,
            "artifacts": artifacts,
        }),
    )?;
    eprintln!(
        "complete: {} ({} error scenarios, {} skipped)",
        args.out.display(),
        scenarios.len() - 1,
        skipped.len()
    );
    Ok(())
}

fn write_scenario(
    args: &GenerateArgs,
    layout: &Layout,
    designs: &[(&str, seqspec::assay::Assay)],
    name: &str,
    case: Option<&Case>,
    index: u64,
    simulation: Option<&relations::Simulation>,
) -> Result<Scenario> {
    let fault = simulation.filter(|_| matches!(name, "molecule" | "read"));
    let operator = case
        .map(|c| c.error.operator_id())
        .or_else(|| fault.map(|_| "ERR:operator:sequence_substitution".to_owned()));
    let draw = |stream: &str, ordinal: u64| -> Result<simulate::Molecules> {
        let mut m = layout.realize(&mut rng(args.seed, stream, ordinal));
        if let Some(sim) = simulation {
            sim.bind(layout, &mut m)?;
        }
        Ok(m)
    };
    let dir = args.out.join(name);
    fs::create_dir(&dir)?;
    let suffix = if args.gzip { ".gz" } else { "" };
    let truth_name = format!("truth.jsonl{suffix}");
    let files: BTreeMap<_, _> = layout
        .reads
        .iter()
        .enumerate()
        .map(|(i, r)| (r.id.clone(), format!("read-{:03}.fastq{suffix}", i + 1)))
        .collect();
    let mut writers = files
        .iter()
        .map(|(id, file)| Ok((id.clone(), StreamWriter::new(&dir.join(file), args.gzip)?)))
        .collect::<Result<BTreeMap<_, _>>>()?;
    let mut truth = StreamWriter::new(&dir.join(&truth_name), args.gzip)?;
    let mut selected_tuples = 0;
    let mut changed_tuples = 0;
    let mut changed_reads: BTreeMap<_, u64> =
        layout.reads.iter().map(|r| (r.id.clone(), 0)).collect();
    for ordinal in 0..args.records {
        let molecules = draw("baseline", ordinal)?;
        let fraction = case
            .map(|c| c.fraction)
            .or_else(|| fault.map(|_| args.fraction));
        let selected = fraction.is_some_and(|f| {
            rng(args.seed, &format!("selection:{index}"), ordinal).random::<f64>() < f
        });
        selected_tuples += u64::from(selected);
        let outcome = if !selected {
            simulate::perfect(layout, &molecules)?
        } else if let Some(sim) = fault {
            sim.apply(layout, &molecules, name)?
        } else {
            let donor = draw("donor", ordinal)?;
            simulate::apply(
                layout,
                &molecules,
                &donor,
                case.unwrap(),
                &mut rng(args.seed, &format!("edit:{index}"), ordinal),
            )?
        };
        changed_tuples += u64::from(outcome.reads.iter().any(|r| r.changed));
        for observation in &outcome.reads {
            *changed_reads.get_mut(&observation.read).unwrap() += u64::from(observation.changed);
            let writer = writers.get_mut(&observation.read).unwrap();
            writeln!(writer, "@seqgen:{ordinal}\n{}\n+", observation.sequence)?;
            writer.write_all(&vec![args.quality + 33; observation.sequence.len()])?;
            writeln!(writer)?;
        }
        let mut row = json!({
            "tuple": ordinal, "recipient_id": format!("recipient:{ordinal}"),
            "donor_id": outcome.donor_molecules.as_ref().map(|_| format!("donor:{ordinal}")),
            "selected": selected, "operator_id": operator.as_ref().filter(|_|selected),
            "molecules": simulate::strings(&molecules), "outcome": outcome,
        });
        if let Some(sim) = fault {
            row["relation_fault"] = sim.truth(name);
        }
        serde_json::to_writer(&mut truth, &row)?;
        writeln!(truth)?;
    }
    truth.finish()?;
    for writer in writers.into_values() {
        writer.finish()?;
    }
    let mut bindings = BTreeMap::new();
    for (id, filename) in &files {
        let path = dir.join(filename);
        bindings.insert(
            id,
            seqspec::file::File::new(
                filename.clone(),
                filename.clone(),
                "fastq".into(),
                path.metadata()?.len().try_into()?,
                filename.clone(),
                "local".into(),
                file_md5(&path)?,
            ),
        );
    }
    for (name, design) in designs {
        let mut generated = design.clone();
        for read in &mut generated.sequence_spec {
            read.files = vec![bindings[&read.read_id].clone()];
        }
        fs::write(dir.join(name), generated.to_bytes()?)?;
    }
    let mut artifacts = Vec::new();
    for filename in files
        .values()
        .map(String::as_str)
        .chain([truth_name.as_str()])
        .chain(designs.iter().map(|(name, _)| *name))
    {
        artifacts.push(artifact(&args.out, &dir.join(filename))?);
    }
    Ok(Scenario {
        name: name.into(),
        case: case.cloned(),
        operator_id: operator,
        tuples: args.records,
        selected_tuples,
        changed_tuples,
        changed_reads,
        fastq_files: files,
        artifacts,
    })
}
