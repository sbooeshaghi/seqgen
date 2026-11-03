use clap::Parser;

fn main() -> anyhow::Result<()> {
    seqgen::run(seqgen::Cli::parse())
}
