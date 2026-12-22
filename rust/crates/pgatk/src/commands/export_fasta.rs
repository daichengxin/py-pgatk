use std::path::Path;

use anyhow::Result;
use pgatk_graph::export_fasta_from_dir;

use crate::cli::ExportFastaArgs;

pub fn run(args: ExportFastaArgs) -> Result<()> {
    let summary = export_fasta_from_dir(
        Path::new(&args.graph),
        Path::new(&args.output),
        args.max_alterations,
    )?;
    println!(
        "Exported {} FASTA entries from {} proteins / {} alterations / {} carriers / {} combinations",
        summary.fasta_entries,
        summary.proteins,
        summary.alterations,
        summary.carriers,
        summary.combinations
    );
    Ok(())
}
