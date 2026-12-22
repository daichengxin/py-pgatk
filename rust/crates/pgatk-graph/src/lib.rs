//! Protein variation graph: schema v1, Parquet writer, and flat FASTA export.
//!
//! The graph is a directory of Parquet tables:
//!
//! ```text
//! proteins.parquet    one row per reference protein/backbone
//! alterations.parquet one row per protein edit (bubble)
//! origins.parquet     one row per source record behind an alteration
//! samples.parquet     sample metadata (empty when the source has no samples)
//! carriers.parquet    alteration × sample genotypes (empty likewise)
//! sites.parquet       annotated PTM sites (reserved; empty in v1)
//! metadata.json       schema version, reference md5, settings
//! ```
//!
//! Coordinates in `alterations` are 0-based half-open on the reference
//! protein. Identifiers are content-derived so independent runs merge by union.

use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use anyhow::{bail, Context, Result};
use arrow::array::{
    Array, ArrayRef, Float64Array, StringArray, UInt32Array, UInt64Array, UInt8Array,
};
use arrow::datatypes::{DataType, Field, Schema};
use arrow::record_batch::RecordBatch;
use indexmap::IndexMap;
use md5::{Digest, Md5};
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use parquet::arrow::ArrowWriter;
use parquet::basic::Compression;
use parquet::file::metadata::KeyValue;
use parquet::file::properties::WriterProperties;
use serde::{Deserialize, Serialize};

pub const SCHEMA_VERSION: u32 = 1;

/// Hard ceiling per protein so variant-dense genes cannot exhaust memory even
/// when the caller asks for `--max-alterations 8`.
const MAX_COMBINATIONS_PER_PROTEIN: usize = 100_000;

/// Only combine alterations whose start coordinates fall within one typical
/// tryptic peptide length (50 aa). This keeps combinations local and prevents
/// distant edits on the same haplotype from producing artificial proteins.
const MAX_COMBINATION_SPAN_AA: u32 = 50;

/// Key stored in every Parquet file's footer metadata.
pub const PARQUET_SCHEMA_VERSION_KEY: &str = "pgatk.schema_version";

fn md5_hex(text: &str) -> String {
    md5_hex_bytes(text.as_bytes())
}

fn md5_hex_bytes(text: &[u8]) -> String {
    let mut hasher = Md5::new();
    hasher.update(text);
    hex::encode(hasher.finalize())
}

/// MD5 of the sorted MD5 hashes of every sequence in a reference proteome.
///
/// Commands use this for `metadata.reference_proteome_md5` so the value covers
/// all reference sequences in the input, not only backbones that happen to
/// carry an alteration.
pub fn reference_proteome_md5<I, B>(sequences: I) -> String
where
    I: IntoIterator<Item = B>,
    B: AsRef<[u8]>,
{
    let mut hashes: Vec<String> = sequences
        .into_iter()
        .map(|seq| md5_hex_bytes(seq.as_ref()))
        .collect();
    hashes.sort_unstable();
    md5_hex(&hashes.join("\n"))
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ProteinRow {
    pub protein_id: String,
    pub accession: String,
    pub gene: Option<String>,
    pub transcript: Option<String>,
    pub sequence: String,
    pub sequence_md5: String,
}

impl ProteinRow {
    pub fn new(
        protein_id: impl Into<String>,
        accession: impl Into<String>,
        gene: Option<String>,
        transcript: Option<String>,
        sequence: impl Into<String>,
    ) -> Self {
        let sequence = sequence.into();
        let sequence_md5 = md5_hex(&sequence);
        Self {
            protein_id: protein_id.into(),
            accession: accession.into(),
            gene,
            transcript,
            sequence,
            sequence_md5,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AlterationRow {
    pub alteration_id: String,
    pub protein_id: String,
    pub start: u32,
    pub end: u32,
    pub ref_aa: String,
    pub alt_aa: String,
    pub kind: String,
    pub consequence: Option<String>,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct OriginDraft {
    pub fasta_header: String,
    pub assembly: Option<String>,
    pub chrom: Option<String>,
    pub pos: Option<u64>,
    pub ref_allele: Option<String>,
    pub alt_allele: Option<String>,
    pub transcript: Option<String>,
    pub source_database: Option<String>,
    pub source_version: Option<String>,
    pub record_id: Option<String>,
    pub population_af: Option<f64>,
    pub clinical_significance: Option<String>,
    pub evidence: Option<String>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct OriginRow {
    pub alteration_id: String,
    pub ordinal: u64,
    pub fasta_header: String,
    pub assembly: Option<String>,
    pub chrom: Option<String>,
    pub pos: Option<u64>,
    pub ref_allele: Option<String>,
    pub alt_allele: Option<String>,
    pub transcript: Option<String>,
    pub source_database: Option<String>,
    pub source_version: Option<String>,
    pub record_id: Option<String>,
    pub population_af: Option<f64>,
    pub clinical_significance: Option<String>,
    pub evidence: Option<String>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SampleRow {
    pub sample_id: String,
    pub cohort: Option<String>,
    pub ancestry: Option<String>,
    pub metadata_json: Option<String>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CarrierRow {
    pub alteration_id: String,
    pub sample_id: String,
    pub genotype: Option<String>,
    pub phase_set: Option<String>,
    pub haplotype: Option<u8>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Combination {
    pub protein_id: String,
    pub alteration_ids: Vec<String>,
    pub sample_ids: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SiteRow {
    pub protein_id: String,
    pub position: u32,
    pub modification: String,
    pub source: Option<String>,
    pub evidence: Option<String>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct GraphMetadata {
    pub schema_version: u32,
    pub pgatk_version: String,
    pub reference_proteome_md5: String,
    pub assembly: Option<String>,
    pub annotation_release: Option<String>,
    pub settings: serde_json::Value,
}

#[derive(Default)]
pub struct GraphBuilder {
    proteins: IndexMap<String, ProteinRow>,
    alterations: IndexMap<String, AlterationRow>,
    origins: Vec<OriginRow>,
    samples: IndexMap<String, SampleRow>,
    carriers: Vec<CarrierRow>,
    sites: Vec<SiteRow>,
}

fn edit_kind(ref_aa: &str, alt_aa: &str) -> &'static str {
    if ref_aa.is_empty() {
        "insertion"
    } else if alt_aa.is_empty() {
        "deletion"
    } else if alt_aa.contains('*') && !ref_aa.contains('*') {
        "stop_gained"
    } else if ref_aa.contains('*') && !alt_aa.contains('*') {
        "stop_lost"
    } else if ref_aa.len() == 1 && alt_aa.len() == 1 {
        "substitution"
    } else if ref_aa.len() != alt_aa.len() {
        "frameshift_or_inframe"
    } else {
        "complex"
    }
}

/// Minimal protein-level edit between a reference and a mutant sequence.
fn diff_edit(reference: &str, mutant: &str) -> Option<(usize, usize, String, String)> {
    if reference == mutant {
        return None;
    }
    let r = reference.as_bytes();
    let m = mutant.as_bytes();
    let mut prefix = 0usize;
    while prefix < r.len() && prefix < m.len() && r[prefix] == m[prefix] {
        prefix += 1;
    }
    let mut suffix = 0usize;
    while suffix < r.len().saturating_sub(prefix)
        && suffix < m.len().saturating_sub(prefix)
        && r[r.len() - 1 - suffix] == m[m.len() - 1 - suffix]
    {
        suffix += 1;
    }
    let end = r.len() - suffix;
    let ref_aa = &reference[prefix..end];
    let alt_end = m.len() - suffix;
    let alt_aa = &mutant[prefix..alt_end];
    Some((prefix, end, ref_aa.to_string(), alt_aa.to_string()))
}

impl GraphBuilder {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn add_protein(&mut self, protein: ProteinRow) -> Result<()> {
        if let Some(existing) = self.proteins.get(&protein.protein_id) {
            if existing.sequence != protein.sequence {
                bail!(
                    "protein {} has conflicting sequences in one graph",
                    protein.protein_id
                );
            }
            return Ok(());
        }
        self.proteins.insert(protein.protein_id.clone(), protein);
        Ok(())
    }

    /// Add one mutant protein as an alteration plus a source origin.
    ///
    /// Returns the alteration id. A source record whose mutant equals the
    /// reference is kept as an `identity` alteration and also returns `Some`.
    pub fn add_variant(
        &mut self,
        protein: ProteinRow,
        mutant: &str,
        consequence: Option<String>,
        origin: OriginDraft,
    ) -> Result<Option<String>> {
        self.add_protein(protein.clone())?;
        let (start, end, ref_aa, alt_aa, kind) =
            if let Some((start, end, ref_aa, alt_aa)) = diff_edit(&protein.sequence, mutant) {
                let kind = edit_kind(&ref_aa, &alt_aa).to_string();
                (start, end, ref_aa, alt_aa, kind)
            } else {
                // A source record can claim a variant that leaves the protein
                // unchanged. Keep it as an identity alteration so provenance
                // and flat-FASTA export remain complete.
                (
                    0usize,
                    0usize,
                    String::new(),
                    String::new(),
                    "identity".to_string(),
                )
            };
        // Use the source-independent accession plus the sequence hash as the
        // backbone key. Two proteins that share a reference sequence but have
        // different accessions stay separate; the same protein imported from
        // two sources (COSMIC, VCF, ClinVar, cBioPortal) gets one alteration.
        let alteration_id = md5_hex(&format!(
            "{}:{}:{}:{}:{}:{}",
            protein.accession, protein.sequence_md5, start, end, ref_aa, alt_aa
        ));
        if !self.alterations.contains_key(&alteration_id) {
            self.alterations.insert(
                alteration_id.clone(),
                AlterationRow {
                    alteration_id: alteration_id.clone(),
                    protein_id: protein.protein_id.clone(),
                    start: start as u32,
                    end: end as u32,
                    ref_aa: ref_aa.clone(),
                    alt_aa: alt_aa.clone(),
                    kind,
                    consequence,
                },
            );
        }
        let ordinal = self.origins.len() as u64;
        self.origins.push(OriginRow {
            alteration_id: alteration_id.clone(),
            ordinal,
            fasta_header: origin.fasta_header,
            assembly: origin.assembly,
            chrom: origin.chrom,
            pos: origin.pos,
            ref_allele: origin.ref_allele,
            alt_allele: origin.alt_allele,
            transcript: origin.transcript,
            source_database: origin.source_database,
            source_version: origin.source_version,
            record_id: origin.record_id,
            population_af: origin.population_af,
            clinical_significance: origin.clinical_significance,
            evidence: origin.evidence,
        });
        Ok(Some(alteration_id))
    }

    pub fn add_sample(&mut self, sample: SampleRow) {
        self.samples.insert(sample.sample_id.clone(), sample);
    }

    pub fn add_carrier(&mut self, carrier: CarrierRow) {
        self.carriers.push(carrier);
    }

    pub fn add_site(&mut self, site: SiteRow) {
        self.sites.push(site);
    }

    pub fn protein_count(&self) -> usize {
        self.proteins.len()
    }

    pub fn alteration_count(&self) -> usize {
        self.alterations.len()
    }

    pub fn origin_count(&self) -> usize {
        self.origins.len()
    }

    pub fn origins(&self) -> &[OriginRow] {
        &self.origins
    }

    pub fn write(&self, dir: &Path, mut metadata: GraphMetadata) -> Result<()> {
        metadata.schema_version = SCHEMA_VERSION;
        if metadata.reference_proteome_md5.is_empty() {
            metadata.reference_proteome_md5 =
                reference_proteome_md5(self.proteins.values().map(|p| p.sequence.as_bytes()));
        }
        let parent = dir
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."));
        std::fs::create_dir_all(parent)?;
        let name = dir
            .file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_else(|| "graph".to_string());
        let unique = format!(
            "{}.{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map(|d| d.as_nanos())
                .unwrap_or(0)
        );
        let temp = parent.join(format!(".{name}.{unique}.tmp"));
        std::fs::create_dir(&temp)?;

        let write_result = (|| -> Result<()> {
            write_proteins(&temp, &self.proteins)?;
            write_alterations(&temp, &self.alterations)?;
            write_origins(&temp, &self.origins)?;
            write_samples(&temp, &self.samples)?;
            write_carriers(&temp, &self.carriers)?;
            write_sites(&temp, &self.sites)?;
            // metadata.json is written last, after every Parquet table.
            let meta_path = temp.join("metadata.json");
            let mut writer = BufWriter::new(File::create(meta_path)?);
            serde_json::to_writer_pretty(&mut writer, &metadata)?;
            writer.flush()?;
            Ok(())
        })();
        if let Err(err) = write_result {
            let _ = std::fs::remove_dir_all(&temp);
            return Err(err);
        }

        if !dir.exists() {
            if let Err(err) = std::fs::rename(&temp, dir) {
                let _ = std::fs::remove_dir_all(&temp);
                return Err(err.into());
            }
            return Ok(());
        }

        // Publish by swapping the complete new directory into place. The old
        // directory is moved aside first and restored if the rename fails, so
        // a rerun never leaves a mixed half-old/half-new graph.
        let backup = parent.join(format!(".{name}.{unique}.bak"));
        if let Err(err) = std::fs::rename(dir, &backup) {
            let _ = std::fs::remove_dir_all(&temp);
            return Err(err.into());
        }
        match std::fs::rename(&temp, dir) {
            Ok(()) => {
                if backup.is_dir() {
                    let _ = std::fs::remove_dir_all(&backup);
                } else {
                    let _ = std::fs::remove_file(&backup);
                }
                Ok(())
            }
            Err(err) => {
                let _ = std::fs::rename(&backup, dir);
                let _ = std::fs::remove_dir_all(&temp);
                Err(err.into())
            }
        }
    }
}

fn parquet_writer_properties() -> WriterProperties {
    WriterProperties::builder()
        .set_compression(Compression::SNAPPY)
        .set_max_row_group_row_count(Some(128 * 1024))
        .set_key_value_metadata(Some(vec![KeyValue::new(
            PARQUET_SCHEMA_VERSION_KEY.to_string(),
            SCHEMA_VERSION.to_string(),
        )]))
        .build()
}

fn write_batch(path: &Path, schema: Arc<Schema>, columns: Vec<ArrayRef>) -> Result<()> {
    let file = File::create(path).with_context(|| format!("create {}", path.display()))?;
    let mut writer = ArrowWriter::try_new(file, schema.clone(), Some(parquet_writer_properties()))?;
    let batch = RecordBatch::try_new(schema, columns)?;
    writer.write(&batch)?;
    writer.close()?;
    Ok(())
}

fn proteins_schema() -> Arc<Schema> {
    Arc::new(Schema::new(vec![
        Field::new("protein_id", DataType::Utf8, false),
        Field::new("accession", DataType::Utf8, false),
        Field::new("gene", DataType::Utf8, true),
        Field::new("transcript", DataType::Utf8, true),
        Field::new("sequence", DataType::Utf8, false),
        Field::new("sequence_md5", DataType::Utf8, false),
    ]))
}

fn write_proteins(dir: &Path, proteins: &IndexMap<String, ProteinRow>) -> Result<()> {
    let ids: Vec<String> = proteins.keys().cloned().collect();
    let acc: Vec<String> = proteins.values().map(|p| p.accession.clone()).collect();
    let genes: Vec<Option<String>> = proteins.values().map(|p| p.gene.clone()).collect();
    let tx: Vec<Option<String>> = proteins.values().map(|p| p.transcript.clone()).collect();
    let seq: Vec<String> = proteins.values().map(|p| p.sequence.clone()).collect();
    let md5: Vec<String> = proteins.values().map(|p| p.sequence_md5.clone()).collect();
    write_batch(
        &dir.join("proteins.parquet"),
        proteins_schema(),
        vec![
            Arc::new(StringArray::from(ids)),
            Arc::new(StringArray::from(acc)),
            Arc::new(StringArray::from(genes)),
            Arc::new(StringArray::from(tx)),
            Arc::new(StringArray::from(seq)),
            Arc::new(StringArray::from(md5)),
        ],
    )
}

fn alterations_schema() -> Arc<Schema> {
    Arc::new(Schema::new(vec![
        Field::new("alteration_id", DataType::Utf8, false),
        Field::new("protein_id", DataType::Utf8, false),
        Field::new("start", DataType::UInt32, false),
        Field::new("end", DataType::UInt32, false),
        Field::new("ref_aa", DataType::Utf8, false),
        Field::new("alt_aa", DataType::Utf8, false),
        Field::new("kind", DataType::Utf8, false),
        Field::new("consequence", DataType::Utf8, true),
    ]))
}

fn write_alterations(dir: &Path, alterations: &IndexMap<String, AlterationRow>) -> Result<()> {
    let mut sorted: Vec<&AlterationRow> = alterations.values().collect();
    sorted.sort_by(|a, b| {
        a.protein_id
            .cmp(&b.protein_id)
            .then_with(|| a.start.cmp(&b.start))
            .then_with(|| a.end.cmp(&b.end))
            .then_with(|| a.alteration_id.cmp(&b.alteration_id))
    });
    let ids: Vec<String> = sorted.iter().map(|a| a.alteration_id.clone()).collect();
    let proteins: Vec<String> = sorted.iter().map(|a| a.protein_id.clone()).collect();
    let starts: Vec<u32> = sorted.iter().map(|a| a.start).collect();
    let ends: Vec<u32> = sorted.iter().map(|a| a.end).collect();
    let refs: Vec<String> = sorted.iter().map(|a| a.ref_aa.clone()).collect();
    let alts: Vec<String> = sorted.iter().map(|a| a.alt_aa.clone()).collect();
    let kinds: Vec<String> = sorted.iter().map(|a| a.kind.clone()).collect();
    let consequences: Vec<Option<String>> = sorted.iter().map(|a| a.consequence.clone()).collect();
    write_batch(
        &dir.join("alterations.parquet"),
        alterations_schema(),
        vec![
            Arc::new(StringArray::from(ids)),
            Arc::new(StringArray::from(proteins)),
            Arc::new(UInt32Array::from(starts)),
            Arc::new(UInt32Array::from(ends)),
            Arc::new(StringArray::from(refs)),
            Arc::new(StringArray::from(alts)),
            Arc::new(StringArray::from(kinds)),
            Arc::new(StringArray::from(consequences)),
        ],
    )
}

fn origins_schema() -> Arc<Schema> {
    Arc::new(Schema::new(vec![
        Field::new("alteration_id", DataType::Utf8, false),
        Field::new("ordinal", DataType::UInt64, false),
        Field::new("fasta_header", DataType::Utf8, false),
        Field::new("assembly", DataType::Utf8, true),
        Field::new("chrom", DataType::Utf8, true),
        Field::new("pos", DataType::UInt64, true),
        Field::new("ref_allele", DataType::Utf8, true),
        Field::new("alt_allele", DataType::Utf8, true),
        Field::new("transcript", DataType::Utf8, true),
        Field::new("source_database", DataType::Utf8, true),
        Field::new("source_version", DataType::Utf8, true),
        Field::new("record_id", DataType::Utf8, true),
        Field::new("population_af", DataType::Float64, true),
        Field::new("clinical_significance", DataType::Utf8, true),
        Field::new("evidence", DataType::Utf8, true),
    ]))
}

fn write_origins(dir: &Path, origins: &[OriginRow]) -> Result<()> {
    let mut origins: Vec<&OriginRow> = origins.iter().collect();
    origins.sort_by_key(|o| o.ordinal);
    let alteration_ids: Vec<String> = origins.iter().map(|o| o.alteration_id.clone()).collect();
    let ordinals: Vec<u64> = origins.iter().map(|o| o.ordinal).collect();
    let headers: Vec<String> = origins.iter().map(|o| o.fasta_header.clone()).collect();
    let assemblies: Vec<Option<String>> = origins.iter().map(|o| o.assembly.clone()).collect();
    let chroms: Vec<Option<String>> = origins.iter().map(|o| o.chrom.clone()).collect();
    let positions: Vec<Option<u64>> = origins.iter().map(|o| o.pos).collect();
    let refs: Vec<Option<String>> = origins.iter().map(|o| o.ref_allele.clone()).collect();
    let alts: Vec<Option<String>> = origins.iter().map(|o| o.alt_allele.clone()).collect();
    let tx: Vec<Option<String>> = origins.iter().map(|o| o.transcript.clone()).collect();
    let dbs: Vec<Option<String>> = origins.iter().map(|o| o.source_database.clone()).collect();
    let versions: Vec<Option<String>> = origins.iter().map(|o| o.source_version.clone()).collect();
    let record_ids: Vec<Option<String>> = origins.iter().map(|o| o.record_id.clone()).collect();
    let afs: Vec<Option<f64>> = origins.iter().map(|o| o.population_af).collect();
    let clin: Vec<Option<String>> = origins
        .iter()
        .map(|o| o.clinical_significance.clone())
        .collect();
    let evidence: Vec<Option<String>> = origins.iter().map(|o| o.evidence.clone()).collect();
    write_batch(
        &dir.join("origins.parquet"),
        origins_schema(),
        vec![
            Arc::new(StringArray::from(alteration_ids)),
            Arc::new(UInt64Array::from(ordinals)),
            Arc::new(StringArray::from(headers)),
            Arc::new(StringArray::from(assemblies)),
            Arc::new(StringArray::from(chroms)),
            Arc::new(UInt64Array::from(positions)),
            Arc::new(StringArray::from(refs)),
            Arc::new(StringArray::from(alts)),
            Arc::new(StringArray::from(tx)),
            Arc::new(StringArray::from(dbs)),
            Arc::new(StringArray::from(versions)),
            Arc::new(StringArray::from(record_ids)),
            Arc::new(Float64Array::from(afs)),
            Arc::new(StringArray::from(clin)),
            Arc::new(StringArray::from(evidence)),
        ],
    )
}

fn samples_schema() -> Arc<Schema> {
    Arc::new(Schema::new(vec![
        Field::new("sample_id", DataType::Utf8, false),
        Field::new("cohort", DataType::Utf8, true),
        Field::new("ancestry", DataType::Utf8, true),
        Field::new("metadata_json", DataType::Utf8, true),
    ]))
}

fn write_samples(dir: &Path, samples: &IndexMap<String, SampleRow>) -> Result<()> {
    let ids: Vec<String> = samples.keys().cloned().collect();
    let cohorts: Vec<Option<String>> = samples.values().map(|s| s.cohort.clone()).collect();
    let ancestry: Vec<Option<String>> = samples.values().map(|s| s.ancestry.clone()).collect();
    let metadata: Vec<Option<String>> = samples.values().map(|s| s.metadata_json.clone()).collect();
    write_batch(
        &dir.join("samples.parquet"),
        samples_schema(),
        vec![
            Arc::new(StringArray::from(ids)),
            Arc::new(StringArray::from(cohorts)),
            Arc::new(StringArray::from(ancestry)),
            Arc::new(StringArray::from(metadata)),
        ],
    )
}

fn carriers_schema() -> Arc<Schema> {
    Arc::new(Schema::new(vec![
        Field::new("alteration_id", DataType::Utf8, false),
        Field::new("sample_id", DataType::Utf8, false),
        Field::new("genotype", DataType::Utf8, true),
        Field::new("phase_set", DataType::Utf8, true),
        Field::new("haplotype", DataType::UInt8, true),
    ]))
}

fn write_carriers(dir: &Path, carriers: &[CarrierRow]) -> Result<()> {
    let alterations: Vec<String> = carriers.iter().map(|c| c.alteration_id.clone()).collect();
    let samples: Vec<String> = carriers.iter().map(|c| c.sample_id.clone()).collect();
    let genotypes: Vec<Option<String>> = carriers.iter().map(|c| c.genotype.clone()).collect();
    let phase_sets: Vec<Option<String>> = carriers.iter().map(|c| c.phase_set.clone()).collect();
    let haplotypes: Vec<Option<u8>> = carriers.iter().map(|c| c.haplotype).collect();
    write_batch(
        &dir.join("carriers.parquet"),
        carriers_schema(),
        vec![
            Arc::new(StringArray::from(alterations)),
            Arc::new(StringArray::from(samples)),
            Arc::new(StringArray::from(genotypes)),
            Arc::new(StringArray::from(phase_sets)),
            Arc::new(UInt8Array::from(haplotypes)),
        ],
    )
}

fn sites_schema() -> Arc<Schema> {
    Arc::new(Schema::new(vec![
        Field::new("protein_id", DataType::Utf8, false),
        Field::new("position", DataType::UInt32, false),
        Field::new("modification", DataType::Utf8, false),
        Field::new("source", DataType::Utf8, true),
        Field::new("evidence", DataType::Utf8, true),
    ]))
}

fn write_sites(dir: &Path, sites: &[SiteRow]) -> Result<()> {
    let proteins: Vec<String> = sites.iter().map(|s| s.protein_id.clone()).collect();
    let positions: Vec<u32> = sites.iter().map(|s| s.position).collect();
    let modifications: Vec<String> = sites.iter().map(|s| s.modification.clone()).collect();
    let sources: Vec<Option<String>> = sites.iter().map(|s| s.source.clone()).collect();
    let evidence: Vec<Option<String>> = sites.iter().map(|s| s.evidence.clone()).collect();
    write_batch(
        &dir.join("sites.parquet"),
        sites_schema(),
        vec![
            Arc::new(StringArray::from(proteins)),
            Arc::new(UInt32Array::from(positions)),
            Arc::new(StringArray::from(modifications)),
            Arc::new(StringArray::from(sources)),
            Arc::new(StringArray::from(evidence)),
        ],
    )
}

fn check_parquet_schema_version(path: &Path) -> Result<()> {
    let file = File::open(path).with_context(|| format!("open {}", path.display()))?;
    let builder = ParquetRecordBatchReaderBuilder::try_new(file)?;
    let metadata = builder.metadata().file_metadata();
    if let Some(entries) = metadata.key_value_metadata() {
        if let Some(entry) = entries
            .iter()
            .find(|entry| entry.key == PARQUET_SCHEMA_VERSION_KEY)
        {
            let version = entry
                .value
                .as_deref()
                .and_then(|value| value.parse::<u32>().ok())
                .with_context(|| {
                    format!(
                        "{} has an invalid {} value",
                        path.display(),
                        PARQUET_SCHEMA_VERSION_KEY
                    )
                })?;
            if version != SCHEMA_VERSION {
                bail!(
                    "{} uses schema version {}, this pgatk reads schema version {}",
                    path.display(),
                    version,
                    SCHEMA_VERSION
                );
            }
        }
    }
    Ok(())
}

/// Read only `metadata.json` (lightweight inspection for consumers that do
/// not need to materialise every Parquet table).
pub fn read_graph_metadata(dir: &Path) -> Result<GraphMetadata> {
    let meta_path = dir.join("metadata.json");
    let text = std::fs::read_to_string(&meta_path)
        .with_context(|| format!("open {}", meta_path.display()))?;
    serde_json::from_str(&text).with_context(|| format!("parse {}", meta_path.display()))
}

fn read_table(path: &Path) -> Result<Vec<RecordBatch>> {
    check_parquet_schema_version(path)?;
    let file = File::open(path).with_context(|| format!("open {}", path.display()))?;
    let builder = ParquetRecordBatchReaderBuilder::try_new(file)?;
    let reader = builder.build()?;
    let mut batches = Vec::new();
    for batch in reader {
        batches.push(batch?);
    }
    Ok(batches)
}

fn str_at(batch: &RecordBatch, col: usize, row: usize) -> Option<String> {
    batch
        .column(col)
        .as_any()
        .downcast_ref::<StringArray>()
        .map(|a| a.value(row).to_string())
}

fn opt_str_at(batch: &RecordBatch, col: usize, row: usize) -> Option<String> {
    let a = batch.column(col).as_any().downcast_ref::<StringArray>()?;
    if a.is_null(row) {
        None
    } else {
        Some(a.value(row).to_string())
    }
}

pub struct GraphReader {
    pub proteins: IndexMap<String, ProteinRow>,
    pub alterations: IndexMap<String, AlterationRow>,
    pub origins: Vec<OriginRow>,
    pub samples: IndexMap<String, SampleRow>,
    pub carriers: Vec<CarrierRow>,
}

impl GraphReader {
    pub fn open(dir: &Path) -> Result<Self> {
        Self::open_filtered(dir, true, true)
    }

    fn open_filtered(dir: &Path, load_origins: bool, load_carriers: bool) -> Result<Self> {
        let mut proteins = IndexMap::new();
        for batch in read_table(&dir.join("proteins.parquet"))? {
            for row in 0..batch.num_rows() {
                let row = ProteinRow {
                    protein_id: str_at(&batch, 0, row).unwrap_or_default(),
                    accession: str_at(&batch, 1, row).unwrap_or_default(),
                    gene: opt_str_at(&batch, 2, row),
                    transcript: opt_str_at(&batch, 3, row),
                    sequence: str_at(&batch, 4, row).unwrap_or_default(),
                    sequence_md5: str_at(&batch, 5, row).unwrap_or_default(),
                };
                proteins.insert(row.protein_id.clone(), row);
            }
        }
        let mut alterations = IndexMap::new();
        for batch in read_table(&dir.join("alterations.parquet"))? {
            for row in 0..batch.num_rows() {
                let alteration = AlterationRow {
                    alteration_id: str_at(&batch, 0, row).unwrap_or_default(),
                    protein_id: str_at(&batch, 1, row).unwrap_or_default(),
                    start: batch
                        .column(2)
                        .as_any()
                        .downcast_ref::<UInt32Array>()
                        .map(|a| a.value(row))
                        .unwrap_or(0),
                    end: batch
                        .column(3)
                        .as_any()
                        .downcast_ref::<UInt32Array>()
                        .map(|a| a.value(row))
                        .unwrap_or(0),
                    ref_aa: str_at(&batch, 4, row).unwrap_or_default(),
                    alt_aa: str_at(&batch, 5, row).unwrap_or_default(),
                    kind: str_at(&batch, 6, row).unwrap_or_default(),
                    consequence: opt_str_at(&batch, 7, row),
                };
                alterations.insert(alteration.alteration_id.clone(), alteration);
            }
        }
        let mut origins = Vec::new();
        if load_origins {
            for batch in read_table(&dir.join("origins.parquet"))? {
                for row in 0..batch.num_rows() {
                    origins.push(OriginRow {
                        alteration_id: str_at(&batch, 0, row).unwrap_or_default(),
                        ordinal: batch
                            .column(1)
                            .as_any()
                            .downcast_ref::<UInt64Array>()
                            .map(|a| a.value(row))
                            .unwrap_or(0),
                        fasta_header: str_at(&batch, 2, row).unwrap_or_default(),
                        assembly: opt_str_at(&batch, 3, row),
                        chrom: opt_str_at(&batch, 4, row),
                        pos: batch
                            .column(5)
                            .as_any()
                            .downcast_ref::<UInt64Array>()
                            .and_then(|a| {
                                if a.is_null(row) {
                                    None
                                } else {
                                    Some(a.value(row))
                                }
                            }),
                        ref_allele: opt_str_at(&batch, 6, row),
                        alt_allele: opt_str_at(&batch, 7, row),
                        transcript: opt_str_at(&batch, 8, row),
                        source_database: opt_str_at(&batch, 9, row),
                        source_version: opt_str_at(&batch, 10, row),
                        record_id: opt_str_at(&batch, 11, row),
                        population_af: batch
                            .column(12)
                            .as_any()
                            .downcast_ref::<Float64Array>()
                            .and_then(|a| {
                                if a.is_null(row) {
                                    None
                                } else {
                                    Some(a.value(row))
                                }
                            }),
                        clinical_significance: opt_str_at(&batch, 13, row),
                        evidence: opt_str_at(&batch, 14, row),
                    });
                }
            }
        }
        let mut samples = IndexMap::new();
        for batch in read_table(&dir.join("samples.parquet"))? {
            for row in 0..batch.num_rows() {
                let sample = SampleRow {
                    sample_id: str_at(&batch, 0, row).unwrap_or_default(),
                    cohort: opt_str_at(&batch, 1, row),
                    ancestry: opt_str_at(&batch, 2, row),
                    metadata_json: opt_str_at(&batch, 3, row),
                };
                samples.insert(sample.sample_id.clone(), sample);
            }
        }
        let mut carriers = Vec::new();
        if load_carriers {
            for batch in read_table(&dir.join("carriers.parquet"))? {
                for row in 0..batch.num_rows() {
                    carriers.push(CarrierRow {
                        alteration_id: str_at(&batch, 0, row).unwrap_or_default(),
                        sample_id: str_at(&batch, 1, row).unwrap_or_default(),
                        genotype: opt_str_at(&batch, 2, row),
                        phase_set: opt_str_at(&batch, 3, row),
                        haplotype: batch
                            .column(4)
                            .as_any()
                            .downcast_ref::<UInt8Array>()
                            .and_then(|a| {
                                if a.is_null(row) {
                                    None
                                } else {
                                    Some(a.value(row))
                                }
                            }),
                    });
                }
            }
        }
        Ok(Self {
            proteins,
            alterations,
            origins,
            samples,
            carriers,
        })
    }

    pub fn mutant_sequence(&self, origin: &OriginRow) -> Result<String> {
        self.mutant_sequence_for_alteration(&origin.alteration_id)
    }

    pub fn mutant_sequence_for_alteration(&self, alteration_id: &str) -> Result<String> {
        let alteration = self
            .alterations
            .get(alteration_id)
            .with_context(|| format!("missing alteration {alteration_id}"))?;
        let protein = self
            .proteins
            .get(&alteration.protein_id)
            .with_context(|| format!("missing protein {}", alteration.protein_id))?;
        let start = alteration.start as usize;
        let end = alteration.end as usize;
        if end > protein.sequence.len() || start > end {
            bail!(
                "alteration {} is outside protein {}",
                alteration.alteration_id,
                protein.protein_id
            );
        }
        if protein.sequence[start..end] != alteration.ref_aa {
            bail!(
                "alteration {} ref does not match protein {}",
                alteration.alteration_id,
                protein.protein_id
            );
        }
        let mut out =
            String::with_capacity(protein.sequence.len() - (end - start) + alteration.alt_aa.len());
        out.push_str(&protein.sequence[..start]);
        out.push_str(&alteration.alt_aa);
        out.push_str(&protein.sequence[end..]);
        Ok(out)
    }

    /// Enumerate compatible alterations carried on one sample haplotype.
    ///
    /// Only non-overlapping edits on the same `(sample, phase_set, haplotype)`
    /// whose start positions lie within [`MAX_COMBINATION_SPAN_AA`] are
    /// combined. Frameshift/stop-gain/stop-loss alterations end the haplotype.
    /// `max_alterations` is capped at 8 and combinations are capped per
    /// protein; reaching the cap stops adding combinations for that protein
    /// (with a warning) instead of aborting the whole export. Pass 1 to disable
    /// combinations.
    pub fn enumerate_combinations(&self, max_alterations: usize) -> Result<Vec<Combination>> {
        self.enumerate_combinations_with_limit(max_alterations, MAX_COMBINATIONS_PER_PROTEIN)
    }

    fn enumerate_combinations_with_limit(
        &self,
        max_alterations: usize,
        max_combinations_per_protein: usize,
    ) -> Result<Vec<Combination>> {
        if max_alterations < 2 {
            return Ok(Vec::new());
        }
        if max_alterations > 8 {
            eprintln!(
                "Warning: max_alterations {max_alterations} exceeds the supported maximum of 8; capping at 8."
            );
        }
        let max_alterations = max_alterations.min(8);
        let mut groups: IndexMap<(String, Option<String>, u8), Vec<&CarrierRow>> = IndexMap::new();
        for carrier in &self.carriers {
            if let Some(haplotype) = carrier.haplotype {
                groups
                    .entry((
                        carrier.sample_id.clone(),
                        carrier.phase_set.clone(),
                        haplotype,
                    ))
                    .or_default()
                    .push(carrier);
            }
        }

        let mut combinations: IndexMap<(String, Vec<String>), Combination> = IndexMap::new();
        let mut combination_counts: HashMap<String, usize> = HashMap::new();
        let mut truncated_proteins: HashSet<String> = HashSet::new();
        for ((sample_id, _, _), carriers) in groups {
            let mut by_protein: IndexMap<String, Vec<&AlterationRow>> = IndexMap::new();
            for carrier in carriers {
                if let Some(alteration) = self.alterations.get(&carrier.alteration_id) {
                    if alteration.kind == "identity" {
                        continue;
                    }
                    by_protein
                        .entry(alteration.protein_id.clone())
                        .or_default()
                        .push(alteration);
                }
            }
            for (protein_id, mut alterations) in by_protein {
                if truncated_proteins.contains(&protein_id) {
                    continue;
                }
                alterations.sort_by_key(|a| (a.start, a.end, a.alteration_id.clone()));
                alterations.dedup_by_key(|a| a.alteration_id.clone());
                if alterations.len() < 2 {
                    continue;
                }
                let Some(protein) = self.proteins.get(&protein_id) else {
                    continue;
                };
                let mut chosen = Vec::new();
                let mut truncated = false;
                enumerate_group(
                    &alterations,
                    protein.sequence.len(),
                    0,
                    max_alterations,
                    &mut chosen,
                    &mut combinations,
                    &mut combination_counts,
                    max_combinations_per_protein,
                    &sample_id,
                    &mut truncated,
                )?;
                if truncated {
                    eprintln!(
                        "Warning: capped combinations for protein {protein_id} at {max_combinations_per_protein}; skipping further combinations for this protein."
                    );
                    truncated_proteins.insert(protein_id);
                }
            }
        }

        let mut out: Vec<Combination> = combinations.into_values().collect();
        out.sort_by(|a, b| {
            a.protein_id
                .cmp(&b.protein_id)
                .then_with(|| a.alteration_ids.cmp(&b.alteration_ids))
        });
        Ok(out)
    }

    /// Reconstruct a combination's protein sequence from the reference and its
    /// edits. Combinations store only alteration ids, so enumeration does not
    /// retain a full protein sequence per combination in memory.
    pub fn combination_sequence(&self, combination: &Combination) -> Result<String> {
        let protein = self
            .proteins
            .get(&combination.protein_id)
            .with_context(|| format!("missing protein {}", combination.protein_id))?;
        let mut edits = Vec::with_capacity(combination.alteration_ids.len());
        for alteration_id in &combination.alteration_ids {
            let alteration = self
                .alterations
                .get(alteration_id)
                .with_context(|| format!("missing alteration {alteration_id}"))?;
            if alteration.protein_id != combination.protein_id {
                bail!(
                    "alteration {} belongs to protein {}, not {}",
                    alteration_id,
                    alteration.protein_id,
                    combination.protein_id
                );
            }
            edits.push(alteration);
        }
        apply_edits(&protein.sequence, &edits)
    }

    /// Export one FASTA entry per origin, ordered by the source ordinal, and
    /// optionally append phased multi-alteration combinations.
    pub fn export_fasta_with_combinations(
        &self,
        path: &Path,
        max_alterations: usize,
    ) -> Result<usize> {
        self.export_fasta_with_combinations_limit(
            path,
            max_alterations,
            MAX_COMBINATIONS_PER_PROTEIN,
        )
    }

    fn export_fasta_with_combinations_limit(
        &self,
        path: &Path,
        max_alterations: usize,
        max_combinations_per_protein: usize,
    ) -> Result<usize> {
        let combinations =
            self.enumerate_combinations_with_limit(max_alterations, max_combinations_per_protein)?;
        let origins = self.unique_origins_by_ordinal();
        write_fasta_atomic(path, |out| {
            for origin in &origins {
                writeln!(out, ">{}", origin.fasta_header)?;
                writeln!(out, "{}", self.mutant_sequence(origin)?)?;
            }
            for combination in &combinations {
                let header = format!(
                    "{}:{}",
                    combination.protein_id,
                    combination.alteration_ids.join("+")
                );
                writeln!(out, ">{header}")?;
                writeln!(out, "{}", self.combination_sequence(combination)?)?;
            }
            Ok(())
        })?;
        Ok(combinations.len())
    }

    /// Export one FASTA entry per origin, ordered by the source ordinal.
    pub fn export_fasta(&self, path: &Path) -> Result<()> {
        let origins = self.unique_origins_by_ordinal();
        write_fasta_atomic(path, |out| {
            for origin in &origins {
                writeln!(out, ">{}", origin.fasta_header)?;
                writeln!(out, "{}", self.mutant_sequence(origin)?)?;
            }
            Ok(())
        })
    }

    /// Flat pgatk FASTA files deduplicate repeated headers (COSMIC and
    /// cBioPortal can have many source rows behind one header). Keep the first
    /// origin in source order so export reproduces the flat output while the
    /// graph retains every origin row.
    fn unique_origins_by_ordinal(&self) -> Vec<&OriginRow> {
        let mut origins: Vec<&OriginRow> = self.origins.iter().collect();
        origins.sort_by_key(|o| o.ordinal);
        let mut seen: HashSet<&str> = HashSet::new();
        origins
            .into_iter()
            .filter(|o| seen.insert(o.fasta_header.as_str()))
            .collect()
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ExportSummary {
    pub fasta_entries: usize,
    pub proteins: usize,
    pub alterations: usize,
    pub carriers: usize,
    pub combinations: usize,
}

fn parquet_row_count(path: &Path) -> Result<usize> {
    let file = File::open(path).with_context(|| format!("open {}", path.display()))?;
    let builder = ParquetRecordBatchReaderBuilder::try_new(file)?;
    Ok(builder.metadata().file_metadata().num_rows() as usize)
}

/// Export a graph directory without materialising `origins.parquet` (or
/// `carriers.parquet` when combinations are disabled) in memory.
///
/// Origins are streamed in `ordinal` order in bounded Arrow batches.
pub fn export_fasta_from_dir(
    dir: &Path,
    path: &Path,
    max_alterations: usize,
) -> Result<ExportSummary> {
    let reader = GraphReader::open_filtered(dir, false, max_alterations >= 2)?;
    let combinations = if max_alterations >= 2 {
        reader.enumerate_combinations_with_limit(max_alterations, MAX_COMBINATIONS_PER_PROTEIN)?
    } else {
        Vec::new()
    };
    let carriers = if max_alterations >= 2 {
        reader.carriers.len()
    } else {
        parquet_row_count(&dir.join("carriers.parquet"))?
    };
    let origins_path = dir.join("origins.parquet");
    let mut origin_entries = 0usize;
    write_fasta_atomic(path, |out| {
        check_parquet_schema_version(&origins_path)?;
        let file = File::open(&origins_path)
            .with_context(|| format!("open {}", origins_path.display()))?;
        let builder = ParquetRecordBatchReaderBuilder::try_new(file)?;
        let parquet_reader = builder.with_batch_size(8192).build()?;
        let mut seen_headers: HashSet<String> = HashSet::new();
        for batch in parquet_reader {
            let batch = batch?;
            let ids = batch
                .column_by_name("alteration_id")
                .and_then(|column| column.as_any().downcast_ref::<StringArray>())
                .context("origins.parquet missing alteration_id")?;
            let headers = batch
                .column_by_name("fasta_header")
                .and_then(|column| column.as_any().downcast_ref::<StringArray>())
                .context("origins.parquet missing fasta_header")?;
            for row in 0..batch.num_rows() {
                let header = headers.value(row);
                if !seen_headers.insert(header.to_string()) {
                    continue;
                }
                let sequence = reader.mutant_sequence_for_alteration(ids.value(row))?;
                writeln!(out, ">{header}")?;
                writeln!(out, "{sequence}")?;
                origin_entries += 1;
            }
        }
        for combination in &combinations {
            let header = format!(
                "{}:{}",
                combination.protein_id,
                combination.alteration_ids.join("+")
            );
            writeln!(out, ">{header}")?;
            writeln!(out, "{}", reader.combination_sequence(combination)?)?;
        }
        Ok(())
    })?;
    Ok(ExportSummary {
        fasta_entries: origin_entries + combinations.len(),
        proteins: reader.proteins.len(),
        alterations: reader.alterations.len(),
        carriers,
        combinations: combinations.len(),
    })
}

fn is_terminal_alteration(alteration: &AlterationRow, protein_len: usize) -> bool {
    if matches!(alteration.kind.as_str(), "stop_gained" | "stop_lost") {
        return true;
    }
    if alteration.alt_aa.contains('*') || alteration.ref_aa.contains('*') {
        return true;
    }
    let changes_length = alteration.alt_aa.len() != alteration.ref_aa.len();
    if changes_length && alteration.end as usize >= protein_len {
        return true;
    }
    match alteration.consequence.as_deref() {
        Some(c) => {
            let c = c.to_ascii_lowercase();
            c.contains("frameshift") || c.contains("stop_gained") || c.contains("stop_lost")
        }
        None => false,
    }
}

fn apply_edits(protein: &str, edits: &[&AlterationRow]) -> Result<String> {
    let mut out = String::with_capacity(protein.len());
    let mut cursor = 0usize;
    for edit in edits {
        let start = edit.start as usize;
        let end = edit.end as usize;
        if start < cursor || end > protein.len() || start > end {
            bail!(
                "overlapping or out-of-range alteration {}",
                edit.alteration_id
            );
        }
        if protein[start..end] != edit.ref_aa {
            bail!(
                "alteration {} does not match the reference protein",
                edit.alteration_id
            );
        }
        out.push_str(&protein[cursor..start]);
        out.push_str(&edit.alt_aa);
        cursor = end;
    }
    out.push_str(&protein[cursor..]);
    Ok(out)
}

#[allow(clippy::too_many_arguments)]
fn enumerate_group(
    alterations: &[&AlterationRow],
    protein_len: usize,
    start_idx: usize,
    max_alterations: usize,
    chosen: &mut Vec<usize>,
    combinations: &mut IndexMap<(String, Vec<String>), Combination>,
    combination_counts: &mut HashMap<String, usize>,
    max_combinations_per_protein: usize,
    sample_id: &str,
    truncated: &mut bool,
) -> Result<()> {
    if *truncated {
        return Ok(());
    }
    if chosen.len() >= 2 {
        let edits: Vec<&AlterationRow> = chosen.iter().map(|&i| alterations[i]).collect();
        let ids: Vec<String> = edits.iter().map(|a| a.alteration_id.clone()).collect();
        let protein_id = edits[0].protein_id.clone();
        let key = (protein_id.clone(), ids.clone());
        if !combinations.contains_key(&key) {
            let count = combination_counts.entry(protein_id.clone()).or_insert(0);
            if *count >= max_combinations_per_protein {
                *truncated = true;
                return Ok(());
            }
            *count += 1;
        }
        combinations
            .entry(key)
            .and_modify(|c| {
                if !c.sample_ids.iter().any(|s| s == sample_id) {
                    c.sample_ids.push(sample_id.to_string());
                }
            })
            .or_insert_with(|| Combination {
                protein_id,
                alteration_ids: ids,
                sample_ids: vec![sample_id.to_string()],
            });
    }
    if chosen.len() == max_alterations {
        return Ok(());
    }
    for i in start_idx..alterations.len() {
        if *truncated {
            break;
        }
        if let Some(&first) = chosen.first() {
            // Alterations are sorted by start; once the first edit is more
            // than one peptide length behind, no later edit can join it.
            if alterations[i]
                .start
                .saturating_sub(alterations[first].start)
                > MAX_COMBINATION_SPAN_AA
            {
                break;
            }
        }
        if let Some(&last) = chosen.last() {
            let last_alt = alterations[last];
            if is_terminal_alteration(last_alt, protein_len) {
                break;
            }
            if last_alt.end > alterations[i].start {
                continue;
            }
            if last_alt.start == last_alt.end
                && alterations[i].start == alterations[i].end
                && last_alt.start == alterations[i].start
            {
                continue;
            }
        }
        chosen.push(i);
        enumerate_group(
            alterations,
            protein_len,
            i + 1,
            max_alterations,
            chosen,
            combinations,
            combination_counts,
            max_combinations_per_protein,
            sample_id,
            truncated,
        )?;
        chosen.pop();
    }
    Ok(())
}

fn write_fasta_atomic<F>(path: &Path, write: F) -> Result<()>
where
    F: FnOnce(&mut BufWriter<File>) -> Result<()>,
{
    let parent = path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    let file_name = path
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_else(|| "output".to_string());
    let temp = parent.join(format!(
        ".{}.{}.{}.tmp",
        file_name,
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map(|d| d.as_nanos())
            .unwrap_or(0)
    ));
    let file = File::create(&temp)?;
    let result = (|| -> Result<()> {
        let mut out = BufWriter::new(file);
        write(&mut out)?;
        out.flush()?;
        Ok(())
    })();
    if let Err(err) = result {
        let _ = std::fs::remove_file(&temp);
        return Err(err);
    }
    if let Err(err) = std::fs::rename(&temp, path) {
        let _ = std::fs::remove_file(&temp);
        return Err(err.into());
    }
    Ok(())
}

pub fn graph_dir(path: &Path) -> PathBuf {
    path.to_path_buf()
}

#[cfg(test)]
mod tests {
    use super::*;
    use tempfile::tempdir;

    #[test]
    fn diff_and_roundtrip() {
        let mut builder = GraphBuilder::new();
        let protein = ProteinRow::new("P1", "P1", None, None, "MPEPTIDEK");
        builder
            .add_variant(
                protein.clone(),
                "MPEPTIDQK",
                Some("missense_variant".to_string()),
                OriginDraft {
                    fasta_header: "var_1.10.A.C_P1".to_string(),
                    chrom: Some("1".to_string()),
                    pos: Some(10),
                    ..Default::default()
                },
            )
            .unwrap();
        let dir = tempdir().unwrap();
        builder
            .write(
                dir.path(),
                GraphMetadata {
                    schema_version: SCHEMA_VERSION,
                    pgatk_version: "test".to_string(),
                    reference_proteome_md5: String::new(),
                    assembly: Some("GRCh38".to_string()),
                    annotation_release: None,
                    settings: serde_json::json!({}),
                },
            )
            .unwrap();
        let reader = GraphReader::open(dir.path()).unwrap();
        assert_eq!(reader.proteins.len(), 1);
        assert_eq!(reader.alterations.len(), 1);
        let alteration = reader.alterations.values().next().unwrap();
        assert_eq!(alteration.kind, "substitution");
        let out = dir.path().join("out.fa");
        reader.export_fasta(&out).unwrap();
        let text = std::fs::read_to_string(out).unwrap();
        assert_eq!(text, ">var_1.10.A.C_P1\nMPEPTIDQK\n");
    }

    #[test]
    fn single_aa_stops_are_classified_as_stop_edits() {
        assert_eq!(edit_kind("Q", "*"), "stop_gained");
        assert_eq!(edit_kind("*", "Q"), "stop_lost");
        assert_eq!(edit_kind("Q", "R"), "substitution");
    }

    #[test]
    fn phased_combinations_are_enumerated() {
        let mut builder = GraphBuilder::new();
        let protein = ProteinRow::new("P1", "P1", None, None, "MPEPTIDEK");
        let first = builder
            .add_variant(
                protein.clone(),
                "APEPTIDEK",
                Some("missense_variant".to_string()),
                OriginDraft {
                    fasta_header: "v1".to_string(),
                    ..Default::default()
                },
            )
            .unwrap()
            .unwrap();
        let second = builder
            .add_variant(
                protein,
                "MPEPTIDER",
                Some("missense_variant".to_string()),
                OriginDraft {
                    fasta_header: "v2".to_string(),
                    ..Default::default()
                },
            )
            .unwrap()
            .unwrap();
        builder.add_sample(SampleRow {
            sample_id: "S1".to_string(),
            cohort: None,
            ancestry: None,
            metadata_json: None,
        });
        for alteration_id in [first, second] {
            builder.add_carrier(CarrierRow {
                alteration_id,
                sample_id: "S1".to_string(),
                genotype: Some("1|1".to_string()),
                phase_set: Some("ps1".to_string()),
                haplotype: Some(0),
            });
        }
        let dir = tempdir().unwrap();
        builder
            .write(
                dir.path(),
                GraphMetadata {
                    schema_version: SCHEMA_VERSION,
                    pgatk_version: "test".to_string(),
                    reference_proteome_md5: String::new(),
                    assembly: None,
                    annotation_release: None,
                    settings: serde_json::json!({}),
                },
            )
            .unwrap();
        let reader = GraphReader::open(dir.path()).unwrap();
        assert_eq!(reader.enumerate_combinations(1).unwrap().len(), 0);
        let combinations = reader.enumerate_combinations(2).unwrap();
        assert_eq!(combinations.len(), 1);
        assert_eq!(
            reader.combination_sequence(&combinations[0]).unwrap(),
            "APEPTIDER"
        );
        assert_eq!(combinations[0].sample_ids, vec!["S1".to_string()]);
    }

    fn graph_with_two_multi_variant_proteins() -> GraphReader {
        let mut builder = GraphBuilder::new();
        for (protein_id, sequence) in [("P1", "MPEPTIDEK"), ("P2", "MKVTAAGQR")] {
            let protein = ProteinRow::new(protein_id, protein_id, None, None, sequence);
            let mutants: Vec<String> = (0..3)
                .map(|i| {
                    let mut chars: Vec<char> = sequence.chars().collect();
                    chars[i] = if chars[i] == 'A' { 'G' } else { 'A' };
                    chars.into_iter().collect()
                })
                .collect();
            for (i, mutant) in mutants.into_iter().enumerate() {
                let id = builder
                    .add_variant(
                        protein.clone(),
                        &mutant,
                        None,
                        OriginDraft {
                            fasta_header: format!("v_{protein_id}_{i}"),
                            ..Default::default()
                        },
                    )
                    .unwrap()
                    .unwrap();
                builder.add_carrier(CarrierRow {
                    alteration_id: id,
                    sample_id: "S1".to_string(),
                    genotype: None,
                    phase_set: None,
                    haplotype: Some(0),
                });
            }
        }
        let dir = tempdir().unwrap();
        builder
            .write(
                dir.path(),
                GraphMetadata {
                    schema_version: SCHEMA_VERSION,
                    pgatk_version: "test".to_string(),
                    reference_proteome_md5: String::new(),
                    assembly: None,
                    annotation_release: None,
                    settings: serde_json::json!({}),
                },
            )
            .unwrap();
        GraphReader::open(dir.path()).unwrap()
    }

    #[test]
    fn combination_limit_is_per_protein() {
        let reader = graph_with_two_multi_variant_proteins();
        // Three pair combinations per protein: a global limit of three would
        // fail on the second protein, while the per-protein limit allows both.
        let combinations = reader.enumerate_combinations_with_limit(2, 3).unwrap();
        assert_eq!(combinations.len(), 6);
        assert_eq!(
            combinations.iter().filter(|c| c.protein_id == "P1").count(),
            3
        );
        assert_eq!(
            combinations.iter().filter(|c| c.protein_id == "P2").count(),
            3
        );
    }

    #[test]
    fn combination_limit_caps_per_protein_without_aborting_export() {
        let reader = graph_with_two_multi_variant_proteins();
        let dir = tempdir().unwrap();
        let existing = dir.path().join("existing.fa");
        std::fs::write(&existing, "old contents\n").unwrap();
        let count = reader
            .export_fasta_with_combinations_limit(&existing, 2, 2)
            .unwrap();
        assert_eq!(count, 4);
        let text = std::fs::read_to_string(&existing).unwrap();
        assert_ne!(text, "old contents\n");
        assert_eq!(text.matches('>').count(), 3 + 3 + 4);
        assert_eq!(text.matches(">P1:").count(), 2);
        assert_eq!(text.matches(">P2:").count(), 2);
        let leftovers: Vec<_> = std::fs::read_dir(dir.path())
            .unwrap()
            .map(|e| e.unwrap().file_name())
            .filter(|n| n.to_string_lossy().ends_with(".tmp"))
            .collect();
        assert!(leftovers.is_empty());
    }

    #[test]
    fn terminality_uses_the_edit_sequence_and_stops_combination() {
        let truncating = AlterationRow {
            alteration_id: "a".to_string(),
            protein_id: "P1".to_string(),
            start: 5,
            end: 9,
            ref_aa: "IDEK".to_string(),
            alt_aa: String::new(),
            kind: "deletion".to_string(),
            consequence: None,
        };
        assert!(is_terminal_alteration(&truncating, 9));
        let stop = AlterationRow {
            start: 2,
            end: 3,
            ref_aa: "A".to_string(),
            alt_aa: "*".to_string(),
            kind: "complex".to_string(),
            consequence: None,
            ..truncating.clone()
        };
        assert!(is_terminal_alteration(&stop, 9));
        let missense = AlterationRow {
            start: 2,
            end: 3,
            ref_aa: "A".to_string(),
            alt_aa: "G".to_string(),
            kind: "substitution".to_string(),
            consequence: None,
            ..truncating
        };
        assert!(!is_terminal_alteration(&missense, 9));
    }

    #[test]
    fn combinations_are_restricted_to_one_peptide_window() {
        let mut builder = GraphBuilder::new();
        let sequence = format!("M{}K", "A".repeat(100));
        let protein = ProteinRow::new("P1", "P1", None, None, sequence.clone());
        let mut ids = Vec::new();
        for pos in [10usize, 20, 80] {
            let mut mutant: Vec<char> = sequence.chars().collect();
            mutant[pos] = 'G';
            let id = builder
                .add_variant(
                    protein.clone(),
                    &mutant.into_iter().collect::<String>(),
                    None,
                    OriginDraft {
                        fasta_header: format!("v{pos}"),
                        ..Default::default()
                    },
                )
                .unwrap()
                .unwrap();
            builder.add_carrier(CarrierRow {
                alteration_id: id.clone(),
                sample_id: "S1".to_string(),
                genotype: Some("1|1".to_string()),
                phase_set: Some("ps".to_string()),
                haplotype: Some(0),
            });
            ids.push(id);
        }
        let dir = tempdir().unwrap();
        builder
            .write(
                dir.path(),
                GraphMetadata {
                    schema_version: SCHEMA_VERSION,
                    pgatk_version: "test".to_string(),
                    reference_proteome_md5: String::new(),
                    assembly: None,
                    annotation_release: None,
                    settings: serde_json::json!({}),
                },
            )
            .unwrap();
        let reader = GraphReader::open(dir.path()).unwrap();
        let combinations = reader.enumerate_combinations(3).unwrap();
        assert_eq!(combinations.len(), 1);
        assert_eq!(combinations[0].alteration_ids.len(), 2);
        assert!(combinations[0].alteration_ids.contains(&ids[0]));
        assert!(combinations[0].alteration_ids.contains(&ids[1]));
    }

    #[test]
    fn alteration_ids_use_stable_accession_not_local_protein_id() {
        let mut first = GraphBuilder::new();
        let a = first
            .add_variant(
                ProteinRow::new("COSMIC:G:1", "T1", None, None, "MPEPTIDEK"),
                "APEPTIDEK",
                None,
                OriginDraft {
                    fasta_header: "a".to_string(),
                    ..Default::default()
                },
            )
            .unwrap()
            .unwrap();
        let mut second = GraphBuilder::new();
        let b = second
            .add_variant(
                ProteinRow::new("T1", "T1", None, None, "MPEPTIDEK"),
                "APEPTIDEK",
                None,
                OriginDraft {
                    fasta_header: "b".to_string(),
                    ..Default::default()
                },
            )
            .unwrap()
            .unwrap();
        let c = second
            .add_variant(
                ProteinRow::new("T2", "T2", None, None, "MPEPTIDEK"),
                "APEPTIDEK",
                None,
                OriginDraft {
                    fasta_header: "c".to_string(),
                    ..Default::default()
                },
            )
            .unwrap()
            .unwrap();
        assert_eq!(a, b);
        assert_ne!(b, c);
    }

    #[test]
    fn graph_write_is_atomic_and_parquet_layout_is_sorted_with_metadata() {
        let mut builder = GraphBuilder::new();
        let protein = ProteinRow::new("P1", "P1", None, None, "MPEPTIDEK");
        for (mutant, i) in [("MPEPTIDQK", 2u32), ("APEPTIDEK", 0u32)].into_iter() {
            builder
                .add_variant(
                    protein.clone(),
                    mutant,
                    None,
                    OriginDraft {
                        fasta_header: format!("v{i}"),
                        ..Default::default()
                    },
                )
                .unwrap();
        }
        let dir = tempdir().unwrap();
        let graph_dir = dir.path().join("graph");
        let metadata = || GraphMetadata {
            schema_version: SCHEMA_VERSION,
            pgatk_version: "test".to_string(),
            reference_proteome_md5: String::new(),
            assembly: None,
            annotation_release: None,
            settings: serde_json::json!({}),
        };
        builder.write(&graph_dir, metadata()).unwrap();
        builder.write(&graph_dir, metadata()).unwrap();
        let reader = GraphReader::open(&graph_dir).unwrap();
        assert_eq!(reader.alterations.len(), 2);

        let file = File::open(graph_dir.join("alterations.parquet")).unwrap();
        let parquet = ParquetRecordBatchReaderBuilder::try_new(file).unwrap();
        let meta = parquet.metadata().file_metadata();
        let kv = meta
            .key_value_metadata()
            .unwrap()
            .iter()
            .find(|kv| kv.key == PARQUET_SCHEMA_VERSION_KEY)
            .unwrap();
        assert_eq!(kv.value.as_deref(), Some("1"));
        let compressed = parquet
            .metadata()
            .row_groups()
            .iter()
            .flat_map(|rg| rg.columns())
            .all(|col| col.compression() != Compression::UNCOMPRESSED);
        assert!(compressed);
        let batches: Vec<RecordBatch> = parquet
            .build()
            .unwrap()
            .collect::<std::result::Result<Vec<_>, _>>()
            .unwrap();
        assert_eq!(batches[0].num_rows(), 2);
        let starts = batches[0]
            .column(2)
            .as_any()
            .downcast_ref::<UInt32Array>()
            .unwrap();
        assert_eq!((starts.value(0), starts.value(1)), (0, 7));
        let leftovers: Vec<_> = std::fs::read_dir(dir.path())
            .unwrap()
            .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
            .filter(|n| n.ends_with(".tmp") || n.ends_with(".bak"))
            .collect();
        assert!(leftovers.is_empty());
    }
}
