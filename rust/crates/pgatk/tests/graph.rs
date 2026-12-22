use std::path::PathBuf;

use assert_cmd::Command;
use pgatk_graph::{
    CarrierRow, GraphBuilder, GraphMetadata, GraphReader, OriginDraft, ProteinRow, SampleRow,
    SCHEMA_VERSION,
};
use tempfile::tempdir;

fn testdata(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../../rust/parity/testdata")
        .join(name)
}

#[test]
fn graph_export_roundtrip_and_carriers() {
    let dir = tempdir().unwrap();
    std::fs::copy(testdata("test.fa"), dir.path().join("test.fa")).unwrap();
    std::fs::copy(testdata("test.gtf"), dir.path().join("test.gtf")).unwrap();
    std::fs::copy(
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../config/ensembl_config.yaml"),
        dir.path().join("ensembl_config.yaml"),
    )
    .unwrap();

    // First data record with two phased samples (S1 carries ALT A, S2 ALT T).
    let vcf = std::fs::read_to_string(testdata("test.vcf")).unwrap();
    let mut out = String::new();
    for line in vcf.lines() {
        if line.starts_with("#CHROM") {
            out.push_str(line);
            out.push_str("\tFORMAT\tS1\tS2\n");
        } else if line.starts_with('#') {
            out.push_str(line);
            out.push('\n');
        } else {
            out.push_str(line);
            out.push_str("\tGT:PS\t0|1:ps1\t1|0:ps1\n");
            break;
        }
    }
    std::fs::write(dir.path().join("test.vcf"), out).unwrap();

    Command::cargo_bin("pgatk")
        .unwrap()
        .current_dir(dir.path())
        .args([
            "vcf-to-proteindb",
            "--config_file",
            "ensembl_config.yaml",
            "--vcf",
            "test.vcf",
            "--input_fasta",
            "test.fa",
            "--gene_annotations_gtf",
            "test.gtf",
            "--protein_prefix",
            "ensvar",
            "--af_field",
            "MAF",
            "--annotation_field_name",
            "CSQ",
            "--biotype_str",
            "feature_type",
            "--include_biotypes",
            "mRNA,ncRNA",
            "--output_proteindb",
            "out.fa",
            "--graph-out",
            "graph",
        ])
        .assert()
        .success();

    Command::cargo_bin("pgatk")
        .unwrap()
        .current_dir(dir.path())
        .args([
            "export-fasta",
            "--graph",
            "graph",
            "--output",
            "exported.fa",
        ])
        .assert()
        .success();

    let graph = GraphReader::open(&dir.path().join("graph")).unwrap();
    assert_eq!(graph.proteins.len(), 2);
    assert_eq!(graph.alterations.len(), 4);
    assert_eq!(graph.samples.len(), 2);
    assert_eq!(graph.carriers.len(), 4);
    let metadata: serde_json::Value = serde_json::from_str(
        &std::fs::read_to_string(dir.path().join("graph/metadata.json")).unwrap(),
    )
    .unwrap();
    assert_eq!(metadata["assembly"], "GRCh38");
    assert_eq!(metadata["annotation_release"], "95");
    assert!(!metadata["reference_proteome_md5"]
        .as_str()
        .unwrap()
        .is_empty());
    assert!(graph.carriers.iter().any(|c| c.sample_id == "S1"
        && c.genotype.as_deref() == Some("0|1")
        && c.phase_set.as_deref() == Some("ps1")
        && c.haplotype == Some(1)));

    assert_eq!(
        std::fs::read(dir.path().join("out.fa")).unwrap(),
        std::fs::read(dir.path().join("exported.fa")).unwrap()
    );
}

#[test]
fn export_enumerates_phased_combinations() {
    let dir = tempdir().unwrap();
    let graph_dir = dir.path().join("graph");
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
    builder
        .write(
            &graph_dir,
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

    Command::cargo_bin("pgatk")
        .unwrap()
        .args([
            "export-fasta",
            "--graph",
            graph_dir.to_str().unwrap(),
            "--output",
            dir.path().join("out.fa").to_str().unwrap(),
            "--max-alterations",
            "2",
        ])
        .assert()
        .success();

    let text = std::fs::read_to_string(dir.path().join("out.fa")).unwrap();
    assert_eq!(text.matches('>').count(), 3);
    assert!(text.contains("APEPTIDER"));
}

#[test]
fn identical_backbones_keep_separate_alterations() {
    let dir = tempdir().unwrap();
    let graph_dir = dir.path().join("graph");
    let mut builder = GraphBuilder::new();
    let t1 = ProteinRow::new("T1", "T1", None, None, "MKEPTIDEK");
    let t2 = ProteinRow::new("T2", "T2", None, None, "MKEPTIDEK");
    let t1_k2q = builder
        .add_variant(
            t1.clone(),
            "MQEPTIDEK",
            Some("missense_variant".to_string()),
            OriginDraft {
                fasta_header: "t1_k2q".to_string(),
                ..Default::default()
            },
        )
        .unwrap()
        .unwrap();
    let t1_m1v = builder
        .add_variant(
            t1,
            "VKEPTIDEK",
            Some("missense_variant".to_string()),
            OriginDraft {
                fasta_header: "t1_m1v".to_string(),
                ..Default::default()
            },
        )
        .unwrap()
        .unwrap();
    let t2_m1v = builder
        .add_variant(
            t2,
            "VKEPTIDEK",
            Some("missense_variant".to_string()),
            OriginDraft {
                fasta_header: "t2_m1v".to_string(),
                ..Default::default()
            },
        )
        .unwrap()
        .unwrap();
    assert_ne!(
        t1_m1v, t2_m1v,
        "the same edit on two identical backbones needs two alteration ids"
    );

    builder.add_sample(SampleRow {
        sample_id: "S1".to_string(),
        cohort: None,
        ancestry: None,
        metadata_json: None,
    });
    for alteration_id in [t1_k2q.clone(), t2_m1v.clone()] {
        builder.add_carrier(CarrierRow {
            alteration_id,
            sample_id: "S1".to_string(),
            genotype: Some("0|1".to_string()),
            phase_set: Some("ps1".to_string()),
            haplotype: Some(0),
        });
    }
    builder
        .write(
            &graph_dir,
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

    let reader = GraphReader::open(&graph_dir).unwrap();
    assert_eq!(reader.alterations[&t1_m1v].protein_id, "T1");
    assert_eq!(reader.alterations[&t2_m1v].protein_id, "T2");
    assert!(reader.enumerate_combinations(2).unwrap().is_empty());

    Command::cargo_bin("pgatk")
        .unwrap()
        .args([
            "export-fasta",
            "--graph",
            graph_dir.to_str().unwrap(),
            "--output",
            dir.path().join("out.fa").to_str().unwrap(),
            "--max-alterations",
            "2",
        ])
        .assert()
        .success();

    let text = std::fs::read_to_string(dir.path().join("out.fa")).unwrap();
    assert!(!text.contains("VQEPTIDEK"));
}

#[test]
fn cosmic_graph_keeps_many_to_one_origins_and_export_matches_flat_fasta() {
    let dir = tempdir().unwrap();
    std::fs::copy(
        testdata("test_cosmic_mutations.tsv"),
        dir.path().join("mutations.tsv"),
    )
    .unwrap();
    std::fs::copy(
        testdata("test_cosmic_genes.fa"),
        dir.path().join("genes.fa"),
    )
    .unwrap();
    std::fs::copy(
        testdata("test_cosmic_classification.tsv"),
        dir.path().join("classification.tsv"),
    )
    .unwrap();
    std::fs::copy(
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../config/cosmic_config.yaml"),
        dir.path().join("cosmic_config.yaml"),
    )
    .unwrap();

    Command::cargo_bin("pgatk")
        .unwrap()
        .current_dir(dir.path())
        .args([
            "cosmic-to-proteindb",
            "--config_file",
            "cosmic_config.yaml",
            "--input_mutation",
            "mutations.tsv",
            "--input_genes",
            "genes.fa",
            "--output_db",
            "cosmic.fa",
            "--clinical_sample_file",
            "classification.tsv",
            "--filter_column",
            "PRIMARY_SITE",
            "--split_by_filter_column",
            "--accepted_values",
            "all",
            "--graph-out",
            "graph",
        ])
        .assert()
        .success();

    Command::cargo_bin("pgatk")
        .unwrap()
        .current_dir(dir.path())
        .args([
            "export-fasta",
            "--graph",
            "graph",
            "--output",
            "exported.fa",
        ])
        .assert()
        .success();

    let graph = GraphReader::open(&dir.path().join("graph")).unwrap();
    let unique_headers: std::collections::HashSet<_> = graph
        .origins
        .iter()
        .map(|o| o.fasta_header.as_str())
        .collect();
    assert_eq!(unique_headers.len(), 7);
    assert_eq!(
        graph.origins.len(),
        10,
        "duplicate source rows must keep origins"
    );
    assert!(graph.origins.iter().all(|o| o.record_id.is_some()));
    assert_eq!(graph.samples.len(), 10);
    assert_eq!(graph.carriers.len(), 10);
    assert_eq!(
        std::fs::read(dir.path().join("cosmic.fa")).unwrap(),
        std::fs::read(dir.path().join("exported.fa")).unwrap()
    );
}

#[test]
fn synonymous_vcf_variant_is_excluded_from_both_flat_and_graph_export() {
    let dir = tempdir().unwrap();
    std::fs::write(dir.path().join("t.fa"), ">T1 CDS=1-9\nATGAAATAA\n").unwrap();
    std::fs::write(
        dir.path().join("t.gtf"),
        "1\ttest\tgene\t1\t9\t.\t+\t.\tgene_id \"G\";\n\
         1\ttest\ttranscript\t1\t9\t.\t+\t.\tgene_id \"G\"; transcript_id \"T1\";\n\
         1\ttest\tCDS\t1\t9\t.\t+\t0\tgene_id \"G\"; transcript_id \"T1\";\n",
    )
    .unwrap();
    std::fs::write(
        dir.path().join("t.vcf"),
        "##fileformat=VCFv4.3\n\
         ##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format=Allele|Consequence|Feature_type|Feature\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         1\t3\t.\tA\tG\t.\tPASS\tCSQ=G|missense_variant|mRNA|T1\n",
    )
    .unwrap();
    Command::cargo_bin("pgatk")
        .unwrap()
        .current_dir(dir.path())
        .args([
            "vcf-to-proteindb",
            "-f",
            "t.fa",
            "-v",
            "t.vcf",
            "-g",
            "t.gtf",
            "--annotation_field_name",
            "CSQ",
            "-o",
            "out.fa",
            "--graph-out",
            "graph",
        ])
        .assert()
        .success();
    Command::cargo_bin("pgatk")
        .unwrap()
        .current_dir(dir.path())
        .args([
            "export-fasta",
            "--graph",
            "graph",
            "--output",
            "exported.fa",
        ])
        .assert()
        .success();
    assert_eq!(
        std::fs::read(dir.path().join("out.fa")).unwrap(),
        std::fs::read(dir.path().join("exported.fa")).unwrap()
    );
}
