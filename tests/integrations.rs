use assert_cmd::Command;
use bincode::{config, decode_from_std_read};
use predicates::prelude::*;
use std::fs::{self, File};
use std::io::{BufReader, Write};
use std::path::Path;
use tempfile::TempDir;

fn create_fastq(path: &Path, records: &[(&str, &str, &str)]) -> std::io::Result<()> {
    let mut file = File::create(path)?;
    for (id, seq, qual) in records {
        writeln!(file, "@{}", id)?;
        writeln!(file, "{}", seq)?;
        writeln!(file, "+")?;
        writeln!(file, "{}", qual)?;
    }
    Ok(())
}

fn create_fasta(path: &Path, records: &[(&str, &str)]) -> std::io::Result<()> {
    let mut file = File::create(path)?;
    for (id, seq) in records {
        writeln!(file, ">{}", id)?;
        writeln!(file, "{}", seq)?;
    }
    Ok(())
}

fn nucleaze_cmd() -> Command {
    Command::from_std(std::process::Command::new(assert_cmd::cargo::cargo_bin!(
        "nucleaze"
    )))
}

#[test]
fn test_basic_filtering_unpaired() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let reads_path = temp.path().join("reads.fq");
    let matched_path = temp.path().join("matched.fq");
    let unmatched_path = temp.path().join("unmatched.fq");

    // Reference: simple ACGT pattern
    create_fasta(&ref_path, &[("ref1", "ACGTACGTACGTACGTACGTA")]).unwrap();

    // Reads: 1 match, 1 total mismatch, 1 partial mismatch (suffix differs)
    create_fastq(
        &reads_path,
        &[
            ("read1", "ACGTACGTACGTACGTACGTA", "IIIIIIIIIIIIIIIIIIIII"), // Match
            ("read2", "TTTTTTTTTTTTTTTTTTTTT", "IIIIIIIIIIIIIIIIIIIII"), // Mismatch
            ("read3", "ACGTACGTACGTTTTTTTTTT", "IIIIIIIIIIIIIIIIIIIII"), // Mismatch (partial)
        ],
    )
    .unwrap();

    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .arg("--outm")
        .arg(&matched_path)
        .arg("--outu")
        .arg(&unmatched_path)
        .arg("--k")
        .arg("21")
        .assert()
        .success();

    let matched = fs::read_to_string(&matched_path).unwrap();
    assert!(matched.contains("read1"));
    assert!(!matched.contains("read2"));
    assert!(!matched.contains("read3"));

    let unmatched = fs::read_to_string(&unmatched_path).unwrap();
    assert!(!unmatched.contains("read1"));
    assert!(unmatched.contains("read2"));
    assert!(unmatched.contains("read3"));
}

#[test]
fn test_filtering_ambiguous_sequences() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let reads_path = temp.path().join("reads.fq");
    let matched_path = temp.path().join("matched.fq");
    let unmatched_path = temp.path().join("unmatched.fq");

    create_fasta(&ref_path, &[("ref1", "ACGTAAAAAAAAAAAAAAAAA")]).unwrap();

    // 'N' bases should break the k-mer chain
    create_fastq(
        &reads_path,
        &[("read1", "ACGTNNNNNNNNNNNNNNNNN", "IIIIIIIIIIIIIIIIIIIII")],
    )
    .unwrap();

    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .arg("--outm")
        .arg(&matched_path)
        .arg("--outu")
        .arg(&unmatched_path)
        .arg("--k")
        .arg("10")
        .assert()
        .success();

    let matched = fs::read_to_string(&matched_path).unwrap();
    assert!(!matched.contains("read1"));

    let unmatched = fs::read_to_string(&unmatched_path).unwrap();
    assert!(unmatched.contains("read1"));
}

#[test]
fn test_reference_kmer_crossing_parallel_chunk_boundary() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let reads_path = temp.path().join("reads.fq");
    let matched_path = temp.path().join("matched.fq");

    // Exact and Bloom indexing deliberately use different chunk sizes. Place a
    // unique mixed k-mer across a boundary for each mode so both overlap paths
    // are covered.
    let reference_len: usize = 9 << 20;
    let exact_boundary = reference_len.div_ceil(4);
    let bloom_boundary = 1 << 20;
    let mut reference = vec![b'A'; reference_len];
    reference[exact_boundary - 10..exact_boundary].fill(b'C');
    reference[exact_boundary..exact_boundary + 11].fill(b'G');
    reference[bloom_boundary - 10..bloom_boundary].fill(b'G');
    reference[bloom_boundary..bloom_boundary + 11].fill(b'T');
    let reference = String::from_utf8(reference).unwrap();
    create_fasta(&ref_path, &[("ref", &reference)]).unwrap();
    create_fastq(
        &reads_path,
        &[
            (
                "exact_boundary",
                "CCCCCCCCCCGGGGGGGGGGG",
                "IIIIIIIIIIIIIIIIIIIII",
            ),
            (
                "bloom_boundary",
                "GGGGGGGGGGTTTTTTTTTTT",
                "IIIIIIIIIIIIIIIIIIIII",
            ),
        ],
    )
    .unwrap();

    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .arg("--outm")
        .arg(&matched_path)
        .arg("--k")
        .arg("21")
        .arg("--threads")
        .arg("4")
        .assert()
        .success();

    let exact_matches = fs::read_to_string(&matched_path).unwrap();
    assert!(exact_matches.contains("exact_boundary"));
    assert!(exact_matches.contains("bloom_boundary"));

    fs::remove_file(&matched_path).unwrap();
    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .arg("--outm")
        .arg(&matched_path)
        .arg("--k")
        .arg("21")
        .arg("--threads")
        .arg("4")
        .arg("--fpr")
        .arg("0.01")
        .assert()
        .success();

    let bloom_matches = fs::read_to_string(&matched_path).unwrap();
    assert!(bloom_matches.contains("exact_boundary"));
    assert!(bloom_matches.contains("bloom_boundary"));
}

#[test]
fn test_periodic_reference_compaction_preserves_kmer_phases() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("periodic.fa");
    let reads_path = temp.path().join("reads.fq");
    let matched_path = temp.path().join("matched.fq");

    let reference = "AC".repeat(2048);
    create_fasta(&ref_path, &[("periodic", &reference)]).unwrap();
    create_fastq(
        &reads_path,
        &[
            ("phase0", "ACACACACACACACACACACA", "IIIIIIIIIIIIIIIIIIIII"),
            ("phase1", "CACACACACACACACACACAC", "IIIIIIIIIIIIIIIIIIIII"),
        ],
    )
    .unwrap();

    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .arg("--outm")
        .arg(&matched_path)
        .arg("--k")
        .arg("21")
        .arg("--threads")
        .arg("4")
        .assert()
        .success();

    let matches = fs::read_to_string(&matched_path).unwrap();
    assert!(matches.contains("phase0"));
    assert!(matches.contains("phase1"));
}

#[test]
fn test_interleaved_input_separate_output() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let reads_path = temp.path().join("interleaved.fq");
    let matched1_path = temp.path().join("m1.fq");
    let matched2_path = temp.path().join("m2.fq");
    let unmatched1_path = temp.path().join("u1.fq");
    let unmatched2_path = temp.path().join("u2.fq");

    create_fasta(&ref_path, &[("ref1", "AAAAA")]).unwrap();

    // R1 matches, R2 mismatches -> Both should go to matched because they are paired
    // R3 mismatches, R4 mismatches -> Both to unmatched
    create_fastq(
        &reads_path,
        &[
            ("read1/1", "AAAAA", "IIIII"), // Match
            ("read1/2", "TTTTT", "IIIII"), // Mismatch, but pair matches
            ("read2/1", "CCCCC", "IIIII"), // Mismatch
            ("read2/2", "GGGGG", "IIIII"), // Mismatch
        ],
    )
    .unwrap();

    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .arg("--outm")
        .arg(&matched1_path)
        .arg("--outm2")
        .arg(&matched2_path)
        .arg("--outu")
        .arg(&unmatched1_path)
        .arg("--outu2")
        .arg(&unmatched2_path)
        .arg("-i") // Critical flag
        .arg("-k")
        .arg("5")
        .assert()
        .success();

    // Check Pair 1 (Matched)
    let m1 = fs::read_to_string(&matched1_path).unwrap();
    let m2 = fs::read_to_string(&matched2_path).unwrap();
    assert!(m1.contains("read1/1"));
    assert!(m2.contains("read1/2"));

    // Check Pair 2 (Unmatched)
    let u1 = fs::read_to_string(&unmatched1_path).unwrap();
    let u2 = fs::read_to_string(&unmatched2_path).unwrap();
    assert!(u1.contains("read2/1"));
    assert!(u2.contains("read2/2"));
}

#[test]
fn test_paired_input_files() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let r1_path = temp.path().join("r1.fq");
    let r2_path = temp.path().join("r2.fq");
    let m1_path = temp.path().join("m1.fq");
    let m2_path = temp.path().join("m2.fq");
    let u1_path = temp.path().join("u1.fq");
    let u2_path = temp.path().join("u2.fq");

    create_fasta(&ref_path, &[("ref", "AAAAA")]).unwrap();

    // Pair 1: R1 matches
    create_fastq(
        &r1_path,
        &[("p1_1", "AAAAA", "IIIII"), ("p2_1", "TTTTT", "IIIII")],
    )
    .unwrap();
    // Pair 2: Neither matches
    create_fastq(
        &r2_path,
        &[("p1_2", "CCCCC", "IIIII"), ("p2_2", "GGGGG", "IIIII")],
    )
    .unwrap();

    nucleaze_cmd()
        .arg("--in")
        .arg(&r1_path)
        .arg("--in2")
        .arg(&r2_path)
        .arg("--ref")
        .arg(&ref_path)
        .arg("--outm")
        .arg(&m1_path)
        .arg("--outm2")
        .arg(&m2_path)
        .arg("--outu")
        .arg(&u1_path)
        .arg("--outu2")
        .arg(&u2_path)
        .arg("--k")
        .arg("5")
        .assert()
        .success();

    assert!(fs::read_to_string(&m1_path).unwrap().contains("p1_1"));
    assert!(fs::read_to_string(&m2_path).unwrap().contains("p1_2"));
    assert!(fs::read_to_string(&u1_path).unwrap().contains("p2_1"));
    assert!(fs::read_to_string(&u2_path).unwrap().contains("p2_2"));
}

#[test]
fn test_missing_interleaved_flag_failure() {
    // This tests the logic that detects missing --interinput flag
    // based on arg combinations
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let reads_path = temp.path().join("reads.fq");

    create_fasta(&ref_path, &[("ref", "AAAAA")]).unwrap();
    create_fastq(&reads_path, &[("r1", "AAAAA", "IIIII")]).unwrap();

    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        // Providing paired OUTPUTs for single INPUT implies interleaved,
        // but without --interinput flag, this should fail/panic.
        .arg("--outm")
        .arg("m1.fq")
        .arg("--outm2")
        .arg("m2.fq")
        .arg("--outu")
        .arg("u1.fq")
        .arg("--outu2")
        .arg("u2.fq")
        .assert()
        .failure();
}

// --- New Architecture Tests (Bloom Filter & Serialization) ---

#[test]
fn test_serialized_reference_persistence() {
    // This test ensures the new Vec+Bloom system can serialize and deserialize correctly.
    // NOTE: This test verifies that the binary format works as expected.
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let bin_path = temp.path().join("ref.bin");
    let reads_path = temp.path().join("reads.fq");
    let matched_path = temp.path().join("matched.fq");
    let unmatched_path = temp.path().join("unmatched.fq");

    create_fasta(&ref_path, &[("ref", "ACGTACGT")]).unwrap();
    create_fastq(&reads_path, &[("r1", "ACGTACGT", "IIIIIIII")]).unwrap();

    // 1. Run to generate the binary reference
    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .arg("--saveref")
        .arg(&bin_path) // Save the index
        .arg("--outm")
        .arg(&matched_path)
        .arg("--outu")
        .arg(&unmatched_path)
        .arg("--k")
        .arg("8")
        .assert()
        .success();

    assert!(bin_path.exists(), "Binary reference file was not created");

    // Clear outputs
    fs::remove_file(&matched_path).unwrap();

    // 2. Run using the binary reference
    // This stresses the load_serialized_kmers function.
    // IF the Bloom filter is not rebuilt on load, this step will find 0 matches!
    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--binref")
        .arg(&bin_path) // Load the index
        // No --ref argument here
        .arg("--outm")
        .arg(&matched_path)
        .arg("--outu")
        .arg(&unmatched_path)
        .arg("--k")
        .arg("8")
        .assert()
        .success();

    let matched = fs::read_to_string(&matched_path).unwrap();
    assert!(
        matched.contains("r1"),
        "Failed to match read using loaded binary reference"
    );
}

// --- Parameter Validation Tests ---

#[test]
fn test_minhits_threshold() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let reads_path = temp.path().join("reads.fq");
    let matched_path = temp.path().join("matched.fq");
    let unmatched_path = temp.path().join("unmatched.fq");

    create_fasta(&ref_path, &[("ref", "AAAAA")]).unwrap();
    // Read has 5 bases.
    // k=4.
    // kmers: AAAA, AAAA (2 kmers).
    create_fastq(&reads_path, &[("r1", "AAAAA", "IIIII")]).unwrap();

    // With minhits=2, it should match (both kmers match)
    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .arg("--outm")
        .arg(&matched_path)
        .arg("--outu")
        .arg(&unmatched_path)
        .arg("--k")
        .arg("4")
        .arg("--minhits")
        .arg("2")
        .assert()
        .success();

    assert!(fs::read_to_string(&matched_path).unwrap().contains("r1"));

    fs::remove_file(&matched_path).unwrap();

    // With minhits=3, it should fail (only 2 kmers total)
    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .arg("--outm")
        .arg(&matched_path)
        .arg("--outu")
        .arg(&unmatched_path)
        .arg("--k")
        .arg("4")
        .arg("--minhits")
        .arg("3")
        .assert()
        .success(); // Command succeeds, but read is unmatched

    assert!(!fs::read_to_string(&matched_path).unwrap().contains("r1"));
    assert!(fs::read_to_string(&unmatched_path).unwrap().contains("r1"));
}

#[test]
#[cfg(target_os = "linux")]
fn test_memory_allocation_limits() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let reads_path = temp.path().join("reads.fq");

    create_fasta(&ref_path, &[("ref", "ACGT")]).unwrap();
    create_fastq(&reads_path, &[("r1", "ACGT", "IIII")]).unwrap();

    // Impossible memory limit
    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .arg("--k")
        .arg("4")
        .arg("--maxmem")
        .arg("1B")
        .assert()
        .failure();

    // Reasonable memory limit
    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .arg("--k")
        .arg("4")
        .arg("--maxmem")
        .arg("1G")
        .assert()
        .success();
}

#[test]
fn test_canonical_kmers() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let reads_path = temp.path().join("reads.fq");
    let matched_path = temp.path().join("matched.fq");
    let unmatched_path = temp.path().join("unmatched.fq");

    // Ref: All T's
    create_fasta(&ref_path, &[("ref", "TTTTT")]).unwrap();
    // Read: All A's (Reverse complement of TTTTT)
    create_fastq(&reads_path, &[("r1", "AAAAA", "IIIII")]).unwrap();

    // 1. Without canonical, AAAAA != TTTTT
    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .arg("--outm")
        .arg(&matched_path)
        .arg("--outu")
        .arg(&unmatched_path)
        .arg("--k")
        .arg("5")
        .assert()
        .success();

    assert!(fs::read_to_string(&unmatched_path).unwrap().contains("r1"));

    // 2. With canonical, AAAAA == TTTTT (rc)
    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .arg("--outm")
        .arg(&matched_path)
        .arg("--outu")
        .arg(&unmatched_path)
        .arg("--k")
        .arg("5")
        .arg("--canonical")
        .assert()
        .success();

    assert!(fs::read_to_string(&matched_path).unwrap().contains("r1"));
}

#[test]
fn test_duplicate_file_args_error() {
    let temp = TempDir::new().unwrap();
    let p = temp.path().join("f.fq");
    create_fastq(&p, &[("r", "A", "I")]).unwrap();

    // Same file for input 1 and 2
    nucleaze_cmd()
        .arg("--in")
        .arg(&p)
        .arg("--in2")
        .arg(&p)
        .arg("--ref")
        .arg(&p)
        .assert()
        .failure();
}

#[test]
fn test_metadata_kmer_functional() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let reads_path = temp.path().join("reads.fq");
    let matched_path = temp.path().join("matched.fq");
    let unmatched_path = temp.path().join("unmatched.fq");
    let saveref_path = temp.path().join("index.bin");

    create_fasta(&ref_path, &[("ref1", "ACGTACGTACGT")]).unwrap();
    create_fastq(&reads_path, &[("r1", "ACGTACGTACGT", "IIIIIIIIIIII")]).unwrap();

    let k: i32 = 5;

    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .arg("--outm")
        .arg(&matched_path)
        .arg("--outu")
        .arg(&unmatched_path)
        .arg("--k")
        .arg(&k.to_string())
        .arg("--saveref")
        .arg(&saveref_path)
        .assert()
        .success();

    let f = File::open(&saveref_path).unwrap();
    let mut reader = BufReader::new(f);

    let ref_kmers: Vec<Vec<u64>> =
        decode_from_std_read(&mut reader, config::standard().with_fixed_int_encoding()).unwrap();

    // k is recorded in the index as a sentinel "k-mer" equal to `u64::MAX ^ k`,
    // stored in the same shards as real k-mers. Real k-mers are 2-bit packed into
    // the low 2*k bits, so for k <= 31 the sentinel's high bits keep it disjoint
    // from every real k-mer and no collision is possible. The docs advertise k in
    // 1..=31, but the CLI only rejects k > 32, so k == 32 is accepted in code; at
    // k == 32 a real k-mer spans all 64 bits and could in principle equal the
    // sentinel — a remote collision the scheme does not currently guard against.
    let size_metadata = u64::MAX ^ k as u64;
    // The sentinel is hashed into one of the index shards, so search all shards
    // rather than assuming it lands in a specific one.
    assert!(
        ref_kmers.iter().any(|shard| shard.contains(&size_metadata)),
        "saved index should contain the k={} metadata sentinel",
        k
    );

    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--outm")
        .arg(&matched_path)
        .arg("--outu")
        .arg(&unmatched_path)
        .arg("--k")
        .arg("6".to_string()) // saved index carries the k=5 sentinel
        .arg("--binref")
        .arg(&saveref_path)
        // No --ref fallback: the k=6 request rejects the k=5 index, and with no
        // reference to rebuild from the run must fail.
        .assert()
        .failure();
}

#[test]
fn test_ref_with_short_seqs_errors() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let reads_path = temp.path().join("reads.fq");

    // Reference sequences shorter than k (k=10)
    create_fasta(&ref_path, &[("short1", "ACGT")]).unwrap();
    create_fastq(&reads_path, &[("r1", "ACGT", "IIII")]).unwrap();

    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .arg("--k")
        .arg("10")
        .assert()
        .failure();
}

#[test]
fn test_interleaved() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let reads_path = temp.path().join("reads1.fq");
    let matched_path = temp.path().join("matched1.fq");
    let unmatched_path = temp.path().join("unmatched1.fq");

    create_fasta(&ref_path, &[("ref1", "ACGTACGTACGTACGTACGTA")]).unwrap();

    create_fastq(
        &reads_path,
        &[
            ("read1", "ACGTACGTACGTACGTACGTA", "IIIIIIIIIIIIIIIIIIIII"),
            ("read2", "TTTTTTTTTTTTTTTTTTTTT", "IIIIIIIIIIIIIIIIIIIII"),
            ("read3", "TTTTTTTTTTTTTTTTTTTTT", "IIIIIIIIIIIIIIIIIIIII"),
            ("read4", "TTTTTTTTTTTTTTTTTTTTT", "IIIIIIIIIIIIIIIIIIIII"),
        ],
    )
    .unwrap();

    Command::from_std(std::process::Command::new(assert_cmd::cargo::cargo_bin!(
        "nucleaze"
    )))
    .arg("--in")
    .arg(&reads_path)
    .arg("--ref")
    .arg(&ref_path)
    .arg("--outm")
    .arg(&matched_path)
    .arg("--outu")
    .arg(&unmatched_path)
    .arg("--interinput")
    .assert()
    .success();

    assert!(matched_path.exists());

    let matched_content = fs::read_to_string(&matched_path).unwrap();
    assert!(matched_content.contains("read1"));
    assert!(matched_content.contains("ACGTACGTACGTACGTACGTA"));
    assert!(matched_content.contains("read2"));
    assert!(matched_content.contains("TTTTTTTTTTTTTTTTTTTTT"));

    let unmatched_content = fs::read_to_string(&unmatched_path).unwrap();
    assert!(unmatched_content.contains("read3"));
    assert!(unmatched_content.contains("TTTTTTTTTTTTTTTTTTTTT"));
    assert!(unmatched_content.contains("read4"));
    assert!(unmatched_content.contains("TTTTTTTTTTTTTTTTTTTTT"));
}

#[test]
fn test_inter_in_paired_out() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let reads_path = temp.path().join("reads1.fq");
    let matched1_path = temp.path().join("matched1.fq");
    let matched2_path = temp.path().join("matched2.fq");
    let unmatched1_path = temp.path().join("unmatched1.fq");
    let unmatched2_path = temp.path().join("unmatched2.fq");

    create_fasta(&ref_path, &[("ref1", "ACGTACGTACGTACGTACGTA")]).unwrap();

    create_fastq(
        &reads_path,
        &[
            ("read1", "ACGTACGTACGTACGTACGTA", "IIIIIIIIIIIIIIIIIIIII"),
            ("read2", "TTTTTTTTTTTTTTTTTTTTT", "IIIIIIIIIIIIIIIIIIIII"),
            ("read3", "TTTTTTTTTTTTTTTTTTTTT", "IIIIIIIIIIIIIIIIIIIII"),
            ("read4", "TTTTTTTTTTTTTTTTTTTTT", "IIIIIIIIIIIIIIIIIIIII"),
        ],
    )
    .unwrap();

    Command::from_std(std::process::Command::new(assert_cmd::cargo::cargo_bin!(
        "nucleaze"
    )))
    .arg("--in")
    .arg(&reads_path)
    .arg("--ref")
    .arg(&ref_path)
    .arg("--outm")
    .arg(&matched1_path)
    .arg("--outm2")
    .arg(&matched2_path)
    .arg("--outu")
    .arg(&unmatched1_path)
    .arg("--outu2")
    .arg(&unmatched2_path)
    .arg("--interinput")
    .assert()
    .success();

    assert!(matched1_path.exists());
    assert!(matched2_path.exists());

    let matched1_content = fs::read_to_string(&matched1_path).unwrap();
    assert!(matched1_content.contains("read1"));
    assert!(matched1_content.contains("ACGTACGTACGTACGTACGTA"));

    let matched2_content = fs::read_to_string(&matched2_path).unwrap();
    assert!(matched2_content.contains("read2"));
    assert!(matched2_content.contains("TTTTTTTTTTTTTTTTTTTTT"));

    let unmatched1_content = fs::read_to_string(&unmatched1_path).unwrap();
    assert!(unmatched1_content.contains("read3"));
    assert!(unmatched1_content.contains("TTTTTTTTTTTTTTTTTTTTT"));

    let unmatched2_content = fs::read_to_string(&unmatched2_path).unwrap();
    assert!(unmatched2_content.contains("read4"));
    assert!(unmatched2_content.contains("TTTTTTTTTTTTTTTTTTTTT"));
}

#[test]
fn test_inter_in_paired_out_no_flag() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let reads_path = temp.path().join("reads1.fq");
    let matched1_path = temp.path().join("matched1.fq");
    let matched2_path = temp.path().join("matched2.fq");
    let unmatched1_path = temp.path().join("unmatched1.fq");
    let unmatched2_path = temp.path().join("unmatched2.fq");

    create_fasta(&ref_path, &[("ref1", "ACGTACGTACGTACGTACGTA")]).unwrap();

    create_fastq(
        &reads_path,
        &[
            ("read1", "ACGTACGTACGTACGTACGTA", "IIIIIIIIIIIIIIIIIIIII"),
            ("read2", "TTTTTTTTTTTTTTTTTTTTT", "IIIIIIIIIIIIIIIIIIIII"),
            ("read3", "TTTTTTTTTTTTTTTTTTTTT", "IIIIIIIIIIIIIIIIIIIII"),
            ("read4", "TTTTTTTTTTTTTTTTTTTTT", "IIIIIIIIIIIIIIIIIIIII"),
        ],
    )
    .unwrap();

    Command::from_std(std::process::Command::new(assert_cmd::cargo::cargo_bin!(
        "nucleaze"
    )))
    .arg("--in")
    .arg(&reads_path)
    .arg("--ref")
    .arg(&ref_path)
    .arg("--outm")
    .arg(&matched1_path)
    .arg("--outm2")
    .arg(&matched2_path)
    .arg("--outu")
    .arg(&unmatched1_path)
    .arg("--outu2")
    .arg(&unmatched2_path)
    .assert()
    .failure();
}

#[test]
fn test_paired_in_inter_out() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let reads1_path = temp.path().join("reads1.fq");
    let reads2_path = temp.path().join("reads2.fq");
    let matched_path = temp.path().join("matched1.fq");
    let unmatched_path = temp.path().join("unmatched1.fq");

    create_fasta(&ref_path, &[("ref1", "ACGTACGTACGTACGTACGTA")]).unwrap();

    create_fastq(
        &reads1_path,
        &[
            ("read1/1", "ACGTACGTACGTACGTACGTA", "IIIIIIIIIIIIIIIIIIIII"),
            ("read2/1", "TTTTTTTTTTTTTTTTTTTTT", "IIIIIIIIIIIIIIIIIIIII"),
            ("read3/1", "ACGTACGTACGTTTTTTTTTT", "IIIIIIIIIIIIIIIIIIIII"),
        ],
    )
    .unwrap();

    create_fastq(
        &reads2_path,
        &[
            ("read1/2", "CCCCCCCCCCCCCCCCCCCCC", "IIIIIIIIIIIIIIIIIIIII"),
            ("read2/2", "AAAAAAAAAAAAAAAAAAAAA", "IIIIIIIIIIIIIIIIIIIII"),
            ("read3/2", "TTTTTTTTTTTTACGTACGTA", "IIIIIIIIIIIIIIIIIIIII"),
        ],
    )
    .unwrap();

    Command::from_std(std::process::Command::new(assert_cmd::cargo::cargo_bin!(
        "nucleaze"
    )))
    .arg("--in")
    .arg(&reads1_path)
    .arg("--in2")
    .arg(&reads2_path)
    .arg("--ref")
    .arg(&ref_path)
    .arg("--outm")
    .arg(&matched_path)
    .arg("--outu")
    .arg(&unmatched_path)
    .assert()
    .success();

    assert!(matched_path.exists());
    assert!(matched_path.exists());

    let matched_content = fs::read_to_string(&matched_path).unwrap();
    assert!(matched_content.contains("read1/1"));
    assert!(matched_content.contains("ACGTACGTACGTACGTACGTA"));
    assert!(matched_content.contains("read1/2"));
    assert!(matched_content.contains("CCCCCCCCCCCCCCCCCCCCC"));

    let unmatched_content = fs::read_to_string(&unmatched_path).unwrap();
    assert!(unmatched_content.contains("read2/1"));
    assert!(unmatched_content.contains("TTTTTTTTTTTTTTTTTTTTT"));
    assert!(unmatched_content.contains("read2/2"));
    assert!(unmatched_content.contains("AAAAAAAAAAAAAAAAAAAAA"));
    assert!(unmatched_content.contains("read3/1"));
    assert!(unmatched_content.contains("ACGTACGTACGTTTTTTTTTT"));
    assert!(unmatched_content.contains("read3/2"));
    assert!(unmatched_content.contains("TTTTTTTTTTTTACGTACGTA"));
}

#[test]
fn test_serialized_reference() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let bin_path = temp.path().join("ref.bin");
    let reads_path = temp.path().join("reads.fq");
    let matched_path = temp.path().join("matched.fq");
    let unmatched_path = temp.path().join("unmatched.fq");

    create_fasta(&ref_path, &[("ref1", "ACGTACGTACGTACGTACGTG")]).unwrap();

    create_fastq(
        &reads_path,
        &[("read1", "ACGTACGTACGTACGTACGTG", "IIIIIIIIIIIIIIIIIIIII")],
    )
    .unwrap();

    // First run: create serialized reference
    Command::from_std(std::process::Command::new(assert_cmd::cargo::cargo_bin!(
        "nucleaze"
    )))
    .arg("--in")
    .arg(&reads_path)
    .arg("--ref")
    .arg(&ref_path)
    .arg("--saveref")
    .arg(&bin_path)
    .arg("--outm")
    .arg(&matched_path)
    .arg("--outu")
    .arg(&unmatched_path)
    .assert()
    .success();

    // Verify binary file was created
    assert!(bin_path.exists());

    // Second run: use serialized reference
    fs::remove_file(&matched_path).unwrap();
    fs::remove_file(&unmatched_path).unwrap();

    Command::from_std(std::process::Command::new(assert_cmd::cargo::cargo_bin!(
        "nucleaze"
    )))
    .arg("--in")
    .arg(&reads_path)
    .arg("--ref")
    .arg(&ref_path)
    .arg("--binref")
    .arg(&bin_path)
    .arg("--outm")
    .arg(&matched_path)
    .arg("--outu")
    .arg(&unmatched_path)
    .assert()
    .success()
    .stdout(predicate::str::contains("Loaded"));
}

#[test]
fn test_different_k_values() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let reads_path = temp.path().join("reads.fq");

    create_fasta(&ref_path, &[("ref1", "ACGTACGTACGTACGTACGTC")]).unwrap();

    create_fastq(
        &reads_path,
        &[("read1", "ACGTACGTACGTACGTACGTC", "IIIIIIIIIIIIIIIIIIIII")],
    )
    .unwrap();

    for k in [5, 11, 15, 21].iter() {
        let matched = temp.path().join(format!("matched_k{}.fq", k));
        let unmatched = temp.path().join(format!("unmatched_k{}.fq", k));

        Command::from_std(std::process::Command::new(assert_cmd::cargo::cargo_bin!(
            "nucleaze"
        )))
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .arg("--outm")
        .arg(&matched)
        .arg("--outu")
        .arg(&unmatched)
        .arg("--k")
        .arg(k.to_string())
        .assert()
        .success();
    }
}

#[test]
fn test_duplicate_read_files() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let reads_path = temp.path().join("reads.fq");
    let reads_path_dup = temp.path().join("reads.fq");
    let matched_path = temp.path().join("matched.fq");
    let unmatched_path = temp.path().join("unmatched.fq");

    create_fasta(&ref_path, &[("ref1", "ACGTACGTACGTACGTACGTC")]).unwrap();

    create_fastq(
        &reads_path,
        &[("read1", "ACGTACGTACGTACGTACGTC", "IIIIIIIIIIIIIIIIIIIII")],
    )
    .unwrap();

    create_fastq(
        &reads_path_dup,
        &[("read1", "ACGTACGTACGTACGTACGTC", "IIIIIIIIIIIIIIIIIIIII")],
    )
    .unwrap();

    Command::from_std(std::process::Command::new(assert_cmd::cargo::cargo_bin!(
        "nucleaze"
    )))
    .arg("--in")
    .arg(&reads_path)
    .arg("--in2")
    .arg(&reads_path_dup)
    .arg("--ref")
    .arg(&ref_path)
    .arg("--outm")
    .arg(&matched_path)
    .arg("--outu")
    .arg(&unmatched_path)
    .assert()
    .failure();
}

#[test]
fn test_fasta_output_format() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let reads_path = temp.path().join("reads.fq");
    let matched_fasta_path = temp.path().join("matched.fa");
    let matched_fastq_path = temp.path().join("matched.fq");
    let unmatched_fasta_path = temp.path().join("unmatched.fa");
    let unmatched_fastq_path = temp.path().join("unmatched.fq");

    create_fasta(&ref_path, &[("ref1", "ACGTACGTACGTACGTACGTA")]).unwrap();

    create_fastq(
        &reads_path,
        &[("read1", "ACGTACGTACGTACGTACGTA", "IIIIIIIIIIIIIIIIIIIII")],
    )
    .unwrap();

    Command::from_std(std::process::Command::new(assert_cmd::cargo::cargo_bin!(
        "nucleaze"
    )))
    .arg("--in")
    .arg(&reads_path)
    .arg("--ref")
    .arg(&ref_path)
    .arg("--outm")
    .arg(&matched_fasta_path)
    .arg("--outu")
    .arg(&unmatched_fasta_path)
    .assert()
    .success();

    let matched = fs::read_to_string(&matched_fasta_path).unwrap();
    assert!(matched.starts_with(">"));
    assert!(!matched.contains("@"));
    assert!(!matched.contains("+"));
    assert!(!matched.contains("IIIIIIIIIIIIIIIIIIIII"));

    Command::from_std(std::process::Command::new(assert_cmd::cargo::cargo_bin!(
        "nucleaze"
    )))
    .arg("--in")
    .arg(&reads_path)
    .arg("--ref")
    .arg(&ref_path)
    .arg("--outm")
    .arg(&matched_fastq_path)
    .arg("--outu")
    .arg(&unmatched_fastq_path)
    .assert()
    .success();

    let matched = fs::read_to_string(&matched_fastq_path).unwrap();
    assert!(matched.starts_with("@"));
    assert!(matched.contains("IIIIIIIIIIIIIIIIIIIII"));
    assert!(!matched.contains(">"));
}

#[test]
fn test_missing_required_args() {
    Command::from_std(std::process::Command::new(assert_cmd::cargo::cargo_bin!(
        "nucleaze"
    )))
    .assert()
    .failure();
}

#[test]
fn test_threads_argument() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let reads_path = temp.path().join("reads.fq");
    let matched_path = temp.path().join("matched.fq");
    let unmatched_path = temp.path().join("unmatched.fq");

    create_fasta(&ref_path, &[("ref1", "ACGTACGTACGTACGTACGTG")]).unwrap();

    create_fastq(
        &reads_path,
        &[("read1", "ACGTACGTACGTACGTACGTG", "IIIIIIIIIIIIIIIIIIIII")],
    )
    .unwrap();

    Command::from_std(std::process::Command::new(assert_cmd::cargo::cargo_bin!(
        "nucleaze"
    )))
    .arg("--in")
    .arg(&reads_path)
    .arg("--ref")
    .arg(&ref_path)
    .arg("--outm")
    .arg(&matched_path)
    .arg("--outu")
    .arg(&unmatched_path)
    .arg("--threads")
    .arg("2")
    .assert()
    .success();
}

#[test]
fn test_stdin_input() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let outm = temp.path().join("m.fq");
    let outu = temp.path().join("u.fq");

    create_fasta(&ref_path, &[("ref1", "ACGTACGTACGTACGTACGTA")]).unwrap();
    let stdin_data = "@read1\nACGTACGTACGTACGTACGTA\n+\nIIIIIIIIIIIIIIIIIIIII\n";

    // Test stdin default (no --in)
    nucleaze_cmd()
        .args([
            "--ref",
            ref_path.to_str().unwrap(),
            "--outm",
            outm.to_str().unwrap(),
            "--outu",
            outu.to_str().unwrap(),
        ])
        .write_stdin(stdin_data)
        .assert()
        .success()
        .stdout(predicate::str::contains("reads from stdin"));

    // Test explicit --in -
    nucleaze_cmd()
        .args([
            "--in",
            "-",
            "--ref",
            ref_path.to_str().unwrap(),
            "--outm",
            outm.to_str().unwrap(),
            "--outu",
            outu.to_str().unwrap(),
        ])
        .write_stdin(stdin_data)
        .assert()
        .success()
        .stdout(predicate::str::contains("reads from stdin"));
}

#[test]
fn test_bloom_filter_basic_matching() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let reads_path = temp.path().join("reads.fq");
    let matched_path = temp.path().join("matched.fq");
    let unmatched_path = temp.path().join("unmatched.fq");

    create_fasta(&ref_path, &[("ref1", "ACGTACGTACGTACGTACGTA")]).unwrap();

    create_fastq(
        &reads_path,
        &[
            ("read1", "ACGTACGTACGTACGTACGTA", "IIIIIIIIIIIIIIIIIIIII"), // Match
            ("read2", "TTTTTTTTTTTTTTTTTTTTT", "IIIIIIIIIIIIIIIIIIIII"), // Mismatch
        ],
    )
    .unwrap();

    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .arg("--outm")
        .arg(&matched_path)
        .arg("--outu")
        .arg(&unmatched_path)
        .arg("--k")
        .arg("21")
        .arg("--fpr")
        .arg("0.01")
        .assert()
        .success();

    let matched = fs::read_to_string(&matched_path).unwrap();
    assert!(
        matched.contains("read1"),
        "Bloom mode should match read1 (exact k-mer match). Matched output: {:?}",
        matched
    );

    let unmatched = fs::read_to_string(&unmatched_path).unwrap();
    assert!(
        unmatched.contains("read2"),
        "Bloom mode should not match read2 (all T's). Unmatched output: {:?}",
        unmatched
    );
}

#[test]
fn test_bloom_filter_saveref() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let reads_path = temp.path().join("reads.fq");
    let matched_path = temp.path().join("matched.fq");
    let unmatched_path = temp.path().join("unmatched.fq");
    let saveref_path = temp.path().join("index.bin");

    create_fasta(&ref_path, &[("ref1", "ACGTACGTACGTACGTACGTA")]).unwrap();
    create_fastq(
        &reads_path,
        &[("read1", "ACGTACGTACGTACGTACGTA", "IIIIIIIIIIIIIIIIIIIII")],
    )
    .unwrap();

    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .arg("--outm")
        .arg(&matched_path)
        .arg("--outu")
        .arg(&unmatched_path)
        .arg("--k")
        .arg("21")
        .arg("--fpr")
        .arg("0.01")
        .arg("--saveref")
        .arg(&saveref_path)
        .assert()
        .success()
        .stdout(predicate::str::contains("Saved bloom filter to"));

    // Verify bloom index was created
    let nkb_path = temp.path().join("index.bin.nkb");
    assert!(nkb_path.exists());
}

#[test]
fn test_bloom_filter_canonical() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let reads_path = temp.path().join("reads.fq");
    let matched_path = temp.path().join("matched.fq");
    let unmatched_path = temp.path().join("unmatched.fq");

    // Ref: all T's
    create_fasta(&ref_path, &[("ref", "TTTTT")]).unwrap();
    // Read: all A's (reverse complement of TTTTT)
    create_fastq(&reads_path, &[("r1", "AAAAA", "IIIII")]).unwrap();

    // With bloom + canonical, AAAAA should match TTTTT
    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .arg("--outm")
        .arg(&matched_path)
        .arg("--outu")
        .arg(&unmatched_path)
        .arg("--k")
        .arg("5")
        .arg("--canonical")
        .arg("--fpr")
        .arg("0.01")
        .assert()
        .success();

    let matched = fs::read_to_string(&matched_path).unwrap();
    assert!(
        matched.contains("r1"),
        "Bloom + canonical should match AAAAA against TTTTT ref. Matched: {:?}",
        matched
    );
}

#[test]
fn test_bloom_filter_large_ref_canonical() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let reads_path = temp.path().join("reads.fq");
    let matched_path = temp.path().join("matched.fq");
    let unmatched_path = temp.path().join("unmatched.fq");

    // Generate a large-ish reference (~5000 bases, multiple sequences)
    let bases = [b'A', b'C', b'G', b'T'];
    let ref_seq1: String = (0..2000).map(|i| bases[i % 4] as char).collect();
    let ref_seq2: String = (0..2000).map(|i| bases[(i + 1) % 4] as char).collect();
    let ref_seq3: String = (0..1000).map(|i| bases[(i + 2) % 4] as char).collect();

    {
        let mut f = File::create(&ref_path).unwrap();
        writeln!(f, ">ref1\n{}", ref_seq1).unwrap();
        writeln!(f, ">ref2\n{}", ref_seq2).unwrap();
        writeln!(f, ">ref3\n{}", ref_seq3).unwrap();
    }

    // Reads: first 21 bases from ref_seq1 (exact match), and a non-matching read
    let matching_read: String = ref_seq1.chars().take(50).collect();
    let nonmatching_read =
        "AAAAACCCCCGGGGGTTTTTAGAGAG".to_string() + "TCTCTCAAAAACCCCCGGGGGTTTTTAGAGAG";

    {
        let mut f = File::create(&reads_path).unwrap();
        let qual_m: String = (0..matching_read.len()).map(|_| 'I').collect();
        let qual_n: String = (0..nonmatching_read.len()).map(|_| 'I').collect();
        writeln!(f, "@match\n{}\n+\n{}", matching_read, qual_m).unwrap();
        writeln!(f, "@nomatch\n{}\n+\n{}", nonmatching_read, qual_n).unwrap();
    }

    // Run with bloom + canonical
    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .arg("--outm")
        .arg(&matched_path)
        .arg("--outu")
        .arg(&unmatched_path)
        .arg("--k")
        .arg("21")
        .arg("--canonical")
        .arg("--fpr")
        .arg("0.01")
        .assert()
        .success();

    let matched = fs::read_to_string(&matched_path).unwrap();
    assert!(
        matched.contains("match"),
        "Bloom+canonical should find the matching read. Matched output: {:?}",
        matched
    );
}

#[test]
fn test_profile_records_every_hit_without_changing_matches() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let r1_path = temp.path().join("r1.fq");
    let r2_path = temp.path().join("r2.fq");
    let profile_path = temp.path().join("hits.tsv");

    create_fasta(&ref_path, &[("ref", "ACGTTGCAAGGCTA")]).unwrap();

    create_fastq(
        &r1_path,
        &[
            ("p0 a comment", "ACGTTGCA", "IIIIIIII"), // four overlapping hits
            ("p1", "GGGGGGGG", "IIIIIIII"),           // no hits
            ("p2", "ACGTTNGCAAG", "IIIIIIIIIII"),     // one hit either side of the N
            ("p3", "ACGTTCCC", "IIIIIIII"),           // one hit, below minhits
        ],
    )
    .unwrap();
    create_fastq(
        &r2_path,
        &[
            ("p0", "TTTTTTTT", "IIIIIIII"), // no hits
            ("p1", "TAGCCTT", "IIIIIII"),   // reverse complement of AAGGCTA: three hits
            ("p2", "CCCCCCCC", "IIIIIIII"),
            ("p3", "CCCCCCCC", "IIIIIIII"),
        ],
    )
    .unwrap();

    let run = |matched: &Path, unmatched: &Path, profile: Option<&Path>| {
        let mut cmd = nucleaze_cmd();
        cmd.arg("--in")
            .arg(&r1_path)
            .arg("--in2")
            .arg(&r2_path)
            .arg("--ref")
            .arg(&ref_path)
            .arg("--outm")
            .arg(matched)
            .arg("--outu")
            .arg(unmatched)
            .args(["--k", "5", "--minhits", "2", "--canonical", "--order"]);
        if let Some(path) = profile {
            cmd.arg("--profile").arg(path);
        }
        cmd.assert().success();
    };

    let plain_m = temp.path().join("plain_m.fq");
    let plain_u = temp.path().join("plain_u.fq");
    let prof_m = temp.path().join("prof_m.fq");
    let prof_u = temp.path().join("prof_u.fq");
    run(&plain_m, &plain_u, None);
    run(&prof_m, &prof_u, Some(&profile_path));

    // Profiling must not change which reads match.
    let matched = fs::read_to_string(&prof_m).unwrap();
    assert_eq!(matched, fs::read_to_string(&plain_m).unwrap());
    assert_eq!(
        fs::read_to_string(&prof_u).unwrap(),
        fs::read_to_string(&plain_u).unwrap()
    );
    for id in ["@p0", "@p1", "@p2"] {
        assert!(matched.contains(id), "{id} should match");
    }
    assert!(!matched.contains("@p3"), "one hit is below minhits 2");

    let profile = fs::read_to_string(&profile_path).unwrap();
    let lines: Vec<&str> = profile.lines().collect();
    assert_eq!(
        lines[0],
        "#nucleaze-profile\tversion=1\talphabet=nt\tk=5\tcanonical=true\tminhits=2"
    );
    assert_eq!(
        lines[1],
        "read_idx\tmate\tread_id\tread_len\twindows\tpos\tkmer"
    );
    assert_eq!(*lines.last().unwrap(), "#total_reads\t8");

    let rows: Vec<Vec<&str>> = lines[2..lines.len() - 1]
        .iter()
        .map(|line| line.split('\t').collect())
        .collect();
    // (read_idx, mate, read_id, read_len, windows, pos); reads without hits have no row.
    let expected = [
        ("0", "1", "p0", "8", "4", "0,1,2,3"),
        ("3", "2", "p1", "7", "3", "0,1,2"),
        ("4", "1", "p2", "11", "2", "0,6"),
        ("6", "1", "p3", "8", "4", "0"),
    ];
    assert_eq!(rows.len(), expected.len(), "profile was:\n{profile}");
    for (row, want) in rows.iter().zip(expected) {
        assert_eq!(
            (row[0], row[1], row[2], row[3], row[4], row[5]),
            want,
            "profile was:\n{profile}"
        );
        assert_eq!(
            row[6].split(',').count(),
            row[5].split(',').count(),
            "one k-mer per position"
        );
    }
    // ACGTT is 0x6f; its reverse complement AACGT is 0x1b, the canonical value.
    assert_eq!(rows[3][6], "1b");
}

#[test]
fn test_translated_alphabet_matches_through_silent_changes_on_both_strands() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let reads_path = temp.path().join("reads.fq");
    let index_path = temp.path().join("aa.bin");
    let profile_path = temp.path().join("hits.tsv");
    let matched_path = temp.path().join("matched.fq");

    // M A K W D E R H I
    let gene = "ATGGCTAAATGGGATGAACGTCATATT";
    // The same protein with GCT -> GCC (alanine both), and its reverse complement.
    let silent = "ATGGCCAAATGGGATGAACGTCATATT";
    let silent_rc = "AATATGACGTTCATCCCATTTGGCCAT";
    create_fasta(&ref_path, &[("gene", gene)]).unwrap();
    let qual = "I".repeat(27);
    create_fastq(
        &reads_path,
        &[
            ("fwd", silent, &qual),
            ("rev", silent_rc, &qual),
            ("other", "ACACACACACACACACACACACACACA", &qual),
        ],
    )
    .unwrap();

    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .arg("--saveref")
        .arg(&index_path)
        .arg("--outm")
        .arg(&matched_path)
        .arg("--profile")
        .arg(&profile_path)
        .args([
            "--k",
            "7",
            "--alphabet",
            "aa20",
            "--minhits",
            "3",
            "--order",
        ])
        .assert()
        .success()
        .stdout(predicate::str::contains("Matches:\t\t2 reads"));

    let profile = fs::read_to_string(&profile_path).unwrap();
    let lines: Vec<&str> = profile.lines().collect();
    assert!(lines[0].contains("alphabet=aa20\tk=7\tcanonical=false"));
    assert_eq!(
        lines[1],
        "read_idx\tmate\tread_id\tread_len\twindows\tpos\tframe\tkmer"
    );
    // Positions of the hits in one reading frame.
    let in_frame = |row: &str, frame: &str| -> Vec<String> {
        let cols: Vec<&str> = row.split('\t').collect();
        cols[5]
            .split(',')
            .zip(cols[6].split(','))
            .filter(|(_, f)| *f == frame)
            .map(|(p, _)| p.to_string())
            .collect()
    };
    let fwd = lines.iter().find(|l| l.contains("\tfwd\t")).unwrap();
    let rev = lines.iter().find(|l| l.contains("\trev\t")).unwrap();
    assert_eq!(
        in_frame(fwd, "0"),
        ["0", "3", "6"],
        "profile was:\n{profile}"
    );
    assert_eq!(
        in_frame(rev, "3"),
        ["0", "3", "6"],
        "profile was:\n{profile}"
    );
    assert!(!profile.contains("\tother\t"));

    // The same read fails as nucleotides at a k-mer of the same span: the change breaks
    // every 21-base window but the last.
    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .args(["--k", "21", "--minhits", "3", "--canonical"])
        .assert()
        .success()
        .stdout(predicate::str::contains("Matches:\t\t0 reads"));

    // A saved index loads for its own alphabet and is refused for another.
    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--binref")
        .arg(&index_path)
        .args(["--k", "7", "--alphabet", "aa20", "--minhits", "3"])
        .assert()
        .success()
        .stdout(predicate::str::contains("Loaded"))
        .stdout(predicate::str::contains("Matches:\t\t2 reads"));
    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--binref")
        .arg(&index_path)
        .args(["--k", "7", "--alphabet", "murphy10"])
        .assert()
        .stderr(predicate::str::contains(
            "Invalid serialized reference file",
        ));

    // k beyond what fits in 64 bits is refused.
    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .args(["--k", "13", "--alphabet", "aa20"])
        .assert()
        .failure()
        .stderr(predicate::str::contains("too large for --alphabet aa20"));
}

#[test]
fn test_sharedwith_lists_index_kmers_found_in_another_fasta() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let host_path = temp.path().join("host.fa");
    let out_path = temp.path().join("shared.bin");

    create_fasta(&ref_path, &[("ref", "ACGTTGCAAGGCTA")]).unwrap();
    // Shares ACGTT (as its reverse complement AACGT) and GGCTA with the reference.
    create_fasta(&host_path, &[("h1", "GGAACGTGG"), ("h2", "TTGGCTATT")]).unwrap();

    nucleaze_cmd()
        .arg("--ref")
        .arg(&ref_path)
        .arg("--sharedwith")
        .arg(&host_path)
        .arg("--sharedout")
        .arg(&out_path)
        .args(["--k", "5", "--canonical", "--threads", "2"])
        .assert()
        .success()
        .stdout(predicate::str::contains("Wrote 2 index k-mer(s)"));

    let bytes = fs::read(&out_path).unwrap();
    let mut kmers: Vec<u64> = bytes
        .chunks(8)
        .map(|c| u64::from_le_bytes(c.try_into().unwrap()))
        .collect();
    kmers.sort();
    // AACGT = 0x1b; GGCTA = 0b10_10_01_11_00 = 0x29c, smaller than its reverse complement.
    assert_eq!(kmers, [0x1b, 0x29c]);

    // --subtract removes those k-mers: a read that matched only through one of them no
    // longer matches, and the reduced index can be saved and loaded.
    let reads_path = temp.path().join("reads.fq");
    let reduced_path = temp.path().join("reduced.bin");
    create_fastq(
        &reads_path,
        &[
            ("host_like", "GGAACGTGG", "IIIIIIIII"),
            ("viral", "GTTGCAAGG", "IIIIIIIII"),
        ],
    )
    .unwrap();
    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .args(["--k", "5", "--canonical"])
        .assert()
        .success()
        .stdout(predicate::str::contains("Matches:\t\t2 reads"));
    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .arg("--subtract")
        .arg(&out_path)
        .arg("--saveref")
        .arg(&reduced_path)
        .args(["--k", "5", "--canonical"])
        .assert()
        .success()
        .stdout(predicate::str::contains("Removed 2 k-mer(s)"))
        .stdout(predicate::str::contains("Matches:\t\t1 reads"));
    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--binref")
        .arg(&reduced_path)
        .args(["--k", "5", "--canonical"])
        .assert()
        .success()
        .stdout(predicate::str::contains("Loaded 7 k-mer(s)"))
        .stdout(predicate::str::contains("Matches:\t\t1 reads"));

    nucleaze_cmd()
        .arg("--ref")
        .arg(&ref_path)
        .arg("--sharedwith")
        .arg(&host_path)
        .assert()
        .failure()
        .stderr(predicate::str::contains("must be given together"));
}

#[test]
fn test_seqidmap_assigns_each_kmer_to_its_first_reference_sequence() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let map_path = temp.path().join("seqids.bin");

    // Four 5-mers each; ACGTT is in both and belongs to the first.
    create_fasta(
        &ref_path,
        &[("seqA first", "ACGTTGCA"), ("seqB", "ACGTTCCC")],
    )
    .unwrap();

    nucleaze_cmd()
        .arg("--ref")
        .arg(&ref_path)
        .arg("--seqidmap")
        .arg(&map_path)
        .args(["--k", "5", "--canonical", "--threads", "4"])
        .assert()
        .success()
        .stdout(predicate::str::contains("Wrote 7 k-mer(s)"));

    let bytes = fs::read(&map_path).unwrap();
    assert_eq!(bytes.len(), 7 * 12);
    let mut records: Vec<(u64, u32)> = bytes
        .chunks(12)
        .map(|r| {
            (
                u64::from_le_bytes(r[..8].try_into().unwrap()),
                u32::from_le_bytes(r[8..].try_into().unwrap()),
            )
        })
        .collect();
    records.sort();
    assert_eq!(records.iter().filter(|(_, n)| *n == 0).count(), 4);
    assert_eq!(records.iter().filter(|(_, n)| *n == 1).count(), 3);
    assert!(records.contains(&(0x1b, 0)), "shared k-mer goes to seqA");

    let names = fs::read_to_string(temp.path().join("seqids.bin.names.tsv")).unwrap();
    assert_eq!(names, "0\tseqA\n1\tseqB\n");

    // Without --ref there is nothing to map.
    nucleaze_cmd()
        .arg("--binref")
        .arg(&ref_path)
        .arg("--seqidmap")
        .arg(&map_path)
        .assert()
        .failure()
        .stderr(predicate::str::contains("--seqidmap needs --ref"));
}

/// Runs one screen and returns the ids of the matched and unmatched reads (first file only
/// for paired output).
fn screen_ids(
    temp: &TempDir,
    name: &str,
    inputs: &[&Path],
    ref_path: &Path,
    extra: &[&str],
) -> (String, String) {
    let m1 = temp.path().join(format!("{name}_m1.fq"));
    let u1 = temp.path().join(format!("{name}_u1.fq"));
    let mut cmd = nucleaze_cmd();
    cmd.arg("--in").arg(inputs[0]);
    if inputs.len() == 2 {
        cmd.arg("--in2").arg(inputs[1]);
        cmd.arg("--outm2")
            .arg(temp.path().join(format!("{name}_m2.fq")));
        cmd.arg("--outu2")
            .arg(temp.path().join(format!("{name}_u2.fq")));
    }
    cmd.arg("--ref")
        .arg(ref_path)
        .arg("--outm")
        .arg(&m1)
        .arg("--outu")
        .arg(&u1)
        .args(["--k", "5"])
        .args(extra)
        .assert()
        .success();
    (
        fs::read_to_string(&m1).unwrap(),
        fs::read_to_string(&u1).unwrap(),
    )
}

#[test]
fn test_pairhits_adds_the_hits_of_both_reads() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let r1_path = temp.path().join("r1.fq");
    let r2_path = temp.path().join("r2.fq");

    // Reference 5-mers: ACGTA CGTAC GTACG TACGT.
    create_fasta(&ref_path, &[("ref", "ACGTACGT")]).unwrap();
    // minhits 3. Hits in (R1, R2): p0 = (2, 1) adds to 3; p1 = (2, 0) stays at 2;
    // p2 = (0, 0); p3 = (3, 0) reaches 3 alone; p4 = (1, 1) adds to 2.
    create_fastq(
        &r1_path,
        &[
            ("p0_1", "ACGTAC", "IIIIII"),
            ("p1_1", "ACGTAC", "IIIIII"),
            ("p2_1", "TTTTTT", "IIIIII"),
            ("p3_1", "ACGTACG", "IIIIIII"),
            ("p4_1", "ACGTAT", "IIIIII"),
        ],
    )
    .unwrap();
    create_fastq(
        &r2_path,
        &[
            ("p0_2", "ACGTAT", "IIIIII"),
            ("p1_2", "GGGGGG", "IIIIII"),
            ("p2_2", "CCCCCC", "IIIIII"),
            ("p3_2", "GGGGGG", "IIIIII"),
            ("p4_2", "ACGTAT", "IIIIII"),
        ],
    )
    .unwrap();

    let reads = [r1_path.as_path(), r2_path.as_path()];
    let ids = |text: &str| -> Vec<String> {
        text.lines()
            .filter(|l| l.starts_with('@'))
            .map(|l| l.trim_start_matches('@').to_string())
            .collect()
    };

    // Default: a pair passes when either read reaches minhits on its own.
    let (matched, _) = screen_ids(&temp, "default", &reads, &ref_path, &["--minhits", "3"]);
    assert_eq!(ids(&matched), ["p3_1"]);

    // --pairhits: the two reads' hits are added.
    let (matched, unmatched) = screen_ids(
        &temp,
        "pairhits",
        &reads,
        &ref_path,
        &["--minhits", "3", "--pairhits"],
    );
    assert_eq!(ids(&matched), ["p0_1", "p3_1"]);
    assert_eq!(ids(&unmatched), ["p1_1", "p2_1", "p4_1"]);

    // At minhits 1 the two rules agree.
    let (default1, _) = screen_ids(&temp, "default1", &reads, &ref_path, &["--minhits", "1"]);
    let (pair1, _) = screen_ids(
        &temp,
        "pair1",
        &reads,
        &ref_path,
        &["--minhits", "1", "--pairhits"],
    );
    assert_eq!(ids(&default1), ids(&pair1));

    // Interleaved input gives the same answer as two files.
    let inter_path = temp.path().join("inter.fq");
    let mut inter = File::create(&inter_path).unwrap();
    let r1_text = fs::read_to_string(&r1_path).unwrap();
    let r2_text = fs::read_to_string(&r2_path).unwrap();
    let r1_lines: Vec<&str> = r1_text.lines().collect();
    let r2_lines: Vec<&str> = r2_text.lines().collect();
    for i in (0..r1_lines.len()).step_by(4) {
        for line in &r1_lines[i..i + 4] {
            writeln!(inter, "{line}").unwrap();
        }
        for line in &r2_lines[i..i + 4] {
            writeln!(inter, "{line}").unwrap();
        }
    }
    drop(inter);
    let (matched, _) = screen_ids(
        &temp,
        "inter",
        &[inter_path.as_path()],
        &ref_path,
        &["--minhits", "3", "--pairhits", "--interinput"],
    );
    // Interleaved output carries both reads of each matched pair.
    assert_eq!(ids(&matched), ["p0_1", "p0_2", "p3_1", "p3_2"]);
}

#[test]
fn test_pairhits_leaves_single_end_input_unchanged() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let reads_path = temp.path().join("reads.fq");

    create_fasta(&ref_path, &[("ref", "ACGTACGT")]).unwrap();
    // Neighbouring reads that would add up to 3 hits if they were wrongly treated as a pair.
    create_fastq(
        &reads_path,
        &[
            ("a", "ACGTAC", "IIIIII"),   // 2 hits
            ("b", "ACGTAT", "IIIIII"),   // 1 hit
            ("c", "ACGTACG", "IIIIIII"), // 3 hits
            ("d", "TTTTTT", "IIIIII"),   // none
        ],
    )
    .unwrap();

    let reads = [reads_path.as_path()];
    for minhits in ["1", "2", "3"] {
        let (plain_m, plain_u) =
            screen_ids(&temp, "plain", &reads, &ref_path, &["--minhits", minhits]);
        let (flag_m, flag_u) = screen_ids(
            &temp,
            "flag",
            &reads,
            &ref_path,
            &["--minhits", minhits, "--pairhits"],
        );
        assert_eq!(plain_m, flag_m, "minhits {minhits}");
        assert_eq!(plain_u, flag_u, "minhits {minhits}");
    }
    let (matched, _) = screen_ids(
        &temp,
        "three",
        &reads,
        &ref_path,
        &["--minhits", "3", "--pairhits"],
    );
    assert!(matched.contains("@c") && !matched.contains("@a") && !matched.contains("@b"));
}

#[test]
fn test_pairhits_applies_to_translated_screens_and_profile_mode() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let r1_path = temp.path().join("r1.fq");
    let r2_path = temp.path().join("r2.fq");

    // A 30-base coding sequence (10 residues); each read covers part of it.
    let coding = "ATGGCTAAATGGGATGAACGTCATATTAAT";
    create_fasta(&ref_path, &[("ref", coding)]).unwrap();
    create_fastq(&r1_path, &[("p_1", &coding[..24], &"I".repeat(24))]).unwrap();
    create_fastq(&r2_path, &[("p_2", &coding[6..], &"I".repeat(24))]).unwrap();

    let run = |tag: &str, extra: &[&str]| -> (bool, String) {
        let m1 = temp.path().join(format!("{tag}_m1.fq"));
        let profile = temp.path().join(format!("{tag}_hits.tsv"));
        nucleaze_cmd()
            .arg("--in")
            .arg(&r1_path)
            .arg("--in2")
            .arg(&r2_path)
            .arg("--ref")
            .arg(&ref_path)
            .arg("--outm")
            .arg(&m1)
            .arg("--outm2")
            .arg(temp.path().join(format!("{tag}_m2.fq")))
            .arg("--outu")
            .arg(temp.path().join(format!("{tag}_u1.fq")))
            .arg("--outu2")
            .arg(temp.path().join(format!("{tag}_u2.fq")))
            .arg("--profile")
            .arg(&profile)
            .args(["--k", "7", "--alphabet", "aa20"])
            .args(extra)
            .assert()
            .success();
        (
            fs::read_to_string(&m1).unwrap().contains("p_1"),
            fs::read_to_string(&profile).unwrap(),
        )
    };

    // Count each mate's hits from a full profile (positions are the 6th column).
    let (_, profile) = run("count", &["--minhits", "1"]);
    let mut counts = [0usize; 2];
    for line in profile
        .lines()
        .filter(|l| !l.starts_with('#') && !l.starts_with("read_idx"))
    {
        let fields: Vec<&str> = line.split('\t').collect();
        let mate: usize = fields[1].parse().unwrap();
        counts[mate - 1] = fields[5].split(',').count();
    }
    assert!(
        counts[0] >= 2 && counts[1] >= 2,
        "both reads need hits: {counts:?}"
    );
    let alone = counts[0].max(counts[1]);
    let together = counts[0] + counts[1];

    // Just above what either read reaches alone, and within what the two reach together.
    let minhits = (alone + 1).to_string();
    assert!(alone + 1 <= together);
    let (matched, _) = run("plain", &["--minhits", &minhits]);
    assert!(
        !matched,
        "neither read reaches {minhits} alone ({counts:?})"
    );
    let (matched, _) = run("pair", &["--minhits", &minhits, "--pairhits"]);
    assert!(
        matched,
        "together the reads have {together} hits, minhits {minhits}"
    );

    // One more than the pair has in total passes nothing, with or without --pairhits.
    let too_many = (together + 1).to_string();
    let (matched, _) = run("none", &["--minhits", &too_many, "--pairhits"]);
    assert!(!matched);
}

#[test]
fn test_pairhits_is_rejected_in_bloom_mode() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let reads_path = temp.path().join("reads.fq");
    create_fasta(&ref_path, &[("ref", "ACGTACGT")]).unwrap();
    create_fastq(&reads_path, &[("a", "ACGTAC", "IIIIII")]).unwrap();
    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .args(["--k", "5", "--fpr", "0.01", "--pairhits"])
        .assert()
        .failure()
        .stderr(predicate::str::contains("--pairhits needs exact mode"));
}

fn reverse_complement(seq: &str) -> String {
    seq.chars()
        .rev()
        .map(|b| match b {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            'T' => 'A',
            other => other,
        })
        .collect()
}

#[test]
fn test_wobble_alphabet_matches_through_third_position_changes() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let reads_path = temp.path().join("reads.fq");
    let index_path = temp.path().join("wobble.bin");
    let matched_path = temp.path().join("matched.fq");

    let gene = "ATGGCTAAATGGGATGAACGTCATATT";
    // Every third base (the codon's last) changed.
    let changed: String = gene
        .chars()
        .enumerate()
        .map(|(i, b)| match (i % 3, b) {
            (2, 'A') => 'C',
            (2, _) => 'A',
            (_, b) => b,
        })
        .collect();
    let changed_rc = reverse_complement(&changed);
    create_fasta(&ref_path, &[("gene", gene)]).unwrap();
    let qual = "I".repeat(27);
    create_fastq(
        &reads_path,
        &[
            ("fwd", &changed, &qual),
            ("rev", &changed_rc, &qual),
            ("other", "ACACACACACACACACACACACACACA", &qual),
        ],
    )
    .unwrap();

    // Seeds of 5 two-base letters span 14 bases; the five windows that start on a codon
    // boundary survive the changes.
    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .arg("--saveref")
        .arg(&index_path)
        .arg("--outm")
        .arg(&matched_path)
        .args(["--k", "5", "--alphabet", "wobble", "--minhits", "5"])
        .assert()
        .success()
        .stdout(predicate::str::contains("Matches:\t\t2 reads"));
    let matched = fs::read_to_string(&matched_path).unwrap();
    assert!(matched.contains("@fwd") && matched.contains("@rev"));

    // One more hit than the surviving windows is not reached.
    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--binref")
        .arg(&index_path)
        .args(["--k", "5", "--alphabet", "wobble", "--minhits", "6"])
        .assert()
        .success()
        .stdout(predicate::str::contains("Loaded"))
        .stdout(predicate::str::contains("Matches:\t\t0 reads"));

    // Plain nucleotide k-mers reading the same number of bases find nothing.
    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .args(["--k", "10", "--canonical"])
        .assert()
        .success()
        .stdout(predicate::str::contains("Matches:\t\t0 reads"));

    // The saved index is refused for another alphabet.
    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--binref")
        .arg(&index_path)
        .args(["--k", "5", "--alphabet", "murphy10"])
        .assert()
        .stderr(predicate::str::contains(
            "Invalid serialized reference file",
        ));
}

#[test]
fn test_low_complexity_filters_remove_repetitive_index_kmers() {
    let temp = TempDir::new().unwrap();
    let ref_path = temp.path().join("ref.fa");
    let reads_path = temp.path().join("reads.fq");
    let index_path = temp.path().join("filtered.bin");

    create_fasta(
        &ref_path,
        &[("ref", "AAAAAAAAAAAAAAAAAAAAACGTTGCAAGCTTCGGATCC")],
    )
    .unwrap();
    create_fastq(
        &reads_path,
        &[
            ("polya", "AAAAAAAAAAAAAAA", "IIIIIIIIIIIIIII"),
            ("real", "ACGTTGCAAGCTTCGG", "IIIIIIIIIIIIIIII"),
        ],
    )
    .unwrap();

    let run = |extra: &[&str]| {
        let mut cmd = nucleaze_cmd();
        cmd.arg("--in")
            .arg(&reads_path)
            .arg("--ref")
            .arg(&ref_path)
            .args(["--k", "8"])
            .args(extra);
        cmd.assert()
    };

    run(&[])
        .success()
        .stdout(predicate::str::contains("Matches:\t\t2 reads"));
    // Only AAAAAAAA has a single letter.
    run(&["--mindistinct", "2"])
        .success()
        .stdout(predicate::str::contains("Removed 1 low-complexity k-mer(s)"))
        .stdout(predicate::str::contains("Matches:\t\t1 reads"));
    run(&["--minentropy", "1.0"])
        .success()
        .stdout(predicate::str::contains("Matches:\t\t1 reads"));
    run(&["--mindistinct", "2", "--fpr", "0.01"])
        .failure()
        .stderr(predicate::str::contains("need exact mode"));

    // The reduced index is what gets saved.
    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&ref_path)
        .arg("--saveref")
        .arg(&index_path)
        .args(["--k", "8", "--mindistinct", "2"])
        .assert()
        .success();
    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--binref")
        .arg(&index_path)
        .args(["--k", "8"])
        .assert()
        .success()
        .stdout(predicate::str::contains("Loaded"))
        .stdout(predicate::str::contains("Matches:\t\t1 reads"));
}

#[test]
fn test_second_index_matches_reads_that_either_index_matches() {
    let temp = TempDir::new().unwrap();
    let nt_ref = temp.path().join("nt.fa");
    let gene_ref = temp.path().join("gene.fa");
    let reads_path = temp.path().join("reads.fq");
    let nt_index = temp.path().join("nt.bin");
    let aa_index = temp.path().join("aa.bin");
    let matched_path = temp.path().join("matched.fq");

    create_fasta(&nt_ref, &[("nt", "TCGATCGGCTAAGCTTAGGCATCGATGC")]).unwrap();
    // M A K W D E R H I, and a read with one silent change (GCT -> GCC).
    create_fasta(&gene_ref, &[("gene", "ATGGCTAAATGGGATGAACGTCATATT")]).unwrap();
    let qual27 = "I".repeat(27);
    create_fastq(
        &reads_path,
        &[
            ("by_nt", "TCGATCGGCTAAGCTTAGGC", &"I".repeat(20)),
            ("by_aa", "ATGGCCAAATGGGATGAACGTCATATT", &qual27),
            ("neither", "ACACACACACACACACACACACACACA", &qual27),
        ],
    )
    .unwrap();

    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&nt_ref)
        .arg("--saveref")
        .arg(&nt_index)
        .args(["--k", "12"])
        .assert()
        .success()
        .stdout(predicate::str::contains("Matches:\t\t1 reads"));
    nucleaze_cmd()
        .arg("--in")
        .arg(&reads_path)
        .arg("--ref")
        .arg(&gene_ref)
        .arg("--saveref")
        .arg(&aa_index)
        .args(["--k", "7", "--alphabet", "aa20", "--minhits", "3"])
        .assert()
        .success()
        .stdout(predicate::str::contains("Matches:\t\t1 reads"));

    let both = |extra: &[&str]| {
        let mut cmd = nucleaze_cmd();
        cmd.arg("--in")
            .arg(&reads_path)
            .arg("--binref")
            .arg(&nt_index)
            .arg("--binref2")
            .arg(&aa_index)
            .arg("--outm")
            .arg(&matched_path)
            .args(["--k", "12"])
            .args(extra);
        cmd.assert()
    };

    both(&["--k2", "7", "--alphabet2", "aa20", "--minhits2", "3"])
        .success()
        .stdout(predicate::str::contains("(second index)"))
        .stdout(predicate::str::contains("Matches:\t\t2 reads"));
    let matched = fs::read_to_string(&matched_path).unwrap();
    assert!(matched.contains("@by_nt") && matched.contains("@by_aa"));
    assert!(!matched.contains("@neither"));

    // The second index keeps its own threshold: a 27-base read has only 14 windows over
    // its six frames.
    both(&["--k2", "7", "--alphabet2", "aa20", "--minhits2", "15"])
        .success()
        .stdout(predicate::str::contains("Matches:\t\t1 reads"));

    both(&["--alphabet2", "aa20"])
        .failure()
        .stderr(predicate::str::contains("--binref2 needs --k2"));
    both(&["--k2", "6", "--alphabet2", "aa20"])
        .failure()
        .stderr(predicate::str::contains("could not load --binref2"));
    both(&["--k2", "7", "--alphabet2", "aa20", "--profile", "hits.tsv"])
        .failure()
        .stderr(predicate::str::contains("without --binref2"));
}

#[test]
fn test_second_index_can_add_up_the_hits_of_a_pair() {
    let temp = TempDir::new().unwrap();
    let nt_ref = temp.path().join("nt.fa");
    let other_ref = temp.path().join("other.fa");
    let r1_path = temp.path().join("r1.fq");
    let r2_path = temp.path().join("r2.fq");
    let nt_index = temp.path().join("nt.bin");
    let other_index = temp.path().join("other.bin");

    create_fasta(&nt_ref, &[("nt", "TCGATCGGCTAAGCTTAGGCATCGATGC")]).unwrap();
    create_fasta(&other_ref, &[("other", "GGATCCAAGT")]).unwrap();
    // Each mate has one 5-mer of the second reference; the first index matches nothing.
    create_fastq(&r1_path, &[("p/1", "GGATCTTTTTTT", "IIIIIIIIIIII")]).unwrap();
    create_fastq(&r2_path, &[("p/2", "TTTTTTTCAAGT", "IIIIIIIIIIII")]).unwrap();

    for (reference, index, k) in [(&nt_ref, &nt_index, "12"), (&other_ref, &other_index, "5")] {
        nucleaze_cmd()
            .arg("--in")
            .arg(&r1_path)
            .arg("--ref")
            .arg(reference)
            .arg("--saveref")
            .arg(index)
            .args(["--k", k])
            .assert()
            .success();
    }

    let pair = |extra: &[&str]| {
        let mut cmd = nucleaze_cmd();
        cmd.arg("--in")
            .arg(&r1_path)
            .arg("--in2")
            .arg(&r2_path)
            .arg("--binref")
            .arg(&nt_index)
            .arg("--binref2")
            .arg(&other_index)
            .args(["--k", "12", "--k2", "5", "--minhits2", "2"])
            .args(extra);
        cmd.assert()
    };
    pair(&[])
        .success()
        .stdout(predicate::str::contains("Matches:\t\t0 reads"));
    pair(&["--pairhits2"])
        .success()
        .stdout(predicate::str::contains("Matches:\t\t2 reads"));
}
