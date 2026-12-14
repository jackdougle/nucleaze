//! Argument parsing & validation
mod core;

use std::env;
use std::io;
use std::time::Instant;

use clap::Parser;
use rlimit::{Resource, setrlimit};

const ABOUT: &str = "Nucleaze 1.5.0-alpha
Written by Jack Douglass & Evan Fields
Last modified March 1st, 2026

Nucleaze compares DNA sequences from input file to DNA sequences from reference
 file using k-mer analysis. Splits up reference file sequences into k-mers of
 specified length to build k-mer index, then compares each input read sequence
 for matching k-mers. If a read sequence has >= minhits matching k-mers, it
 will be printed as a match. Very memory-efficient and performant. Processes
 paired reads in two files or as a single interleaved file.

USAGE: nucleaze [--in <reads FASTX>] [--ref <ref FASTX>] ...

INPUT PARAMETERS
    --in <file>         Input FASTA/FASTQ file containing reads to be filtered.
                        Defaults to stdin if not specified.
    --in2 <file>        Second input file for 2nd pair of reads. 
                        Must be same length as main input file.
    --ref <file>        (-r) Reference FASTA/FASTQ file containing sequences to
                        build reference k-mer index. Program will serialize
                        reference k-mers and build to --binref path for future
                        use. Not necessary if '--binref <file>' is provided.
    --saveref <file>    (-s) Path at which to store serialized k-mer index if
                        no valid serialized k-mer index is provided.
    --binref <file>     (-b) Binary file containing serialized k-mer index,
                        increases performance. Nucleaze makes this
                        automatically based on '--ref' file if '--saveref'
                        <file> is provided.

OUTPUT PARAMETERS: use 'stdout.fa / stdout.fq to pipe to stdout'
    --outm <file>       Output file for reads that have >= minhits k-mer 
                        matches to reference k-mers. FASTA format if .fa, .fna,
                        or .fasta, FASTQ format otherwise.
    --outu <file>       Output file for reads that have < minhits k-mer matches
                        to reference k-mers. FASTA format if .fa, .fna, or
                        .fasta, FASTQ format otherwise.
    --outm2 <file>      Output file for 2nd pair of matched reads.
    --outu2 <file>      Output file for 2nd pair of unmatched reads.
    --profile <file>    Write a TSV row for every read with at least one k-mer
                        match, listing the position and value of every match.
                        Reads are scanned in full instead of stopping at
                        minhits, so this is slower. Matched and unmatched
                        outputs are unchanged.
    --seqidmap <file>   With --ref: write every reference k-mer and the number
                        of the first reference sequence that contains it
                        (12-byte records: u64 k-mer, u32 number, little-endian)
                        and <file>.names.tsv, then exit without reading reads.
    --sharedwith <file> With --sharedout <file>: write the index k-mers that
                        also occur in this FASTA (such as a host genome) as
                        little-endian u64 values, then exit without reading
                        reads.
    --subtract <file>   Remove the k-mers listed in this file (the format
                        --sharedout writes) from the index before it is used.
                        With --saveref the reduced index is saved, also when
                        it was loaded with --binref. Exact mode only.
    --pairhits          Paired input: count the k-mer matches of both reads of
                        a pair together. A pair is a match when its two reads'
                        matches add up to --minhits, so one read with 2 matches
                        and its mate with 1 pass at --minhits 3. Without this
                        flag a pair matches when either read reaches --minhits
                        alone. Single-end input is unchanged: each read is
                        judged on its own. Exact mode only.

K-MER ALPHABET
    --alphabet nt       nt, aa20, murphy10, dayhoff6 or wobble. aa20, murphy10
                        and dayhoff6 translate reference and reads in all six
                        reading frames and match amino-acid k-mers; --k then
                        counts residues (at most 12, 16 and 21) and a stop
                        codon ends a k-mer. murphy10 and dayhoff6 merge similar
                        amino acids into 10 and 6 groups. With --profile, each
                        hit also records its reading frame (0-2 forward, 3-5
                        reverse complement).
                        wobble matches nucleotide seeds that read two bases and
                        skip the third (11011...011), so changes at a codon's
                        third position do not break them. --k then counts the
                        two-base letters (at most 16): --k 12 reads 24 bases
                        over a span of 35. Both strands give the same seed;
                        --profile reports frame 0. All but nt: exact mode only.

INDEX FILTERS (exact mode only)
    --mindistinct 0     Remove index k-mers with fewer than this many different
                        letters, such as poly-A or poly-Q runs. A letter is a
                        base (nt), a two-base group (wobble) or an amino acid
                        or amino-acid group. With --saveref the reduced index
                        is saved, also when it was loaded with --binref.
    --minentropy 0      Remove index k-mers whose letter composition has less
                        Shannon entropy than this many bits.

SECOND INDEX
    --binref2 <file>    A second saved index (built earlier with --saveref).
                        A read matches when either index matches it, so a
                        nucleotide or wobble screen can run together with a
                        translated one. Needs --k2. Not with --profile or
                        --fpr. --canonical applies to both indexes.
    --k2 <int>          K-mer size of the second index.
    --alphabet2 nt      Alphabet of the second index.
    --minhits2 1        Minimum matches for the second index.
    --pairhits2         --pairhits for the second index.

MEMORY & PERFORMANCE PARAMETERS
    --k 21              (-k) K-mer size (number of bases per k-mer). Ranges
                        from 1-31, larger k-mers will have less matches.
    --minhits 1         Minimum number of k-mer matches a read sequence must
                        have to be considered a match.
    --threads auto      (-t) Number of threads to use for parallel processing.
                        Program will use all available threads by default.
    --maxmem auto       (-m) Maximum memory to use, in human readable format.
                        '--maxmem 5G' will specify 5 gigabytes, '--maxmem 200M'
                        will specify 200 megabytes. No memory limit by default.
    --interinput        (-i) Enable flag to input as interleaved paired-end
                        reads, omit flag for unpaired reads.
    --order             (-o) Enable flag to get read outputs ordered by
                        sequence ID.
    --canonical         (-c) K-mers are stored and compared in canonical form
                        (lowest of forward and reverse-complement).
    --fpr 0             False positive rate for bloom filter mode (default: 0,
                        disabled). Set > 0 to enable bloom filter mode.
    --bloomcap 5M       Estimated total k-mers in reference genome for bloom
                        filter sizing (default: 5M). Only used when
                        --fpr > 0.

Function and usage documentation at /README.md.
Contact jack.gdouglass@gmail.com for any questions or issues encountered.
";

#[derive(Parser)]
#[command(version, override_help = ABOUT)]
struct Args {
    /// Amount of bases in a k-mer
    #[arg(short, long)]
    k: Option<usize>,

    /// Min number of k-mer hits to match a read
    #[arg(long)]
    minhits: Option<u8>,

    /// Max amount of threads to use
    #[arg(short, long)]
    threads: Option<usize>,

    /// Memory cap in human-readable format
    #[arg(short, long)]
    maxmem: Option<String>,

    /// FASTA/FASTQ path for reference sequences
    #[arg(short, long)]
    r#ref: Option<String>,

    /// FASTA/FASTQ path for read sequences (defaults to stdin)
    #[arg(long)]
    r#in: Option<String>,

    /// FASTA/FASTQ path for 2nd pair of reads
    #[arg(long)]
    in2: Option<String>,

    /// Path to store serialized reference index
    #[arg(short, long)]
    saveref: Option<String>,

    /// Binary file containing serialized ref k-mers
    #[arg(short, long)]
    binref: Option<String>,

    /// Output file of matched reads
    #[arg(long)]
    outm: Option<String>,

    /// Output file of unmatched reads
    #[arg(long)]
    outu: Option<String>,

    /// Output file for second pair of matched reads
    #[arg(long)]
    outm2: Option<String>,

    /// Output file for second pair of unmatched reads
    #[arg(long)]
    outu2: Option<String>,

    /// Enabling flag signals interleaved input
    #[arg(short, long)]
    interinput: bool,

    /// Enabling flag causes ordered output
    #[arg(short, long)]
    order: bool,

    /// Enabling flag uses canonical k-mers for comparison
    #[arg(short, long)]
    canonical: bool,

    /// False positive rate for bloom filter mode (0 = lossless mode)
    #[arg(long)]
    fpr: Option<f64>,

    /// Write every k-mer hit of every read to this TSV file
    #[arg(long)]
    profile: Option<String>,

    /// Write each reference k-mer with the first reference sequence containing it, then exit
    #[arg(long)]
    seqidmap: Option<String>,

    /// K-mer alphabet: nt, aa20, murphy10 or dayhoff6
    #[arg(long)]
    alphabet: Option<String>,

    /// FASTA whose k-mers are looked up in the index; needs --sharedout
    #[arg(long)]
    sharedwith: Option<String>,

    /// Output file for --sharedwith
    #[arg(long)]
    sharedout: Option<String>,

    /// File of k-mers (as written by --sharedout) to remove from the index
    #[arg(long)]
    subtract: Option<String>,

    /// Paired input: a pair matches when both reads' k-mer hits together reach minhits
    #[arg(long)]
    pairhits: bool,

    /// Remove index k-mers with fewer different letters than this
    #[arg(long)]
    mindistinct: Option<u32>,

    /// Remove index k-mers whose letters have less entropy (bits) than this
    #[arg(long)]
    minentropy: Option<f64>,

    /// Second saved index; a read matches when either index matches it
    #[arg(long)]
    binref2: Option<String>,

    /// K-mer size of the second index
    #[arg(long)]
    k2: Option<usize>,

    /// Alphabet of the second index
    #[arg(long)]
    alphabet2: Option<String>,

    /// Min number of k-mer hits for the second index
    #[arg(long)]
    minhits2: Option<u8>,

    /// --pairhits for the second index
    #[arg(long)]
    pairhits2: bool,
}

fn main() -> io::Result<()> {
    let start_time = Instant::now();

    let args = Args::parse();

    let version = env!("CARGO_PKG_VERSION");
    let user_args: Vec<String> = env::args().skip(1).collect();
    println!("Nucleaze v{} [{}]", version, user_args.join(" "));

    if let Some(maxmem_str) = &args.maxmem {
        match parse_size(maxmem_str) {
            Ok(size_bytes) => {
                let soft_limit = size_bytes;
                let hard_limit = size_bytes;
                println!("Setting memory limit to {} bytes", size_bytes);
                if let Err(e) = setrlimit(Resource::AS, soft_limit, hard_limit) {
                    eprintln!("Failed to set memory limit: {}", e);
                    std::process::exit(1);
                }
            }
            Err(e) => {
                eprintln!("Could not parse --maxmem value: {}, exiting.", e);
                std::process::exit(1);
            }
        }
    }

    match validate_args(&args) {
        Ok(()) => {}
        Err(e) => {
            eprintln!("{}", e);
            std::process::exit(1);
        }
    }

    core::run(args, start_time)?;

    Ok(())
}

fn parse_size(input: &str) -> Result<u64, String> {
    let s = input.trim().to_uppercase();

    // Split into (number, suffix)
    let (num_str, multiplier) = match s.strip_suffix('G') {
        Some(n) => (n, 1024u64.pow(3)),
        None => match s.strip_suffix('M') {
            Some(n) => (n, 1024u64.pow(2)),
            None => match s.strip_suffix('K') {
                Some(n) => (n, 1024u64),
                None => match s.strip_suffix('B') {
                    Some(n) => (n, 1),
                    None => (s.as_str(), 1), // no unit
                },
            },
        },
    };

    num_str
        .parse::<u64>()
        .map(|n| n * multiplier)
        .map_err(|_| format!("Invalid size format: '{}'", input))
}

/// Validate command-line arguments to catch common errors early
fn validate_args(args: &Args) -> io::Result<()> {
    // Assert at least one of --ref or --binref is present
    if args.r#ref.is_none() && args.binref.is_none() {
        if args.r#in.is_none() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "Please provide required arguments: --in <reads> and either --ref <refs.fastx> or --binref <refs.bin>",
            ));
        }

        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "Please provide reference path: --ref <refs.fastx> or --binref <refs.bin>",
        ));
    }

    if args.seqidmap.is_some() && args.r#ref.is_none() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "Argument error: --seqidmap needs --ref <refs.fastx>",
        ));
    }

    if args.sharedwith.is_some() != args.sharedout.is_some() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "Argument error: --sharedwith and --sharedout must be given together",
        ));
    }

    // Validate k-mer size (must fit in 64-bit encoding: 32 bases * 2 bits = 64 bits)
    if let Some(k) = args.k {
        if k > 32 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "Argument error: k-mer size {} is too large. Maximum supported k-mer size is 32 \
                     (k-mers are encoded as 64-bit integers using 2 bits per base).",
                    k
                ),
            ));
        }
        if k == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "Argument error: k-mer size must be at least 1",
            ));
        }
    }

    // Prevent using same file for both inputs
    if let (Some(in1), Some(in2)) = (&args.r#in, &args.in2) {
        if in1 == in2 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "Argument error: both inputs (--in and --in2) cannot be the same file",
            ));
        }
    }

    // Prevent using same file for matched and unmatched outputs
    if let (Some(outm), Some(outu)) = (&args.outm, &args.outu) {
        if outm == outu {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "Argument error: matches (--outm) and non-matches (--outu) cannot have the same output path",
            ));
        }
    }

    // Prevent using same file for paired matched and unmatched outputs
    if let (Some(outm2), Some(outu2)) = (&args.outm2, &args.outu2) {
        if outm2 == outu2 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "Argument error: matches (--outm2) and non-matches (--outu2) cannot have the same output path",
            ));
        }
    }

    // if let Some(_cap) = args.bloomcap
    //     && args.fpr.is_none()
    // {
    //     return Err(io::Error::new(
    //         io::ErrorKind::InvalidInput,
    //         "Argument error: You must input a false positive rate (--fpr) if you input --bloomcap",
    //     ));
    // }

    Ok(())
}
