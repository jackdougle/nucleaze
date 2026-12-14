![Topic](https://img.shields.io/badge/bioinformatics-sequence_decontamination-blue)
![GitHub Workflow Status](https://img.shields.io/github/actions/workflow/status/jackdougle/nucleaze/rust.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-yellow.svg)](LICENSE) 
[![crates.io](https://img.shields.io/crates/v/nucleaze.svg?label=crates.io)](https://crates.io/crates/nucleaze)
[![Rust forum](https://img.shields.io/badge/Rust_forum-blog_post-orange?logo=rust)](https://users.rust-lang.org/t/introducing-nucleaze-fast-multi-threaded-k-mer-sequence-filtration/138630)

# **Nucleaze 🧬**
A high-performance Rust tool for filtering DNA/RNA reads based on a set of reference k-mers.
Inspired by [BBDuk](https://archive.jgi.doe.gov/data-and-tools/software-tools/bbtools/bb-tools-user-guide/bbduk-guide/) by Brian Bushnell. Provides performant and memory-efficient read processing with support for both paired and unpaired FASTA/FASTQ files, with multiple files or in interleaved format.  

---

## **Features and Default Behavior**

**Sequence filtration w/ k-mers**:  
- Reads are compared to reference sequences by matching k-mers.
- If a read sequence has at least x k-mers also found in reference dataset, it is a match
  - x is 1 by default, changed with `--minhits <int>`

**Approximate mode w/ Bloom filters**:
- Uses a Bloom filter to reduce memory usage, with a configurable false-positive rate
- Enable with `--fpr <rate>` (for example, `--fpr 0.01`); exact mode is the default

**Input/output modes**:
- Reads from stdin by default (or use `--in -` explicitly)
- Use `--outm`/`--outu`/`--outm2`/`--outu2` `stdout.fa`/`stdout.fq` to pipe results to stdout

**Paired reads support**:  
- Paired inputs and outputs can be specified by adding more input/output files
- Interleaved inputs or outputs, signify interleaved input with `--interinput`
- Automatic detection of input/output mode

**Multithreading**:  
- Adjustable thread count via `--threads` argument  
- Defaults to all available CPU cores

**Memory limit**:  
- Specify maximum memory usage with `--maxmem <String>` (e.g., `5G` for 5 gigabytes, `500M` for 500 megabytes)  

**De/serializing references**:  
- Builds a serialized reference k-mer index using Bincode if `--binref <file>` is provided from references provided with `--ref <file>`
- Uses saved index on subsequent runs if `--binref <file>` is included

**K-mer alphabets** (exact mode only):
- `--alphabet nt` (default) matches nucleotide k-mers
- `--alphabet aa20`, `murphy10` or `dayhoff6` translates reference and reads in all six reading frames and matches amino-acid k-mers, so reads still match after changes that keep the protein the same. `murphy10` and `dayhoff6` merge similar amino acids into 10 and 6 groups
- `--alphabet wobble` matches nucleotide seeds that read two bases and skip the third (`11011...011`), so changes at a codon's third position do not break them

**Index filters** (exact mode only):
- `--subtract <file>` removes listed k-mers, such as those shared with a host genome
- `--mindistinct <int>` and `--minentropy <bits>` remove repetitive k-mers such as poly-A or poly-Q runs

**Two indexes in one run**:
- `--binref2 <file>` adds a second saved index with its own k, alphabet and hit rule
- A read matches when either index matches it. See [Screening with two indexes](#screening-with-two-indexes)

**Paired hit counting and hit profiles**:
- `--pairhits` adds up the hits of both reads of a pair before comparing with `--minhits`
- `--profile <file>` writes every k-mer hit of every read to a TSV file

---

## **Installation**

### **1. Install Rust**
If using UNIX, run this command and follow the ensuing instructions:

```bash
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh
```

If using Windows, download the correct installer from [Rustup](https://rustup.rs/#).

### **2. Download the release executable**

```bash
brew install nucleaze
```

### **3. Run program with necessary arguments**
Nucleaze requires at least one of `--ref` or `--binref` to be provided. Input defaults to stdin if `--in` is not specified.

See more parameter documentation at **[./src/main.rs](/src/main.rs)**

---

## **Example Usage**
```bash
./nucleaze --in reads.fq --ref refs.fa --outm matched.fq --outu unmatched.fq --k 21
```

This command:
1. Builds 21-mer index from `refs.fa` sequences
2. Reads input reads from `reads.fq` into chunks of size 10,000
3. Processes each read into 21-mers and checks against reference index
4. Outputs matched reads to `matched.fq` and unmatched reads to `unmatched.fq`

---

## **Screening with two indexes**

Different kinds of k-mer catch different reads. Wobble seeds do well on reads that differ from the reference anywhere, and translated k-mers do well on protein-coding reads that have drifted further. Running both and keeping a read that either one matches catches more than either alone.

Nucleaze supports **two** indexes per run: the main one (`--ref` or `--binref`) and a second one (`--binref2`). To combine more than two, run nucleaze again on the unmatched reads (`--outu`) with the next index.

The second index must be a saved index, so build each index first:

```bash
# Build and save each index (any small reads file will do for --in)
nucleaze --in reads.fq --ref refs.fa --k 12 --alphabet wobble   --mindistinct 6 --saveref wobble.bin
nucleaze --in reads.fq --ref refs.fa --k 13 --alphabet murphy10 --minentropy 2  --saveref murphy.bin

# Screen paired reads with both
nucleaze --in R1.fq --in2 R2.fq --outm matched.fq --outu unmatched.fq \
  --binref wobble.bin --k 12 --alphabet wobble \
  --binref2 murphy.bin --k2 13 --alphabet2 murphy10 --minhits2 3 --pairhits2
```

Here a pair is a match if either read has one wobble-seed hit, or if the two reads have three Murphy-10 hits between them.

Each index keeps its own settings: `--k`, `--alphabet`, `--minhits` and `--pairhits` apply to the main index, and `--k2`, `--alphabet2`, `--minhits2` and `--pairhits2` to the second. The index filters (`--subtract`, `--mindistinct`, `--minentropy`) apply to the main index only, so filter the second index when you build it. `--canonical` applies to both. `--binref2` cannot be used with `--fpr` or `--profile`.

To remove k-mers shared with a host genome from an index:

```bash
nucleaze --binref wobble.bin --k 12 --alphabet wobble --sharedwith host.fa --sharedout shared.bin
nucleaze --in reads.fq --binref wobble.bin --k 12 --alphabet wobble --subtract shared.bin --saveref wobble-nohost.bin
```

---

## **Options for alphabets, filters and profiling**

All of these need exact mode (`--fpr` unset or 0), except `--profile`.

| Option | What it does |
|---|---|
| `--alphabet <name>` | `nt` (default), `aa20`, `murphy10`, `dayhoff6` or `wobble`. For the amino-acid alphabets `--k` counts residues (at most 12, 16 and 21) and a stop codon ends a k-mer. For `wobble`, `--k` counts two-base letters (at most 16): `--k 12` reads 24 bases over a span of 35, and both strands give the same seed. |
| `--mindistinct <int>` | Remove index k-mers with fewer than this many different letters. A letter is a base (`nt`), a two-base group (`wobble`), or an amino acid or amino-acid group. |
| `--minentropy <bits>` | Remove index k-mers whose letter composition has less Shannon entropy than this. |
| `--subtract <file>` | Remove the k-mers listed in this file (the format `--sharedout` writes) from the index. |
| `--sharedwith <fasta>` `--sharedout <file>` | Write the index k-mers that also occur in another FASTA, such as a host genome, then exit. |
| `--binref2 <file>` | Second saved index. A read matches when either index matches it. Needs `--k2`. |
| `--k2 <int>` | K-mer size of the second index. |
| `--alphabet2 <name>` | Alphabet of the second index (default `nt`). |
| `--minhits2 <int>` | Minimum hits for the second index (default 1). |
| `--pairhits2` | `--pairhits` for the second index. |
| `--pairhits` | Paired input: a pair matches when its two reads' hits add up to `--minhits`, instead of either read reaching it alone. |
| `--profile <file>` | Write a TSV row for every read with at least one hit, listing the position and value of every hit. Reads are scanned in full, so this is slower. With an amino-acid alphabet each hit also records its reading frame. |
| `--seqidmap <file>` | With `--ref`: write every reference k-mer with the number of the first reference sequence that contains it, plus `<file>.names.tsv`, then exit. |

With `--saveref`, an index changed by `--subtract`, `--mindistinct` or `--minentropy` is saved in its reduced form, also when it was loaded with `--binref`.

---

## **License**

This project is licensed under the MIT License, see [LICENSE](LICENSE) for details. There is lots of room for improvement here so new additions or suggestions are welcome!

---

## **Crates Used**

- [Needletail](https://github.com/onecodex/needletail) — FASTA/FASTQ file parsing and bitkmer operations
- [Bincode](https://sr.ht/~stygianentity/bincode/) — K-mer hashset serialization/deserialization
- [Rayon](https://github.com/rayon-rs/rayon) — Multithreading
- [Clap](https://github.com/clap-rs/clap) — CLI
- [Num-Cpus](https://github.com/seanmonstar/num_cpus) — detection of available threads
- [Sysinfo](https://github.com/GuillaumeGomez/sysinfo) — system memory information
- [Crossbeam](https://github.com/crossbeam-rs/crossbeam) — asynchronous channels

---

#### Please email jgddouglass@gmail.com with any questions or feature requests.
