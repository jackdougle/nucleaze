//! Operations for extracting and measuring k-mers from FASTX records
use needletail::bitkmer::canonical;
use rayon::prelude::*;
use rustc_hash::FxHashSet;
use std::fs::File;
use std::io::{BufReader, BufWriter, Read as IoRead, Write as IoWrite};
use std::sync::atomic::{AtomicU64, Ordering as AtomicOrdering};

pub trait KmerStore: Send + Sync {
    fn new(size: usize, fpr: f64) -> Self;
    fn map(&self, kmer: &u64) -> usize;
    fn stage(&self, kmer: u64, subindex: &mut Vec<Vec<u64>>);
    fn insert(&mut self, kmer: &u64);
    fn contains(&self, kmer: &u64) -> bool;
    fn count(&self) -> usize;
    fn clear(&mut self);
    fn from_serialized(&mut self, data: Vec<Vec<u64>>);
    fn absorb_shards(&mut self, shards: Vec<FxHashSet<u64>>);
}

pub struct HashShards {
    index: Vec<FxHashSet<u64>>,
    mask: usize,
}

impl KmerStore for HashShards {
    fn new(_: usize, _: f64) -> Self {
        let num_idx = 1024;
        HashShards {
            index: vec![FxHashSet::default(); num_idx],
            mask: num_idx - 1,
        }
    }

    /// Insert k-mer into respective shard.
    #[inline(always)]
    fn insert(&mut self, kmer: &u64) {
        let idx = self.map(kmer);
        self.index[idx].insert(*kmer);
    }

    /// Hash k-mer and return shard index.
    #[inline(always)]
    fn map(&self, kmer: &u64) -> usize {
        let hashed = kmer ^ (kmer >> 12);
        hashed as usize & self.mask
    }

    /// Add a k-mer to a temporary & external subindex.
    #[inline(always)]
    fn stage(&self, kmer: u64, subindex: &mut Vec<Vec<u64>>) {
        let idx = self.map(&kmer);
        subindex[idx].push(kmer);
    }

    /// Check shard for presence for k-mer.
    #[inline(always)]
    fn contains(&self, kmer: &u64) -> bool {
        let idx = self.map(kmer);
        unsafe { self.index.get_unchecked(idx).contains(kmer) }
    }

    /// Return number of k-mers.
    fn count(&self) -> usize {
        self.index.iter().map(|i| i.len()).sum()
    }

    /// Remove k-mers from index.
    fn clear(&mut self) {
        self.index = vec![FxHashSet::default(); self.mask + 1];
    }

    /// Absorb pre-sharded sets directly into the index.
    fn absorb_shards(&mut self, shards: Vec<FxHashSet<u64>>) {
        self.index = shards;
    }

    /// Add serialized k-mers to reference index.
    fn from_serialized(&mut self, data: Vec<Vec<u64>>) {
        self.index
            .par_iter_mut()
            .zip(data.into_par_iter())
            .for_each(|(set, vec)| {
                // Reserve space to avoid reallocations
                set.reserve(vec.len());
                for kmer in vec {
                    set.insert(kmer);
                }
            });
    }
}

impl HashShards {
    /// Remove a k-mer; returns whether it was present.
    pub fn remove(&mut self, kmer: &u64) -> bool {
        let idx = self.map(kmer);
        self.index[idx].remove(kmer)
    }

    /// Keep only the k-mers for which `keep` returns true; returns how many were removed.
    pub fn retain<F: Fn(&u64) -> bool + Sync>(&mut self, keep: F) -> usize {
        self.index
            .par_iter_mut()
            .map(|set| {
                let before = set.len();
                set.retain(|kmer| keep(kmer));
                before - set.len()
            })
            .sum()
    }

    /// Tranpose reference index to a serializable format.
    pub fn serialize(&self) -> Vec<Vec<u64>> {
        self.index
            .iter()
            .map(|set| set.iter().cloned().collect())
            .collect()
    }
}

/// Compute optimal blocked bloom filter parameters for `n` items at target `fpr`.
/// Returns (num_blocks, n_hashes). Each block is 512 bits (1 cache line).
pub fn bloom_params(n: usize, fpr: f64) -> (usize, u8) {
    let n = n.max(64) as f64;
    let m_standard = (-(n * fpr.ln()) / (2.0f64.ln().powi(2))).ceil() as u64;
    // 2x correction for cache-line blocked bloom filter: all probes for one item
    // target the same 512-bit block, so block occupancy follows a Poisson distribution.
    // By Jensen's inequality the average FPR exceeds the FPR at mean occupancy;
    // doubling the bit count compensates (Putze, Sanders, Singler 2007).
    let m_corrected = m_standard * 2;
    let k_h = ((m_corrected as f64 / n) * 2.0f64.ln()).round() as u8;
    let k_h = k_h.max(1).min(8);
    let num_blocks_raw = ((m_corrected + 511) / 512).max(1);
    let num_blocks = num_blocks_raw.next_power_of_two() as usize;
    (num_blocks, k_h)
}

/// Compute per-k-mer FPR from per-read FPR, assuming ~150bp reads.
pub fn per_kmer_fpr(read_fpr: f64, k: usize) -> f64 {
    let queries_per_read = 150usize.saturating_sub(k).max(1) + 1;
    1.0 - (1.0 - read_fpr).powf(1.0 / queries_per_read as f64)
}

/// Two independent hash values for bloom filter probing.
/// Uses multiply + add + xor-shift to ensure full-width entropy
/// (needed for bit-extraction probing where every 9-bit window matters).
#[inline(always)]
fn bloom_hash(item: u64) -> (u64, u64) {
    let mut h1 = item
        .wrapping_mul(0x9E3779B97F4A7C15)
        .wrapping_add(0x9E3779B97F4A7C15);
    h1 ^= h1 >> 17;
    let mut h2 = item
        .wrapping_mul(0xBF58476D1CE4E5B9)
        .wrapping_add(0xBF58476D1CE4E5B9);
    h2 ^= h2 >> 17;
    (h1, h2)
}

/// Issue a prefetch for the given address into L1 cache.
#[inline(always)]
fn prefetch_read(ptr: *const u8) {
    #[cfg(target_arch = "aarch64")]
    unsafe {
        std::arch::asm!("prfm pldl1keep, [{ptr}]", ptr = in(reg) ptr);
    }
    #[cfg(target_arch = "x86_64")]
    unsafe {
        std::arch::x86_64::_mm_prefetch::<{ std::arch::x86_64::_MM_HINT_T0 }>(ptr as *const i8);
    }
}

/// Cache-line blocked bloom filter.
///
/// Each block is 512 bits (8 × u64 = 1 cache line). Queries touch exactly
/// one block, so each lookup is a single cache-line fetch from DRAM.
pub struct MiniBloom {
    data: Vec<AtomicU64>,
    num_blocks_mask: u64,
    pub num_hashes: u32,
    pub num_bits: u64,
    count: usize,
}

unsafe impl Send for MiniBloom {}
unsafe impl Sync for MiniBloom {}

impl MiniBloom {
    /// Extract a 9-bit probe position from pre-mixed hash values.
    /// Probes 0–6 use non-overlapping 9-bit windows of h2 (63 bits).
    /// Probes 7+ use upper bits of h1 (above block-selection bits).
    #[inline(always)]
    fn extract_probe(h2: u64, h1_upper: u64, i: u32) -> u64 {
        if i < 7 {
            (h2 >> (i * 9)) & 511
        } else {
            (h1_upper >> ((i - 7) * 9)) & 511
        }
    }

    /// Number of 512-bit blocks in this filter.
    #[inline(always)]
    pub fn num_blocks(&self) -> usize {
        (self.num_blocks_mask + 1) as usize
    }

    /// Compute hash, issue prefetch for the target block, return prehashed state.
    #[inline(always)]
    pub fn hash_and_prefetch(&self, item: u64) -> (usize, u64, u64) {
        let (h1, h2) = bloom_hash(item);
        let block_start = ((h1 & self.num_blocks_mask) as usize) << 3;
        let h1_upper = h1 >> (self.num_blocks_mask + 1).trailing_zeros();
        let ptr = unsafe { self.data.as_ptr().add(block_start) };
        prefetch_read(ptr as *const u8);
        (block_start, h2, h1_upper)
    }

    /// Insert with compile-time-known hash count for full loop unrolling.
    #[inline(always)]
    fn insert_prehashed_unrolled<const HASHES: u32>(
        &self,
        block_start: usize,
        h2: u64,
        h1_upper: u64,
    ) {
        for i in 0..HASHES {
            let bit_pos = Self::extract_probe(h2, h1_upper, i);
            let word_idx = (bit_pos >> 6) as usize;
            let bit_mask = 1u64 << (bit_pos & 63);
            unsafe { self.data.get_unchecked(block_start + word_idx) }
                .fetch_or(bit_mask, AtomicOrdering::Relaxed);
        }
    }

    /// Query with compile-time-known hash count for full loop unrolling.
    #[inline(always)]
    fn contains_prehashed_unrolled<const HASHES: u32>(
        &self,
        block_start: usize,
        h2: u64,
        h1_upper: u64,
    ) -> bool {
        for i in 0..HASHES {
            let bit_pos = Self::extract_probe(h2, h1_upper, i);
            let word_idx = (bit_pos >> 6) as usize;
            let bit_mask = 1u64 << (bit_pos & 63);
            if unsafe {
                self.data
                    .get_unchecked(block_start + word_idx)
                    .load(AtomicOrdering::Relaxed)
            } & bit_mask
                == 0
            {
                return false;
            }
        }
        true
    }

    /// Insert using pre-computed hash values (block already prefetched).
    /// Dispatches to a const-generic monomorphized version so LLVM can fully
    /// unroll the probe loop and resolve all shift amounts at compile time.
    #[inline(always)]
    pub fn insert_prehashed(&self, block_start: usize, h2: u64, h1_upper: u64) {
        match self.num_hashes {
            1 => self.insert_prehashed_unrolled::<1>(block_start, h2, h1_upper),
            2 => self.insert_prehashed_unrolled::<2>(block_start, h2, h1_upper),
            3 => self.insert_prehashed_unrolled::<3>(block_start, h2, h1_upper),
            4 => self.insert_prehashed_unrolled::<4>(block_start, h2, h1_upper),
            5 => self.insert_prehashed_unrolled::<5>(block_start, h2, h1_upper),
            6 => self.insert_prehashed_unrolled::<6>(block_start, h2, h1_upper),
            7 => self.insert_prehashed_unrolled::<7>(block_start, h2, h1_upper),
            _ => self.insert_prehashed_unrolled::<8>(block_start, h2, h1_upper),
        }
    }

    /// Query using pre-computed hash values (block already prefetched).
    /// Dispatches to a const-generic monomorphized version so LLVM can fully
    /// unroll the probe loop and resolve all shift amounts at compile time.
    #[inline(always)]
    pub fn contains_prehashed(&self, block_start: usize, h2: u64, h1_upper: u64) -> bool {
        match self.num_hashes {
            1 => self.contains_prehashed_unrolled::<1>(block_start, h2, h1_upper),
            2 => self.contains_prehashed_unrolled::<2>(block_start, h2, h1_upper),
            3 => self.contains_prehashed_unrolled::<3>(block_start, h2, h1_upper),
            4 => self.contains_prehashed_unrolled::<4>(block_start, h2, h1_upper),
            5 => self.contains_prehashed_unrolled::<5>(block_start, h2, h1_upper),
            6 => self.contains_prehashed_unrolled::<6>(block_start, h2, h1_upper),
            7 => self.contains_prehashed_unrolled::<7>(block_start, h2, h1_upper),
            _ => self.contains_prehashed_unrolled::<8>(block_start, h2, h1_upper),
        }
    }

    /// Compute per-block fill statistics: (avg_fill, min_fill, max_fill).
    pub fn fill_stats(&self) -> (f64, f64, f64) {
        let num_blocks = self.num_blocks();
        let mut total_bits_set = 0u64;
        let mut min_block = 512u32;
        let mut max_block = 0u32;
        for b in 0..num_blocks {
            let base = b * 8;
            let mut block_bits = 0u32;
            for w in 0..8 {
                block_bits += self.data[base + w]
                    .load(AtomicOrdering::Relaxed)
                    .count_ones();
            }
            total_bits_set += block_bits as u64;
            min_block = min_block.min(block_bits);
            max_block = max_block.max(block_bits);
        }
        let avg = total_bits_set as f64 / (num_blocks as f64 * 512.0);
        let min_f = min_block as f64 / 512.0;
        let max_f = max_block as f64 / 512.0;
        (avg, min_f, max_f)
    }

    /// Persist bloom filter to disk in nucleaze binary format.
    pub fn save(&self, path: &str, k: u64, kmer_count: u64) -> std::io::Result<()> {
        let mut w = BufWriter::new(File::create(path)?);
        w.write_all(b"NBLM")?;
        w.write_all(&2u32.to_le_bytes())?; // version 2 = blocked
        w.write_all(&(self.num_blocks() as u64).to_le_bytes())?;
        w.write_all(&self.num_hashes.to_le_bytes())?;
        w.write_all(&k.to_le_bytes())?;
        w.write_all(&kmer_count.to_le_bytes())?;
        for word in &self.data {
            w.write_all(&word.load(AtomicOrdering::Relaxed).to_le_bytes())?;
        }
        w.flush()
    }

    /// Load bloom filter from nucleaze binary format.
    pub fn load(path: &str) -> std::io::Result<(Self, u64, u64)> {
        let mut r = BufReader::new(File::open(path)?);
        let mut magic = [0u8; 4];
        r.read_exact(&mut magic)?;
        if &magic != b"NBLM" {
            return Err(std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                "not a nucleaze bloom file",
            ));
        }
        let mut buf4 = [0u8; 4];
        let mut buf8 = [0u8; 8];
        r.read_exact(&mut buf4)?; // version
        r.read_exact(&mut buf8)?;
        let num_blocks = u64::from_le_bytes(buf8) as usize;
        r.read_exact(&mut buf4)?;
        let num_hashes = u32::from_le_bytes(buf4);
        r.read_exact(&mut buf8)?;
        let k = u64::from_le_bytes(buf8);
        r.read_exact(&mut buf8)?;
        let kmer_count = u64::from_le_bytes(buf8);

        let total_words = num_blocks * 8;
        let mut data = Vec::with_capacity(total_words);
        for _ in 0..total_words {
            r.read_exact(&mut buf8)?;
            data.push(AtomicU64::new(u64::from_le_bytes(buf8)));
        }

        Ok((
            MiniBloom {
                data,
                num_blocks_mask: num_blocks as u64 - 1,
                num_hashes,
                num_bits: (num_blocks * 512) as u64,
                count: kmer_count as usize,
            },
            k,
            kmer_count,
        ))
    }
}

impl KmerStore for MiniBloom {
    fn new(size: usize, fpr: f64) -> Self {
        let (num_blocks, num_hashes) = bloom_params(size, fpr);
        let total_words = num_blocks * 8;
        let num_bits = (num_blocks * 512) as u64;

        println!(
            "Bloom filter: {} bits ({:.1} MB), {} hash functions, {} blocks",
            num_bits,
            total_words as f64 * 8.0 / 1_000_000.0,
            num_hashes,
            num_blocks,
        );

        MiniBloom {
            data: {
                let raw: Vec<u64> = vec![0u64; total_words];
                // SAFETY: AtomicU64 has the same size, alignment, and bit validity as u64.
                // Zero bits is a valid AtomicU64 representing the value 0.
                unsafe { std::mem::transmute::<Vec<u64>, Vec<AtomicU64>>(raw) }
            },
            num_blocks_mask: num_blocks as u64 - 1,
            num_hashes: num_hashes as u32,
            num_bits,
            count: 0,
        }
    }

    /// Shard index for subindex buffering (not used for bloom bit positions).
    fn map(&self, kmer: &u64) -> usize {
        let hashed = kmer ^ (kmer >> 12);
        hashed as usize & 1023
    }

    /// Insert k-mer by setting bits in a single cache-line block.
    fn insert(&mut self, kmer: &u64) {
        let (h1, h2) = bloom_hash(*kmer);
        let block_start = ((h1 & self.num_blocks_mask) as usize) << 3;
        let h1_upper = h1 >> (self.num_blocks_mask + 1).trailing_zeros();
        for i in 0..self.num_hashes {
            let bit_pos = Self::extract_probe(h2, h1_upper, i);
            let word_idx = (bit_pos >> 6) as usize;
            let bit_mask = 1u64 << (bit_pos & 63);
            self.data[block_start + word_idx].fetch_or(bit_mask, AtomicOrdering::Relaxed);
        }
        self.count += 1;
    }

    /// Buffer k-mer into subindex for later batch insertion.
    fn stage(&self, kmer: u64, subindex: &mut Vec<Vec<u64>>) {
        let idx = self.map(&kmer);
        subindex[idx].push(kmer);
    }

    /// Query bloom filter: all probes hit the same cache-line block.
    /// Early-exits on first missing bit.
    fn contains(&self, kmer: &u64) -> bool {
        let (h1, h2) = bloom_hash(*kmer);
        let block_start = ((h1 & self.num_blocks_mask) as usize) << 3;
        let h1_upper = h1 >> (self.num_blocks_mask + 1).trailing_zeros();
        for i in 0..self.num_hashes {
            let bit_pos = Self::extract_probe(h2, h1_upper, i);
            let word_idx = (bit_pos >> 6) as usize;
            let bit_mask = 1u64 << (bit_pos & 63);
            if unsafe {
                self.data
                    .get_unchecked(block_start + word_idx)
                    .load(AtomicOrdering::Relaxed)
            } & bit_mask
                == 0
            {
                return false;
            }
        }
        true
    }

    /// Clear Bloom filter.
    fn clear(&mut self) {
        for word in &self.data {
            word.store(0, AtomicOrdering::Relaxed);
        }
        self.count = 0;
    }

    /// Return k-mer counter.
    fn count(&self) -> usize {
        self.count
    }

    /// Add serialized k-mers to Bloom filter (parallel).
    fn from_serialized(&mut self, data: Vec<Vec<u64>>) {
        let num_blocks_mask = self.num_blocks_mask;
        let num_hashes = self.num_hashes;
        let bloom_data = &self.data;

        let total: usize = data
            .par_iter()
            .map(|shard| {
                for kmer in shard {
                    let (h1, h2) = bloom_hash(*kmer);
                    let block_start = ((h1 & num_blocks_mask) as usize) << 3;
                    let h1_upper = h1 >> (num_blocks_mask + 1).trailing_zeros();
                    for i in 0..num_hashes {
                        let bit_pos = MiniBloom::extract_probe(h2, h1_upper, i);
                        let word_idx = (bit_pos >> 6) as usize;
                        let bit_mask = 1u64 << (bit_pos & 63);
                        unsafe { bloom_data.get_unchecked(block_start + word_idx) }
                            .fetch_or(bit_mask, AtomicOrdering::Relaxed);
                    }
                }
                shard.len()
            })
            .sum();
        self.count += total;
    }

    /// Insert all buffered k-mers from the sharded accumulator into the Bloom filter (parallel).
    fn absorb_shards(&mut self, shards: Vec<FxHashSet<u64>>) {
        let num_blocks_mask = self.num_blocks_mask;
        let num_hashes = self.num_hashes;
        let bloom_data = &self.data;

        let total: usize = shards
            .par_iter()
            .map(|set| {
                for &kmer in set {
                    let (h1, h2) = bloom_hash(kmer);
                    let block_start = ((h1 & num_blocks_mask) as usize) << 3;
                    let h1_upper = h1 >> (num_blocks_mask + 1).trailing_zeros();
                    for i in 0..num_hashes {
                        let bit_pos = MiniBloom::extract_probe(h2, h1_upper, i);
                        let word_idx = (bit_pos >> 6) as usize;
                        let bit_mask = 1u64 << (bit_pos & 63);
                        unsafe { bloom_data.get_unchecked(block_start + word_idx) }
                            .fetch_or(bit_mask, AtomicOrdering::Relaxed);
                    }
                }
                set.len()
            })
            .sum();
        self.count += total;
    }
}

/// The alphabet k-mers are made of: nucleotides, or amino acids from translating the
/// sequence in all six reading frames, optionally merged into groups of similar residues.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Alphabet {
    Nt,
    /// The 20 amino acids.
    Aa20,
    /// Murphy et al. 10 groups: LVIM, C, A, G, ST, P, FYW, EDNQ, KR, H.
    Murphy10,
    /// Dayhoff 6 groups: AGPST, C, DENQ, FWY, HKR, ILMV.
    Dayhoff6,
    /// Nucleotide seeds that skip every third base (pattern 11011...011), so a change at
    /// a codon's third position leaves the seeds of that phase intact. A letter is a pair
    /// of adjacent bases; `k` counts letters, so a seed reads 2k bases and spans 3k - 1.
    /// Both strands of a window give the same seed.
    Wobble,
}

/// How varied the letters of a packed k-mer are: the number of different letters, and
/// the Shannon entropy of the letter composition in bits. `bits` is the width of one
/// letter (`Alphabet::bits`).
pub fn letter_complexity(kmer: u64, k: usize, bits: u32) -> (u32, f64) {
    let mut counts = [0u8; 32];
    let mask = (1u64 << bits) - 1;
    for j in 0..k {
        counts[((kmer >> (bits as usize * j)) & mask) as usize] += 1;
    }
    let mut distinct = 0u32;
    let mut entropy = 0.0f64;
    for &count in counts.iter().filter(|&&c| c > 0) {
        distinct += 1;
        let share = count as f64 / k as f64;
        entropy -= share * share.log2();
    }
    (distinct, entropy)
}

/// Minimum letter variety an index k-mer must have (`--mindistinct`, `--minentropy`).
/// Repetitive k-mers such as poly-Q or microsatellite seeds match unrelated genomes by
/// chance far more often than they identify a reference.
#[derive(Clone, Copy, Debug, Default)]
pub struct ComplexityFilter {
    pub min_distinct: u32,
    pub min_entropy: f64,
}

impl ComplexityFilter {
    pub fn is_active(&self) -> bool {
        self.min_distinct > 0 || self.min_entropy > 0.0
    }

    pub fn keeps(&self, kmer: u64, k: usize, bits: u32) -> bool {
        let (distinct, entropy) = letter_complexity(kmer, k, bits);
        distinct >= self.min_distinct && entropy >= self.min_entropy
    }
}

impl Alphabet {
    pub fn parse(name: &str) -> Option<Self> {
        match name.to_ascii_lowercase().as_str() {
            "nt" => Some(Alphabet::Nt),
            "aa20" => Some(Alphabet::Aa20),
            "murphy10" => Some(Alphabet::Murphy10),
            "dayhoff6" => Some(Alphabet::Dayhoff6),
            "wobble" => Some(Alphabet::Wobble),
            _ => None,
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Alphabet::Nt => "nt",
            Alphabet::Aa20 => "aa20",
            Alphabet::Murphy10 => "murphy10",
            Alphabet::Dayhoff6 => "dayhoff6",
            Alphabet::Wobble => "wobble",
        }
    }

    /// Bits used per letter of a packed k-mer.
    pub fn bits(self) -> u32 {
        match self {
            Alphabet::Nt => 2,
            Alphabet::Aa20 => 5,
            Alphabet::Murphy10 => 4,
            Alphabet::Dayhoff6 => 3,
            Alphabet::Wobble => 4,
        }
    }

    /// Longest k-mer that fits in 64 bits.
    pub fn max_k(self) -> usize {
        (64 / self.bits()) as usize
    }

    /// Residues that share a letter; the position of a group is its code.
    fn groups(self) -> &'static [&'static str] {
        match self {
            Alphabet::Nt | Alphabet::Wobble => &[],
            Alphabet::Aa20 => &[
                "A", "C", "D", "E", "F", "G", "H", "I", "K", "L", "M", "N", "P", "Q", "R", "S",
                "T", "V", "W", "Y",
            ],
            Alphabet::Murphy10 => &["LVIM", "C", "A", "G", "ST", "P", "FYW", "EDNQ", "KR", "H"],
            Alphabet::Dayhoff6 => &["AGPST", "C", "DENQ", "FWY", "HKR", "ILMV"],
        }
    }

    /// Value stored in a saved index to mark its k and alphabet. It cannot be a real k-mer.
    pub fn sentinel(self, k: usize) -> u64 {
        let tag = match self {
            Alphabet::Nt => 0u64,
            Alphabet::Aa20 => 1,
            Alphabet::Murphy10 => 2,
            Alphabet::Dayhoff6 => 3,
            Alphabet::Wobble => 4,
        };
        u64::MAX ^ k as u64 ^ (tag << 8)
    }
}

/// Six-frame translation of a nucleotide sequence into packed amino-acid k-mers.
pub struct Translator {
    pub alphabet: Alphabet,
    k: usize,
    bits: u32,
    cap: u64,
    top_shift: u32,
    /// Letter code for each codon (bases packed A=0, C=1, G=2, T=3, first base highest);
    /// `STOP` for stop codons.
    table: [u8; 64],
}

const STOP: u8 = 0xFF;

impl Translator {
    pub fn new(alphabet: Alphabet, k: usize) -> Self {
        assert!(
            alphabet != Alphabet::Nt,
            "nucleotide k-mers are not translated"
        );
        assert!(
            k >= 1 && k <= alphabet.max_k(),
            "k out of range for alphabet"
        );
        // The standard genetic code with bases in the order T, C, A, G.
        const STANDARD: &[u8; 64] =
            b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
        const TCAG: [usize; 4] = [2, 1, 3, 0]; // position of A, C, G, T in "TCAG"
        let mut code = [STOP; 256];
        for (group, residues) in alphabet.groups().iter().enumerate() {
            for residue in residues.bytes() {
                code[residue as usize] = group as u8;
            }
        }
        let mut table = [STOP; 64];
        for (codon, entry) in table.iter_mut().enumerate() {
            let idx = TCAG[codon >> 4] * 16 + TCAG[(codon >> 2) & 3] * 4 + TCAG[codon & 3];
            *entry = code[STANDARD[idx] as usize];
        }
        let bits = alphabet.bits();
        Translator {
            alphabet,
            k,
            bits,
            cap: if bits as usize * k >= 64 {
                u64::MAX
            } else {
                (1u64 << (bits as usize * k)) - 1
            },
            top_shift: bits * (k as u32 - 1),
            table,
        }
    }

    /// Number of bases spanned by one k-mer.
    pub fn window_bases(&self) -> usize {
        3 * self.k
    }

    /// Call `f(start, frame, kmer)` for every k-mer of every reading frame, where `start`
    /// is the first base of the window in `seq`. Frames 0-2 read `seq` forwards and
    /// frames 3-5 read its reverse complement; `start % 3` is the frame's offset. Both
    /// strands pack a peptide the same way, first residue in the highest bits, so a
    /// peptide has one value whichever strand it is read from. A stop codon ends the
    /// k-mers of its frame and a base outside ACGT ends those of every frame.
    /// `f` returns false to stop early.
    #[inline(always)]
    pub fn for_each_kmer<F: FnMut(u32, u8, u64) -> bool>(&self, seq: &[u8], mut f: F) {
        if self.alphabet == Alphabet::Wobble {
            // Seeds of k two-base letters with one skipped base between letters. The
            // pattern reads the same backwards, so the smaller of a window's seed and
            // its reverse complement's seed is one value for both strands.
            let span = 3 * self.k - 1;
            let mut fwd = [0u64; 3];
            let mut rev = [0u64; 3];
            let mut valid = 0usize;
            let mut prev = 0u64;
            for (i, &base) in seq.iter().enumerate() {
                let Some(bits) = encode(base) else {
                    valid = 0;
                    continue;
                };
                valid += 1;
                if valid >= 2 {
                    let r = i % 3;
                    fwd[r] = ((fwd[r] << 4) | (prev << 2) | bits) & self.cap;
                    rev[r] = (rev[r] >> 4) | ((((bits ^ 3) << 2) | (prev ^ 3)) << self.top_shift);
                    if valid >= span
                        && !f((i + 1 - span) as u32, 0, std::cmp::min(fwd[r], rev[r]))
                    {
                        return;
                    }
                }
                prev = bits;
            }
            return;
        }
        let need = self.k as u32;
        let span = 3 * self.k;
        let mut codon = 0usize;
        let mut rc_codon = 0usize;
        let mut valid = 0usize;
        let mut fwd = [0u64; 3];
        let mut rev = [0u64; 3];
        let mut fwd_len = [0u32; 3];
        let mut rev_len = [0u32; 3];

        for (i, &base) in seq.iter().enumerate() {
            let Some(bits) = encode(base) else {
                valid = 0;
                fwd_len = [0; 3];
                rev_len = [0; 3];
                continue;
            };
            let bits = bits as usize;
            codon = ((codon << 2) | bits) & 0x3F;
            rc_codon = (rc_codon >> 2) | ((bits ^ 0b11) << 4);
            valid += 1;
            if valid < 3 {
                continue;
            }
            // The codon ending here starts at i - 2, which has the same offset as i + 1.
            let frame = (i + 1) % 3;
            let start = (i + 1).wrapping_sub(span) as u32;

            let letter = self.table[codon];
            if letter == STOP {
                fwd_len[frame] = 0;
            } else {
                fwd[frame] = ((fwd[frame] << self.bits) | letter as u64) & self.cap;
                fwd_len[frame] += 1;
                if fwd_len[frame] >= need && !f(start, frame as u8, fwd[frame]) {
                    return;
                }
            }

            // On the other strand the peptide runs right to left, so each new codon is
            // one residue earlier and enters at the top.
            let letter = self.table[rc_codon];
            if letter == STOP {
                rev_len[frame] = 0;
            } else {
                rev[frame] = (rev[frame] >> self.bits) | ((letter as u64) << self.top_shift);
                rev_len[frame] += 1;
                if rev_len[frame] >= need && !f(start, 3 + frame as u8, rev[frame]) {
                    return;
                }
            }
        }
    }
}

/// K-mer encoding, storage, and sequence processing operations
pub struct KmerProcessor<S: KmerStore> {
    pub k: usize,
    pub k_cap: u64,
    pub threshold: u8,
    pub use_canonical: bool,
    pub ref_kmers: S,
    /// Set for amino-acid alphabets: k-mers then come from six-frame translation, `k`
    /// counts residues, and `use_canonical` has no effect.
    pub translator: Option<Translator>,
}

impl<S: KmerStore> KmerProcessor<S> {
    pub fn new(k: usize, threshold: u8, use_canonical: bool, ref_kmers: S) -> Self {
        KmerProcessor {
            k,
            k_cap: if k >= 32 {
                u64::MAX
            } else {
                (1 << (k * 2)) - 1
            },
            threshold,
            use_canonical,
            ref_kmers,
            translator: None,
        }
    }

    /// Switch to k-mers of `alphabet`. Call before any k-mer is added.
    pub fn with_alphabet(mut self, alphabet: Alphabet) -> Self {
        self.translator = match alphabet {
            Alphabet::Nt => None,
            other => Some(Translator::new(other, self.k)),
        };
        self
    }

    pub fn alphabet(&self) -> Alphabet {
        self.translator
            .as_ref()
            .map_or(Alphabet::Nt, |t| t.alphabet)
    }

    /// Number of bases spanned by one k-mer.
    pub fn window_bases(&self) -> usize {
        self.translator
            .as_ref()
            .map_or(self.k, |t| t.window_bases())
    }

    /// Value stored in a saved index to mark its k and alphabet.
    pub fn sentinel(&self) -> u64 {
        self.alphabet().sentinel(self.k)
    }

    /// Call `f` with every k-mer of `seq` in the form the index stores.
    pub fn for_each_kmer<F: FnMut(u64)>(&self, seq: &[u8], mut f: F) {
        if let Some(translator) = &self.translator {
            translator.for_each_kmer(seq, |_, _, kmer| {
                f(kmer);
                true
            });
            return;
        }
        let mut kmer = 0u64;
        let mut valid = 0usize;
        for &base in seq {
            if let Some(bits) = encode(base) {
                kmer = ((kmer << 2) | bits) & self.k_cap;
                valid += 1;
                if valid >= self.k {
                    f(if self.use_canonical {
                        canonical((kmer, self.k as u8)).0.0
                    } else {
                        kmer
                    });
                }
            } else {
                kmer = 0;
                valid = 0;
            }
        }
    }

    /// Add k-mers from sequence to reference index.
    pub fn process_ref(&self, seq: &[u8], subindex: &mut Vec<Vec<u64>>) {
        if let Some(translator) = &self.translator {
            translator.for_each_kmer(seq, |_, _, kmer| {
                self.stage_kmer(kmer, subindex);
                true
            });
            return;
        }

        let mut kmer = 0u64;
        let mut valid = 0usize;

        for &base in seq {
            if let Some(bits) = encode(base) {
                kmer = ((kmer << 2) | bits) & self.k_cap;
                valid += 1;

                if valid >= self.k {
                    let kmer_to_store = if self.use_canonical {
                        canonical((kmer, self.k as u8)).0.0
                    } else {
                        kmer
                    };

                    self.stage_kmer(kmer_to_store, subindex);
                }
            } else {
                kmer = 0;
                valid = 0;
            }
        }
    }

    /// Check if a read has enough matching k-mers against the reference.
    pub fn process_read(&self, seq: &[u8]) -> bool {
        if let Some(translator) = &self.translator {
            let mut hits = 0u8;
            translator.for_each_kmer(seq, |_, _, kmer| {
                if self.contains_kmer(&kmer) {
                    hits += 1;
                }
                hits < self.threshold
            });
            return hits >= self.threshold;
        }

        if seq.len() < self.k {
            return false;
        }

        let mut hits = 0;
        let mut kmer = 0;
        let mut rc_kmer = 0;
        let mut valid = 0;

        for &base in seq {
            match encode(base) {
                Some(base) => {
                    kmer = ((kmer << 2) | base) & self.k_cap;

                    // Update rc kmer: (rc >> 2) | (complement << shift)
                    let rc_base = base ^ 0b11; // Inverse of bits (A -> T)
                    rc_kmer = (rc_kmer >> 2) | (rc_base << (2 * (self.k - 1)));

                    valid += 1;

                    if valid >= self.k {
                        let is_hit = if self.use_canonical {
                            self.contains_kmer(&std::cmp::min(kmer, rc_kmer))
                        } else {
                            self.contains_kmer(&kmer)
                        };

                        if is_hit {
                            hits += 1;
                            if hits >= self.threshold {
                                return true;
                            }
                        }
                    }
                }
                None => {
                    valid = 0;
                    kmer = 0;
                    rc_kmer = 0;
                }
            }
        }

        false
    }

    /// Count a read's matching k-mer windows, stopping once the count reaches the
    /// threshold. The result is `min(hits, threshold)`, so `hit_count(seq) >= threshold`
    /// is exactly `process_read(seq)`. Used by `--pairhits`, which adds the counts of the
    /// two reads of a pair: capping loses nothing, because a read that reaches the
    /// threshold on its own already makes the pair match.
    pub fn hit_count(&self, seq: &[u8]) -> u8 {
        let mut hits = 0u8;
        if let Some(translator) = &self.translator {
            translator.for_each_kmer(seq, |_, _, kmer| {
                if self.contains_kmer(&kmer) {
                    hits += 1;
                }
                hits < self.threshold
            });
            return hits;
        }

        if seq.len() < self.k {
            return 0;
        }

        let mut kmer = 0;
        let mut rc_kmer = 0;
        let mut valid = 0;

        for &base in seq {
            match encode(base) {
                Some(base) => {
                    kmer = ((kmer << 2) | base) & self.k_cap;
                    let rc_base = base ^ 0b11;
                    rc_kmer = (rc_kmer >> 2) | (rc_base << (2 * (self.k - 1)));
                    valid += 1;

                    if valid >= self.k {
                        let is_hit = if self.use_canonical {
                            self.contains_kmer(&std::cmp::min(kmer, rc_kmer))
                        } else {
                            self.contains_kmer(&kmer)
                        };
                        if is_hit {
                            hits += 1;
                            if hits >= self.threshold {
                                return hits;
                            }
                        }
                    }
                }
                None => {
                    valid = 0;
                    kmer = 0;
                    rc_kmer = 0;
                }
            }
        }

        hits
    }

    /// Record every matching k-mer window in a read, without stopping at the threshold.
    /// Appends `(window start, queried k-mer)` to `hits` in read order and returns the
    /// number of valid windows examined. Used by `--profile`.
    ///
    /// With an amino-acid alphabet the first value is `start << 3 | frame`, where frames
    /// 0-2 read the sequence forwards and 3-5 read its reverse complement.
    pub fn profile_read(&self, seq: &[u8], hits: &mut Vec<(u32, u64)>) -> u32 {
        let mut windows = 0u32;
        if let Some(translator) = &self.translator {
            translator.for_each_kmer(seq, |start, frame, kmer| {
                windows += 1;
                if self.contains_kmer(&kmer) {
                    hits.push(((start << 3) | frame as u32, kmer));
                }
                true
            });
            return windows;
        }

        let mut kmer = 0u64;
        let mut rc_kmer = 0u64;
        let mut valid = 0usize;
        let rc_shift = 2 * (self.k - 1);

        for (i, &base) in seq.iter().enumerate() {
            match encode(base) {
                Some(bits) => {
                    kmer = ((kmer << 2) | bits) & self.k_cap;
                    rc_kmer = (rc_kmer >> 2) | ((bits ^ 0b11) << rc_shift);
                    valid += 1;

                    if valid >= self.k {
                        windows += 1;
                        let query = if self.use_canonical {
                            std::cmp::min(kmer, rc_kmer)
                        } else {
                            kmer
                        };
                        if self.contains_kmer(&query) {
                            hits.push(((i + 1 - self.k) as u32, query));
                        }
                    }
                }
                None => {
                    valid = 0;
                    kmer = 0;
                    rc_kmer = 0;
                }
            }
        }

        windows
    }

    // KmerProcessor wrapper for KmerStore::stage().
    #[inline(always)]
    pub fn stage_kmer(&self, kmer: u64, subindex: &mut Vec<Vec<u64>>) {
        self.ref_kmers.stage(kmer, subindex);
    }

    // KmerProcessor wrapper for KmerStore::insert().
    #[inline(always)]
    pub fn insert_kmer(&mut self, kmer: &u64) {
        self.ref_kmers.insert(kmer);
    }

    // KmerProcessor wrapper for KmerStore::contains().
    #[inline(always)]
    pub fn contains_kmer(&self, kmer: &u64) -> bool {
        self.ref_kmers.contains(kmer)
    }

    // KmerProcessor wrapper for KmerStore::count().
    pub fn num_kmers(&self) -> usize {
        self.ref_kmers.count()
    }
}

impl KmerProcessor<MiniBloom> {
    /// Extract k-mers from a sequence and insert them into the bloom filter.
    /// Uses a depth-16 ring buffer to prefetch cache lines far enough ahead
    /// to hide DRAM latency (~250 cycles) behind useful computation.
    /// Each loop iteration is ~17 cycles, so depth 16 gives ~272 cycles of
    /// lead time — enough to fully cover the round-trip to main memory.
    #[inline(always)]
    pub fn insert_kmers_bloom(&self, seq: &[u8]) -> u64 {
        const DEPTH: usize = 16;

        let bloom = &self.ref_kmers;
        let mut kmer = 0u64;
        let mut rc_kmer = 0u64;
        let mut valid_bases = 0usize;
        let mut count = 0u64;
        let rc_shift = 2 * (self.k - 1);

        let mut queue = [(0usize, 0u64, 0u64); DEPTH];
        let mut q_head: usize = 0;
        let mut q_len: usize = 0;

        for &base in seq {
            if let Some(bits) = encode(base) {
                kmer = ((kmer << 2) | bits) & self.k_cap;
                rc_kmer = (rc_kmer >> 2) | ((bits ^ 3) << rc_shift);
                valid_bases += 1;

                if valid_bases >= self.k {
                    let canonical = if self.use_canonical {
                        std::cmp::min(kmer, rc_kmer)
                    } else {
                        kmer
                    };
                    let pending = bloom.hash_and_prefetch(canonical);

                    // When full, the oldest prefetch has had DEPTH iterations to arrive in L1
                    if q_len == DEPTH {
                        let (bs, h2, h1u) = queue[q_head];
                        bloom.insert_prehashed(bs, h2, h1u);
                        count += 1;
                    } else {
                        q_len += 1;
                    }

                    queue[q_head] = pending;
                    q_head = (q_head + 1) & (DEPTH - 1);
                }
            } else {
                // Drain queue on ambiguous base
                while q_len > 0 {
                    let idx = (q_head + DEPTH - q_len) & (DEPTH - 1);
                    let (bs, h2, h1u) = queue[idx];
                    bloom.insert_prehashed(bs, h2, h1u);
                    count += 1;
                    q_len -= 1;
                }
                kmer = 0;
                rc_kmer = 0;
                valid_bases = 0;
                q_head = 0;
            }
        }

        // Drain remaining
        while q_len > 0 {
            let idx = (q_head + DEPTH - q_len) & (DEPTH - 1);
            let (bs, h2, h1u) = queue[idx];
            bloom.insert_prehashed(bs, h2, h1u);
            count += 1;
            q_len -= 1;
        }
        count
    }

    /// Check if a read matches the reference bloom filter.
    /// Uses a depth-16 prefetch ring buffer so the cache line for each k-mer's
    /// block is fetched from DRAM ~16 iterations (~272 cycles) before it is
    /// read, fully hiding main memory latency behind k-mer extraction work.
    #[inline(always)]
    pub fn process_read_bloom(&self, seq: &[u8]) -> bool {
        const DEPTH: usize = 16;

        if seq.len() < self.k {
            return false;
        }
        let bloom = &self.ref_kmers;
        let mut hits: u8 = 0;
        let mut kmer: u64 = 0;
        let mut rc_kmer: u64 = 0;
        let mut valid_bases: usize = 0;
        let rc_shift = 2 * (self.k - 1);

        let mut queue = [(0usize, 0u64, 0u64); DEPTH];
        let mut q_head: usize = 0;
        let mut q_len: usize = 0;

        for &base in seq {
            match encode(base) {
                Some(bits) => {
                    kmer = ((kmer << 2) | bits) & self.k_cap;
                    rc_kmer = (rc_kmer >> 2) | ((bits ^ 3) << rc_shift);
                    valid_bases += 1;

                    if valid_bases >= self.k {
                        let canonical = if self.use_canonical {
                            std::cmp::min(kmer, rc_kmer)
                        } else {
                            kmer
                        };
                        let pending = bloom.hash_and_prefetch(canonical);

                        if q_len == DEPTH {
                            let (bs, h2, h1u) = queue[q_head];
                            if bloom.contains_prehashed(bs, h2, h1u) {
                                hits += 1;
                                if hits >= self.threshold {
                                    return true;
                                }
                            }
                        } else {
                            q_len += 1;
                        }

                        queue[q_head] = pending;
                        q_head = (q_head + 1) & (DEPTH - 1);
                    }
                }
                None => {
                    // Drain queue on ambiguous base
                    while q_len > 0 {
                        let idx = (q_head + DEPTH - q_len) & (DEPTH - 1);
                        let (bs, h2, h1u) = queue[idx];
                        if bloom.contains_prehashed(bs, h2, h1u) {
                            hits += 1;
                            if hits >= self.threshold {
                                return true;
                            }
                        }
                        q_len -= 1;
                    }
                    valid_bases = 0;
                    kmer = 0;
                    rc_kmer = 0;
                    q_head = 0;
                }
            }
        }

        // Drain remaining
        while q_len > 0 {
            let idx = (q_head + DEPTH - q_len) & (DEPTH - 1);
            let (bs, h2, h1u) = queue[idx];
            if bloom.contains_prehashed(bs, h2, h1u) {
                hits += 1;
                if hits >= self.threshold {
                    return true;
                }
            }
            q_len -= 1;
        }
        false
    }
}

impl KmerProcessor<HashShards> {
    pub fn serialize_kmers(&self) -> Vec<Vec<u64>> {
        self.ref_kmers.serialize()
    }
}

#[inline(always)]
/// Encodes UTF8 bases to 2 bits.
pub fn encode(b: u8) -> Option<u64> {
    // A=00, C=01, G=10, T/U=11
    static BASE_TABLE: [u8; 256] = {
        let mut bases = [0xFF; 256];
        bases[b'A' as usize] = 0;
        bases[b'a' as usize] = 0;
        bases[b'C' as usize] = 1;
        bases[b'c' as usize] = 1;
        bases[b'G' as usize] = 2;
        bases[b'g' as usize] = 2;
        bases[b'T' as usize] = 3;
        bases[b't' as usize] = 3;
        bases[b'U' as usize] = 3;
        bases[b'u' as usize] = 3;
        bases
    };

    let v = unsafe { *BASE_TABLE.get_unchecked(b as usize) };
    if v == 0xFF { None } else { Some(v as u64) }
}

#[cfg(test)]
mod complexity_tests {
    use super::*;

    #[test]
    fn letter_complexity_counts_letters_and_entropy() {
        // Four 2-bit letters: A A A A.
        assert_eq!(letter_complexity(0, 4, 2), (1, 0.0));
        // A C G T: every letter once, two bits of entropy.
        let (distinct, entropy) = letter_complexity(0b00_01_10_11, 4, 2);
        assert_eq!(distinct, 4);
        assert!((entropy - 2.0).abs() < 1e-12);
        // Twelve 5-bit letters, half one letter and half another: one bit.
        let kmer = (0..12).fold(0u64, |v, j| (v << 5) | if j % 2 == 0 { 3 } else { 17 });
        let (distinct, entropy) = letter_complexity(kmer, 12, 5);
        assert_eq!(distinct, 2);
        assert!((entropy - 1.0).abs() < 1e-12);
    }

    #[test]
    fn filter_applies_both_minimums_and_retain_removes_the_rest() {
        let filter = ComplexityFilter {
            min_distinct: 3,
            min_entropy: 0.0,
        };
        assert!(filter.is_active());
        assert!(!ComplexityFilter::default().is_active());
        assert!(!filter.keeps(0b00_01_00_01, 4, 2));
        assert!(filter.keeps(0b00_01_10_01, 4, 2));
        let by_entropy = ComplexityFilter {
            min_distinct: 0,
            min_entropy: 1.9,
        };
        assert!(by_entropy.keeps(0b00_01_10_11, 4, 2));
        assert!(!by_entropy.keeps(0b00_01_10_01, 4, 2));

        let mut store = HashShards::new(0, 0.0);
        for kmer in [0b00_01_00_01u64, 0b00_01_10_01, 0b00_01_10_11] {
            store.insert(&kmer);
        }
        let removed = store.retain(|kmer| filter.keeps(*kmer, 4, 2));
        assert_eq!(removed, 1);
        assert_eq!(store.count(), 2);
        assert!(!store.contains(&0b00_01_00_01));
    }
}

#[cfg(test)]
mod wobble_tests {
    use super::*;

    fn seeds(seq: &[u8], k: usize) -> Vec<(u32, u64)> {
        let t = Translator::new(Alphabet::Wobble, k);
        let mut out = Vec::new();
        t.for_each_kmer(seq, |start, _, kmer| {
            out.push((start, kmer));
            true
        });
        out
    }

    fn revcomp(seq: &[u8]) -> Vec<u8> {
        seq.iter()
            .rev()
            .map(|b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                other => *other,
            })
            .collect()
    }

    #[test]
    fn wobble_seeds_ignore_every_third_base_and_match_either_strand() {
        let seq = b"ATGGCTAAACGTTTGACCGGTATCCAGGAATGCTTAGCAAGTCCGATTGA".to_vec();
        let k = 4; // span 11
        let a = seeds(&seq, k);
        assert_eq!(a.len(), seq.len() - 11 + 1);
        assert_eq!(a[0].0, 0);
        // Explicit value of the first window: letters at offsets (0,1) (3,4) (6,7) (9,10).
        let enc = |b: u8| encode(b).unwrap();
        let fwd = [0usize, 3, 6, 9]
            .iter()
            .fold(0u64, |v, &o| (v << 4) | (enc(seq[o]) << 2) | enc(seq[o + 1]));
        let rc = revcomp(&seq[..11]);
        let rev = [0usize, 3, 6, 9]
            .iter()
            .fold(0u64, |v, &o| (v << 4) | (enc(rc[o]) << 2) | enc(rc[o + 1]));
        assert_eq!(a[0].1, fwd.min(rev));

        // Changing every third base (offsets 2, 5, 8, ...) keeps the seeds of that phase.
        let mut changed = seq.clone();
        for i in (2..changed.len()).step_by(3) {
            changed[i] = if changed[i] == b'A' { b'C' } else { b'A' };
        }
        let b = seeds(&changed, k);
        for (x, y) in a.iter().zip(&b) {
            if x.0 % 3 == 0 {
                assert_eq!(x.1, y.1, "start {}", x.0);
            }
        }
        assert!(a.iter().zip(&b).any(|(x, y)| x.1 != y.1));

        // The reverse complement gives the same seeds in reverse order.
        let mut c: Vec<u64> = seeds(&revcomp(&seq), k).into_iter().map(|s| s.1).collect();
        c.reverse();
        assert_eq!(a.iter().map(|s| s.1).collect::<Vec<_>>(), c);

        // An N interrupts: no seed covers it.
        let mut with_n = seq.clone();
        with_n[20] = b'N';
        for (start, _) in seeds(&with_n, k) {
            assert!(start as usize > 20 || (start as usize) + 11 <= 20);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::cmp::min;
    use std::io::Write;

    fn encode_forward(seq: &[u8]) -> u64 {
        seq.iter().fold(0, |encoded, &base| {
            (encoded << 2) | encode(base).expect("invalid base in test sequence")
        })
    }

    fn encode_reverse_complement(seq: &[u8]) -> u64 {
        seq.iter().rev().fold(0, |encoded, &base| {
            (encoded << 2) | (encode(base).expect("invalid base in test sequence") ^ 0b11)
        })
    }

    fn k_cap_for(k: usize) -> u64 {
        if k >= 32 {
            u64::MAX
        } else {
            (1u64 << (k * 2)) - 1
        }
    }

    fn kmer_bytes_from_bits(bits: u64, k: usize) -> Vec<u8> {
        const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
        (0..k)
            .map(|i| {
                let shift = 2 * (k - 1 - i);
                BASES[((bits >> shift) & 3) as usize]
            })
            .collect()
    }

    /// Mirrors the sliding-window logic in `process_read` and bloom paths.
    fn sliding_kmer_windows(seq: &[u8], k: usize) -> Vec<(u64, u64)> {
        let k_cap = k_cap_for(k);
        let mut kmer = 0u64;
        let mut rc_kmer = 0u64;
        let mut valid = 0usize;
        let mut windows = Vec::new();

        for &base in seq {
            if let Some(bits) = encode(base) {
                kmer = ((kmer << 2) | bits) & k_cap;
                let rc_base = bits ^ 0b11;
                rc_kmer = (rc_kmer >> 2) | (rc_base << (2 * (k - 1)));
                valid += 1;

                if valid >= k {
                    windows.push((kmer, rc_kmer));
                }
            } else {
                kmer = 0;
                rc_kmer = 0;
                valid = 0;
            }
        }

        windows
    }

    fn hash_processor(k: usize, threshold: u8, use_canonical: bool) -> KmerProcessor<HashShards> {
        KmerProcessor::new(k, threshold, use_canonical, HashShards::new(0, 0.0))
    }

    /// Follow the same stage/deduplicate/absorb path used by reference indexing.
    fn add_hash_references(processor: &mut KmerProcessor<HashShards>, seqs: &[&[u8]]) {
        let mut staged = vec![Vec::new(); 1024];
        for seq in seqs {
            processor.process_ref(seq, &mut staged);
        }
        let shards = staged
            .into_iter()
            .map(|kmers| kmers.into_iter().collect::<FxHashSet<_>>())
            .collect();
        processor.ref_kmers.absorb_shards(shards);
    }

    fn bloom_processor(k: usize, threshold: u8, use_canonical: bool) -> KmerProcessor<MiniBloom> {
        KmerProcessor::new(k, threshold, use_canonical, MiniBloom::new(10_000, 1e-9))
    }

    fn bloom_words(bloom: &MiniBloom) -> Vec<u64> {
        bloom
            .data
            .iter()
            .map(|word| word.load(AtomicOrdering::Relaxed))
            .collect()
    }

    // Encoding and canonicalization

    #[test]
    fn encode_accepts_dna_rna_and_both_cases() {
        for bases in [b"ACGT".as_slice(), b"acgt".as_slice()] {
            assert_eq!(
                bases.iter().map(|&b| encode(b)).collect::<Vec<_>>(),
                [Some(0), Some(1), Some(2), Some(3),]
            );
        }
        assert_eq!(encode(b'U'), Some(3));
        assert_eq!(encode(b'u'), Some(3));
    }

    #[test]
    fn encode_rejects_ambiguous_and_non_base_bytes() {
        for base in [b'N', b'n', b'-', b'X', 0, 0xff] {
            assert_eq!(encode(base), None, "byte {base:#04x} should be invalid");
        }
    }

    #[test]
    fn forward_and_reverse_complement_encodings_have_expected_bits() {
        let cases: &[(&[u8], u64, u64)] = &[
            (b"A", 0b00, 0b11),
            (b"C", 0b01, 0b10),
            (b"G", 0b10, 0b01),
            (b"T", 0b11, 0b00),
            (b"AC", 0b0001, 0b1011),
            (b"AT", 0b0011, 0b0011),
            (b"ACGT", 0b00011011, 0b00011011),
        ];

        for &(seq, forward, reverse_complement) in cases {
            assert_eq!(encode_forward(seq), forward, "forward encoding of {seq:?}");
            assert_eq!(
                encode_reverse_complement(seq),
                reverse_complement,
                "reverse-complement encoding of {seq:?}"
            );
        }
    }

    #[test]
    fn canonical_encoding_selects_the_smaller_strand() {
        let seq = b"TTA";
        let forward = encode_forward(seq);
        let reverse_complement = encode_reverse_complement(seq);
        assert_eq!(forward, 0b111100);
        assert_eq!(reverse_complement, 0b110000);
        assert_eq!(min(forward, reverse_complement), reverse_complement);

        for palindrome in [b"AT".as_slice(), b"GC", b"ATAT", b"GCGC"] {
            assert_eq!(
                encode_forward(palindrome),
                encode_reverse_complement(palindrome)
            );
        }
    }

    #[test]
    fn canonical_kmer_representation_is_consistent_across_code_paths() {
        for k in [1usize, 3, 5, 8, 11] {
            for bits in 0..(1u64 << (2 * k)) {
                let seq = kmer_bytes_from_bits(bits, k);
                let forward = encode_forward(&seq);
                let batch_rc = encode_reverse_complement(&seq);
                let windows = sliding_kmer_windows(&seq, k);
                assert_eq!(windows.len(), 1, "k={k} seq={seq:?}");

                let (sliding_forward, sliding_rc) = windows[0];
                assert_eq!(sliding_forward, forward, "k={k} seq={seq:?}");
                assert_eq!(sliding_rc, batch_rc, "k={k} seq={seq:?}");

                let needletail = canonical((forward, k as u8)).0.0;
                let min_canonical = min(forward, batch_rc);
                assert_eq!(
                    needletail, min_canonical,
                    "needletail vs batch min mismatch for k={k} seq={seq:?}"
                );
                assert_eq!(
                    needletail,
                    min(sliding_forward, sliding_rc),
                    "needletail vs sliding min mismatch for k={k} seq={seq:?}"
                );
            }
        }

        for k in [15usize, 21, 31, 32] {
            let rolling_seq: Vec<u8> = (0..(k + 64)).map(|i| b"ACGT"[i % 4]).collect();
            for (forward, sliding_rc) in sliding_kmer_windows(&rolling_seq, k) {
                let needletail = canonical((forward, k as u8)).0.0;
                assert_eq!(
                    needletail,
                    min(forward, sliding_rc),
                    "rolling-window mismatch for k={k}, forward={forward:#x}, rc={sliding_rc:#x}"
                );
            }

            for seq in [
                b"TTA".as_slice(),
                b"ATGCCAGT".as_slice(),
                b"AAAA".as_slice(),
                b"ACGTACGT".as_slice(),
            ] {
                if seq.len() < k {
                    continue;
                }
                for (forward, sliding_rc) in sliding_kmer_windows(seq, k) {
                    let needletail = canonical((forward, k as u8)).0.0;
                    assert_eq!(
                        needletail,
                        min(forward, sliding_rc),
                        "spot-check mismatch for k={k}, seq={seq:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn process_ref_with_canonical_enabled_stores_needletail_form() {
        let processor = hash_processor(3, 1, true);
        let seq = b"ACGNTTA";
        let mut staged = vec![Vec::new(); 1024];
        processor.process_ref(seq, &mut staged);

        let mut actual: Vec<u64> = staged.into_iter().flatten().collect();
        actual.sort_unstable();

        let mut expected: Vec<u64> = sliding_kmer_windows(seq, 3)
            .into_iter()
            .map(|(forward, _)| canonical((forward, 3)).0.0)
            .collect();
        expected.sort_unstable();

        assert_eq!(
            actual, expected,
            "reference indexing must store needletail canonical k-mers for every window"
        );
    }

    // Exact sharded store

    #[test]
    fn hash_shards_stage_insert_query_count_and_clear() {
        let mut store = HashShards::new(123, 0.25);
        assert_eq!(store.count(), 0);

        let kmer = 0x1234_5678_9abc_def0;
        let other = 0xfedc_ba98_7654_3210;
        assert!(store.map(&kmer) < 1024);
        assert!(!store.contains(&kmer));

        let mut staged = vec![Vec::new(); 1024];
        store.stage(kmer, &mut staged);
        assert_eq!(staged.iter().map(Vec::len).sum::<usize>(), 1);
        assert_eq!(staged[store.map(&kmer)], [kmer]);
        assert!(!store.contains(&kmer), "staging must not insert early");

        store.insert(&kmer);
        store.insert(&kmer);
        store.insert(&other);
        assert!(store.contains(&kmer));
        assert!(store.contains(&other));
        assert_eq!(store.count(), 2, "the exact store deduplicates k-mers");

        store.clear();
        assert_eq!(store.count(), 0);
        assert!(!store.contains(&kmer));
        assert!(!store.contains(&other));
    }

    #[test]
    fn hash_shards_serialization_round_trip_preserves_exact_set() {
        let values = [0, 1, 42, u32::MAX as u64, u64::MAX];
        let mut original = HashShards::new(0, 0.0);
        for value in values {
            original.insert(&value);
        }

        let serialized = original.serialize();
        assert_eq!(serialized.len(), 1024);
        assert_eq!(serialized.iter().map(Vec::len).sum::<usize>(), values.len());

        let mut restored = HashShards::new(0, 0.0);
        restored.from_serialized(serialized);
        assert_eq!(restored.count(), values.len());
        for value in values {
            assert!(restored.contains(&value));
        }
        assert!(!restored.contains(&123_456_789));
    }

    #[test]
    fn hash_shards_absorbs_pre_sharded_sets() {
        let values = [7, 11, 13, 17];
        let template = HashShards::new(0, 0.0);
        let mut shards = vec![FxHashSet::default(); 1024];
        for value in values {
            shards[template.map(&value)].insert(value);
        }

        let mut store = HashShards::new(0, 0.0);
        store.absorb_shards(shards);
        assert_eq!(store.count(), values.len());
        for value in values {
            assert!(store.contains(&value));
        }
    }

    // Generic processor behavior, using the exact store so absence is deterministic.

    #[test]
    fn processor_initialization_sets_fields_and_kmer_mask() {
        for (k, expected_cap) in [
            (1, 0b11),
            (5, (1u64 << 10) - 1),
            (21, (1u64 << 42) - 1),
            (31, (1u64 << 62) - 1),
            (32, u64::MAX),
        ] {
            let processor = hash_processor(k, 3, true);
            assert_eq!(processor.k, k);
            assert_eq!(processor.k_cap, expected_cap);
            assert_eq!(processor.threshold, 3);
            assert!(processor.use_canonical);
            assert_eq!(processor.num_kmers(), 0);
        }
    }

    #[test]
    fn process_ref_stages_each_rolling_window() {
        let processor = hash_processor(3, 1, false);
        let mut staged = vec![Vec::new(); 1024];
        processor.process_ref(b"ACGTA", &mut staged);

        let mut actual: Vec<u64> = staged.into_iter().flatten().collect();
        actual.sort_unstable();
        let mut expected = vec![
            encode_forward(b"ACG"),
            encode_forward(b"CGT"),
            encode_forward(b"GTA"),
        ];
        expected.sort_unstable();
        assert_eq!(actual, expected);
    }

    #[test]
    fn process_ref_resets_windows_at_invalid_bases() {
        let processor = hash_processor(3, 1, false);
        let mut staged = vec![Vec::new(); 1024];
        processor.process_ref(b"ACGNTAAC", &mut staged);

        let mut actual: Vec<u64> = staged.into_iter().flatten().collect();
        actual.sort_unstable();
        let mut expected = vec![
            encode_forward(b"ACG"),
            encode_forward(b"TAA"),
            encode_forward(b"AAC"),
        ];
        expected.sort_unstable();
        assert_eq!(actual, expected, "no k-mer may span the N");
    }

    #[test]
    fn reference_loading_deduplicates_repeated_kmers() {
        let mut processor = hash_processor(3, 1, false);
        add_hash_references(&mut processor, &[b"ACGTA", b"ACGTA"]);
        assert_eq!(processor.num_kmers(), 3);
        assert_eq!(
            processor
                .serialize_kmers()
                .iter()
                .map(Vec::len)
                .sum::<usize>(),
            3
        );
        for seq in [b"ACG".as_slice(), b"CGT", b"GTA"] {
            assert!(processor.contains_kmer(&encode_forward(seq)));
        }
    }

    #[test]
    fn canonical_references_match_both_strands() {
        let mut processor = hash_processor(5, 1, true);
        add_hash_references(&mut processor, &[b"ATGCCAGT"]);

        assert!(processor.process_read(b"ATGCCAGT"));
        assert!(processor.process_read(b"ACTGGCAT"));
    }

    #[test]
    fn noncanonical_references_are_strand_specific() {
        let mut processor = hash_processor(5, 1, false);
        add_hash_references(&mut processor, &[b"ATGCC"]);

        assert!(processor.process_read(b"ATGCC"));
        assert!(!processor.process_read(b"GGCAT"));
    }

    #[test]
    fn process_read_enforces_threshold_exactly() {
        let mut processor = hash_processor(3, 2, false);
        add_hash_references(&mut processor, &[b"AAACCC"]);

        assert!(
            !processor.process_read(b"AAA"),
            "one hit is below threshold two"
        );
        assert!(
            processor.process_read(b"AAAC"),
            "AAA and AAC are two reference hits"
        );

        let mut repeated_hit_processor = hash_processor(3, 3, false);
        add_hash_references(&mut repeated_hit_processor, &[b"AAA"]);
        assert!(
            repeated_hit_processor.process_read(b"AAAAA"),
            "three matching windows, even if equal, meet threshold three"
        );
    }

    #[test]
    fn process_read_handles_short_empty_and_interrupted_reads() {
        let mut processor = hash_processor(3, 1, false);
        add_hash_references(&mut processor, &[b"AAA"]);

        assert!(!processor.process_read(b""));
        assert!(!processor.process_read(b"AA"));
        assert!(!processor.process_read(b"AANAA"));
        assert!(processor.process_read(b"AANAAA"));
    }

    #[test]
    fn profile_read_records_every_hit_and_agrees_with_process_read() {
        // Reference AAACCC has the 3-mers AAA, AAC, ACC, CCC.
        let reference: &[u8] = b"AAACCC";
        let read: &[u8] = b"AAACNGGGTTT";

        let mut exact = hash_processor(3, 1, false);
        add_hash_references(&mut exact, &[reference]);
        let mut hits = Vec::new();
        let windows = exact.profile_read(read, &mut hits);
        // Windows: AAA, AAC before the N; GGG, GGT, GTT, TTT after it.
        assert_eq!(windows, 6);
        assert_eq!(
            hits,
            vec![(0, encode_forward(b"AAA")), (1, encode_forward(b"AAC"))],
            "no window may span the N, and scanning continues past the first hit"
        );

        // With canonical k-mers, GGG and GGT (reverse complements of CCC and ACC) also hit,
        // and each hit reports the canonical value that was looked up.
        let mut canon = hash_processor(3, 1, true);
        add_hash_references(&mut canon, &[reference]);
        hits.clear();
        canon.profile_read(read, &mut hits);
        let positions: Vec<u32> = hits.iter().map(|h| h.0).collect();
        assert_eq!(positions, vec![0, 1, 5, 6, 7, 8]);
        for &(pos, kmer) in &hits {
            let window = &read[pos as usize..pos as usize + 3];
            assert_eq!(
                kmer,
                min(encode_forward(window), encode_reverse_complement(window))
            );
        }

        // The number of recorded hits decides a match exactly as process_read does.
        for threshold in 1..=8u8 {
            for use_canonical in [false, true] {
                let mut processor = hash_processor(3, threshold, use_canonical);
                add_hash_references(&mut processor, &[reference]);
                for candidate in [read, b"AAAC".as_slice(), b"TTTTTT", b"AC", b"GGGTTTAAACCC"] {
                    hits.clear();
                    processor.profile_read(candidate, &mut hits);
                    assert_eq!(
                        hits.len() >= threshold as usize,
                        processor.process_read(candidate),
                        "threshold={threshold} canonical={use_canonical} read={candidate:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn hit_count_is_the_hit_total_capped_at_the_threshold() {
        // Reference AAACCC has the 3-mers AAA, AAC, ACC, CCC.
        let reference: &[u8] = b"AAACCC";
        let candidates: [&[u8]; 7] = [
            b"AAACNGGGTTT",
            b"AAAC",
            b"AAACCC",
            b"TTTTTT",
            b"AC",
            b"",
            b"GGGTTTAAACCC",
        ];
        for use_canonical in [false, true] {
            for threshold in 1..=6u8 {
                let mut processor = hash_processor(3, threshold, use_canonical);
                add_hash_references(&mut processor, &[reference]);
                for candidate in candidates {
                    let mut hits = Vec::new();
                    processor.profile_read(candidate, &mut hits);
                    let count = processor.hit_count(candidate);
                    assert_eq!(
                        count as usize,
                        hits.len().min(threshold as usize),
                        "threshold={threshold} canonical={use_canonical} read={candidate:?}"
                    );
                    assert_eq!(
                        count >= threshold,
                        processor.process_read(candidate),
                        "threshold={threshold} canonical={use_canonical} read={candidate:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn sequences_at_k_and_k_plus_one_have_one_and_two_windows() {
        let processor = hash_processor(10, 1, false);
        for (sequence, expected_windows) in [
            (b"ACGTACGTAC".as_slice(), 1),
            (b"ACGTACGTACT".as_slice(), 2),
        ] {
            let mut staged = vec![Vec::new(); 1024];
            processor.process_ref(sequence, &mut staged);
            assert_eq!(staged.iter().map(Vec::len).sum::<usize>(), expected_windows);
        }
    }

    #[test]
    fn processor_supports_full_valid_k_range() {
        for k in [1, 3, 5, 11, 21, 31, 32] {
            let sequence: Vec<u8> = (0..k).map(|i| b"ACGT"[i % 4]).collect();
            let mut processor = hash_processor(k, 1, true);
            add_hash_references(&mut processor, &[&sequence]);
            assert_eq!(processor.num_kmers(), 1, "exactly one window for k={k}");
            assert!(processor.process_read(&sequence));
        }
    }

    // Bloom sizing, hashing, and storage

    #[test]
    fn bloom_parameters_are_bounded_power_of_two_blocks() {
        for &(size, fpr) in &[(0, 0.1), (1, 0.01), (1_000, 0.01), (1_000_000, 1e-6)] {
            let (blocks, hashes) = bloom_params(size, fpr);
            assert!(blocks >= 1);
            assert!(blocks.is_power_of_two());
            assert!((1..=8).contains(&hashes));
        }

        let (small, _) = bloom_params(1_000, 0.01);
        let (large, _) = bloom_params(1_000_000, 0.01);
        let (loose, _) = bloom_params(10_000, 0.1);
        let (strict, _) = bloom_params(10_000, 1e-9);
        assert!(large >= small);
        assert!(strict >= loose);
    }

    #[test]
    fn per_kmer_fpr_composes_to_requested_read_fpr() {
        for &(read_fpr, k) in &[(0.1, 21), (0.01, 31), (1e-6, 63)] {
            let per_kmer = per_kmer_fpr(read_fpr, k);
            let queries = 150usize.saturating_sub(k).max(1) + 1;
            let recomposed = 1.0 - (1.0 - per_kmer).powi(queries as i32);
            assert!((recomposed - read_fpr).abs() < 1e-12);
            assert!(per_kmer > 0.0 && per_kmer <= read_fpr);
        }
    }

    #[test]
    fn bloom_hash_and_probe_extraction_are_deterministic_and_bounded() {
        let item = 0x0123_4567_89ab_cdef;
        assert_eq!(bloom_hash(item), bloom_hash(item));
        assert_ne!(bloom_hash(item), bloom_hash(item + 1));

        let (h1, h2) = bloom_hash(item);
        for i in 0..8 {
            assert!(MiniBloom::extract_probe(h2, h1, i) < 512);
        }
        assert_eq!(MiniBloom::extract_probe(0x1ff, 0, 0), 0x1ff);
        assert_eq!(MiniBloom::extract_probe(0, 0x155, 7), 0x155);
    }

    #[test]
    fn bloom_insert_query_count_and_clear_have_no_false_negatives() {
        let mut bloom = MiniBloom::new(1_000, 1e-9);
        let values = [0, 1, 42, u64::MAX];
        assert_eq!(bloom.num_bits, bloom.num_blocks() as u64 * 512);
        assert!(!bloom.contains(&42), "an empty bloom filter cannot match");

        for value in values {
            bloom.insert(&value);
        }
        for value in values {
            assert!(
                bloom.contains(&value),
                "inserted values must never be absent"
            );
        }
        assert_eq!(bloom.count(), values.len());

        bloom.insert(&42);
        assert_eq!(
            bloom.count(),
            values.len() + 1,
            "Bloom count tracks insertions rather than estimated cardinality"
        );
        bloom.clear();
        assert_eq!(bloom.count(), 0);
        assert!(bloom_words(&bloom).iter().all(|&word| word == 0));
    }

    #[test]
    fn prehashed_paths_match_regular_insert_and_query_for_all_hash_counts() {
        let item = 0xdead_beef_cafe_babe;
        for hashes in 1..=8 {
            let mut regular = MiniBloom::new(1_000, 0.01);
            let prehashed = MiniBloom::new(1_000, 0.01);
            regular.num_hashes = hashes;
            let mut prehashed = prehashed;
            prehashed.num_hashes = hashes;

            regular.insert(&item);
            let (block_start, h2, h1_upper) = prehashed.hash_and_prefetch(item);
            assert!(!prehashed.contains_prehashed(block_start, h2, h1_upper));
            prehashed.insert_prehashed(block_start, h2, h1_upper);

            assert!(prehashed.contains_prehashed(block_start, h2, h1_upper));
            assert_eq!(bloom_words(&prehashed), bloom_words(&regular));
        }
    }

    #[test]
    fn bloom_bulk_loading_paths_preserve_every_input() {
        let values = [3, 5, 8, 13, 21];
        let template = MiniBloom::new(1_000, 1e-9);

        let mut serialized = vec![Vec::new(); 1024];
        for value in values {
            template.stage(value, &mut serialized);
        }
        let mut from_serialized = MiniBloom::new(1_000, 1e-9);
        from_serialized.from_serialized(serialized);
        assert_eq!(from_serialized.count(), values.len());
        for value in values {
            assert!(from_serialized.contains(&value));
        }

        let mut shards = vec![FxHashSet::default(); 1024];
        for value in values {
            shards[template.map(&value)].insert(value);
        }
        let mut absorbed = MiniBloom::new(1_000, 1e-9);
        absorbed.absorb_shards(shards);
        assert_eq!(absorbed.count(), values.len());
        for value in values {
            assert!(absorbed.contains(&value));
        }
    }

    #[test]
    fn bloom_fill_stats_measure_actual_bits_per_block() {
        let bloom = MiniBloom::new(1_000, 0.01);
        bloom.data[0].store(0b1011, AtomicOrdering::Relaxed);
        bloom.data[8].store(0b1, AtomicOrdering::Relaxed);

        let (average, minimum, maximum) = bloom.fill_stats();
        let expected_average = 4.0 / bloom.num_bits as f64;
        assert!((average - expected_average).abs() < f64::EPSILON);
        assert_eq!(minimum, 0.0);
        assert_eq!(maximum, 3.0 / 512.0);
    }

    #[test]
    fn bloom_save_load_round_trip_preserves_bits_and_metadata() {
        let mut bloom = MiniBloom::new(1_000, 1e-9);
        let values = [2, 3, 5, 7, 11];
        for value in values {
            bloom.insert(&value);
        }
        let file = tempfile::NamedTempFile::new().unwrap();
        let path = file.path().to_str().unwrap();

        bloom.save(path, 31, values.len() as u64).unwrap();
        let (loaded, k, count) = MiniBloom::load(path).unwrap();
        assert_eq!(k, 31);
        assert_eq!(count, values.len() as u64);
        assert_eq!(loaded.count(), values.len());
        assert_eq!(loaded.num_hashes, bloom.num_hashes);
        assert_eq!(loaded.num_bits, bloom.num_bits);
        assert_eq!(bloom_words(&loaded), bloom_words(&bloom));
        for value in values {
            assert!(loaded.contains(&value));
        }
    }

    #[test]
    fn bloom_load_rejects_bad_magic_and_truncated_files() {
        let mut bad_magic = tempfile::NamedTempFile::new().unwrap();
        bad_magic.write_all(b"NOPE").unwrap();
        let error = match MiniBloom::load(bad_magic.path().to_str().unwrap()) {
            Ok(_) => panic!("bad magic was accepted"),
            Err(error) => error,
        };
        assert_eq!(error.kind(), std::io::ErrorKind::InvalidData);

        let mut truncated = tempfile::NamedTempFile::new().unwrap();
        truncated.write_all(b"NBLM").unwrap();
        let error = match MiniBloom::load(truncated.path().to_str().unwrap()) {
            Ok(_) => panic!("truncated bloom file was accepted"),
            Err(error) => error,
        };
        assert_eq!(error.kind(), std::io::ErrorKind::UnexpectedEof);
    }

    // Bloom-specialized processor paths

    #[test]
    fn optimized_bloom_insertion_counts_windows_and_resets_at_invalid_bases() {
        let processor = bloom_processor(3, 1, false);
        let count = processor.insert_kmers_bloom(b"ACGTNAAAANCC");
        assert_eq!(count, 4, "two ACGT windows plus two AAAA windows");

        for seq in [b"ACG".as_slice(), b"CGT", b"AAA"] {
            assert!(processor.contains_kmer(&encode_forward(seq)));
        }

        let mut expected = MiniBloom::new(10_000, 1e-9);
        for seq in [b"ACG".as_slice(), b"CGT", b"AAA"] {
            expected.insert(&encode_forward(seq));
        }
        assert_eq!(
            bloom_words(&processor.ref_kmers),
            bloom_words(&expected),
            "the optimized path must not set bits for windows spanning N"
        );
    }

    #[test]
    fn optimized_bloom_insertion_handles_more_than_prefetch_depth() {
        let processor = bloom_processor(5, 1, true);
        let sequence = b"ACGTTGCAACGTAGCTTACGGTACCGATTCGAACGT";
        let expected_windows = sequence.len() - processor.k + 1;
        assert_eq!(
            processor.insert_kmers_bloom(sequence),
            expected_windows as u64
        );
        assert!(processor.process_read_bloom(sequence));
    }

    #[test]
    fn optimized_bloom_query_enforces_threshold_and_boundaries() {
        let processor = bloom_processor(3, 2, false);
        processor.insert_kmers_bloom(b"AAAC");

        assert!(!processor.process_read_bloom(b""));
        assert!(!processor.process_read_bloom(b"AA"));
        assert!(!processor.process_read_bloom(b"AAA"));
        assert!(processor.process_read_bloom(b"AAAC"));
    }

    #[test]
    fn optimized_and_generic_bloom_queries_agree_on_known_hits_and_empty_filter() {
        let populated = bloom_processor(5, 1, true);
        populated.insert_kmers_bloom(b"ATGCCAGT");
        for read in [b"ATGCCAGT".as_slice(), b"ACTGGCAT"] {
            assert!(populated.process_read(read));
            assert!(populated.process_read_bloom(read));
        }

        let empty = bloom_processor(5, 1, true);
        for read in [b"ATGCCAGT".as_slice(), b"TTTTTTTT"] {
            assert!(!empty.process_read(read));
            assert!(!empty.process_read_bloom(read));
        }
    }

    #[test]
    fn optimized_bloom_query_drains_prefetched_windows_before_and_after_invalid_base() {
        let processor = bloom_processor(3, 2, false);
        processor.insert_kmers_bloom(b"AAAC");

        assert!(
            processor.process_read_bloom(b"AAACN"),
            "AAA and AAC before N must both be queried"
        );
        assert!(
            processor.process_read_bloom(b"NAAAC"),
            "AAA and AAC after N must both be queried"
        );
    }
}

#[cfg(test)]
mod translation_tests {
    use super::*;

    fn translate(codon: &[u8]) -> Option<u8> {
        const BASES: &[u8; 4] = b"TCAG";
        const TABLE: &[u8; 64] =
            b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
        let mut idx = 0;
        for base in codon {
            idx = idx * 4 + BASES.iter().position(|b| b == &base.to_ascii_uppercase())?;
        }
        Some(TABLE[idx])
    }

    fn revcomp(seq: &[u8]) -> Vec<u8> {
        seq.iter()
            .rev()
            .map(|b| match b.to_ascii_uppercase() {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                other => other,
            })
            .collect()
    }

    fn letter(alphabet: Alphabet, residue: u8) -> u64 {
        alphabet
            .groups()
            .iter()
            .position(|g| g.bytes().any(|r| r == residue))
            .unwrap() as u64
    }

    /// Pack a window's peptide, or None if it has a stop codon or a base outside ACGT.
    fn pack(alphabet: Alphabet, window: &[u8]) -> Option<u64> {
        let mut kmer = 0u64;
        for codon in window.chunks(3) {
            let residue = translate(codon)?;
            if residue == b'*' {
                return None;
            }
            kmer = (kmer << alphabet.bits()) | letter(alphabet, residue);
        }
        Some(kmer)
    }

    /// Every k-mer of every frame, found one window at a time.
    fn naive(alphabet: Alphabet, k: usize, seq: &[u8]) -> Vec<(u32, u8, u64)> {
        let mut out = Vec::new();
        if seq.len() < 3 * k {
            return out;
        }
        for start in 0..=seq.len() - 3 * k {
            let window = &seq[start..start + 3 * k];
            if let Some(kmer) = pack(alphabet, window) {
                out.push((start as u32, (start % 3) as u8, kmer));
            }
            if let Some(kmer) = pack(alphabet, &revcomp(window)) {
                out.push((start as u32, 3 + (start % 3) as u8, kmer));
            }
        }
        out.sort();
        out
    }

    fn single_pass(alphabet: Alphabet, k: usize, seq: &[u8]) -> Vec<(u32, u8, u64)> {
        let mut out = Vec::new();
        Translator::new(alphabet, k).for_each_kmer(seq, |start, frame, kmer| {
            out.push((start, frame, kmer));
            true
        });
        out.sort();
        out
    }

    fn random_dna(len: usize, seed: u64, n_every: usize) -> Vec<u8> {
        let mut state = seed;
        (0..len)
            .map(|i| {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                if n_every > 0 && i % n_every == n_every - 1 {
                    b'N'
                } else {
                    b"ACGTacgt"[(state >> 33) as usize % 8]
                }
            })
            .collect()
    }

    #[test]
    fn codon_table_and_alphabets() {
        assert_eq!(translate(b"ATG"), Some(b'M'));
        assert_eq!(translate(b"TGG"), Some(b'W'));
        assert_eq!(translate(b"TAA"), Some(b'*'));
        assert_eq!(translate(b"GCT"), Some(b'A'));
        assert_eq!(translate(b"AAA"), Some(b'K'));
        for alphabet in [Alphabet::Aa20, Alphabet::Murphy10, Alphabet::Dayhoff6] {
            let residues: String = alphabet.groups().concat();
            let mut sorted: Vec<char> = residues.chars().collect();
            sorted.sort();
            assert_eq!(sorted.iter().collect::<String>(), "ACDEFGHIKLMNPQRSTVWY");
            assert!(alphabet.groups().len() <= 1 << alphabet.bits());
            assert_eq!(Alphabet::parse(alphabet.name()), Some(alphabet));
        }
        assert_eq!(
            (Alphabet::Aa20.max_k(), Alphabet::Murphy10.max_k()),
            (12, 16)
        );
        assert_eq!(Alphabet::Dayhoff6.max_k(), 21);
        assert_eq!(Alphabet::Nt.sentinel(24), u64::MAX ^ 24);
    }

    #[test]
    fn one_peptide_has_one_value_on_either_strand() {
        // ATG AAA TGG GCT = M K W A; one k-mer in frame 0.
        let seq = b"ATGAAATGGGCT";
        let t = Translator::new(Alphabet::Aa20, 4);
        let expected = [b'M', b'K', b'W', b'A']
            .iter()
            .fold(0u64, |acc, r| (acc << 5) | letter(Alphabet::Aa20, *r));
        let forward = single_pass(Alphabet::Aa20, 4, seq);
        assert!(forward.contains(&(0, 0, expected)));
        // Read from the other strand, the same peptide is found in a reverse frame.
        let reverse = single_pass(Alphabet::Aa20, 4, &revcomp(seq));
        assert!(reverse.contains(&(0, 3, expected)));
        assert_eq!(t.window_bases(), 12);
    }

    #[test]
    fn single_pass_matches_window_by_window_translation() {
        for (alphabet, ks) in [
            (Alphabet::Aa20, vec![1, 7, 12]),
            (Alphabet::Murphy10, vec![9, 16]),
            (Alphabet::Dayhoff6, vec![12, 21]),
        ] {
            for k in ks {
                for seed in 0..4u64 {
                    // Some sequences with scattered Ns, to test resets.
                    let n_every = if seed % 2 == 0 { 0 } else { 97 };
                    let seq = random_dna(400, seed * 31 + k as u64, n_every);
                    let got = single_pass(alphabet, k, &seq);
                    assert_eq!(got, naive(alphabet, k, &seq), "{:?} k={}", alphabet, k);
                    if k <= 7 {
                        assert!(!got.is_empty());
                    }
                }
            }
        }
        // Shorter than one window: nothing.
        assert!(single_pass(Alphabet::Aa20, 7, b"ATGAAATGGGCT").is_empty());
    }

    #[test]
    fn reduced_alphabets_merge_similar_residues() {
        // CTG (L) and ATT (I) are different residues in the same Murphy and Dayhoff group.
        let a = b"GCTCTGGCT";
        let b = b"GCTATTGCT";
        for (alphabet, same) in [
            (Alphabet::Aa20, false),
            (Alphabet::Murphy10, true),
            (Alphabet::Dayhoff6, true),
        ] {
            let ka = single_pass(alphabet, 3, a);
            let kb = single_pass(alphabet, 3, b);
            let frame0 = |v: &[(u32, u8, u64)]| v.iter().find(|x| x.1 == 0).unwrap().2;
            assert_eq!(frame0(&ka) == frame0(&kb), same, "{:?}", alphabet);
        }
    }

    #[test]
    fn translated_processor_indexes_six_frames_and_matches_either_strand() {
        let reference = random_dna(600, 7, 0);
        let k = 7;
        let mut processor =
            KmerProcessor::new(k, 2, true, HashShards::new(0, 0.0)).with_alphabet(Alphabet::Aa20);
        let mut staged = vec![Vec::new(); 1024];
        processor.process_ref(&reference, &mut staged);
        for kmer in staged.into_iter().flatten() {
            processor.insert_kmer(&kmer);
        }
        assert_eq!(processor.alphabet(), Alphabet::Aa20);
        assert_eq!(processor.window_bases(), 21);

        let read = &reference[100..250];
        let expected = naive(Alphabet::Aa20, k, read).len();
        assert!(expected > 20, "need stop-free windows for a useful test");
        for seq in [read.to_vec(), revcomp(read)] {
            assert!(processor.process_read(&seq));
            let mut hits = Vec::new();
            let windows = processor.profile_read(&seq, &mut hits);
            assert_eq!(windows as usize, expected);
            assert_eq!(
                hits.len(),
                expected,
                "every window of a reference read matches"
            );
            for (packed, _) in &hits {
                assert_eq!((packed >> 3) % 3, (packed & 7) % 3, "frame is start % 3");
                assert!(packed & 7 < 6);
            }
        }

        // The capped count agrees with the full profile for translated k-mers too.
        for threshold in [1u8, 2, 5, 200] {
            let mut capped = KmerProcessor::new(k, threshold, true, HashShards::new(0, 0.0))
                .with_alphabet(Alphabet::Aa20);
            let mut staged = vec![Vec::new(); 1024];
            capped.process_ref(&reference, &mut staged);
            for kmer in staged.into_iter().flatten() {
                capped.insert_kmer(&kmer);
            }
            for seq in [read.to_vec(), revcomp(read), b"ACGT".to_vec()] {
                let mut hits = Vec::new();
                capped.profile_read(&seq, &mut hits);
                assert_eq!(
                    capped.hit_count(&seq) as usize,
                    hits.len().min(threshold as usize)
                );
                assert_eq!(
                    capped.hit_count(&seq) >= threshold,
                    capped.process_read(&seq)
                );
            }
        }

        // A synonymous change keeps the frame's k-mers: GCT -> GCC, both alanine.
        let mut coding = b"ATGGCTAAATGGGATGAACGTCATATT".to_vec(); // M A K W D E R H I
        let mut p2 =
            KmerProcessor::new(k, 1, false, HashShards::new(0, 0.0)).with_alphabet(Alphabet::Aa20);
        let mut staged = vec![Vec::new(); 1024];
        p2.process_ref(&coding, &mut staged);
        for kmer in staged.into_iter().flatten() {
            p2.insert_kmer(&kmer);
        }
        coding[5] = b'C';
        let mut hits = Vec::new();
        p2.profile_read(&coding, &mut hits);
        let frame0: Vec<_> = hits.iter().filter(|(p, _)| p & 7 == 0).collect();
        assert_eq!(frame0.len(), 3, "all three frame-0 windows still match");

        let unrelated = random_dna(150, 99, 0);
        assert!(!processor.process_read(&unrelated));
    }
}
