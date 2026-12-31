//! GATK 4.4 standard BQSR covariates: ReadGroup, QualityScore, Context, Cycle (base
//! substitution keys only; `--compute-indel-bqsr-tables` is off by default).

use rust_htslib::bam;

/// `RecalibrationArgumentCollection` defaults used by the covariates.
#[derive(Debug, Clone)]
pub struct CovariateArgs {
    pub mismatches_context_size: usize,
    pub maximum_cycle_value: i32,
    pub low_qual_tail: u8,
}

impl Default for CovariateArgs {
    fn default() -> Self {
        Self {
            mismatches_context_size: 2,
            maximum_cycle_value: 500,
            low_qual_tail: 2,
        }
    }
}

const LENGTH_BITS: u32 = 4;
const LENGTH_MASK: i32 = 15;

/// `BaseUtils.simpleBaseToBaseIndex`.
pub fn simple_base_to_base_index(b: u8) -> i32 {
    match b {
        b'A' | b'a' | b'*' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => -1,
    }
}

fn base_index_to_simple_base(i: i32) -> u8 {
    match i {
        0 => b'A',
        1 => b'C',
        2 => b'G',
        3 => b'T',
        _ => b'.',
    }
}

fn create_mask(context_size: usize) -> i32 {
    let mut mask = 0i32;
    for _ in 0..context_size {
        mask = (mask << 2) | 3;
    }
    mask << LENGTH_BITS
}

fn key_from_context(dna: &[u8], start: usize, end: usize) -> i32 {
    let mut key = (end - start) as i32;
    let mut bit_offset = LENGTH_BITS;
    for &b in &dna[start..end] {
        let bi = simple_base_to_base_index(b);
        if bi == -1 {
            return -1;
        }
        key |= bi << bit_offset;
        bit_offset += 2;
    }
    key
}

/// `ContextCovariate.contextFromKey`.
pub fn context_from_key(key: i32) -> String {
    let length = (key & LENGTH_MASK) as usize;
    let mut mask = 48i32;
    let mut offset = LENGTH_BITS;
    let mut dna = String::with_capacity(length);
    for _ in 0..length {
        let bi = (key & mask) >> offset;
        dna.push(base_index_to_simple_base(bi) as char);
        mask <<= 2;
        offset += 2;
    }
    dna
}

/// `ContextCovariate.keyFromContext(String)`.
pub fn key_from_context_str(dna: &str) -> i32 {
    key_from_context(dna.as_bytes(), 0, dna.len())
}

/// `ContextCovariate.contextWith`.
fn context_with(bases: &[u8], context_size: usize, mask: i32) -> Vec<i32> {
    let read_length = bases.len();
    let mut keys = Vec::with_capacity(read_length);
    let mut i = 1;
    while i < context_size && i <= read_length {
        keys.push(-1);
        i += 1;
    }
    if read_length < context_size {
        return keys;
    }
    let new_base_offset = 2 * (context_size as u32 - 1) + LENGTH_BITS;
    let mut current_key = key_from_context(bases, 0, context_size);
    keys.push(current_key);
    let mut current_n_penalty: usize = 0;
    if current_key == -1 {
        current_key = 0;
        current_n_penalty = context_size - 1;
        let mut offset = new_base_offset as i32;
        loop {
            let bi = simple_base_to_base_index(bases[current_n_penalty]);
            if bi == -1 {
                break;
            }
            current_key |= bi << offset;
            offset -= 2;
            // Java decrements an int that cannot underflow here: the first base of the
            // context was not ACGT, so the walk stops at index 0 at the latest.
            current_n_penalty -= 1;
        }
    }
    for current_index in context_size..read_length {
        let bi = simple_base_to_base_index(bases[current_index]);
        if bi == -1 {
            current_n_penalty = context_size;
            current_key = 0;
        } else {
            current_key = (current_key >> 2) & mask;
            current_key |= bi << new_base_offset;
            current_key |= context_size as i32;
        }
        if current_n_penalty == 0 {
            keys.push(current_key);
        } else {
            current_n_penalty -= 1;
            keys.push(-1);
        }
    }
    keys
}

fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        b'a' => b't',
        b'c' => b'g',
        b'g' => b'c',
        b't' => b'a',
        other => other,
    }
}

/// `ContextCovariate.getStrandedClippedBytes`: `clipLowQualEnds(WRITE_NS)`, then reverse
/// complement for a reverse-strand read. An all-low-quality read becomes empty.
fn stranded_clipped_bases(bases: &[u8], quals: &[u8], reverse: bool, low_q_tail: u8) -> Vec<u8> {
    let n = bases.len();
    if n == 0 {
        return Vec::new();
    }
    let mut right: isize = n as isize - 1;
    while right >= 0 && quals[right as usize] <= low_q_tail {
        right -= 1;
    }
    let mut left = 0usize;
    while left < n && quals[left] <= low_q_tail {
        left += 1;
    }
    if left as isize > right {
        return Vec::new();
    }
    let mut out = bases.to_vec();
    for b in out.iter_mut().skip(right as usize + 1) {
        *b = b'N';
    }
    for b in out.iter_mut().take(left) {
        *b = b'N';
    }
    if reverse {
        out.reverse();
        for b in &mut out {
            *b = complement(*b);
        }
    }
    out
}

/// `CycleCovariate.keyFromCycle`.
pub fn key_from_cycle(cycle: i32, max_cycle: i32) -> Result<i32, String> {
    let mut result = cycle.abs();
    if result > max_cycle {
        return Err(format!(
            "The maximum allowed value for the cycle is {max_cycle}, but a larger cycle ({result}) was detected.  Please use the --maximum-cycle-value argument (when creating the recalibration table in BaseRecalibrator) to increase this value (at the expense of requiring more memory to run)"
        ));
    }
    result <<= 1;
    if cycle < 0 {
        result += 1;
    }
    Ok(result)
}

/// `CycleCovariate.cycleFromKey`.
pub fn cycle_from_key(key: i32) -> i32 {
    let mut cycle = key >> 1;
    if key & 1 != 0 {
        cycle = -cycle;
    }
    cycle
}

/// Per-offset base-substitution keys of one read: `[read group, quality, context, cycle]`.
/// A key of -1 means "no value" (the table is not updated for that covariate).
pub fn compute_keys(
    rec: &bam::Record,
    read_group_key: i32,
    args: &CovariateArgs,
) -> Result<Vec<[i32; 4]>, String> {
    let bases = rec.seq().as_bytes();
    let quals = rec.qual();
    let n = bases.len();
    let reverse = rec.is_reverse();
    let mut keys = vec![[read_group_key, 0, 0, 0]; n];
    for (i, k) in keys.iter_mut().enumerate() {
        k[1] = i32::from(quals[i]);
    }

    let clipped = stranded_clipped_bases(&bases, quals, reverse, args.low_qual_tail);
    let mask = create_mask(args.mismatches_context_size);
    let mismatch_keys = context_with(&clipped, args.mismatches_context_size, mask);
    if clipped.len() != n {
        for k in keys.iter_mut() {
            k[2] = 0;
        }
    }
    let after = clipped.len();
    for i in 0..after {
        let offset = if reverse { after - i - 1 } else { i };
        keys[offset][2] = mismatch_keys[i];
    }

    // Cycle.
    let second_in_pair = rec.is_paired() && rec.is_last_in_template();
    let read_order_factor = if second_in_pair { -1 } else { 1 };
    let (mut cycle, increment) = if reverse {
        (n as i32 * read_order_factor, -read_order_factor)
    } else {
        (read_order_factor, read_order_factor)
    };
    for k in keys.iter_mut() {
        k[3] = key_from_cycle(cycle, args.maximum_cycle_value)?;
        cycle += increment;
    }
    Ok(keys)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn context_keys_round_trip() {
        for ctx in ["AC", "GT", "TT", "AA", "ACG"] {
            assert_eq!(context_from_key(key_from_context_str(ctx)), ctx);
        }
    }

    #[test]
    fn context_with_masks_leading_and_n_positions() {
        let mask = create_mask(2);
        let keys = context_with(b"ACNGT", 2, mask);
        let ctx: Vec<String> = keys
            .iter()
            .map(|&k| {
                if k < 0 {
                    "-".into()
                } else {
                    context_from_key(k)
                }
            })
            .collect();
        assert_eq!(ctx, ["-", "AC", "-", "-", "GT"]);
    }

    #[test]
    fn cycle_keys() {
        assert_eq!(cycle_from_key(key_from_cycle(5, 500).unwrap()), 5);
        assert_eq!(cycle_from_key(key_from_cycle(-7, 500).unwrap()), -7);
        assert!(key_from_cycle(501, 500).is_err());
    }
}
