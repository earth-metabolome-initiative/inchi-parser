//! Base-26 letter encoding of SHA-256 digests, as the IUPAC reference does it.

// Every index is below 17576, so each letter offset is below 26.
#![allow(clippy::cast_possible_truncation)]

/// Number of letter triplets the encoding can produce.
#[cfg(test)]
const TRIPLET_COUNT: usize = 16384;

/// First index of the triplets starting with `E`.
const E_START: usize = 4 * 676;
/// Number of triplets starting with `E`.
const E_COUNT: usize = 676;
/// Index of `TAA`.
const T_START: usize = 19 * 676;
/// Number of triplets from `TAA` to `TTV` inclusive.
const T_COUNT: usize = 19 * 26 + 22;

/// Letters of the `index`-th triplet of `AAA…ZZZ`, skipping the triplets that
/// start with `E` and those from `TAA` to `TTV`.
pub(super) const fn triplet(index: usize) -> [u8; 3] {
    let mut n = index;
    if n >= E_START {
        n += E_COUNT;
    }
    if n >= T_START {
        n += T_COUNT;
    }
    [b'A' + (n / 676) as u8, b'A' + (n / 26 % 26) as u8, b'A' + (n % 26) as u8]
}

/// Letters of a doublet index below 512.
pub(super) const fn doublet(index: usize) -> [u8; 2] {
    [b'A' + (index / 26) as u8, b'A' + (index % 26) as u8]
}

/// The 14 letters of the skeleton block from a SHA-256 digest.
pub(super) fn skeleton_letters(a: &[u8; 32]) -> [u8; 14] {
    let (a0, a1, a2, a3, a4, a5, a6) = (
        usize::from(a[0]),
        usize::from(a[1]),
        usize::from(a[2]),
        usize::from(a[3]),
        usize::from(a[4]),
        usize::from(a[5]),
        usize::from(a[6]),
    );
    let parts = [
        triplet(a0 | (a1 & 0x3f) << 8),
        triplet(a1 >> 6 | a2 << 2 | (a3 & 0x0f) << 10),
        triplet(a3 >> 4 | a4 << 4 | (a5 & 0x03) << 12),
        triplet(a5 >> 2 | a6 << 6),
    ];
    let last = doublet(usize::from(a[7]) | usize::from(a[8] & 1) << 8);
    let mut out = [0; 14];
    for (position, part) in parts.iter().enumerate() {
        out[position * 3..position * 3 + 3].copy_from_slice(part);
    }
    out[12..].copy_from_slice(&last);
    out
}

/// The 8 letters of the stereo-isotope block from a SHA-256 digest.
pub(super) fn stereo_isotope_letters(a: &[u8; 32]) -> [u8; 8] {
    let (a0, a1, a2, a3, a4) = (
        usize::from(a[0]),
        usize::from(a[1]),
        usize::from(a[2]),
        usize::from(a[3]),
        usize::from(a[4]),
    );
    let t1 = triplet(a0 | (a1 & 0x3f) << 8);
    let t2 = triplet(a1 >> 6 | a2 << 2 | (a3 & 0x0f) << 10);
    let d = doublet(a3 >> 4 | (a4 & 0x1f) << 4);
    [t1[0], t1[1], t1[2], t2[0], t2[1], t2[2], d[0], d[1]]
}

#[cfg(test)]
mod tests {
    use sha2::{Digest, Sha256};

    use super::*;

    #[test]
    fn triplets_follow_the_reference_rules() {
        let mut previous = triplet(0);
        assert_eq!(previous, *b"AAA");
        for index in 1..TRIPLET_COUNT {
            let current = triplet(index);
            assert!(previous < current, "triplet {index} not increasing");
            assert_ne!(current[0], b'E');
            assert!(!(*b"TAA"..=*b"TTV").contains(&current), "triplet {index} in TAA-TTV");
            previous = current;
        }
        assert_eq!(previous, *b"ZZZ");
    }

    #[test]
    fn empty_string_hash_encodes_to_uhfffaoy() {
        let digest: [u8; 32] = Sha256::digest(b"").into();
        assert_eq!(&stereo_isotope_letters(&digest), b"UHFFFAOY");
    }
}
