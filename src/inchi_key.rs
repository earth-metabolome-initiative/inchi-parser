//! Module for full InChIKeys.

use core::{fmt, str::FromStr};

use sha2::{Digest, Sha256};

use crate::{
    constants,
    errors::{Error, InChIKeyError},
    inchi::InChI,
    version::{StandardVersion1_07_4, Version},
};

mod base26;

/// Length of `InChI=1S/`, the text before the first layer of a Standard InChI.
const STANDARD_PREFIX_LENGTH: usize =
    constants::INCHI_PREFIX.len() + StandardVersion1_07_4::VERSION_PREFIX.len() + "/".len();

const LENGTH: usize = 27;
const HYPHEN_INDICES: [usize; 2] = [SKELETON_LENGTH, VERSION_INDEX + 1];
const SKELETON_LENGTH: usize = 14;
const STEREO_ISOTOPE_LENGTH: usize = 8;
/// Index of the first stereo-isotope letter, after the first hyphen.
const STEREO_ISOTOPE_START: usize = SKELETON_LENGTH + 1;
/// Index just after the stereo-isotope letters.
const STEREO_ISOTOPE_END: usize = STEREO_ISOTOPE_START + STEREO_ISOTOPE_LENGTH;
/// Index of the standard flag letter, `S`.
const STANDARD_FLAG_INDEX: usize = STEREO_ISOTOPE_END;
/// Index of the version letter, `A`.
const VERSION_INDEX: usize = STANDARD_FLAG_INDEX + 1;
/// Index of the protonation flag letter.
const PROTONATION_INDEX: usize = LENGTH - 1;
/// Longest stereo-isotope text the reference hashes twice.
const MAX_DOUBLED_TEXT: usize = 254;
const POSITIVE_FLAGS: &[u8; 12] = b"OPQRSTUVWXYZ";
const NEGATIVE_FLAGS: &[u8; 12] = b"MLKJIHGFEDCB";

/// A full InChIKey, three blocks of 14, 10 and 1 ASCII uppercase letters
/// joined by hyphens.
///
/// The standard flag, version and protonation letters are not checked. Keys
/// order as their strings do.
///
/// ```
/// use inchi_parser::inchi_key::InChIKey;
///
/// let caffeine: InChIKey = "RYYVLZVUVIJVGH-UHFFFAOYSA-N".parse()?;
/// assert_eq!(caffeine.as_str(), "RYYVLZVUVIJVGH-UHFFFAOYSA-N");
/// # Ok::<(), inchi_parser::errors::InChIKeyError>(())
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct InChIKey([u8; LENGTH]);

impl InChIKey {
    /// Derives the key of a Standard InChI.
    ///
    /// The text is parsed to validate it and then hashed as given, following
    /// the IUPAC reference. It is never trimmed or re-printed.
    ///
    /// # Errors
    ///
    /// Returns the error parsing the text as a Standard InChI returns.
    ///
    /// ```
    /// use inchi_parser::inchi_key::InChIKey;
    ///
    /// let key = InChIKey::from_inchi(
    ///     "InChI=1S/C8H10N4O2/c1-10-4-9-6-5(10)7(13)12(3)8(14)11(6)2/h4H,1-3H3",
    /// )?;
    /// assert_eq!(key.as_str(), "RYYVLZVUVIJVGH-UHFFFAOYSA-N");
    /// # Ok::<(), inchi_parser::errors::Error<u16>>(())
    /// ```
    pub fn from_inchi(inchi: &str) -> Result<Self, Error<u16>> {
        inchi.parse::<InChI<StandardVersion1_07_4>>()?;
        // A parsed Standard InChI always starts with this prefix.
        let body = &inchi[STANDARD_PREFIX_LENGTH..];

        // The skeleton text ends at the first layer other than /c /h /q /p.
        let split = body
            .match_indices('/')
            .find(|(index, _)| {
                !matches!(body.as_bytes().get(index + 1), Some(b'c' | b'h' | b'q' | b'p'))
            })
            .map_or(body.len(), |(index, _)| index);
        let stereo_isotope = &body[split..];
        let mut skeleton = &body[..split];
        let mut flag = b'N';
        if let Some(cut) = skeleton.find("/p") {
            flag = protonation_flag(&skeleton[cut + 2..]);
            skeleton = &skeleton[..cut];
        }

        let skeleton_digest = digest(skeleton, false);
        let stereo_digest =
            digest(stereo_isotope, (1..=MAX_DOUBLED_TEXT).contains(&stereo_isotope.len()));

        let mut key = [b'-'; LENGTH];
        key[..SKELETON_LENGTH].copy_from_slice(&base26::skeleton_letters(&skeleton_digest));
        key[STEREO_ISOTOPE_START..STEREO_ISOTOPE_END]
            .copy_from_slice(&base26::stereo_isotope_letters(&stereo_digest));
        key[STANDARD_FLAG_INDEX] = b'S';
        key[VERSION_INDEX] = b'A';
        key[PROTONATION_INDEX] = flag;
        Ok(Self(key))
    }

    /// Returns the 14 letters hashing the skeleton: formula, connections,
    /// hydrogens and charge.
    #[must_use]
    pub fn skeleton_block(&self) -> &str {
        &self.as_str()[..SKELETON_LENGTH]
    }

    /// Returns the 8 letters hashing the stereo and isotope layers.
    #[must_use]
    pub fn stereo_isotope_block(&self) -> &str {
        &self.as_str()[STEREO_ISOTOPE_START..STEREO_ISOTOPE_END]
    }

    /// Returns the key as a string slice.
    #[must_use]
    pub fn as_str(&self) -> &str {
        core::str::from_utf8(&self.0).expect("an InChIKey holds only ASCII letters and hyphens")
    }
}

impl FromStr for InChIKey {
    type Err = InChIKeyError;

    fn from_str(key: &str) -> Result<Self, Self::Err> {
        let bytes: [u8; LENGTH] =
            key.as_bytes().try_into().map_err(|_| InChIKeyError::Length(key.len()))?;
        // Every character before a failing one is ASCII, so the byte index of
        // the failing character is also its character index.
        for (index, character) in key.char_indices() {
            if HYPHEN_INDICES.contains(&index) {
                if character != '-' {
                    return Err(InChIKeyError::MissingHyphen { index });
                }
            } else if !character.is_ascii_uppercase() {
                return Err(InChIKeyError::InvalidCharacter { index, character });
            }
        }
        Ok(Self(bytes))
    }
}

impl fmt::Display for InChIKey {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(self.as_str())
    }
}

/// SHA-256 of `text`, hashed twice end to end when `doubled`.
fn digest(text: &str, doubled: bool) -> [u8; 32] {
    let mut hasher = Sha256::new();
    hasher.update(text.as_bytes());
    if doubled {
        hasher.update(text.as_bytes());
    }
    hasher.finalize().into()
}

/// Protonation flag letter for the text following `/p`, up to the next layer.
fn protonation_flag(after_p: &str) -> u8 {
    let body = after_p.split('/').next().unwrap_or_default();
    let magnitude = body.get(1..).and_then(|digits| digits.parse::<u32>().ok());
    match (body.as_bytes().first(), magnitude) {
        (Some(b'+'), Some(m @ 1..=12)) => POSITIVE_FLAGS[m as usize - 1],
        (Some(b'-'), Some(m @ 1..=12)) => NEGATIVE_FLAGS[m as usize - 1],
        _ => b'A',
    }
}
