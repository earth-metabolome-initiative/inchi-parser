//! Module for full InChIKeys.

use core::{fmt, str::FromStr};

use crate::errors::InChIKeyError;

const LENGTH: usize = 27;
const HYPHEN_INDICES: [usize; 2] = [14, 25];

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
