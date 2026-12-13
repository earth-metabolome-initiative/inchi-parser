//! Module for InChI-related errors.

use molecular_formulas::errors::{NumericError, ParserError};

use crate::impls::main_layer::{
    atom_connection_layer::connection_layer_token_iter::ConnectionLayerSubToken,
    hydrogen_layer::sub_tokens::HydrogenLayerSubTokens,
};

/// Errors that can occur while parsing or handling InChIs.
#[derive(thiserror::Error, Debug, PartialEq, Eq)]
pub enum Error<Idx> {
    /// When the ""InChI="" prefix is missing.
    #[error("Missing 'InChI=' prefix")]
    MissingInchiPrefix,
    /// When the version prefix is missing.
    #[error("Missing version prefix")]
    MissingVersionPrefix,
    /// When a layer prefix is missing a forward slash.
    #[error("Missing '/': {0}")]
    MissingForwardSlash(&'static str),
    /// Molecular formula parse errors
    #[error("Molecular formula parsing error")]
    MolecularFormulaParserError(#[from] ParserError),
    /// Wrong prefix for the layer/sublayer
    #[error("Wrong prefix for the layer")]
    WrongPrefix,
    /// A layer lists a different number of components than the molecular
    /// formula
    #[error(
        "The '{layer}' layer has a different number of components than the formula's {formula_components}"
    )]
    ComponentCountMismatch {
        /// The prefix of the layer whose component count differs
        layer: char,
        /// The number of components in the molecular formula
        formula_components: usize,
    },
    /// Errors while tokenizing the atom connection layer
    #[error("Atom connection tokenization error: {0}")]
    AtomConnectionTokenError(#[from] AtomConnectionTokenError<Idx>),
    /// Errors when converting a numberic value to an other numeric format
    #[error("Numberic error: {0}")]
    TryFromIntError(#[from] core::num::TryFromIntError),
    /// Errors while tokenizing the hydrogen layer
    #[error("Hydrogen layer tokenization error: {0}")]
    HydrogenLayerTokenError(#[from] HydrogenLayerTokenError<Idx>),
    /// Invalid charge value in the `/q` layer.
    #[error("Invalid charge value: '{0}'")]
    InvalidChargeValue(char),
    /// Invalid isotope specification in the `/i` layer.
    #[error("Invalid isotope value: '{0}'")]
    InvalidIsotopeValue(char),
    /// Invalid stereochemistry value.
    #[error("Invalid stereo value: '{0}'")]
    InvalidStereoValue(char),
    /// A layer is out of order, repeated or not part of a standard InChI
    #[error("Layer '{0}' is out of order, repeated or not part of a standard InChI")]
    UnexpectedLayer(char),
    /// Two '/' follow each other, the InChI ends with '/', or a `/p` layer
    /// has no proton count
    #[error("Empty layer")]
    EmptyLayer,
    /// An atom number in the stereo or isotope layers exceeds the atom count
    /// of its component
    #[error("Atom {index} in the '{layer}' layer exceeds the component's {num_atoms} atoms")]
    AtomIndexOutOfBounds {
        /// The prefix of the layer that names the atom
        layer: char,
        /// The 1-based atom number from the input
        index: Idx,
        /// The number of atoms the component numbers
        num_atoms: usize,
    },
}

/// Errors that can occur while tokenizing the atom connection layer.
#[derive(thiserror::Error, Debug, Clone, Copy, PartialEq, Eq)]
pub enum AtomConnectionTokenError<Idx> {
    /// Numeric error
    #[error("Invalid atom index: {0}")]
    NumericError(#[from] NumericError),
    /// Invalid token encountered
    #[error("Invalid character encountered: '{0}'")]
    InvalidCharacter(char),
    /// The underlying iterator is intermittently empty
    #[error("The underlying iterator is empty")]
    UnderlyingIteratorEmpty,
    /// Two atom indices cannot be successive
    #[error("Two atom indices cannot be successive")]
    ConsecutiveAtomIndices,
    /// Illegal consecutive tokens
    #[error("Illegal consecutive tokens: '{previous}' followed by '{illegal}'")]
    IllegalConsecutiveSubTokens {
        /// The previous token
        previous: ConnectionLayerSubToken<Idx>,
        /// The illegal token
        illegal: ConnectionLayerSubToken<Idx>,
    },
    /// Unexpected end of input
    #[error("Unexpected end of input")]
    UnexpectedEndOfInput(ConnectionLayerSubToken<Idx>),
    /// Illegal closing bracket before an opening one
    #[error("There was a closing bracket before an open one.")]
    ClosingBracketBeforeOpeningBracket,
    /// A branch opened with '(' is not closed before the component ends
    #[error("A branch opened with '(' is not closed")]
    UnclosedBranch,
    /// If a comma appears before any edges
    #[error("Comma before any edge was added")]
    CommaBeforeAnyEdge,
    /// Illegal starting token
    #[error("Illegal starting token: '{0}'")]
    IllegalStartingToken(ConnectionLayerSubToken<Idx>),
    /// Self loop detected
    #[error("Self loop detected:  {0}")]
    SelfLoopDetected(Idx),
    /// The same bond is listed more than once, with 1-based atom numbers,
    /// lower first
    #[error("Bond {0}-{1} is listed more than once")]
    RepeatedBond(Idx, Idx),
    /// Atom index is zero (InChI indices are 1-based)
    #[error("Atom index is zero; InChI uses 1-based indices")]
    ZeroAtomIndex,
    /// Atom index exceeds the atom count of its component, hydrogens included
    #[error("Atom index {index} exceeds the component's {num_atoms} atoms")]
    AtomIndexOutOfBounds {
        /// The 1-based atom index from the input
        index: Idx,
        /// The number of atoms in the component, hydrogens included
        num_atoms: usize,
    },
    /// An atom numbered after the heavy atoms, which can only be a hydrogen,
    /// is bonded to fewer than two atoms, while the connection layer lists a
    /// hydrogen only when it bridges two or more atoms
    #[error("Atom {0} is a hydrogen bonded to fewer than two atoms, so it is not bridging")]
    NonBridgingHydrogen(Idx),
}

/// Errors that can occur while parsing a full InChIKey.
#[derive(thiserror::Error, Debug, Clone, Copy, PartialEq, Eq)]
pub enum InChIKeyError {
    /// The key does not have 27 bytes.
    #[error("An InChIKey has 27 characters, found {0} bytes")]
    Length(usize),
    /// The character at a hyphen position is not a hyphen.
    #[error("Expected '-' at index {index}")]
    MissingHyphen {
        /// Zero-based index of the expected hyphen.
        index: usize,
    },
    /// A character outside the hyphen positions is not an ASCII uppercase
    /// letter.
    #[error("Invalid character '{character}' at index {index}")]
    InvalidCharacter {
        /// Zero-based index of the character.
        index: usize,
        /// The invalid character.
        character: char,
    },
}

#[derive(thiserror::Error, Debug, Clone, Copy, PartialEq, Eq)]
/// Errors that can occur while tokenizing the hydrogen layer.
pub enum HydrogenLayerTokenError<Idx> {
    /// Numeric error in an atom index or a hydrogen count
    #[error("Invalid number: {0}")]
    NumericError(#[from] NumericError),
    /// Invalid token encountered
    #[error("Invalid character encountered: '{0}'")]
    InvalidCharacter(char),
    /// Illegal consecutive tokens
    #[error("Illegal consecutive tokens: '{previous}' followed by '{illegal}'")]
    IllegalConsecutiveSubTokens {
        /// The previous token
        previous: HydrogenLayerSubTokens<Idx>,
        /// The illegal token
        illegal: HydrogenLayerSubTokens<Idx>,
    },
    /// Unexpected end of input
    #[error("Unexpected end of input")]
    UnexpectedEndOfInput(HydrogenLayerSubTokens<Idx>),
    /// Integer conversion error (e.g. hydrogen count too large for u8)
    #[error("Integer conversion error: {0}")]
    TryFromIntError(core::num::TryFromIntError),
    /// Atom index is zero (InChI indices are 1-based)
    #[error("Atom index is zero; InChI uses 1-based indices")]
    ZeroAtomIndex,
    /// Atom index exceeds the formula's non-hydrogen atom count
    #[error("Atom index {index} exceeds non-hydrogen atom count {num_atoms}")]
    AtomIndexOutOfBounds {
        /// The 1-based atom index from the input
        index: Idx,
        /// The number of non-hydrogen atoms in the subformula
        num_atoms: usize,
    },
    /// Range start exceeds range end
    #[error("Invalid range: {0} > {1}")]
    InvalidRange(Idx, Idx),
    /// A mobile hydrogen group lists fewer than two atoms, while its
    /// hydrogens move between two or more atoms
    #[error("Mobile hydrogen group lists {0} atoms, fewer than two")]
    MobileGroupTooSmall(usize),
}
