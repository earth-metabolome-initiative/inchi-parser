//! Reads the bonds of one connection layer component in a single pass over
//! its sub-tokens.

use alloc::vec::Vec;
use core::str::Chars;

use crate::{
    errors::AtomConnectionTokenError,
    impls::main_layer::atom_connection_layer::connection_layer_token_iter::{
        ConnectionLayerSubToken, ConnectionLayerSubTokenIter,
    },
    traits::IndexLike,
};

pub(super) trait FromConnectionLayer: Sized {
    /// Index type used in the edges.
    type AtomIndex: IndexLike;
    /// Parses the connection layer text of one component into a vector of
    /// edges, with 0-based atom indices, lower index first.
    ///
    /// # Arguments
    ///
    /// * `tokens` - The characters of the component's connection text.
    /// * `num_atoms` - The number of atoms in the component, hydrogens
    ///   included.
    ///
    /// # Errors
    ///
    /// * Returns `AtomConnectionTokenError` if parsing fails or an atom number
    ///   exceeds `num_atoms`.
    fn from_connection_layer_token(
        tokens: core::iter::Peekable<Chars<'_>>,
        num_atoms: usize,
    ) -> Result<Self, AtomConnectionTokenError<Self::AtomIndex>>;
}

/// Adds an edge between two atom indices to the edges vector.
fn add_edge<Idx: IndexLike>(
    left_index: Idx,
    right_index: Idx,
    edges: &mut Vec<(Idx, Idx)>,
) -> Result<(), AtomConnectionTokenError<Idx>> {
    if left_index < Idx::ONE || right_index < Idx::ONE {
        return Err(AtomConnectionTokenError::ZeroAtomIndex);
    }
    if left_index == right_index {
        return Err(AtomConnectionTokenError::SelfLoopDetected(left_index));
    }

    let left = left_index - Idx::ONE;
    let right = right_index - Idx::ONE;
    edges.push(if left <= right { (left, right) } else { (right, left) });

    Ok(())
}

impl<Idx: IndexLike> FromConnectionLayer for Vec<(Idx, Idx)> {
    type AtomIndex = Idx;
    fn from_connection_layer_token(
        tokens: core::iter::Peekable<Chars<'_>>,
        num_atoms: usize,
    ) -> Result<Self, AtomConnectionTokenError<Self::AtomIndex>> {
        // Every bond ends at an atom number written after one of `-`, `(`,
        // `,` or `)`, so these characters bound the number of bonds.
        let mut edges = Vec::with_capacity(tokens.clone().filter(|c| !c.is_ascii_digit()).count());
        // The atom each open branch starts from, innermost last.
        let mut branch_roots: Vec<Idx> = Vec::new();
        // The atom the next atom number bonds to.
        let mut last_atom: Option<Idx> = None;
        for sub_token in ConnectionLayerSubTokenIter::from(tokens) {
            match sub_token? {
                ConnectionLayerSubToken::Index(atom) => {
                    if atom.as_() > num_atoms {
                        return Err(AtomConnectionTokenError::AtomIndexOutOfBounds {
                            index: atom,
                            num_atoms,
                        });
                    }
                    if let Some(last) = last_atom {
                        add_edge(last, atom, &mut edges)?;
                    }
                    last_atom = Some(atom);
                }
                // A dash joins two atoms, so it cannot open a component.
                ConnectionLayerSubToken::Dash => {
                    if last_atom.is_none() {
                        return Err(AtomConnectionTokenError::IllegalStartingToken(
                            ConnectionLayerSubToken::Dash,
                        ));
                    }
                }
                ConnectionLayerSubToken::OpenParenthesis => {
                    let Some(root) = last_atom else {
                        return Err(AtomConnectionTokenError::IllegalStartingToken(
                            ConnectionLayerSubToken::OpenParenthesis,
                        ));
                    };
                    branch_roots.push(root);
                }
                ConnectionLayerSubToken::Comma => {
                    let Some(&root) = branch_roots.last() else {
                        return Err(AtomConnectionTokenError::CommaBeforeAnyEdge);
                    };
                    last_atom = Some(root);
                }
                ConnectionLayerSubToken::CloseParenthesis => {
                    let Some(root) = branch_roots.pop() else {
                        return Err(AtomConnectionTokenError::ClosingBracketBeforeOpeningBracket);
                    };
                    last_atom = Some(root);
                }
            }
        }
        if !branch_roots.is_empty() {
            return Err(AtomConnectionTokenError::UnclosedBranch);
        }

        Ok(edges)
    }
}
