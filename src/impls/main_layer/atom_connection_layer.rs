use core::str::Chars;

use crate::{
    inchi::main_layer::{AtomConnectionComponent, AtomConnectionLayer, MolecularGraph},
    traits::{
        parse::{FromStrWithContext, PrefixFromStrWithContext},
        prefix::Prefix,
    },
};
pub mod connection_layer_token_iter;
mod from_connection_layer_token;
use alloc::{string::String, vec::Vec};

use from_connection_layer_token::FromConnectionLayer;
use geometric_traits::prelude::*;
use molecular_formulas::{BaselineDigit, InChIFormula, MolecularFormula, try_fold_number};

use crate::errors::{AtomConnectionTokenError, Error};

impl FromStrWithContext for AtomConnectionLayer {
    type Context<'a> = &'a InChIFormula;
    type Input<'a> = &'a str;
    type Idx = u16;
    fn from_str_with_context(
        input: Self::Input<'_>,
        context: Self::Context<'_>,
    ) -> Result<Self, Error<Self::Idx>> {
        let Some(s) = input.strip_prefix(Self::PREFIX) else {
            return Err(Error::MissingInchiPrefix);
        };

        // If there are multiple molecules in the molecular formula, we need to
        // split the atom connections layer at the ';' character
        let mut subformulas = context.subformulas();
        let mut molecular_graphs = Vec::with_capacity(context.number_of_mixtures());
        for molecular_graph_input in s.split(';') {
            let mut molecular_graph_chars = molecular_graph_input.chars().peekable();

            let (number_of_repetitions, text) = if let Some(Ok(repetitions)) =
                try_fold_number::<u32, BaselineDigit, _>(&mut molecular_graph_chars)
                && molecular_graph_chars.next() == Some('*')
            {
                let text = molecular_graph_input.split_once('*').map_or("", |(_, rest)| rest);
                (repetitions, text)
            } else {
                molecular_graph_chars = molecular_graph_input.chars().peekable();
                (1, molecular_graph_input)
            };

            let Some(mut subformula) = subformulas.next() else {
                return Err(Error::ComponentCountMismatch {
                    layer: Self::PREFIX,
                    formula_components: context.number_of_mixtures(),
                });
            };

            let mut component = AtomConnectionComponent {
                graph: MolecularGraph::from_str_with_context(
                    molecular_graph_chars.clone(),
                    &subformula,
                )?,
                text: String::from(text),
            };

            // A repeated segment is parsed again for each component with a
            // different formula, so that its atom numbers are checked against
            // that component.
            for _ in 1..number_of_repetitions {
                let Some(next_subformula) = subformulas.next() else {
                    return Err(Error::ComponentCountMismatch {
                        layer: Self::PREFIX,
                        formula_components: context.number_of_mixtures(),
                    });
                };
                let next = if next_subformula == subformula {
                    component.clone()
                } else {
                    AtomConnectionComponent {
                        graph: MolecularGraph::from_str_with_context(
                            molecular_graph_chars.clone(),
                            &next_subformula,
                        )?,
                        text: String::from(text),
                    }
                };
                molecular_graphs.push(core::mem::replace(&mut component, next));
                subformula = next_subformula;
            }
            molecular_graphs.push(component);
        }

        if subformulas.next().is_some() {
            return Err(Error::ComponentCountMismatch {
                layer: Self::PREFIX,
                formula_components: context.number_of_mixtures(),
            });
        }

        Ok(molecular_graphs)
    }
}

impl FromStrWithContext for MolecularGraph<u16> {
    type Context<'a> = &'a InChIFormula;
    type Input<'a> = core::iter::Peekable<Chars<'a>>;
    type Idx = u16;
    fn from_str_with_context(
        input: Self::Input<'_>,
        context: Self::Context<'_>,
    ) -> Result<Self, Error<Self::Idx>> {
        // Heavy atoms come first, then the bridging hydrogens, so every atom
        // number stays within the component's atoms, hydrogens included.
        let heavy_atoms = context.number_of_non_hydrogens();
        let mut edges: Vec<(Self::Idx, Self::Idx)> =
            Vec::from_connection_layer_token(input, context.number_of_elements())?;
        edges.sort_unstable();
        if let Some(pair) = edges.windows(2).find(|pair| pair[0] == pair[1]) {
            let (left, right) = pair[0];
            return Err(AtomConnectionTokenError::RepeatedBond(left + 1, right + 1).into());
        }

        let numbered_atoms = edges
            .iter()
            .map(|&(_, right)| usize::from(right) + 1)
            .max()
            .map_or(heavy_atoms, |highest| highest.max(heavy_atoms));
        if heavy_atoms > 0 {
            for atom in heavy_atoms..numbered_atoms {
                let bonds = edges
                    .iter()
                    .filter(|&&(left, right)| {
                        usize::from(left) == atom || usize::from(right) == atom
                    })
                    .count();
                if bonds < 2 {
                    let number = Self::Idx::try_from(atom + 1)?;
                    return Err(AtomConnectionTokenError::NonBridgingHydrogen(number).into());
                }
            }
        }
        let vocab_size = Self::Idx::try_from(numbered_atoms)?;

        let edges: SymmetricCSR2D<CSR2D<Self::Idx, Self::Idx, Self::Idx>> =
            MolcularGraphEdgesBuilder::default()
                .expected_number_of_edges(Self::Idx::try_from(edges.len())?)
                .expected_shape(vocab_size)
                .edges(edges.into_iter())
                .build()
                .expect("sorted edges without self-loops or repeated bonds always build");

        Ok(MolecularGraph::from((vocab_size, edges)))
    }
}

impl PrefixFromStrWithContext for AtomConnectionLayer {}

/// Type alias for a generic undirected edges list builder.
pub type MolcularGraphEdgesBuilder<EdgeIterator, AtomIdx, EdgeIdx> =
    GenericUndirectedMonopartiteEdgesBuilder<
        EdgeIterator,
        UpperTriangularCSR2D<CSR2D<EdgeIdx, AtomIdx, AtomIdx>>,
        SymmetricCSR2D<CSR2D<EdgeIdx, AtomIdx, AtomIdx>>,
    >;
