//! Module defining the structure of the atom connection layer

use alloc::{string::String, vec::Vec};

use geometric_traits::prelude::*;

use crate::traits::prefix::Prefix;
/// A molecular graph that is undirected.
pub type MolecularGraph<Idx> = GenericGraph<Idx, SymmetricCSR2D<CSR2D<Idx, Idx, Idx>>>;

/// One component of the atom connection layer: its bond graph, and its text,
/// which `Display` writes back since the graph does not record the order in
/// which InChI traverses the bonds.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct AtomConnectionComponent {
    /// The bonds between the numbered atoms.
    pub(crate) graph: MolecularGraph<u16>,
    /// The component's connection text, without multiplier.
    pub(crate) text: String,
}

/// The atom connection layer, one entry per formula component.
pub(crate) type AtomConnectionLayer = Vec<AtomConnectionComponent>;

impl Prefix for AtomConnectionLayer {
    const PREFIX: char = 'c';
}
