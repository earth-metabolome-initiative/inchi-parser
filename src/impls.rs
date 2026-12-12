pub(crate) mod charge_layer;
mod display;
mod from_str;
pub(crate) mod isotope_layer;
pub(crate) mod main_layer;
pub(crate) mod proton_layer;
pub(crate) mod stereochemistry_layer;

use molecular_formulas::{InChIFormula, MolecularFormula};

use crate::errors::Error;

/// Returns how many atoms the layers number in one component, the heavy atoms
/// or, in a component without heavy atoms, every atom.
pub(crate) fn numbered_atoms(subformula: &InChIFormula) -> usize {
    let heavy_atoms = subformula.number_of_non_hydrogens();
    if heavy_atoms == 0 { subformula.number_of_elements() } else { heavy_atoms }
}

/// Checks the 1-based atom number `index`, read in `layer`, against the
/// `num_atoms` atoms of its component.
pub(crate) fn check_atom_number(
    layer: char,
    index: u16,
    num_atoms: usize,
) -> Result<(), Error<u16>> {
    if usize::from(index) > num_atoms {
        return Err(Error::AtomIndexOutOfBounds { layer, index, num_atoms });
    }
    Ok(())
}
