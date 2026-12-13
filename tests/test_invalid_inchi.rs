//! Tests for invalid InChI strings

use inchi_parser::{
    errors::{AtomConnectionTokenError, Error, HydrogenLayerTokenError},
    inchi::InChI,
};
use molecular_formulas::errors::ParserError;

#[test]
fn test_missing_inchi_prefix() {
    let inchi_str = "1S/C2H6O/c1-2-3/h3H,2H2,1H3"; // Missing "InChI=" prefix
    let result = inchi_str.parse::<InChI>();
    assert!(matches!(result, Err(Error::MissingInchiPrefix)));
}

#[test]
fn test_missing_version_prefix() {
    let inchi_str = "InChI=/C2H6O/c1-2-3/h3H,2H2,1H3"; // Missing version prefix
    let result = inchi_str.parse::<InChI>();
    assert!(matches!(result, Err(Error::MissingVersionPrefix)));
}

#[test]
fn test_missing_forward_slash() {
    let inchi_str = "InChI=1SC2H6O/c1-2-3/h3H,2H2,1H3"; // Missing '/' after version
    let result = inchi_str.parse::<InChI>();
    assert!(matches!(result, Err(Error::MissingForwardSlash(_))));
}

#[test]
fn test_formula_only_inchi() {
    // A formula-only InChI (no /c or /h layers) is valid.
    let inchi_str = "InChI=1S/C2H6O";
    let result = inchi_str.parse::<InChI>();
    assert!(result.is_ok(), "Formula-only InChI should parse successfully: {result:?}");
}

#[test]
fn test_not_hill_sorted() {
    let inchi_str = "InChI=1S/C2OH6/";
    let result = inchi_str.parse::<InChI>();
    assert!(matches!(result, Err(Error::MolecularFormulaParserError(ParserError::NotHillOrdered))));
}

#[test]
fn test_unbalanced_parenthesis() {
    let inchi_str = "InChI=1S/C2H6O/c1)/";
    let result = inchi_str.parse::<InChI>();
    assert_eq!(
        result,
        Err(Error::AtomConnectionTokenError(
            AtomConnectionTokenError::ClosingBracketBeforeOpeningBracket
        ))
    );
}

#[test]
fn test_unclosed_branch() {
    for inchi in [
        "InChI=1S/C2H6/c1(2",
        "InChI=1S/C3H8/c1-2(3",
        "InChI=1S/C3H8/c1(2,3",
        "InChI=1S/C4H10/c1(2(3)4",
        "InChI=1S/C2H6/c1(2/h1-2H3",
    ] {
        assert_eq!(
            inchi.parse::<InChI>(),
            Err(Error::AtomConnectionTokenError(AtomConnectionTokenError::UnclosedBranch)),
            "{inchi}"
        );
    }
}

#[test]
fn test_inverted_stereo_needs_one_value_per_component() {
    for (inchi, formula_components) in [
        ("InChI=1S/C4H10O/c1-3-4(2)5/h4-5H,3H2,1-2H3/t4-/m00/s1", 1),
        ("InChI=1S/C4H10O/c1-3-4(2)5/h4-5H,3H2,1-2H3/t4-/m0./s1", 1),
        ("InChI=1S/C4H10O/c1-3-4(2)5/h4-5H,3H2,1-2H3/t4-/m/s1", 1),
        ("InChI=1S/2C4H10O/c2*1-3-4(2)5/h2*4-5H,3H2,1-2H3/t2*4-/m0/s1", 2),
    ] {
        assert_eq!(
            inchi.parse::<InChI>(),
            Err(Error::ComponentCountMismatch { layer: 'm', formula_components }),
            "{inchi}"
        );
    }
}

#[test]
fn test_proton_layer_without_count() {
    let result = "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3/p".parse::<InChI>();
    assert_eq!(result, Err(Error::EmptyLayer));
}

#[test]
fn test_self_loop_comma() {
    let inchi_str = "InChI=1S/C16H25NS/c1-12(2)13-7-5-8-15(3)9-6-10-16(4,16(13)15)17-11-18/h13-14H,1,5-10H2,2-4H3/t13-,14-,15+,16-/m1/s1";
    let result = inchi_str.parse::<InChI>();
    assert_eq!(
        result,
        Err(Error::AtomConnectionTokenError(AtomConnectionTokenError::SelfLoopDetected(16)))
    );
}

#[test]
fn test_repeated_bond_dash() {
    let result = "InChI=1S/C2H6O/c1-2-1".parse::<InChI>();
    assert_eq!(
        result,
        Err(Error::AtomConnectionTokenError(AtomConnectionTokenError::RepeatedBond(1, 2)))
    );
}

#[test]
fn test_repeated_bond_branch_reports_lower_atom_first() {
    let result = "InChI=1S/C3H8O/c1-2-3(4)2".parse::<InChI>();
    assert_eq!(
        result,
        Err(Error::AtomConnectionTokenError(AtomConnectionTokenError::RepeatedBond(2, 3)))
    );
}

#[test]
fn test_connection_atom_beyond_formula() {
    // CH4O has 2 heavy atoms and 4 hydrogens, so atom numbers stop at 6.
    let result = "InChI=1S/CH4O/c1-7".parse::<InChI>();
    assert_eq!(
        result,
        Err(Error::AtomConnectionTokenError(AtomConnectionTokenError::AtomIndexOutOfBounds {
            index: 7,
            num_atoms: 6,
        }))
    );
}

#[test]
fn test_connection_hydrogen_bonded_once_is_not_bridging() {
    // Atom 3 can only be a hydrogen, and the connection layer lists a hydrogen
    // only when it bridges two or more atoms.
    let result = "InChI=1S/CH4O/c1-2-3".parse::<InChI>();
    assert_eq!(
        result,
        Err(Error::AtomConnectionTokenError(AtomConnectionTokenError::NonBridgingHydrogen(3)))
    );
}

#[test]
fn test_isotope_atom_beyond_bridging_hydrogens() {
    // Diborane numbers its two bridging hydrogens 3 and 4.
    let result = "InChI=1S/B2H6/c1-3-2-4-1/h1-2H2/i5+1".parse::<InChI>();
    assert_eq!(result, Err(Error::AtomIndexOutOfBounds { layer: 'i', index: 5, num_atoms: 4 }));
}

#[test]
fn test_tetrahedral_atom_beyond_formula() {
    let result = "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3/t99-".parse::<InChI>();
    assert_eq!(result, Err(Error::AtomIndexOutOfBounds { layer: 't', index: 99, num_atoms: 3 }));
}

#[test]
fn test_double_bond_atom_beyond_formula() {
    let result = "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3/b2-60+".parse::<InChI>();
    assert_eq!(result, Err(Error::AtomIndexOutOfBounds { layer: 'b', index: 60, num_atoms: 3 }));
}

#[test]
fn test_isotope_atom_beyond_formula() {
    let result = "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3/i9+1".parse::<InChI>();
    assert_eq!(result, Err(Error::AtomIndexOutOfBounds { layer: 'i', index: 9, num_atoms: 3 }));
}

#[test]
fn test_isotope_atom_bound_is_per_component() {
    // Atom 2 exists in ethanol but not in water, the second component.
    let result = "InChI=1S/C2H6O.H2O/c1-2-3;/h3H,2H2,1H3;1H2/i;2+1".parse::<InChI>();
    assert_eq!(result, Err(Error::AtomIndexOutOfBounds { layer: 'i', index: 2, num_atoms: 1 }));
}

#[test]
fn test_multiplied_hydrogen_segment_is_checked_against_each_component() {
    // Atom 2 exists in ClN, but not in H3N, the third component of `3*`.
    let result = "InChI=1S/2ClN.2H3N.Pt/h3*2H;1H3;".parse::<InChI>();
    assert_eq!(
        result,
        Err(Error::HydrogenLayerTokenError(HydrogenLayerTokenError::AtomIndexOutOfBounds {
            index: 2,
            num_atoms: 1,
        }))
    );
}

#[test]
fn test_multiplied_connection_segment_is_checked_against_each_component() {
    // In CH4, the third component of `3*`, atom 2 can only be a hydrogen with
    // a single bond.
    let result = "InChI=1S/2C2H6.CH4/c3*1-2".parse::<InChI>();
    assert_eq!(
        result,
        Err(Error::AtomConnectionTokenError(AtomConnectionTokenError::NonBridgingHydrogen(2)))
    );
}

#[test]
fn test_mobile_hydrogen_group_needs_two_atoms() {
    let one_atom = "InChI=1S/C2H4O2/c1-2(3)4/h1H3,(H,3)".parse::<InChI>();
    assert_eq!(
        one_atom,
        Err(Error::HydrogenLayerTokenError(HydrogenLayerTokenError::MobileGroupTooSmall(1)))
    );
    let no_atom = "InChI=1S/C2H4O2/c1-2(3)4/h1H3,(H,)".parse::<InChI>();
    assert_eq!(
        no_atom,
        Err(Error::HydrogenLayerTokenError(HydrogenLayerTokenError::MobileGroupTooSmall(0)))
    );
}

#[test]
fn test_hydrogen_molecule_numbers_one_atom() {
    // InChI writes H2 as atom 1 carrying one hydrogen (`/h1H`).
    let result = "InChI=1S/H2/h2H".parse::<InChI>();
    assert_eq!(
        result,
        Err(Error::HydrogenLayerTokenError(HydrogenLayerTokenError::AtomIndexOutOfBounds {
            index: 2,
            num_atoms: 1,
        }))
    );
}

#[test]
fn test_connection_component_starting_with_a_dash() {
    for inchi in
        ["InChI=1S/C2H6O/c-1-2-3/h3H,2H2,1H3", "InChI=1S/C2H6O.CH4O/c1-2-3;-1-2/h3H,2H2,1H3;2H,1H3"]
    {
        let result = inchi.parse::<InChI>();
        assert!(
            matches!(
                result,
                Err(Error::AtomConnectionTokenError(
                    AtomConnectionTokenError::IllegalStartingToken(_)
                ))
            ),
            "a dash needs an atom before it: {inchi} -> {result:?}"
        );
    }
}

#[test]
fn test_connection_layer_starting_with_a_branch() {
    let result = "InChI=1S/C2H6O/c(1-2)3".parse::<InChI>();
    assert!(
        matches!(
            result,
            Err(Error::AtomConnectionTokenError(AtomConnectionTokenError::IllegalStartingToken(_)))
        ),
        "a branch needs an atom before it: {result:?}"
    );
}

#[test]
fn test_self_loop_dash() {
    let inchi_str = "InChI=1S/C16H25NS/c1-12(2)13-7-5-5-15(3)9-6-10-16(4,16(13)15)17-11-18/h13-14H,1,5-10H2,2-4H3/t13-,14-,15+,16-/m1/s1";
    let result = inchi_str.parse::<InChI>();
    assert_eq!(
        result,
        Err(Error::AtomConnectionTokenError(AtomConnectionTokenError::SelfLoopDetected(5)))
    );
}

#[test]
fn test_self_loop_parenthesis() {
    // The string has two self-loops: `12(12)` and `5-5`.
    // The parser now encounters `12(12)` first (parenthesis-based self-loop).
    let inchi_str = "InChI=1S/C16H25NS/c1-12(12)13-7-5-5-15(3)9-6-10-16(4,16(13)15)17-11-18/h13-14H,1,5-10H2,2-4H3/t13-,14-,15+,16-/m1/s1";
    let result = inchi_str.parse::<InChI>();
    assert_eq!(
        result,
        Err(Error::AtomConnectionTokenError(AtomConnectionTokenError::SelfLoopDetected(12)))
    );
}

#[test]
fn test_h_layer_out_of_bounds_atom_index() {
    // C2H6 has 2 non-hydrogen atoms, so atom index 4 is out of bounds.
    let inchi_str = "InChI=1S/C2H6/c1-2/h4H";
    let result = inchi_str.parse::<InChI>();
    assert_eq!(
        result,
        Err(Error::HydrogenLayerTokenError(HydrogenLayerTokenError::AtomIndexOutOfBounds {
            index: 4,
            num_atoms: 2,
        }))
    );
}

#[test]
fn test_h_layer_reversed_range() {
    // Range 5-3 is invalid (start > end).
    let inchi_str = "InChI=1S/C6H12O6/c7-1-2(8)5-3(9)4(10)6(11)12-5/h5-3H";
    let result = inchi_str.parse::<InChI>();
    assert_eq!(
        result,
        Err(Error::HydrogenLayerTokenError(HydrogenLayerTokenError::InvalidRange(5, 3)))
    );
}

#[test]
fn test_unrecognized_layer_prefix() {
    // "xGARBAGE" is not a known layer prefix.
    let inchi_str = "InChI=1S/CH4/xGARBAGE";
    let result = inchi_str.parse::<InChI>();
    assert_eq!(result, Err(Error::UnexpectedLayer('x')));
}

#[test]
fn test_fixed_hydrogen_layer_is_not_standard() {
    let result = "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3/f!!garbage".parse::<InChI>();
    assert_eq!(result, Err(Error::UnexpectedLayer('f')));
}

#[test]
fn test_reconnected_layer_is_not_standard() {
    let result = "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3/r%%".parse::<InChI>();
    assert_eq!(result, Err(Error::UnexpectedLayer('r')));
}

#[test]
fn test_isotopic_stereo_layer_is_parsed() {
    let result = "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3/i1D/tzz".parse::<InChI>();
    assert_eq!(result, Err(Error::InvalidStereoValue('z')));
}

#[test]
fn test_same_as_main_abbreviation_is_isotopic_only() {
    let result = "InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/tm".parse::<InChI>();
    assert_eq!(result, Err(Error::InvalidStereoValue('m')));
}

#[test]
fn test_repeated_hydrogen_layer() {
    let result = "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3/h3H".parse::<InChI>();
    assert_eq!(result, Err(Error::UnexpectedLayer('h')));
}

#[test]
fn test_repeated_tetrahedral_layer() {
    let result = "InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m0/s1/t2+".parse::<InChI>();
    assert_eq!(result, Err(Error::UnexpectedLayer('t')));
}

#[test]
fn test_connection_layer_after_hydrogen_layer() {
    let result = "InChI=1S/C2H6O/h3H,2H2,1H3/c1-2-3".parse::<InChI>();
    assert_eq!(result, Err(Error::UnexpectedLayer('c')));
}

#[test]
fn test_hydrogen_layer_after_charge_layer() {
    let result = "InChI=1S/C2H6O/c1-2-3/q+1/h3H,2H2,1H3".parse::<InChI>();
    assert_eq!(result, Err(Error::UnexpectedLayer('h')));
}

#[test]
fn test_trailing_slash() {
    let result = "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3/".parse::<InChI>();
    assert_eq!(result, Err(Error::EmptyLayer));
}

#[test]
fn test_empty_layer_between_slashes() {
    let result = "InChI=1S/C2H6O/c1-2-3//h3H,2H2,1H3".parse::<InChI>();
    assert_eq!(result, Err(Error::EmptyLayer));
}

#[test]
fn test_proton_only_trailing_slash() {
    let result = "InChI=1S/p+1/".parse::<InChI>();
    assert_eq!(result, Err(Error::EmptyLayer));
}

#[test]
fn test_valid_unimplemented_layers_still_parse() {
    // InChI with charge and stereo layers should parse without error.
    let inchi_str = "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3/q+1/b2-3+";
    let result = inchi_str.parse::<InChI>();
    assert!(result.is_ok(), "Known layers after main layer should be accepted: {result:?}");
}

#[test]
fn test_formula_more_components_than_h_layer() {
    // Formula has 2 components (CH4.C2H6) but /h provides only 1.
    let inchi_str = "InChI=1S/CH4.C2H6/h1H";
    let result = inchi_str.parse::<InChI>();
    assert_eq!(result, Err(Error::ComponentCountMismatch { layer: 'h', formula_components: 2 }));
}

#[test]
fn test_charge_layer_with_more_components_than_formula_names_charge_layer() {
    let result = "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3/q+1;+1".parse::<InChI>();
    assert_eq!(result, Err(Error::ComponentCountMismatch { layer: 'q', formula_components: 1 }));
    assert_eq!(
        result.unwrap_err().to_string(),
        "The 'q' layer has a different number of components than the formula's 1"
    );
}

#[test]
fn test_atom_number_overflow_is_not_reported_as_zero() {
    let error = "InChI=1S/CH4O/c1-70000".parse::<InChI>().unwrap_err();
    assert_eq!(
        error.to_string(),
        "Atom connection tokenization error: Invalid atom index: Positive overflow occurred during numeric operation."
    );
}
