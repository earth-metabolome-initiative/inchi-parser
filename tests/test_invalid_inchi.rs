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
fn test_self_loop_comma() {
    let inchi_str = "InChI=1S/C16H25NS/c1-12(2)13-7-5-8-15(3)9-6-10-16(4,16(13)15)17-11-18/h13-14H,1,5-10H2,2-4H3/t13-,14-,15+,16-/m1/s1";
    let result = inchi_str.parse::<InChI>();
    assert_eq!(
        result,
        Err(Error::AtomConnectionTokenError(AtomConnectionTokenError::SelfLoopDetected(16)))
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
    assert_eq!(result, Err(Error::UnrecognizedLayerPrefix('x')));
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
    assert!(
        matches!(result, Err(Error::FormulaAndConnectionLayerMixtureMismatch(_))),
        "Should error when formula has more components than /h layer: {result:?}"
    );
}

#[test]
fn test_unknown_trailing_segment_is_rejected() {
    let result = "InChI=1S/CH4/h1H4/zzz".parse::<InChI>();
    assert!(matches!(result, Err(Error::UnrecognizedLayerPrefix('z'))), "{result:?}");
}

#[test]
fn test_tetrahedral_before_double_bond_is_rejected() {
    let result = "InChI=1S/C4H8/c1-3-4-2/h3-4H,1-2H3/t3-/b4-3+".parse::<InChI>();
    assert!(matches!(result, Err(Error::UnrecognizedLayerPrefix('b'))), "{result:?}");
}

#[test]
fn test_charge_after_proton_is_rejected() {
    let result = "InChI=1S/Na/q+1/p+1".parse::<InChI>();
    assert!(result.is_ok(), "{result:?}");
    let result = "InChI=1S/Na/p+1/q+1".parse::<InChI>();
    assert!(matches!(result, Err(Error::UnrecognizedLayerPrefix('q'))), "{result:?}");
}

#[test]
fn test_fixed_h_layer_is_rejected() {
    let result = "InChI=1S/CH4/h1H4/f/h1H4".parse::<InChI>();
    assert!(matches!(result, Err(Error::UnrecognizedLayerPrefix('f'))), "{result:?}");
}

#[test]
fn test_reconnected_layer_is_rejected() {
    let result = "InChI=1S/CH4/h1H4/r/c1".parse::<InChI>();
    assert!(matches!(result, Err(Error::UnrecognizedLayerPrefix('r'))), "{result:?}");
}

#[test]
fn test_trailing_whitespace_is_rejected() {
    for s in [
        "InChI=1S/CH4/h1H4 ",
        "InChI=1S/CH4 ",
        "InChI=1S/CH4/h1H4\n",
        "InChI=1S/C6H8O6/c7-1-2(8)5-3(9)4(10)6(11)12-5/h2,5,7-10H,1H2/t2-,5+/m0/s1 ",
        "InChI=1S/p+1 ",
    ] {
        assert!(s.parse::<InChI>().is_err(), "{s:?} should be rejected");
    }
}

#[test]
fn test_trailing_slash_is_rejected() {
    for s in ["InChI=1S/CH4/", "InChI=1S/CH4/h1H4/", "InChI=1S/p+1/"] {
        assert!(s.parse::<InChI>().is_err(), "{s:?} should be rejected");
    }
}

#[test]
fn test_proton_only_still_parses() {
    assert!("InChI=1S/p+1".parse::<InChI>().is_ok());
}

#[test]
fn test_zero_charge_and_proton_rejected() {
    for s in [
        "InChI=1S/O/h1H2/q+0",
        "InChI=1S/O/h1H2/q-0",
        "InChI=1S/ClH.Na/h1H;/q;+0",
        "InChI=1S/O/h1H2/p",
        "InChI=1S/O/h1H2/p+0",
        "InChI=1S/O/h1H2/p-0",
    ] {
        assert!(s.parse::<InChI>().is_err(), "{s} should be rejected");
    }
}

#[test]
fn test_all_empty_charge_parts_rejected() {
    for s in ["InChI=1S/O/h1H2/q", "InChI=1S/ClH.Na/h1H;/q;", "InChI=1S/ClH.Na/h1H;/q"] {
        assert!(s.parse::<InChI>().is_err(), "{s} should be rejected");
    }
}

#[test]
fn test_proton_only_isotopic_body_rejected() {
    for s in ["InChI=1S/p+1/i1+1/hD", "InChI=1S/p+1/ixyz", "InChI=1S/p+1/i", "InChI=1S/p+1/i/"] {
        assert!(s.parse::<InChI>().is_err(), "{s} should be rejected");
    }
}

#[test]
fn test_isotopic_stereo_out_of_order_rejected() {
    let base = "InChI=1S/C9H18O/c1-5-7(2)8(3)6-9(4)10/h9-10H,5-6H2,1-4H3/b8-7-/t9-/m0/s1/i10D";
    for tail in ["/t9+/b8-7+", "/m1/t9+", "/s1/m1", "/t9+/m1/s1/b8-7+"] {
        let s = format!("{base}{tail}");
        assert!(s.parse::<InChI>().is_err(), "{s} should be rejected");
    }
}

#[test]
fn test_m_shorthand_rejected_in_plain_stereo_layer() {
    // `m` only abbreviates "same as the plain Stereo layer"; the plain layer
    // has nothing to copy.
    let inchi_str = "InChI=1S/C2H6O.C2H6O/c1-2-3;1-2-3/h3H,2H2,1H3;3H,2H2,1H3/t2-;m";
    assert!(matches!(inchi_str.parse::<InChI>(), Err(Error::InvalidStereoValue('m'))));
}

#[test]
fn test_m_shorthand_rejected_without_plain_sublayer() {
    // The plain Stereo layer has a `/t` but no `/b`, so a `/b` `m` copies
    // nothing.
    let inchi_str = "InChI=1S/C2H6O.C2H6O/c1-2-3;1-2-3/h3H,2H2,1H3;3H,2H2,1H3/t2-;/m0/s1/i3D;/bm;";
    assert!(matches!(inchi_str.parse::<InChI>(), Err(Error::InvalidStereoValue('m'))));
    // No plain Stereo layer at all.
    let inchi_str = "InChI=1S/C2H6O.C2H6O/c1-2-3;1-2-3/h3H,2H2,1H3;3H,2H2,1H3/i3D;/tm;";
    assert!(matches!(inchi_str.parse::<InChI>(), Err(Error::InvalidStereoValue('m'))));
}
