//! `Display` writes a parsed InChI back as the same string.

use inchi_parser::inchi::InChI;

/// Standard InChIs from PubChem, unless marked otherwise, each covering a
/// layer or a writing rule.
const ROUND_TRIP: &[&str] = &[
    "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3",
    "InChI=1S/C6H12O6/c7-1-3(9)5(11)6(12)4(10)2-8/h1,3-6,8-12H,2H2/t3-,4+,5+,6+/m0/s1",
    // Mobile hydrogens, with a negative charge, and a proton layer.
    "InChI=1S/C6H9N3O3/c7-5(6(11)12)2-1-4(10)3-9-8/h3,5H,1-2,7H2,(H-,10,11,12)/p+1",
    "InChI=1S/C11H14NO9P/c13-8-7(5-20-22(17,18)19)21-10(9(8)14)12-3-1-2-6(4-12)11(15)16/h1-4,7-10,13-14H,5H2,(H2-,15,16,17,18,19)/p+1",
    "InChI=1S/AsH3O4/c2-1(3,4)5/h(H3,2,3,4,5)/p-2",
    // `N*` multipliers: identical segments of different formulas are joined,
    // except in /c and /h, where the components also need the same number of
    // atoms (13 and 12 atoms below, so `1-10H;1-10H` stays apart).
    "InChI=1S/2ClH.2H2N.Pt/h2*1H;2*1H2;/q;;2*-1;+4/p-2",
    "InChI=1S/2C4H10O2/c1-4(5)3-6-2;1-4(3-5)6-2/h2*4-5H,3H2,1-2H3",
    "InChI=1S/C6H6O2.C6H4O2/c2*7-5-1-2-6(8)4-3-5/h1-4,7-8H;1-4H",
    "InChI=1S/BrH.ClH.Pb/h2*1H;/q;;+2/p-2",
    "InChI=1S/2NO3.2H2N.2H2O.Pt/c2*2-1(3)4;;;;;/h;;4*1H2;/q4*-1;;;+4",
    "InChI=1S/C12H10O.C12H10/c1-3-7-11(8-4-1)13-12-9-5-2-6-10-12;1-3-7-11(8-4-1)12-9-5-2-6-10-12/h1-10H;1-10H",
    // H2 numbers one atom, like ClH, so their identical /h segments join.
    "InChI=1S/C7H15N3O.ClH.H2/c1-9(2)7(11)10-5-3-8-4-6-10;;/h8H,3-6H2,1-2H3;2*1H/p-1",
    "InChI=1S/2C10H12/c2*1-3-9(2)10-7-5-4-6-8-10/h2*3-8H,1-2H3/b9-3+;9-3-",
    "InChI=1S/C15H11I4NO4.C15H12I3NO4.2Na/c16-8-4-7(5-9(17)13(8)21)24-14-10(18)1-6(2-11(14)19)3-12(20)15(22)23;16-9-6-8(1-2-13(9)20)23-14-10(17)3-7(4-11(14)18)5-12(19)15(21)22;;/h1-2,4-5,12,21H,3,20H2,(H,22,23);1-4,6,12,20H,5,19H2,(H,21,22);;/q;;2*+1/p-2/t2*12-;;/m00../s1",
    // One /m character per component, `.` for a component without stereo.
    "InChI=1S/2C20H24N2O2.H2O4S/c2*1-3-13-12-22-9-7-14(13)10-19(22)20(23)16-6-8-21-18-5-4-15(24-2)11-17(16)18;1-5(2,3)4/h2*3-6,8,11,13-14,19-20,23H,1,7,9-10,12H2,2H3;(H2,1,2,3,4)/t2*13-,14?,19+,20-;/m00./s1",
    "InChI=1S/C6H8O4.C5H14N2.Pt/c7-4(8)6(5(9)10)2-1-3-6;1-5(4-7)2-3-6;/h1-3H2,(H,7,8)(H,9,10);5H,2-4,6-7H2,1H3;/t;5-;/m.1./s1",
    // Isotope layer, its exchangeable hydrogens and its stereo.
    "InChI=1S/Fe/i1-1",
    "InChI=1S/H2O/h1H2/i/hD2",
    "InChI=1S/CH5N.ClH/c1-2;/h2H2,1H3;1H/i1D3;/hD3",
    "InChI=1S/C5H10/c1-4-5(2)3/h4H,1-3H3/i2D3/b5-4-",
    "InChI=1S/C6H14O6/c7-1-3(9)5(11)6(12)4(10)2-8/h3-12H,1-2H2/t3-,4+,5-,6-/m1/s1/i3+2/t3-,4+,5+,6+/m0",
    // Isotopic `m`, the stereo of the main layer for that component.
    "InChI=1S/C11H13NO4.C6H13NO2/c13-10(14)7-12-9(11(15)16)6-8-4-2-1-3-5-8;1-4(2)3-5(7)6(8)9/h1-5,9,12H,6-7H2,(H,13,14)(H,15,16);4-5H,3,7H2,1-2H3,(H,8,9)/t9-;5-/m00/s1/i7D;/t7?,9-;m",
    // Bridging hydrogens and proton-only InChIs.
    "InChI=1S/B2H6/c1-3-2-4-1/h1-2H2",
    "InChI=1S/p+1",
    "InChI=1S/p+1/i/hD",
];

#[test]
fn test_display_writes_the_parsed_string_back() {
    for &inchi in ROUND_TRIP {
        let parsed: InChI = inchi.parse().unwrap_or_else(|error| panic!("{inchi}: {error}"));
        assert_eq!(parsed.to_string(), inchi);
    }
}

#[test]
fn test_isotopic_abbreviation_runs_use_a_count() {
    // Constructed: both components of the isotopic /b equal the main layer's.
    let inchi = "InChI=1S/2C4H8/c2*1-3-4-2/h2*3-4H,1-2H3/b2*4-3+/i1D;/b2m";
    let parsed: InChI = inchi.parse().unwrap_or_else(|error| panic!("{inchi}: {error}"));
    assert_eq!(parsed.to_string(), inchi);
}
