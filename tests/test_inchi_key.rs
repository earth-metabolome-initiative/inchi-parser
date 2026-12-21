//! Case table for parsing full InChIKeys.

use inchi_parser::{errors::InChIKeyError, inchi_key::InChIKey};

const CASES: &[(&str, Result<(), InChIKeyError>)] = &[
    // Caffeine.
    ("RYYVLZVUVIJVGH-UHFFFAOYSA-N", Ok(())),
    // D-glucopyranose.
    ("WQZGKKKJIJFFOK-GASJEMHNSA-N", Ok(())),
    (
        "ryyvlzvuvijvgh-uhfffaoysa-n",
        Err(InChIKeyError::InvalidCharacter { index: 0, character: 'r' }),
    ),
    ("RYYVLZVUVIJVGH-UHFFFAOYSA", Err(InChIKeyError::Length(25))),
    ("RYYVLZVUVIJVG-UHFFFAOYSA-N", Err(InChIKeyError::Length(26))),
    ("RYYVLZVUVIJVGH-UHFFFAOYS-N", Err(InChIKeyError::Length(26))),
    ("RYYVLZVUVIJVGH-UHFFFAOYSA-NN", Err(InChIKeyError::Length(28))),
    (
        "RYYVLZVUVIJVGH-UHFFFAOY5A-N",
        Err(InChIKeyError::InvalidCharacter { index: 23, character: '5' }),
    ),
    (" RYYVLZVUVIJVGH-UHFFFAOYSA-N", Err(InChIKeyError::Length(28))),
    ("", Err(InChIKeyError::Length(0))),
    ("RYYVLZVUVIJVGHXUHFFFAOYSA-N", Err(InChIKeyError::MissingHyphen { index: 14 })),
    ("RYYVLZVUVIJVGH-UHFFFAOYSAXN", Err(InChIKeyError::MissingHyphen { index: 25 })),
    (
        "RYYVLZVUVIJVG-HUHFFFAOYSA-N",
        Err(InChIKeyError::InvalidCharacter { index: 13, character: '-' }),
    ),
    // 27 bytes, the É taking two of them.
    (
        "ÉYVLZVUVIJVGH-UHFFFAOYSA-N",
        Err(InChIKeyError::InvalidCharacter { index: 0, character: 'É' }),
    ),
];

#[test]
fn inchi_key_case_table() {
    for (input, expected) in CASES {
        let parsed = input.parse::<InChIKey>();
        assert_eq!(parsed.map(|_| ()), *expected, "input {input:?}");
    }
}

#[test]
fn inchi_keys_order_as_their_strings() -> Result<(), InChIKeyError> {
    let mut strings = [
        "WQZGKKKJIJFFOK-GASJEMHNSA-N",
        "RYYVLZVUVIJVGH-UHFFFAOYSA-N",
        "RYYVLZVUVIJVGH-UHFFFAOYSA-M",
        "RYYVLZVUVIJVGH-AHFFFAOYSA-N",
    ];
    let mut keys =
        strings.map(str::parse::<InChIKey>).into_iter().collect::<Result<Vec<_>, _>>()?;
    strings.sort_unstable();
    keys.sort_unstable();
    assert_eq!(keys.iter().map(InChIKey::as_str).collect::<Vec<_>>(), strings);
    Ok(())
}

#[test]
fn inchi_key_round_trips_through_display_and_as_str() -> Result<(), InChIKeyError> {
    let caffeine = "RYYVLZVUVIJVGH-UHFFFAOYSA-N";
    let key: InChIKey = caffeine.parse()?;
    assert_eq!(key.as_str(), caffeine);
    assert_eq!(key.to_string(), caffeine);
    Ok(())
}

const CAFFEINE: &str = "InChI=1S/C8H10N4O2/c1-10-4-9-6-5(10)7(13)12(3)8(14)11(6)2/h4H,1-3H3";

#[test]
fn caffeine_key_from_inchi() {
    let key = InChIKey::from_inchi(CAFFEINE).unwrap();
    assert_eq!(key.as_str(), "RYYVLZVUVIJVGH-UHFFFAOYSA-N");
    assert_eq!(key.skeleton_block(), "RYYVLZVUVIJVGH");
    assert_eq!(key.stereo_isotope_block(), "UHFFFAOY");
}

#[test]
fn unparsable_text_returns_the_parse_error() {
    let text = "InChI=1S/C8H10N4O2/c1-10-4-9-6-5(10)7(13)12(3)8(14)11(6)2/h4H,1-3H3 ";
    let expected = text.parse::<inchi_parser::inchi::InChI>().unwrap_err();
    assert_eq!(InChIKey::from_inchi(text).unwrap_err(), expected);
}

#[test]
fn isotopic_stereo_changes_the_stereo_isotope_block() {
    let base = "InChI=1S/C9H18O/c1-5-7(2)8(3)6-9(4)10/h9-10H,5-6H2,1-4H3/b8-7-/t9-/m0/s1/i10D";
    let with_stereo = InChIKey::from_inchi(&format!("{base}/b8-7+/t9+/m1/s1")).unwrap();
    let without = InChIKey::from_inchi(base).unwrap();
    assert_eq!(with_stereo.skeleton_block(), without.skeleton_block());
    assert_ne!(with_stereo.stereo_isotope_block(), without.stereo_isotope_block());
}

const GLYCINE: &str = "InChI=1S/C2H5NO2/c3-1-2(4)5/h1,3H2,(H,4,5)";

const INCHI_TO_KEY: &[(&str, &str)] = &[
    // Alanine, stereo layer.
    ("InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m0/s1", "QNAYBMKLOCPYGJ-REOHCLBHSA-N"),
    // Heavy water, isotopic layer with its own /h.
    ("InChI=1S/H2O/h1H2/i/hD2", "XLYOFNOQVPJJNP-ZSJDYOACSA-N"),
    // Ethanol-1-d, isotopic layer.
    ("InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3/i1D", "LFQSCWFLJHTTHZ-MICDWDOJSA-N"),
    ("InChI=1S/C2H5NO2/c3-1-2(4)5/h1,3H2,(H,4,5)/p-1", "DHMQDGOQFOQNFH-UHFFFAOYSA-M"),
    ("InChI=1S/C2H5NO2/c3-1-2(4)5/h1,3H2,(H,4,5)/p+1", "DHMQDGOQFOQNFH-UHFFFAOYSA-O"),
    ("InChI=1S/ClH.Na/h1H;/q;+1/p-1", "FAPWRFPIFSIZLT-UHFFFAOYSA-M"),
    // Proton only: no `/` before `p`, so no flag is split off.
    ("InChI=1S/p+1", "GPRLSGONYQIRFK-UHFFFAOYSA-N"),
    // Deuteron: isotopic layer with an empty body.
    ("InChI=1S/p+1/i/hD", "GPRLSGONYQIRFK-DYCDLGHISA-N"),
];

#[test]
fn inchi_to_key_case_table() {
    for (inchi, key) in INCHI_TO_KEY {
        assert_eq!(InChIKey::from_inchi(inchi).unwrap().as_str(), *key, "input {inchi:?}");
    }
}

#[test]
fn protonation_beyond_twelve_gives_flag_a() {
    let neutral = InChIKey::from_inchi(GLYCINE).unwrap();
    for sign in ["+", "-"] {
        let key = InChIKey::from_inchi(&format!("{GLYCINE}/p{sign}13")).unwrap();
        assert_eq!(key.as_str().as_bytes()[26], b'A', "sign {sign}");
        assert_eq!(key.as_str()[..25], neutral.as_str()[..25], "sign {sign}");
    }
}
