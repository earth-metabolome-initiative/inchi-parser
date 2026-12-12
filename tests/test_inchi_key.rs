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
