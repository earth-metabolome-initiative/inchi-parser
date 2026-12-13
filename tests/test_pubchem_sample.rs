//! Parses the committed PubChem sample, every 12000th InChI of PubChem's
//! `CID-InChI-Key` file (see `benches/parse_pubchem.rs`), and checks that each
//! displays as the same string.

use std::{
    fs::File,
    io::{BufRead, BufReader},
};

use flate2::read::GzDecoder;
use inchi_parser::inchi::InChI;

#[test]
fn test_pubchem_sample_parses_and_displays_unchanged() {
    let file = File::open(concat!(env!("CARGO_MANIFEST_DIR"), "/benches/pubchem_sample.txt.gz"))
        .expect("the PubChem sample is committed under benches");
    let mut checked = 0usize;
    let mut failures = Vec::new();
    for line in BufReader::new(GzDecoder::new(file)).lines() {
        let inchi = line.expect("the PubChem sample is valid gzip text");
        checked += 1;
        match inchi.parse::<InChI>() {
            Ok(parsed) if parsed.to_string() == inchi => {}
            Ok(parsed) => failures.push(format!("{inchi} displayed as {parsed}")),
            Err(error) => failures.push(format!("{inchi}: {error}")),
        }
    }
    assert_eq!(checked, 10_425);
    assert!(
        failures.is_empty(),
        "{} failures, first: {:?}",
        failures.len(),
        &failures[..3.min(failures.len())]
    );
}
