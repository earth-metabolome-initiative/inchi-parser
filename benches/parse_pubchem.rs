//! Criterion benchmarks for parsing and displaying PubChem InChIs.
//!
//! `pubchem_sample.txt.gz` holds every 12000th InChI of PubChem's
//! `CID-InChI-Key.gz` (Last-Modified 2026-12-12, 125,089,891 entries), 10,425
//! InChIs one per line, made with
//!
//! ```bash
//! curl -s https://ftp.ncbi.nlm.nih.gov/pubchem/Compound/Extras/CID-InChI-Key.gz \
//!   | gunzip | awk -F'\t' 'NR % 12000 == 1 {print $2}' | gzip -9 -n > pubchem_sample.txt.gz
//! ```

use std::{
    fs::File,
    hint::black_box,
    io::{BufRead, BufReader},
};

use criterion::{Criterion, Throughput, criterion_group, criterion_main};
use flate2::read::GzDecoder;
use inchi_parser::inchi::InChI;

fn load_sample() -> Vec<String> {
    let file = File::open(concat!(env!("CARGO_MANIFEST_DIR"), "/benches/pubchem_sample.txt.gz"))
        .expect("the PubChem sample is committed next to this benchmark");
    BufReader::new(GzDecoder::new(file))
        .lines()
        .map(|line| line.expect("the PubChem sample is valid gzip text"))
        .collect()
}

fn pubchem(criterion: &mut Criterion) {
    let sample = load_sample();
    let parsed: Vec<InChI> = sample
        .iter()
        .map(|inchi| inchi.parse().unwrap_or_else(|error| panic!("{inchi}: {error}")))
        .collect();

    let mut group = criterion.benchmark_group("pubchem");
    group.throughput(Throughput::Elements(
        u64::try_from(sample.len()).expect("the sample length fits in u64"),
    ));
    group.bench_function("parse", |bencher| {
        bencher.iter(|| {
            for inchi in &sample {
                black_box(black_box(inchi.as_str()).parse::<InChI>().is_ok());
            }
        });
    });
    group.bench_function("display", |bencher| {
        bencher.iter(|| {
            for inchi in &parsed {
                black_box(black_box(inchi).to_string());
            }
        });
    });
    group.finish();
}

criterion_group!(benches, pubchem);
criterion_main!(benches);
