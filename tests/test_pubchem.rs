//! Parses every InChI of PubChem's `CID-InChI-Key` file and checks that each
//! displays as the same string.
//!
//! The file, about 7.4 GB, is downloaded to `tests/CID-InChI-Key.gz` on the
//! first run:
//!
//! ```bash
//! cargo test --release --test test_pubchem -- --ignored --nocapture
//! ```

use std::{
    collections::BTreeMap,
    fs::File,
    io::{BufRead, BufReader, Write},
    path::Path,
};

use flate2::read::GzDecoder;
use inchi_parser::inchi::InChI;
use indicatif::{ProgressBar, ProgressStyle};
use tokio::io::AsyncWriteExt;

/// The URL for the PubChem CID-InChI-Key gzipped file.
const PUBCHEM_URL: &str = "https://ftp.ncbi.nlm.nih.gov/pubchem/Compound/Extras/CID-InChI-Key.gz";

/// Local file name for the downloaded PubChem data.
const PUBCHEM_FILE: &str = "tests/CID-InChI-Key.gz";

/// Report of the InChIs that failed, written next to the test.
const FAILURE_REPORT: &str = "tests/failed_inchis.txt";

/// How many examples the report keeps per kind of failure.
const EXAMPLES_PER_FAILURE: usize = 3;

#[derive(Debug, thiserror::Error)]
enum PubChemError {
    #[error("downloading {PUBCHEM_URL}")]
    Download(#[from] reqwest::Error),
    #[error("{PUBCHEM_URL} answered with HTTP status {0}")]
    Status(reqwest::StatusCode),
    #[error("reading or writing the PubChem file")]
    Io(#[from] std::io::Error),
    #[error("line {line} of {PUBCHEM_FILE} has no InChI column")]
    MissingColumn { line: u64 },
    #[error("{failures} of {checked} InChIs failed, examples in {FAILURE_REPORT}")]
    Failures { failures: u64, checked: u64 },
}

fn progress_bar(length: u64, template: &str) -> ProgressBar {
    let bar = ProgressBar::new(length);
    bar.set_style(
        ProgressStyle::default_bar()
            .template(template)
            .expect("the progress template is valid")
            .progress_chars("#>-"),
    );
    bar
}

/// Downloads the PubChem file unless it is already present, streaming it into
/// a partial file that is renamed once complete.
async fn ensure_pubchem_file(file_path: &Path) -> Result<(), PubChemError> {
    if file_path.exists() {
        println!("PubChem file already exists at {}", file_path.display());
        return Ok(());
    }

    println!("Downloading {PUBCHEM_URL}...");
    let mut response = reqwest::get(PUBCHEM_URL).await?;
    if !response.status().is_success() {
        return Err(PubChemError::Status(response.status()));
    }

    let bar = progress_bar(
        response.content_length().unwrap_or(0),
        "{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {bytes}/{total_bytes} ({bytes_per_sec}, {eta})",
    );
    let partial_path = file_path.with_extension("gz.part");
    let mut partial = tokio::fs::File::create(&partial_path).await?;
    while let Some(chunk) = response.chunk().await? {
        partial.write_all(&chunk).await?;
        bar.inc(u64::try_from(chunk.len()).expect("a chunk length fits in u64"));
    }
    partial.flush().await?;
    tokio::fs::rename(&partial_path, file_path).await?;
    bar.finish_with_message("Download complete");
    Ok(())
}

/// Parses every InChI of the file and checks its display, writing the
/// failures to [`FAILURE_REPORT`].
fn validate_pubchem_inchi(file_path: &Path) -> Result<(), PubChemError> {
    let reader = BufReader::new(GzDecoder::new(File::open(file_path)?));
    let bar = progress_bar(
        125_000_000,
        "{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} ({eta})",
    );

    let start = std::time::Instant::now();
    let mut checked = 0u64;
    let mut failures = 0u64;
    let mut examples: BTreeMap<String, Vec<String>> = BTreeMap::new();

    for line in reader.lines() {
        let line = line?;
        checked += 1;
        bar.inc(1);
        let inchi = line.split('\t').nth(1).ok_or(PubChemError::MissingColumn { line: checked })?;

        let failure = match inchi.parse::<InChI>() {
            Ok(parsed) => {
                let displayed = parsed.to_string();
                (displayed != inchi)
                    .then(|| (String::from("Display differs"), format!("{inchi} → {displayed}")))
            }
            Err(error) => Some((error.to_string(), String::from(inchi))),
        };
        if let Some((kind, example)) = failure {
            failures += 1;
            let kind_examples = examples.entry(kind).or_default();
            if kind_examples.len() < EXAMPLES_PER_FAILURE {
                kind_examples.push(example);
            }
        }
    }
    bar.finish_with_message("Validation complete");
    println!("Checked {checked} InChIs in {:.1} s", start.elapsed().as_secs_f64());

    if failures == 0 {
        return Ok(());
    }
    let mut report = File::create(FAILURE_REPORT)?;
    for (kind, kind_examples) in &examples {
        writeln!(report, "{kind}")?;
        for example in kind_examples {
            writeln!(report, "  {example}")?;
        }
    }
    Err(PubChemError::Failures { failures, checked })
}

#[test]
#[ignore = "This test downloads a ~7.4 GB file and is time-consuming."]
/// Every InChI of PubChem's CID-InChI-Key file parses and displays as the
/// same string.
///
/// The file is downloaded from
/// <https://ftp.ncbi.nlm.nih.gov/pubchem/Compound/Extras/CID-InChI-Key.gz>.
fn test_pubchem_validation() {
    let file_path = Path::new(PUBCHEM_FILE);
    let runtime = tokio::runtime::Runtime::new().expect("a tokio runtime starts");
    runtime.block_on(ensure_pubchem_file(file_path)).expect("the PubChem file is available");
    if let Err(error) = validate_pubchem_inchi(file_path) {
        panic!("{error}");
    }
}
