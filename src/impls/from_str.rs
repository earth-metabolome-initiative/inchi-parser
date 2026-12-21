use alloc::vec::Vec;
use core::str::FromStr;

use molecular_formulas::InChIFormula;

use crate::{
    errors::Error,
    inchi::{
        InChI, IsotopicLayer, MainLayer,
        charge_layer::ChargeSubLayer,
        isotopic_layer::IsotopeComponent,
        proton_layer::ProtonSublayer,
        stereochemistry_layer::{
            DoubleBondSublayer, InvertedStereoFlagSublayer, StereoChemistryInformationSublayer,
            StereochemistryLayer, TetrahedralSublayer,
        },
    },
    traits::{
        parse::{ConsumeStr, PrefixFromStrWithContext},
        prefix::Prefix,
    },
    version::Version,
};

/// Parses a proton-only InChI (no chemical formula).
///
/// After the `/` separator, the input starts with `p` and may be followed by
/// an isotopic layer with an empty body and a hydrogen isotope sublayer:
/// `/i/hXY`.
fn parse_proton_only<V: Version>(full: &str) -> Result<InChI<V>, Error<u16>> {
    let mut s = full;
    let proton = ProtonSublayer::try_build_layer(&mut s, ())?;

    let isotopic = if let Some(after_i) = s.strip_prefix(IsotopicLayer::PREFIX) {
        let (body, rest) = after_i.split_once('/').unwrap_or((after_i, ""));
        if !body.is_empty() {
            return Err(Error::UnrecognizedLayerPrefix(IsotopicLayer::PREFIX));
        }
        let (h_seg, rest) = rest.split_once('/').unwrap_or((rest, ""));
        let hydrogens = super::isotopic_layer::parse_h_isotope_segment(h_seg)?;
        if hydrogens.is_empty() {
            return Err(Error::UnrecognizedLayerPrefix(IsotopicLayer::PREFIX));
        }
        s = rest;
        Some(IsotopicLayer {
            components: alloc::vec![IsotopeComponent { atoms: Vec::new(), hydrogens }],
            stereochemistry: None,
        })
    } else {
        None
    };

    reject_leftover(s)?;
    reject_trailing_slash(full)?;

    Ok(InChI {
        main_layer: None,
        charge: None,
        proton,
        stereochemistry: None,
        isotopic,
        _version: core::marker::PhantomData,
    })
}

/// Fails if any segment was not consumed by the layers read so far.
fn reject_leftover(s: &str) -> Result<(), Error<u16>> {
    match s.chars().next() {
        None => Ok(()),
        Some(prefix) => Err(Error::UnrecognizedLayerPrefix(prefix)),
    }
}

/// Segment splitting swallows a final `/`, so it is checked on the full input.
fn reject_trailing_slash(s: &str) -> Result<(), Error<u16>> {
    if s.ends_with('/') { Err(Error::UnrecognizedLayerPrefix('/')) } else { Ok(()) }
}

/// Reads the `/b`, `/t`, `/m`, `/s` sublayers, in that order.
///
/// `plain` is the plain Stereo layer when reading the isotopic one, whose
/// `/b` and `/t` components may be abbreviated as `m` ("same as plain").
fn parse_stereochemistry(
    s: &mut &str,
    formula: &InChIFormula,
    plain: Option<&StereochemistryLayer>,
) -> Result<Option<StereochemistryLayer>, Error<u16>> {
    let double_bond = DoubleBondSublayer::try_build_layer(
        s,
        (formula, plain.and_then(StereochemistryLayer::double_bond)),
    )?;
    let tetrahedral = TetrahedralSublayer::try_build_layer(
        s,
        (formula, plain.and_then(StereochemistryLayer::tetrahedral)),
    )?;
    let inverted_stereo_flag = InvertedStereoFlagSublayer::try_build_layer(s, ())?;
    let stereo_info = StereoChemistryInformationSublayer::try_build_layer(s, ())?;

    if double_bond.is_none()
        && tetrahedral.is_none()
        && inverted_stereo_flag.is_none()
        && stereo_info.is_none()
    {
        return Ok(None);
    }
    Ok(Some(StereochemistryLayer { double_bond, tetrahedral, inverted_stereo_flag, stereo_info }))
}

impl<V: Version> FromStr for InChI<V> {
    type Err = Error<u16>;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        // First we remove the "InChI=" prefix
        let Some(s) = s.strip_prefix(crate::constants::INCHI_PREFIX) else {
            return Err(Self::Err::MissingInchiPrefix);
        };

        // Next the version prefix is removed
        let Some(s) = s.strip_prefix(V::VERSION_PREFIX) else {
            return Err(Self::Err::MissingVersionPrefix);
        };

        // Then we remove the first '/' to get the first layer
        let Some(s) = s.strip_prefix('/') else {
            return Err(Self::Err::MissingForwardSlash("Missing chemical formula forward slash"));
        };

        // Proton-only InChIs have no chemical formula — just /p and optionally
        // /i
        if s.starts_with(ProtonSublayer::PREFIX) {
            return parse_proton_only(s);
        }

        // Parse the main layer (formula, connections, hydrogens).
        // Remaining layers after the hydrogen layer are validated but not
        // parsed yet.
        let (main_layer, mut layer_remainder) = MainLayer::consume_str(s)?;

        let charge =
            ChargeSubLayer::try_build_layer(&mut layer_remainder, main_layer.chemical_formula())?;

        let proton = ProtonSublayer::try_build_layer(&mut layer_remainder, ())?;

        let stereochemistry =
            parse_stereochemistry(&mut layer_remainder, main_layer.chemical_formula(), None)?;

        let mut isotopic = IsotopicLayer::try_build_layer(
            &mut layer_remainder,
            (main_layer.chemical_formula(), None),
        )?;
        if let Some(isotopic) = &mut isotopic {
            isotopic.stereochemistry = parse_stereochemistry(
                &mut layer_remainder,
                main_layer.chemical_formula(),
                stereochemistry.as_ref(),
            )?;
        }

        reject_leftover(layer_remainder)?;
        reject_trailing_slash(s)?;

        Ok(InChI {
            main_layer: Some(main_layer),
            charge,
            proton,
            stereochemistry,
            isotopic,
            _version: core::marker::PhantomData,
        })
    }
}
