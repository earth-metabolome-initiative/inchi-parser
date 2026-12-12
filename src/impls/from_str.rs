use alloc::vec::Vec;
use core::str::FromStr;

use crate::{
    errors::Error,
    inchi::{
        InChI, IsotopeLayer, MainLayer, StereochemistryLayer, charge_layer::ChargeSubLayer,
        isotope_layer::IsotopeComponent, proton_layer::ProtonSublayer,
    },
    traits::{
        parse::{ConsumeStr, PrefixFromStrWithContext},
        prefix::Prefix,
    },
    version::Version,
};

/// Rejects whatever the layer parsers left unread, since every layer of a
/// standard InChI has a fixed place.
fn reject_leftover(remainder: &str) -> Result<(), Error<u16>> {
    match remainder.chars().next() {
        None => Ok(()),
        Some('/') => Err(Error::EmptyLayer),
        Some(prefix) => Err(Error::UnexpectedLayer(prefix)),
    }
}

/// Parses a proton-only InChI (no chemical formula).
///
/// After the `/` separator, the input starts with `p` and may optionally
/// include an isotope layer in the form `/i/hXY`.
fn parse_proton_only<V: Version>(mut s: &str) -> Result<InChI<V>, Error<u16>> {
    let proton = ProtonSublayer::try_build_layer(&mut s, ())?;

    // Parse optional isotope layer: only `/i/hXY` form is valid here
    // (empty atom body + hydrogen isotope sublayer).
    let isotope = if s.starts_with(IsotopeLayer::PREFIX) {
        // Consume the "i" segment
        let (_, mut remainder) = s.split_once('/').unwrap_or((s, ""));

        // Check for hydrogen isotope sublayer (/hD, /hT, /hH)
        let hydrogens = if remainder.starts_with('h')
            && remainder.as_bytes().get(1).is_some_and(|&b| b == b'D' || b == b'T' || b == b'H')
        {
            let (h_seg, rest) = remainder.split_once('/').unwrap_or((remainder, ""));
            remainder = rest;
            super::isotope_layer::parse_h_isotope_segment(h_seg)?
        } else {
            Vec::new()
        };

        s = remainder;
        Some(IsotopeLayer {
            components: alloc::vec![IsotopeComponent { atoms: Vec::new(), hydrogens }],
            stereochemistry: None,
        })
    } else {
        None
    };

    reject_leftover(s)?;

    Ok(InChI {
        main_layer: None,
        charge: None,
        proton,
        stereochemistry: None,
        isotope,
        fixed_hydrogen: None,
        reconnected: None,
        _version: core::marker::PhantomData,
    })
}

/// Parses the layers of an InChI that has a chemical formula, in their fixed
/// order.
fn parse_with_formula<V: Version>(s: &str) -> Result<InChI<V>, Error<u16>> {
    let (main_layer, mut layer_remainder) = MainLayer::consume_str(s)?;
    let formula = main_layer.chemical_formula();

    let charge = ChargeSubLayer::try_build_layer(&mut layer_remainder, formula)?;
    let proton = ProtonSublayer::try_build_layer(&mut layer_remainder, ())?;
    let stereochemistry = StereochemistryLayer::try_build(&mut layer_remainder, formula)?;
    let mut isotope = IsotopeLayer::try_build_layer(&mut layer_remainder, (formula, None))?;
    if let Some(isotope) = &mut isotope {
        isotope.stereochemistry = StereochemistryLayer::try_build_isotopic(
            &mut layer_remainder,
            formula,
            stereochemistry.as_ref(),
        )?;
    }

    reject_leftover(layer_remainder)?;

    let numbered_atoms = main_layer.numbered_atoms();
    if let Some(stereochemistry) = &stereochemistry {
        stereochemistry.check_atom_numbers(&numbered_atoms)?;
    }
    if let Some(isotope) = &isotope {
        isotope.check_atom_numbers(&numbered_atoms)?;
    }

    Ok(InChI {
        main_layer: Some(main_layer),
        charge,
        proton,
        stereochemistry,
        isotope,
        fixed_hydrogen: None,
        reconnected: None,
        _version: core::marker::PhantomData,
    })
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

        // Proton-only InChIs have no chemical formula, just /p and optionally
        // /i
        let inchi = if s.starts_with(ProtonSublayer::PREFIX) {
            parse_proton_only(s)?
        } else {
            parse_with_formula(s)?
        };

        // Splitting at '/' drops a final empty segment, so a trailing '/' is
        // only visible on the whole input.
        if s.ends_with('/') {
            return Err(Error::EmptyLayer);
        }
        Ok(inchi)
    }
}
