//! `Display` for [`InChI`], writing the layers back in their fixed order.

use alloc::{string::String, vec::Vec};
use core::fmt::{self, Display, Formatter, Write};

use elements_rs::isotopes::HydrogenIsotope;

use crate::{
    inchi::{
        InChI, IsotopeLayer, MainLayer, StereochemistryLayer,
        isotope_layer::{IsotopeAtom, IsotopeHydrogen},
        main_layer::HydrogenComponent,
        stereochemistry_layer::StereoParity,
    },
    version::Version,
};

impl<V: Version> Display for InChI<V> {
    fn fmt(&self, f: &mut Formatter<'_>) -> fmt::Result {
        write!(f, "{}{}", crate::constants::INCHI_PREFIX, V::VERSION_PREFIX)?;

        if let Some(main) = &self.main_layer {
            write_main_layer(f, main)?;
        }
        if let Some(charge) = &self.charge {
            f.write_str("/q")?;
            let segments: Vec<String> =
                charge.charges.iter().map(|&charge| signed(charge)).collect();
            write_components(f, &segments, None)?;
        }
        if let Some(proton) = &self.proton {
            write!(f, "/p{}", signed(proton.proton_count))?;
        }
        if let Some(stereochemistry) = &self.stereochemistry {
            write_stereochemistry(f, stereochemistry, false, None)?;
        }
        if let Some(isotope) = &self.isotope {
            write_isotope_layer(f, isotope, self.stereochemistry.as_ref())?;
        }
        Ok(())
    }
}

/// Writes a charge or proton count with its sign, and nothing for zero.
fn signed(value: i16) -> String {
    match value.cmp(&0) {
        core::cmp::Ordering::Greater => alloc::format!("+{value}"),
        core::cmp::Ordering::Less => alloc::format!("{value}"),
        core::cmp::Ordering::Equal => String::new(),
    }
}

/// Writes per-component segments joined by `;`. A run of N identical
/// non-empty segments is written once after `N*`, or as `Nm` for the isotopic
/// abbreviation `m`. With `atom_counts`, as for the per-atom `/c` and `/h`
/// layers, a run also needs components with the same number of atoms.
fn write_components(
    f: &mut Formatter<'_>,
    segments: &[String],
    atom_counts: Option<&[usize]>,
) -> fmt::Result {
    let same_atoms = |first: usize, other: usize| {
        atom_counts.is_none_or(|counts| counts.get(first) == counts.get(other))
    };
    let mut index = 0;
    while index < segments.len() {
        if index > 0 {
            f.write_char(';')?;
        }
        let segment = &segments[index];
        let mut run = 1;
        if !segment.is_empty() {
            while index + run < segments.len()
                && segments[index + run] == *segment
                && same_atoms(index, index + run)
            {
                run += 1;
            }
        }
        match (run, segment.as_str()) {
            (1, _) => f.write_str(segment)?,
            (_, "m") => write!(f, "{run}m")?,
            _ => write!(f, "{run}*{segment}")?,
        }
        index += run;
    }
    Ok(())
}

fn write_main_layer(f: &mut Formatter<'_>, main: &MainLayer) -> fmt::Result {
    write!(f, "/{}", main.chemical_formula)?;
    let atom_counts = main.numbered_atoms();
    if let Some(connections) = &main.atom_connections {
        f.write_str("/c")?;
        let segments: Vec<String> =
            connections.iter().map(|component| component.text.clone()).collect();
        write_components(f, &segments, Some(&atom_counts))?;
    }
    if let Some(hydrogens) = &main.hydrogens {
        f.write_str("/h")?;
        let segments: Vec<String> = hydrogens.components.iter().map(hydrogen_segment).collect();
        write_components(f, &segments, Some(&atom_counts))?;
    }
    Ok(())
}

/// Writes one component of the hydrogen layer: the fixed hydrogens grouped by
/// count in ascending order, each group as ranges of consecutive atoms, then
/// the mobile hydrogen groups.
fn hydrogen_segment(component: &HydrogenComponent) -> String {
    let mut segment = String::new();

    let mut counts: Vec<u8> =
        component.fixed_h.iter().copied().filter(|&count| count > 0).collect();
    counts.sort_unstable();
    counts.dedup();
    for count in counts {
        let mut atoms = component
            .fixed_h
            .iter()
            .enumerate()
            .filter(|&(_, &atom_count)| atom_count == count)
            .map(|(atom, _)| atom + 1)
            .peekable();
        while let Some(start) = atoms.next() {
            let mut end = start;
            while atoms.peek() == Some(&(end + 1)) {
                end = atoms.next().unwrap_or(end);
            }
            if !segment.is_empty() {
                segment.push(',');
            }
            push_display(&mut segment, start);
            if end != start {
                segment.push('-');
                push_display(&mut segment, end);
            }
        }
        segment.push('H');
        if count > 1 {
            push_display(&mut segment, count);
        }
    }

    // A comma separates the fixed hydrogens from the first mobile group,
    // while consecutive mobile groups follow each other directly.
    if !segment.is_empty() && !component.mobile_groups.is_empty() {
        segment.push(',');
    }
    for group in &component.mobile_groups {
        segment.push_str("(H");
        if group.count > 1 {
            push_display(&mut segment, group.count);
        }
        if group.negative_count > 0 {
            segment.push('-');
            if group.negative_count > 1 {
                push_display(&mut segment, group.negative_count);
            }
        }
        for &atom in &group.atoms {
            segment.push(',');
            push_display(&mut segment, atom + 1);
        }
        segment.push(')');
    }
    segment
}

fn push_display(segment: &mut String, value: impl Display) {
    write!(segment, "{value}").expect("writing to a String does not fail");
}

/// Writes the `/b`, `/t`, `/m` and `/s` sublayers. In the `isotopic`
/// sublayers, a `/b` or `/t` component identical to its counterpart in
/// `main`, the main stereo layer, is written as the abbreviation `m`.
fn write_stereochemistry(
    f: &mut Formatter<'_>,
    stereochemistry: &StereochemistryLayer,
    isotopic: bool,
    main: Option<&StereochemistryLayer>,
) -> fmt::Result {
    if let Some(double_bond) = &stereochemistry.double_bond {
        f.write_str("/b")?;
        let main_components = main
            .and_then(|stereo| stereo.double_bond.as_ref())
            .map_or(&[][..], |sublayer| sublayer.components.as_slice());
        let segments =
            stereo_segments(&double_bond.components, main_components, isotopic, |bond| {
                alloc::format!("{}-{}{}", bond.atom1 + 1, bond.atom2 + 1, parity(bond.parity))
            });
        write_components(f, &segments, None)?;
    }
    if let Some(tetrahedral) = &stereochemistry.tetrahedral {
        f.write_str("/t")?;
        let main_components = main
            .and_then(|stereo| stereo.tetrahedral.as_ref())
            .map_or(&[][..], |sublayer| sublayer.components.as_slice());
        let segments =
            stereo_segments(&tetrahedral.components, main_components, isotopic, |center| {
                alloc::format!("{}{}", center.atom + 1, parity(center.parity))
            });
        write_components(f, &segments, None)?;
    }
    if let Some(inverted) = &stereochemistry.allene {
        f.write_str("/m")?;
        for value in &inverted.values {
            f.write_char(match value {
                Some(0) => '0',
                Some(_) => '1',
                None => '.',
            })?;
        }
    }
    if let Some(stereo_type) = &stereochemistry.stereo_info {
        write!(f, "/s{}", stereo_type.value)?;
    }
    Ok(())
}

fn stereo_segments<T: PartialEq>(
    components: &[Vec<T>],
    main_components: &[Vec<T>],
    isotopic: bool,
    spec: impl Fn(&T) -> String,
) -> Vec<String> {
    components
        .iter()
        .enumerate()
        .map(|(index, component)| {
            if isotopic && !component.is_empty() && main_components.get(index) == Some(component) {
                return String::from("m");
            }
            component.iter().map(&spec).collect::<Vec<_>>().join(",")
        })
        .collect()
}

fn parity(parity: StereoParity) -> char {
    match parity {
        StereoParity::Plus => '+',
        StereoParity::Minus => '-',
        StereoParity::Unknown => '?',
    }
}

fn write_isotope_layer(
    f: &mut Formatter<'_>,
    isotope: &IsotopeLayer,
    main_stereochemistry: Option<&StereochemistryLayer>,
) -> fmt::Result {
    f.write_str("/i")?;
    let segments: Vec<String> = isotope
        .components
        .iter()
        .map(|component| component.atoms.iter().map(isotope_atom).collect::<Vec<_>>().join(","))
        .collect();
    write_components(f, &segments, None)?;

    // Every component carries the shared exchangeable hydrogen isotopes.
    if let Some(component) = isotope.components.first()
        && !component.hydrogens.is_empty()
    {
        f.write_str("/h")?;
        for &hydrogen in &component.hydrogens {
            f.write_str(&hydrogen_isotope(hydrogen))?;
        }
    }

    if let Some(stereochemistry) = &isotope.stereochemistry {
        write_stereochemistry(f, stereochemistry, true, main_stereochemistry)?;
    }
    Ok(())
}

fn isotope_atom(atom: &IsotopeAtom) -> String {
    let mut text = alloc::format!("{}", atom.atom_index + 1);
    if let Some(shift) = atom.mass_shift {
        write!(text, "{shift:+}").expect("writing to a String does not fail");
    }
    for &hydrogen in &atom.hydrogen_isotopes {
        text.push_str(&hydrogen_isotope(hydrogen));
    }
    text
}

fn hydrogen_isotope(hydrogen: IsotopeHydrogen) -> String {
    let symbol = match hydrogen.isotope {
        HydrogenIsotope::H1 => 'H',
        HydrogenIsotope::D => 'D',
        HydrogenIsotope::T => 'T',
        _ => unreachable!("the isotope layer parser only reads H, D and T"),
    };
    if hydrogen.count > 1 {
        alloc::format!("{symbol}{}", hydrogen.count)
    } else {
        String::from(symbol)
    }
}
