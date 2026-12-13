use alloc::vec::Vec;

use molecular_formulas::{BaselineDigit, InChIFormula, MolecularFormula, try_fold_number};

use crate::{
    errors::Error,
    impls::check_atom_number,
    inchi::stereochemistry_layer::{
        AlleneSublayer, DoubleBondStereo, DoubleBondSublayer, StereoChemistryInformationSublayer,
        StereoParity, StereochemistryLayer, TetrahedralStereo, TetrahedralSublayer,
    },
    traits::{
        parse::{FromStrWithContext, PrefixFromStrWithContext},
        prefix::Prefix,
    },
};

impl StereochemistryLayer {
    /// Checks every atom number of the `/b` and `/t` sublayers against
    /// `numbered_atoms`, the atom count of each component in formula order.
    pub(crate) fn check_atom_numbers(&self, numbered_atoms: &[usize]) -> Result<(), Error<u16>> {
        if let Some(double_bond) = &self.double_bond {
            for (bonds, &num_atoms) in double_bond.components.iter().zip(numbered_atoms) {
                for bond in bonds {
                    check_atom_number(DoubleBondSublayer::PREFIX, bond.atom1 + 1, num_atoms)?;
                    check_atom_number(DoubleBondSublayer::PREFIX, bond.atom2 + 1, num_atoms)?;
                }
            }
        }
        if let Some(tetrahedral) = &self.tetrahedral {
            for (centers, &num_atoms) in tetrahedral.components.iter().zip(numbered_atoms) {
                for center in centers {
                    check_atom_number(TetrahedralSublayer::PREFIX, center.atom + 1, num_atoms)?;
                }
            }
        }
        Ok(())
    }

    /// Consumes the main `/b`, `/t`, `/m` and `/s` sublayers present at the
    /// start of `input`, in that order, and returns `None` when none is
    /// present.
    pub(crate) fn try_build(
        input: &mut &str,
        formula: &InChIFormula,
    ) -> Result<Option<Self>, Error<u16>> {
        Self::try_build_with(input, formula, None, None)
    }

    /// Consumes the isotopic `/b`, `/t`, `/m` and `/s` sublayers that follow
    /// `/i`, where a `/b` or `/t` component written `m` is identical to the
    /// same component of `main`.
    pub(crate) fn try_build_isotopic(
        input: &mut &str,
        formula: &InChIFormula,
        main: Option<&Self>,
    ) -> Result<Option<Self>, Error<u16>> {
        let main_double_bond = main
            .and_then(|stereo| stereo.double_bond.as_ref())
            .map_or(&[][..], |sublayer| sublayer.components.as_slice());
        let main_tetrahedral = main
            .and_then(|stereo| stereo.tetrahedral.as_ref())
            .map_or(&[][..], |sublayer| sublayer.components.as_slice());
        Self::try_build_with(input, formula, Some(main_double_bond), Some(main_tetrahedral))
    }

    fn try_build_with(
        input: &mut &str,
        formula: &InChIFormula,
        main_double_bond: Option<&[Vec<DoubleBondStereo>]>,
        main_tetrahedral: Option<&[Vec<TetrahedralStereo>]>,
    ) -> Result<Option<Self>, Error<u16>> {
        let double_bond = DoubleBondSublayer::try_build_layer(input, (formula, main_double_bond))?;
        let tetrahedral = TetrahedralSublayer::try_build_layer(input, (formula, main_tetrahedral))?;
        let allene = AlleneSublayer::try_build_layer(input, formula)?;
        let stereo_info = StereoChemistryInformationSublayer::try_build_layer(input, ())?;

        if double_bond.is_none()
            && tetrahedral.is_none()
            && allene.is_none()
            && stereo_info.is_none()
        {
            return Ok(None);
        }
        Ok(Some(StereochemistryLayer { double_bond, tetrahedral, allene, stereo_info }))
    }
}

/// Returns how many components the abbreviation `m` or `Nm` stands for, each
/// identical to the main layer's component at the same position, or `None`
/// when `component` is not such an abbreviation.
fn same_as_main_count(component: &str) -> Option<u32> {
    let digits = component.strip_suffix('m')?;
    if digits.is_empty() {
        return Some(1);
    }
    if digits.bytes().all(|byte| byte.is_ascii_digit()) { digits.parse().ok() } else { None }
}

/// Splits an optional `N*` multiplier off `component`, returning how many
/// components it stands for.
fn split_multiplier(component: &str) -> (u32, &str) {
    let digit_count = component.bytes().take_while(u8::is_ascii_digit).count();
    if digit_count > 0 && component.as_bytes().get(digit_count) == Some(&b'*') {
        component[..digit_count]
            .parse::<u32>()
            .ok()
            .map_or((1, component), |count| (count, &component[digit_count + 1..]))
    } else {
        (1, component)
    }
}

/// Parses the `;`-separated components of a `/b` or `/t` sublayer body, one
/// per formula component, with `N*` multipliers. With `main` given, as for an
/// isotopic sublayer, `m` or `Nm` copies the main layer's components at the
/// same positions.
fn parse_stereo_components<T: Clone>(
    body: &str,
    layer: char,
    formula: &InChIFormula,
    main: Option<&[Vec<T>]>,
    parse_spec: fn(&str) -> Result<T, Error<u16>>,
) -> Result<Vec<Vec<T>>, Error<u16>> {
    let formula_components = formula.number_of_mixtures();
    let mismatch = || Error::ComponentCountMismatch { layer, formula_components };
    let mut components: Vec<Vec<T>> = Vec::with_capacity(formula_components);

    for component in body.split(';') {
        if let (Some(main), Some(count)) = (main, same_as_main_count(component)) {
            for _ in 0..count {
                if components.len() == formula_components {
                    return Err(mismatch());
                }
                components.push(main.get(components.len()).cloned().unwrap_or_default());
            }
            continue;
        }

        let (count, component) = split_multiplier(component);
        let specs = if component.is_empty() {
            Vec::new()
        } else {
            component.split(',').map(parse_spec).collect::<Result<Vec<_>, _>>()?
        };
        for _ in 0..count {
            if components.len() == formula_components {
                return Err(mismatch());
            }
            components.push(specs.clone());
        }
    }

    if components.len() != formula_components {
        return Err(mismatch());
    }
    Ok(components)
}

/// Parses a parity character (`+`, `-`, `?`) into a `StereoParity`.
fn parse_parity(c: char) -> Result<StereoParity, Error<u16>> {
    match c {
        '+' => Ok(StereoParity::Plus),
        '-' => Ok(StereoParity::Minus),
        '?' => Ok(StereoParity::Unknown),
        c => Err(Error::InvalidStereoValue(c)),
    }
}

/// Parses a single double bond spec like `12-11+`.
fn parse_double_bond_spec(spec: &str) -> Result<DoubleBondStereo, Error<u16>> {
    let mut chars = spec.chars().peekable();

    // Parse first atom index (1-based)
    let atom1_1based = match try_fold_number::<u16, BaselineDigit, _>(&mut chars) {
        Some(Ok(n)) if n > 0 => n,
        _ => {
            return Err(Error::InvalidStereoValue(spec.chars().next().unwrap_or('?')));
        }
    };

    // Consume '-' separator
    match chars.next() {
        Some('-') => {}
        Some(c) => return Err(Error::InvalidStereoValue(c)),
        None => return Err(Error::InvalidStereoValue('-')),
    }

    // Parse second atom index (1-based)
    let atom2_1based = match try_fold_number::<u16, BaselineDigit, _>(&mut chars) {
        Some(Ok(n)) if n > 0 => n,
        _ => {
            return Err(Error::InvalidStereoValue(chars.next().unwrap_or('?')));
        }
    };

    // Parse parity
    let parity = match chars.next() {
        Some(c) => parse_parity(c)?,
        None => return Err(Error::InvalidStereoValue('?')),
    };

    if chars.next().is_some() {
        return Err(Error::InvalidStereoValue('?'));
    }

    Ok(DoubleBondStereo { atom1: atom1_1based - 1, atom2: atom2_1based - 1, parity })
}

/// Parses a single tetrahedral spec like `13-`.
fn parse_tetrahedral_spec(spec: &str) -> Result<TetrahedralStereo, Error<u16>> {
    let mut chars = spec.chars().peekable();

    // Parse atom index (1-based)
    let atom_1based = match try_fold_number::<u16, BaselineDigit, _>(&mut chars) {
        Some(Ok(n)) if n > 0 => n,
        _ => {
            return Err(Error::InvalidStereoValue(spec.chars().next().unwrap_or('?')));
        }
    };

    // Parse parity
    let parity = match chars.next() {
        Some(c) => parse_parity(c)?,
        None => return Err(Error::InvalidStereoValue('?')),
    };

    if chars.next().is_some() {
        return Err(Error::InvalidStereoValue('?'));
    }

    Ok(TetrahedralStereo { atom: atom_1based - 1, parity })
}

// --- DoubleBondSublayer ---

impl FromStrWithContext for DoubleBondSublayer {
    /// The formula, and the main layer's components when parsing the isotopic
    /// sublayer, against which `m` abbreviates.
    type Context<'a> = (&'a InChIFormula, Option<&'a [Vec<DoubleBondStereo>]>);
    type Input<'a> = &'a str;
    type Idx = u16;

    fn from_str_with_context(
        input: Self::Input<'_>,
        context: Self::Context<'_>,
    ) -> Result<Self, Error<Self::Idx>> {
        let (formula, main) = context;
        let s = input.strip_prefix(Self::PREFIX).ok_or(Error::WrongPrefix)?;
        let components =
            parse_stereo_components(s, Self::PREFIX, formula, main, parse_double_bond_spec)?;
        Ok(DoubleBondSublayer { components })
    }
}

impl PrefixFromStrWithContext for DoubleBondSublayer {}

// --- TetrahedralSublayer ---

impl FromStrWithContext for TetrahedralSublayer {
    /// The formula, and the main layer's components when parsing the isotopic
    /// sublayer, against which `m` abbreviates.
    type Context<'a> = (&'a InChIFormula, Option<&'a [Vec<TetrahedralStereo>]>);
    type Input<'a> = &'a str;
    type Idx = u16;

    fn from_str_with_context(
        input: Self::Input<'_>,
        context: Self::Context<'_>,
    ) -> Result<Self, Error<Self::Idx>> {
        let (formula, main) = context;
        let s = input.strip_prefix(Self::PREFIX).ok_or(Error::WrongPrefix)?;
        let components =
            parse_stereo_components(s, Self::PREFIX, formula, main, parse_tetrahedral_spec)?;
        Ok(TetrahedralSublayer { components })
    }
}

impl PrefixFromStrWithContext for TetrahedralSublayer {}

// --- AlleneSublayer ---

impl FromStrWithContext for AlleneSublayer {
    type Context<'a> = &'a InChIFormula;
    type Input<'a> = &'a str;
    type Idx = u16;

    fn from_str_with_context(
        input: Self::Input<'_>,
        formula: Self::Context<'_>,
    ) -> Result<Self, Error<Self::Idx>> {
        let s = input.strip_prefix(Self::PREFIX).ok_or(Error::WrongPrefix)?;

        // One character per component: `0` or `1`, or `.` for a component
        // without sp3 stereo.
        let values = s
            .chars()
            .map(|c| {
                match c {
                    '0' => Ok(Some(0)),
                    '1' => Ok(Some(1)),
                    '.' => Ok(None),
                    c => Err(Error::InvalidStereoValue(c)),
                }
            })
            .collect::<Result<Vec<_>, _>>()?;
        let formula_components = formula.number_of_mixtures();
        if values.len() != formula_components {
            return Err(Error::ComponentCountMismatch { layer: Self::PREFIX, formula_components });
        }

        Ok(AlleneSublayer { values })
    }
}

impl PrefixFromStrWithContext for AlleneSublayer {}

// --- StereoChemistryInformationSublayer ---

impl FromStrWithContext for StereoChemistryInformationSublayer {
    type Context<'a> = ();
    type Input<'a> = &'a str;
    type Idx = u16;

    fn from_str_with_context(
        input: Self::Input<'_>,
        _context: Self::Context<'_>,
    ) -> Result<Self, Error<Self::Idx>> {
        let s = input.strip_prefix(Self::PREFIX).ok_or(Error::WrongPrefix)?;

        let mut chars = s.chars();
        let c = chars.next().ok_or(Error::InvalidStereoValue('s'))?;
        if chars.next().is_some() {
            return Err(Error::InvalidStereoValue(c));
        }
        match c {
            '1'..='3' => Ok(StereoChemistryInformationSublayer { value: c as u8 - b'0' }),
            _ => Err(Error::InvalidStereoValue(c)),
        }
    }
}

impl PrefixFromStrWithContext for StereoChemistryInformationSublayer {}

#[cfg(test)]
mod tests {
    use core::str::FromStr;

    use molecular_formulas::InChIFormula;

    use crate::{
        errors::Error,
        inchi::stereochemistry_layer::{
            AlleneSublayer, DoubleBondSublayer, StereoChemistryInformationSublayer, StereoParity,
            TetrahedralSublayer,
        },
        traits::parse::FromStrWithContext,
    };

    fn formula(s: &str) -> InChIFormula {
        InChIFormula::from_str(s).expect("valid formula")
    }

    // --- /b tests ---

    #[test]
    fn test_b_single_bond_trans() {
        let f = formula("C12H20");
        let result = DoubleBondSublayer::from_str_with_context("b12-11+", (&f, None)).unwrap();
        assert_eq!(result.components.len(), 1);
        assert_eq!(result.components[0].len(), 1);
        assert_eq!(result.components[0][0].atom1, 11);
        assert_eq!(result.components[0][0].atom2, 10);
        assert_eq!(result.components[0][0].parity, StereoParity::Plus);
    }

    #[test]
    fn test_b_two_bonds() {
        let f = formula("C17H30");
        let result =
            DoubleBondSublayer::from_str_with_context("b12-11+,17-13+", (&f, None)).unwrap();
        assert_eq!(result.components[0].len(), 2);
        assert_eq!(result.components[0][0].atom1, 11);
        assert_eq!(result.components[0][0].atom2, 10);
        assert_eq!(result.components[0][0].parity, StereoParity::Plus);
        assert_eq!(result.components[0][1].atom1, 16);
        assert_eq!(result.components[0][1].atom2, 12);
        assert_eq!(result.components[0][1].parity, StereoParity::Plus);
    }

    #[test]
    fn test_b_plus_and_unknown() {
        let f = formula("C10H16");
        let result = DoubleBondSublayer::from_str_with_context("b6-5+,10-7?", (&f, None)).unwrap();
        assert_eq!(result.components[0].len(), 2);
        assert_eq!(result.components[0][0].parity, StereoParity::Plus);
        assert_eq!(result.components[0][1].parity, StereoParity::Unknown);
    }

    #[test]
    fn test_b_minus_parity() {
        let f = formula("C11H20");
        let result = DoubleBondSublayer::from_str_with_context("b11-6-", (&f, None)).unwrap();
        assert_eq!(result.components[0][0].parity, StereoParity::Minus);
    }

    #[test]
    fn test_b_multi_component() {
        let f = formula("C3H6.C2H4");
        let result = DoubleBondSublayer::from_str_with_context("b3-2+;1-2-", (&f, None)).unwrap();
        assert_eq!(result.components.len(), 2);
        assert_eq!(result.components[0].len(), 1);
        assert_eq!(result.components[0][0].atom1, 2);
        assert_eq!(result.components[0][0].atom2, 1);
        assert_eq!(result.components[0][0].parity, StereoParity::Plus);
        assert_eq!(result.components[1].len(), 1);
        assert_eq!(result.components[1][0].atom1, 0);
        assert_eq!(result.components[1][0].atom2, 1);
        assert_eq!(result.components[1][0].parity, StereoParity::Minus);
    }

    #[test]
    fn test_b_empty_body() {
        let f = formula("C3H6");
        let result = DoubleBondSublayer::from_str_with_context("b", (&f, None)).unwrap();
        assert_eq!(result.components.len(), 1);
        assert_eq!(result.components[0].len(), 0);
    }

    #[test]
    fn test_b_wrong_prefix() {
        let f = formula("C3H6");
        let err = DoubleBondSublayer::from_str_with_context("t3-2+", (&f, None)).unwrap_err();
        assert!(matches!(err, Error::WrongPrefix));
    }

    // --- /t tests ---

    #[test]
    fn test_t_four_centers() {
        let f = formula("C16H30");
        let result =
            TetrahedralSublayer::from_str_with_context("t13-,14-,15+,16-", (&f, None)).unwrap();
        assert_eq!(result.components[0].len(), 4);
        assert_eq!(result.components[0][0].atom, 12);
        assert_eq!(result.components[0][0].parity, StereoParity::Minus);
        assert_eq!(result.components[0][1].atom, 13);
        assert_eq!(result.components[0][1].parity, StereoParity::Minus);
        assert_eq!(result.components[0][2].atom, 14);
        assert_eq!(result.components[0][2].parity, StereoParity::Plus);
        assert_eq!(result.components[0][3].atom, 15);
        assert_eq!(result.components[0][3].parity, StereoParity::Minus);
    }

    #[test]
    fn test_t_two_centers() {
        let f = formula("C5H10");
        let result = TetrahedralSublayer::from_str_with_context("t2-,5+", (&f, None)).unwrap();
        assert_eq!(result.components[0].len(), 2);
        assert_eq!(result.components[0][0].atom, 1);
        assert_eq!(result.components[0][0].parity, StereoParity::Minus);
        assert_eq!(result.components[0][1].atom, 4);
        assert_eq!(result.components[0][1].parity, StereoParity::Plus);
    }

    #[test]
    fn test_t_unknown_parity() {
        let f = formula("C6H12");
        let result = TetrahedralSublayer::from_str_with_context("t6?", (&f, None)).unwrap();
        assert_eq!(result.components[0].len(), 1);
        assert_eq!(result.components[0][0].atom, 5);
        assert_eq!(result.components[0][0].parity, StereoParity::Unknown);
    }

    #[test]
    fn test_t_multi_component() {
        let f = formula("C32H34N4O4.Ni");
        let result = TetrahedralSublayer::from_str_with_context("t15-,19-;", (&f, None)).unwrap();
        assert_eq!(result.components.len(), 2);
        assert_eq!(result.components[0].len(), 2);
        assert_eq!(result.components[0][0].atom, 14);
        assert_eq!(result.components[0][0].parity, StereoParity::Minus);
        assert_eq!(result.components[0][1].atom, 18);
        assert_eq!(result.components[0][1].parity, StereoParity::Minus);
        assert_eq!(result.components[1].len(), 0);
    }

    #[test]
    fn test_t_repetition_prefix() {
        let f = formula("2CH4");
        let result = TetrahedralSublayer::from_str_with_context("t2*1+", (&f, None)).unwrap();
        assert_eq!(result.components.len(), 2);
        for comp in &result.components {
            assert_eq!(comp.len(), 1);
            assert_eq!(comp[0].atom, 0);
            assert_eq!(comp[0].parity, StereoParity::Plus);
        }
    }

    #[test]
    fn test_t_empty_body() {
        let f = formula("CH4");
        let result = TetrahedralSublayer::from_str_with_context("t", (&f, None)).unwrap();
        assert_eq!(result.components.len(), 1);
        assert_eq!(result.components[0].len(), 0);
    }

    #[test]
    fn test_t_wrong_prefix() {
        let f = formula("CH4");
        let err = TetrahedralSublayer::from_str_with_context("b3+", (&f, None)).unwrap_err();
        assert!(matches!(err, Error::WrongPrefix));
    }

    // --- /m tests ---

    /// Returns a formula with `components` components, for the `/m` tests.
    fn components(components: usize) -> InChIFormula {
        formula(&["CH4", "C2H6", "C3H8", "C4H10"][..components].join("."))
    }

    fn parse_m(input: &str, formula_components: usize) -> Result<AlleneSublayer, Error<u16>> {
        AlleneSublayer::from_str_with_context(input, &components(formula_components))
    }

    #[test]
    fn test_m_zero() {
        let result = parse_m("m0", 1).unwrap();
        assert_eq!(result.values, &[Some(0)]);
    }

    #[test]
    fn test_m_one() {
        let result = parse_m("m1", 1).unwrap();
        assert_eq!(result.values, &[Some(1)]);
    }

    #[test]
    fn test_m_zero_dot() {
        let result = parse_m("m0.", 2).unwrap();
        assert_eq!(result.values, &[Some(0), None]);
    }

    #[test]
    fn test_m_one_dot() {
        let result = parse_m("m1.", 2).unwrap();
        assert_eq!(result.values, &[Some(1), None]);
    }

    #[test]
    fn test_m_two_digits_same_group() {
        // m00. → two components value 0 in first group, empty second group
        let result = parse_m("m00.", 3).unwrap();
        assert_eq!(result.values, &[Some(0), Some(0), None]);
    }

    #[test]
    fn test_m_two_digits_no_dot() {
        // m01 → two components: first 0, second 1
        let result = parse_m("m01", 2).unwrap();
        assert_eq!(result.values, &[Some(0), Some(1)]);
    }

    #[test]
    fn test_m_empty_first_group() {
        // m.11 → first group empty, then two components value 1
        let result = parse_m("m.11", 3).unwrap();
        assert_eq!(result.values, &[None, Some(1), Some(1)]);
    }

    #[test]
    fn test_m_two_digits_trailing_dot() {
        // m11. → two components value 1, empty third group
        let result = parse_m("m11.", 3).unwrap();
        assert_eq!(result.values, &[Some(1), Some(1), None]);
    }

    #[test]
    fn test_m_wrong_prefix() {
        let err = parse_m("s1", 1).unwrap_err();
        assert!(matches!(err, Error::WrongPrefix));
    }

    #[test]
    fn test_m_invalid_value() {
        let err = parse_m("m2", 1).unwrap_err();
        assert!(matches!(err, Error::InvalidStereoValue('2')));
    }

    // --- /s tests ---

    #[test]
    fn test_s_absolute() {
        let result = StereoChemistryInformationSublayer::from_str_with_context("s1", ()).unwrap();
        assert_eq!(result.value, 1);
    }

    #[test]
    fn test_s_relative() {
        let result = StereoChemistryInformationSublayer::from_str_with_context("s2", ()).unwrap();
        assert_eq!(result.value, 2);
    }

    #[test]
    fn test_s_racemic() {
        let result = StereoChemistryInformationSublayer::from_str_with_context("s3", ()).unwrap();
        assert_eq!(result.value, 3);
    }

    #[test]
    fn test_s_wrong_prefix() {
        let err = StereoChemistryInformationSublayer::from_str_with_context("m1", ()).unwrap_err();
        assert!(matches!(err, Error::WrongPrefix));
    }

    #[test]
    fn test_s_invalid_value() {
        let err = StereoChemistryInformationSublayer::from_str_with_context("s0", ()).unwrap_err();
        assert!(matches!(err, Error::InvalidStereoValue('0')));
    }

    #[test]
    fn test_s_empty_body() {
        let err = StereoChemistryInformationSublayer::from_str_with_context("s", ()).unwrap_err();
        assert!(matches!(err, Error::InvalidStereoValue('s')));
    }

    #[test]
    fn test_s_value_4_rejected() {
        let err = StereoChemistryInformationSublayer::from_str_with_context("s4", ()).unwrap_err();
        assert!(matches!(err, Error::InvalidStereoValue('4')));
    }

    #[test]
    fn test_s_multi_digit_rejected() {
        // "s12" → first char '1' consumed, then '2' remains → error
        let err = StereoChemistryInformationSublayer::from_str_with_context("s12", ()).unwrap_err();
        assert!(matches!(err, Error::InvalidStereoValue('1')));
    }

    // --- /b error cases ---

    #[test]
    fn test_b_missing_parity() {
        // "b12-11" → no parity char after second atom
        let f = formula("C12H20");
        let err = DoubleBondSublayer::from_str_with_context("b12-11", (&f, None)).unwrap_err();
        assert!(matches!(err, Error::InvalidStereoValue(_)));
    }

    #[test]
    fn test_b_missing_separator() {
        // "b1211+" → no '-' between atoms
        let f = formula("C12H20");
        let err = DoubleBondSublayer::from_str_with_context("b1211+", (&f, None)).unwrap_err();
        assert!(matches!(err, Error::InvalidStereoValue(_)));
    }

    #[test]
    fn test_b_zero_atom_index() {
        // "b0-1+" → atom1 is 0, invalid
        let f = formula("C3H6");
        let err = DoubleBondSublayer::from_str_with_context("b0-1+", (&f, None)).unwrap_err();
        assert!(matches!(err, Error::InvalidStereoValue(_)));
    }

    #[test]
    fn test_b_invalid_parity_char() {
        // "b1-2x" → 'x' is not a valid parity
        let f = formula("C3H6");
        let err = DoubleBondSublayer::from_str_with_context("b1-2x", (&f, None)).unwrap_err();
        assert!(matches!(err, Error::InvalidStereoValue('x')));
    }

    #[test]
    fn test_b_component_mismatch() {
        // Two components in /b but single component formula
        let f = formula("C3H6");
        let err = DoubleBondSublayer::from_str_with_context("b1-2+;1-2-", (&f, None)).unwrap_err();
        assert!(matches!(err, Error::ComponentCountMismatch { layer: 'b', .. }));
    }

    #[test]
    fn test_b_trailing_comma() {
        // "b1-2+," → trailing comma produces empty spec
        let f = formula("C3H6");
        let err = DoubleBondSublayer::from_str_with_context("b1-2+,", (&f, None)).unwrap_err();
        assert!(matches!(err, Error::InvalidStereoValue(_)));
    }

    // --- /t error cases ---

    #[test]
    fn test_t_missing_parity() {
        // "t13" → no parity char after atom
        let f = formula("C16H30");
        let err = TetrahedralSublayer::from_str_with_context("t13", (&f, None)).unwrap_err();
        assert!(matches!(err, Error::InvalidStereoValue(_)));
    }

    #[test]
    fn test_t_zero_atom_index() {
        // "t0+" → atom index is 0, invalid
        let f = formula("CH4");
        let err = TetrahedralSublayer::from_str_with_context("t0+", (&f, None)).unwrap_err();
        assert!(matches!(err, Error::InvalidStereoValue(_)));
    }

    #[test]
    fn test_t_invalid_parity_char() {
        // "t1x" → 'x' is not a valid parity
        let f = formula("CH4");
        let err = TetrahedralSublayer::from_str_with_context("t1x", (&f, None)).unwrap_err();
        assert!(matches!(err, Error::InvalidStereoValue('x')));
    }

    #[test]
    fn test_t_trailing_comma() {
        // "t1+," → trailing comma produces empty spec
        let f = formula("CH4");
        let err = TetrahedralSublayer::from_str_with_context("t1+,", (&f, None)).unwrap_err();
        assert!(matches!(err, Error::InvalidStereoValue(_)));
    }

    #[test]
    fn test_t_component_mismatch() {
        // Two components in /t but single component formula
        let f = formula("CH4");
        let err = TetrahedralSublayer::from_str_with_context("t1+;2-", (&f, None)).unwrap_err();
        assert!(matches!(err, Error::ComponentCountMismatch { layer: 't', .. }));
    }

    // --- /m edge cases ---

    #[test]
    fn test_m_multiple_dots() {
        // m0..1 → four components: '0', no stereo, no stereo, '1'
        let result = parse_m("m0..1", 4).unwrap();
        assert_eq!(result.values, &[Some(0), None, None, Some(1)]);
    }

    #[test]
    fn test_m_dot_between_values() {
        // m0.1 → three components, the middle one without stereo
        let result = parse_m("m0.1", 3).unwrap();
        assert_eq!(result.values, &[Some(0), None, Some(1)]);
    }

    #[test]
    fn test_m_all_empty() {
        // m.. → two components, both without stereo
        let result = parse_m("m..", 2).unwrap();
        assert_eq!(result.values, &[None, None]);
    }

    #[test]
    fn test_m_letter_rejected() {
        let err = parse_m("ma", 1).unwrap_err();
        assert!(matches!(err, Error::InvalidStereoValue('a')));
    }

    // --- try_build_layer tests ---

    use crate::traits::parse::PrefixFromStrWithContext;

    #[test]
    fn test_b_try_build_layer_not_present() {
        let f = formula("CH4");
        let mut input = "t1+";
        let result = DoubleBondSublayer::try_build_layer(&mut input, (&f, None)).unwrap();
        assert!(result.is_none());
        assert_eq!(input, "t1+"); // unchanged
    }

    #[test]
    fn test_t_try_build_layer_consumes_segment() {
        let f = formula("CH4");
        let mut input = "t1+/m0/s1";
        let result = TetrahedralSublayer::try_build_layer(&mut input, (&f, None)).unwrap().unwrap();
        assert_eq!(result.components[0].len(), 1);
        assert_eq!(input, "m0/s1"); // /t consumed
    }

    #[test]
    fn test_m_try_build_layer_consumes_segment() {
        let mut input = "m0/s1";
        let result = AlleneSublayer::try_build_layer(&mut input, &components(1)).unwrap().unwrap();
        assert_eq!(result.values, &[Some(0)]);
        assert_eq!(input, "s1"); // /m consumed
    }

    #[test]
    fn test_s_try_build_layer_at_end() {
        let mut input = "s1";
        let result =
            StereoChemistryInformationSublayer::try_build_layer(&mut input, ()).unwrap().unwrap();
        assert_eq!(result.value, 1);
        assert_eq!(input, ""); // fully consumed
    }

    #[test]
    fn test_b_try_build_layer_at_end() {
        let f = formula("C3H6");
        let mut input = "b1-2+";
        let result = DoubleBondSublayer::try_build_layer(&mut input, (&f, None)).unwrap().unwrap();
        assert_eq!(result.components[0].len(), 1);
        assert_eq!(input, ""); // fully consumed
    }
}
