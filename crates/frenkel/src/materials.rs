//! Material parameter sets for HfO2, Al2O3 and SiN (roadmap M8, clause b).
//!
//! Each set lists **every value the read sources report** for a quantity, not
//! one pick: reported values differ between papers and between phases, and the
//! spread is part of the data ([`MaterialSet::spread`]). Each entry is a
//! [`Parameter`] with a [`Source::Citation`] key (a DOI), the table, figure or
//! page it was read from, and a [`Kind`] saying how the number was obtained.
//!
//! # Sources
//!
//! - RW15: J. Robertson and R. M. Wallace, Mater. Sci. Eng. R 88, 1 (2015),
//!   doi:10.1016/j.mser.2014.11.001.
//! - G12: V. A. Gritsenko, Phys.-Usp. 55, 498 (2012),
//!   doi:10.3367/UFNe.0182.201205d.0531.
//! - S26: J. W. Strand et al., Adv. Funct. Mater. 36, e26647 (2026),
//!   doi:10.1002/adfm.202526647.
//! - GK21: A. A. Gismatulin et al., Sci. Rep. 11, 2417 (2021),
//!   doi:10.1038/s41598-021-82159-7.
//!
//! The measured films of Wang et al., Mater. Sci. Appl. 13, 491 (2022)
//! (doi:10.4236/msa.2022.139030), are a cross-check only and are not entries.
//! J. McPherson, J.-Y. Kim, A. Shanware and H. Mogul, Appl. Phys. Lett. 82,
//! 2121 (2003) (doi:10.1063/1.1565180, **\[read\]**), was checked for
//! breakdown fields of these three materials: its Table II (p. 2122) reports
//! only thermochemical model predictions from Eqs. (2)–(3) scaled to SiO2
//! (`15.0 MV/cm`) by melting point (`T_melt`) and assumed coordination
//! (`HfO2` at `k = 25`: `6.7 MV/cm` cubic CN = 8, `3.9 MV/cm` tetragonal
//! CN = 4; `Al2O3` at `k = 9`: `13.8 MV/cm` trigonal CN = 6, `11.2 MV/cm`
//! tetragonal CN = 4; `Si3N4` at `k = 7.5`: `10.2 MV/cm` tetragonal CN = 4
//! under the metal–oxide bond formula), while its measured TDDB data in
//! Figs. 2–3 (p. 2123; `5e-5 cm^2`, `140 °C`, `E_bd = 29.9 k^(-0.65) MV/cm`
//! at a common short `T_F` in arbitrary units) cover only `SiO2 (k = 3.9)`,
//! `HfSiON (k = 7)`, `Ta2O5 (k = 26)` and `PZT (k = 250)`. Neither model
//! predictions nor unattributed Table II `k` inputs are stored here.
//!
//! # What is and is not here
//!
//! - A quantity a source does not give is absent from the set
//!   ([`MaterialSet::values`] returns an empty list), never filled in. No
//!   source read gives an electron effective mass for HfO2 or Al2O3.
//! - Energies are in eV and positive. A band offset is the offset to Si. The
//!   trap depth is the energy **below the conduction-band minimum** of the
//!   trap level, as a source reports it; thermal, optical and Kohn-Sham
//!   depths are different observables (the entry's `location` and `kind`
//!   say which), and are not interchangeable.
//! - The phase matters (crystalline, amorphous, cubic) and is noted in each
//!   entry's `location` where the source states it. Defect levels referred to
//!   the valence-band maximum (oxygen vacancies and interstitials) are not
//!   entries.
//! - Read-off values from figures carry about 0.1 eV of reading error,
//!   recorded as a standard uncertainty of 0.1 eV on every [`Kind::ReadOff`]
//!   entry (the issue's curator guidance, not a figure from a source). Other
//!   entries state none, so they have `uncertainty() == None`.
//!
//! Provenance rows: `docs/data-provenance.md`, one per set.

use crate::parameter::{Parameter, Source};

/// DOI key of RW15.
const RW15: Source = Source::Citation("doi:10.1016/j.mser.2014.11.001");
/// DOI key of G12.
const G12: Source = Source::Citation("doi:10.3367/UFNe.0182.201205d.0531");
/// DOI key of S26.
const S26: Source = Source::Citation("doi:10.1002/adfm.202526647");
/// DOI key of GK21.
const GK21: Source = Source::Citation("doi:10.1038/s41598-021-82159-7");

/// A physical quantity a set can report.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Quantity {
    /// Static relative permittivity (unit `"1"`).
    Permittivity,
    /// Band gap (unit `"eV"`).
    BandGap,
    /// Conduction-band offset to Si (unit `"eV"`).
    ConductionOffset,
    /// Valence-band offset to Si (unit `"eV"`).
    ValenceOffset,
    /// Electron effective mass in units of the free-electron mass (unit
    /// `"m_e"`).
    ElectronMass,
    /// Depth of an electron trap level below the conduction-band minimum
    /// (unit `"eV"`).
    TrapDepth,
}

/// How a reported value was obtained.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    /// Calculated in the cited paper (DFT or similar).
    Dft,
    /// Measured in the cited paper.
    Measured,
    /// Reviewed or compiled: the cited paper quotes it, the primary source is
    /// elsewhere.
    Reviewed,
    /// Read from a plotted figure (about 0.1 eV reading error).
    ReadOff,
}

/// One reported value, with where it was read.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Reported {
    /// Which quantity.
    pub quantity: Quantity,
    /// The value, with unit and citation key.
    pub parameter: Parameter,
    /// How it was obtained.
    pub kind: Kind,
    /// Table, equation, figure or page in the source, and the stated
    /// conditions (phase, film, method).
    pub location: &'static str,
}

/// Reading error of a value taken from a figure, in eV (about 0.1 eV; an
/// estimate of the reader, not a number a source states).
const READ_OFF_UNCERTAINTY_EV: f64 = 0.1;

const fn ev(
    quantity: Quantity,
    value: f64,
    source: Source,
    kind: Kind,
    location: &'static str,
) -> Reported {
    Reported {
        quantity,
        parameter: Parameter::new(
            value,
            "eV",
            source,
            match kind {
                Kind::ReadOff => Some(READ_OFF_UNCERTAINTY_EV),
                _ => None,
            },
        ),
        kind,
        location,
    }
}

const fn eps(value: f64, source: Source, kind: Kind, location: &'static str) -> Reported {
    Reported {
        quantity: Quantity::Permittivity,
        parameter: Parameter::new(value, "1", source, None),
        kind,
        location,
    }
}

const fn mass(value: f64, source: Source, kind: Kind, location: &'static str) -> Reported {
    Reported {
        quantity: Quantity::ElectronMass,
        parameter: Parameter::new(value, "m_e", source, None),
        kind,
        location,
    }
}

/// The reported values of one material.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MaterialSet {
    /// The material.
    pub name: &'static str,
    entries: &'static [Reported],
}

impl MaterialSet {
    /// Every reported entry, in source order.
    #[must_use]
    pub const fn entries(&self) -> &'static [Reported] {
        self.entries
    }

    /// The entries for one quantity (empty when no read source gives it).
    pub fn values(&self, quantity: Quantity) -> impl Iterator<Item = &'static Reported> {
        self.entries.iter().filter(move |e| e.quantity == quantity)
    }

    /// Smallest and largest reported value of a quantity, or `None` when no
    /// source gives it. This is the spread across sources, phases and kinds.
    #[must_use]
    pub fn spread(&self, quantity: Quantity) -> Option<(f64, f64)> {
        self.values(quantity)
            .map(|e| e.parameter.value())
            .fold(None, |acc, v| match acc {
                None => Some((v, v)),
                Some((lo, hi)) => Some((lo.min(v), hi.max(v))),
            })
    }
}

use Kind::{Dft, Measured, ReadOff, Reviewed};
use Quantity::{BandGap, ConductionOffset, TrapDepth, ValenceOffset};

const HFO2_ENTRIES: &[Reported] = &[
    eps(25.0, RW15, Reviewed, "RW15 Table 1 (p. 5); candidate gate dielectric, phase not stated"),
    ev(BandGap, 5.8, RW15, Reviewed, "RW15 Table 1: experimental band gap"),
    ev(ConductionOffset, 1.4, RW15, Reviewed, "RW15 Table 1: consensus CB offset to Si"),
    ev(ConductionOffset, 1.3, RW15, Dft, "RW15 Table 3: LDA / MIGS calculation"),
    ev(ConductionOffset, 1.3, RW15, Reviewed, "RW15 Table 3: Sayan 2002, photoemission"),
    ev(ConductionOffset, 2.0, RW15, Reviewed, "RW15 Table 3: Afanas'ev 2002, internal photoemission"),
    ev(ConductionOffset, 1.5, RW15, ReadOff, "RW15 Fig. 28 (p. 16): predicted (MIGS/CNL); the HfO2 label is staggered, bar assigned as 1.5 / 3.4"),
    ev(ConductionOffset, 1.4, RW15, ReadOff, "RW15 Fig. 33 (p. 18): c-HfO2 defect diagram, Si edges against the HfO2 gap"),
    ev(ValenceOffset, 3.4, RW15, ReadOff, "RW15 Fig. 28 (p. 16): predicted (MIGS/CNL)"),
    ev(ValenceOffset, 3.2, RW15, ReadOff, "RW15 Fig. 33 (p. 18): c-HfO2 defect diagram"),
    ev(TrapDepth, 0.8, RW15, Reviewed, "RW15 sec. 5.2 (p. 20), Mitard: detrapping versus temperature"),
    ev(TrapDepth, 1.5, RW15, Reviewed, "RW15 sec. 5.2 (p. 20), Mitard: detrapping versus temperature"),
    ev(TrapDepth, 2.0, S26, Reviewed, "S26 sec. 5 (p. 7), its ref. [37]: single polaron trap, amorphous HfO2, DFT"),
    ev(TrapDepth, 3.0, S26, Reviewed, "S26 sec. 5 (p. 7), its ref. [37]: bipolaron trap, amorphous HfO2, DFT"),
    ev(TrapDepth, 2.0, S26, Measured, "S26 sec. 2 (p. 2), Fig. 1b: EPDS photon energy, lower end of 2 to 3.5, 19 nm ALD HfO2 on SiO2/Si; optical"),
    ev(TrapDepth, 3.5, S26, Measured, "S26 sec. 2 (p. 2), Fig. 1b: EPDS photon energy, upper end of 2 to 3.5, 19 nm ALD HfO2 on SiO2/Si; optical"),
];

const AL2O3_ENTRIES: &[Reported] = &[
    eps(9.0, RW15, Reviewed, "RW15 Table 1 (p. 5): sapphire"),
    eps(8.0, RW15, Reviewed, "RW15 Table 1 (p. 5): ALD"),
    ev(BandGap, 8.8, RW15, Reviewed, "RW15 Table 1 and sec. 4.1 (p. 11): sapphire (corundum)"),
    ev(BandGap, 6.4, RW15, Reviewed, "RW15 Table 1: ALD"),
    ev(BandGap, 6.2, RW15, Reviewed, "RW15 sec. 4.1 (p. 11): amorphous, lower end of 6.2 to 6.6"),
    ev(BandGap, 6.6, RW15, Reviewed, "RW15 sec. 4.1 (p. 11): amorphous, upper end of 6.2 to 6.6"),
    ev(BandGap, 5.6, S26, Dft, "S26 sec. 4.1 (p. 4): Kohn-Sham gap, PBE0-TC-LRC, average of 110 melt-quench amorphous models"),
    ev(ConductionOffset, 2.8, RW15, Reviewed, "RW15 Table 1: sapphire"),
    ev(ConductionOffset, 1.6, RW15, Reviewed, "RW15 Table 1: ALD"),
    ev(ConductionOffset, 2.4, RW15, Dft, "RW15 Table 3: LDA / MIGS calculation"),
    ev(ConductionOffset, 2.8, RW15, Reviewed, "RW15 Table 3: Ludeke 2000"),
    ev(ConductionOffset, 2.2, RW15, Reviewed, "RW15 Table 3: Afanas'ev 2007, ALD"),
    ev(ValenceOffset, 4.9, RW15, ReadOff, "RW15 Fig. 28 (p. 16): predicted; based on the 8.8 eV corundum gap (2.8 + 1.1 + 4.9)"),
    ev(TrapDepth, 1.7, S26, Dft, "S26 sec. 4.1 (p. 5): spontaneous intrinsic trap, Kohn-Sham level, lower end of 1.7 to 3.0, amorphous models"),
    ev(TrapDepth, 3.0, S26, Dft, "S26 sec. 4.1 (p. 5): spontaneous intrinsic trap, Kohn-Sham level, upper end of 1.7 to 3.0, amorphous models"),
    ev(TrapDepth, 2.4, S26, Dft, "S26 sec. 4.2 (p. 6): activated intrinsic trap, Kohn-Sham level, upper end of 1.7 to 2.4, amorphous models"),
    ev(TrapDepth, 2.0, S26, Measured, "S26 sec. 2 (p. 2), Fig. 1a: EPDS photon energy, lower end of 2 to 3.5, 20 nm ALD Al2O3 on SiO2/Si; optical"),
    ev(TrapDepth, 3.5, S26, Measured, "S26 sec. 2 (p. 2), Fig. 1a: EPDS photon energy, upper end of 2 to 3.5, 20 nm ALD Al2O3 on SiO2/Si; optical"),
];

const SIN_ENTRIES: &[Reported] = &[
    eps(7.0, RW15, Reviewed, "RW15 Table 1 (p. 5)"),
    eps(7.0, G12, Reviewed, "G12 sec. 1 (p. 498): amorphous"),
    ev(BandGap, 5.3, RW15, Reviewed, "RW15 Table 1"),
    ev(BandGap, 4.5, G12, Dft, "G12 sec. 4 (p. 501): alpha-Si3N4, PBE; stated to agree with optical and injection-barrier data on the amorphous phase"),
    ev(BandGap, 4.6, G12, Reviewed, "G12 Fig. 12 (p. 504): amorphous Si3N4, empirical diagram (its E_c and E_v lines are 4.5 eV apart)"),
    ev(ConductionOffset, 2.4, RW15, Reviewed, "RW15 Table 1 and Fig. 28"),
    ev(ValenceOffset, 1.8, RW15, ReadOff, "RW15 Fig. 28 (p. 16); goes with the 5.3 eV gap of RW15 Table 1, not with 4.5 eV"),
    mass(0.4, G12, Reviewed, "G12 p. 500: experimental m_e = m_h = 0.4 to 0.5 m_0, amorphous; lower end"),
    mass(0.5, G12, Reviewed, "G12 p. 500: experimental m_e = m_h = 0.4 to 0.5 m_0, amorphous; upper end"),
    mass(0.5, G12, Dft, "G12 p. 501: light electron mass, alpha-Si3N4, degeneracy included"),
    ev(TrapDepth, 1.5, G12, Reviewed, "G12 sec. 1 (p. 498): deep electron and hole traps, W about 1.5 eV"),
    ev(TrapDepth, 1.6, GK21, Reviewed, "GK21 p. 2, its refs. 1 and 38: multiphonon trap ionisation energy W_t"),
];

/// HfO2.
pub const HFO2: MaterialSet = MaterialSet {
    name: "HfO2",
    entries: HFO2_ENTRIES,
};

/// Al2O3.
pub const AL2O3: MaterialSet = MaterialSet {
    name: "Al2O3",
    entries: AL2O3_ENTRIES,
};

/// SiN (Si3N4 and SiNx as the sources label it).
pub const SIN: MaterialSet = MaterialSet {
    name: "SiN",
    entries: SIN_ENTRIES,
};

/// HfO2 values.
#[must_use]
pub const fn hfo2() -> MaterialSet {
    HFO2
}

/// Al2O3 values.
#[must_use]
pub const fn al2o3() -> MaterialSet {
    AL2O3
}

/// SiN values.
#[must_use]
pub const fn sin() -> MaterialSet {
    SIN
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fields::{solve_stack, Layer};

    const PROVENANCE: &str = include_str!("../../../docs/data-provenance.md");

    fn sets() -> [MaterialSet; 3] {
        [hfo2(), al2o3(), sin()]
    }

    fn vals(s: &MaterialSet, q: Quantity) -> Vec<f64> {
        s.values(q).map(|e| e.parameter.value()).collect()
    }

    #[test]
    fn values_equal_the_cited_ones() {
        let h = hfo2();
        assert_eq!(vals(&h, Quantity::Permittivity), [25.0]);
        assert_eq!(vals(&h, BandGap), [5.8]);
        assert_eq!(vals(&h, ConductionOffset), [1.4, 1.3, 1.3, 2.0, 1.5, 1.4]);
        assert_eq!(vals(&h, ValenceOffset), [3.4, 3.2]);
        let a = al2o3();
        assert_eq!(vals(&a, Quantity::Permittivity), [9.0, 8.0]);
        assert_eq!(vals(&a, BandGap), [8.8, 6.4, 6.2, 6.6, 5.6]);
        assert_eq!(vals(&a, ConductionOffset), [2.8, 1.6, 2.4, 2.8, 2.2]);
        assert_eq!(vals(&a, ValenceOffset), [4.9]);
        let n = sin();
        assert_eq!(vals(&n, Quantity::Permittivity), [7.0, 7.0]);
        assert_eq!(vals(&n, BandGap), [5.3, 4.5, 4.6]);
        assert_eq!(vals(&n, ConductionOffset), [2.4]);
        assert_eq!(vals(&n, ValenceOffset), [1.8]);
        assert_eq!(vals(&n, Quantity::ElectronMass), [0.4, 0.5, 0.5]);
        assert_eq!(vals(&n, TrapDepth), [1.5, 1.6]);
    }

    #[test]
    fn spread_is_recorded_not_collapsed() {
        assert_eq!(hfo2().spread(ConductionOffset), Some((1.3, 2.0)));
        assert_eq!(al2o3().spread(ConductionOffset), Some((1.6, 2.8)));
        assert_eq!(al2o3().spread(BandGap), Some((5.6, 8.8)));
        assert_eq!(sin().spread(BandGap), Some((4.5, 5.3)));
        assert_eq!(hfo2().spread(TrapDepth), Some((0.8, 3.5)));
    }

    #[test]
    fn absent_quantities_stay_absent() {
        // No read source gives an electron effective mass for these two.
        assert_eq!(hfo2().spread(Quantity::ElectronMass), None);
        assert_eq!(al2o3().spread(Quantity::ElectronMass), None);
        assert_eq!(hfo2().values(Quantity::ElectronMass).count(), 0);
        // SiN has a band-gap-consistent VBO from one source only.
        assert_eq!(sin().values(ValenceOffset).count(), 1);
    }

    #[test]
    fn every_entry_is_cited_with_a_location_and_a_unit() {
        for s in sets() {
            for e in s.entries() {
                assert!(!e.parameter.is_assumed(), "{} {:?}", s.name, e.location);
                assert!(e.location.contains(' '), "{} {:?}", s.name, e.location);
                let unit = match e.quantity {
                    Quantity::Permittivity => "1",
                    Quantity::ElectronMass => "m_e",
                    _ => "eV",
                };
                assert_eq!(e.parameter.unit(), unit, "{} {:?}", s.name, e.location);
                assert!(e.parameter.value() > 0.0);
                let expected = (e.kind == Kind::ReadOff).then_some(0.1);
                assert_eq!(
                    e.parameter.uncertainty(),
                    expected,
                    "{} {:?}",
                    s.name,
                    e.location
                );
            }
        }
    }

    #[test]
    fn every_citation_key_is_in_the_sets_provenance_row() {
        for s in sets() {
            let row = PROVENANCE
                .lines()
                .find(|l| l.starts_with(&format!("| `materials::{}`", s.name)))
                .unwrap_or_else(|| panic!("no provenance row for {}", s.name));
            for e in s.entries() {
                let crate::parameter::Source::Citation(key) = e.parameter.source() else {
                    panic!("not a citation");
                };
                assert!(row.contains(key), "{} row lacks {key}", s.name);
            }
        }
    }

    /// Uncharged two-layer stack from the set permittivities:
    /// `E1 / E2 = eps2 / eps1`.
    #[test]
    fn stack_field_ratio_follows_the_permittivities() {
        let eps1 = hfo2().spread(Quantity::Permittivity).unwrap().1;
        let eps2 = al2o3().spread(Quantity::Permittivity).unwrap().1;
        let layers = [Layer::new(2e-9, eps1), Layer::new(3e-9, eps2)];
        let sol = solve_stack(&layers, 2.0, &[]).unwrap();
        let ratio = sol.field[0] / sol.field[1];
        assert!((ratio - eps2 / eps1).abs() < 1e-12 * ratio, "{ratio}");
        let sum: f64 = sol.voltage_drop.iter().sum();
        assert!((sum - 2.0).abs() < 1e-12);
    }
}
