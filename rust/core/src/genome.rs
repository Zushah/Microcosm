use std::error::Error;
use std::fmt;

use serde::{Deserialize, Serialize};

use crate::chem::{ELEMENT_COUNT, ELEMENT_ORDER, ElementAmounts};
use crate::config::MutationConfig;
use crate::rng::Rng;

pub const MIN_CELL_ENZYMES: usize = 1;
pub const MAX_CELL_ENZYMES: usize = 10;
pub const GENOME_PATCH_SCHEMA: &str = "microcosm.genome_patch.v7";
pub const DEFAULT_HALF_SATURATION: f32 = 0.1;
pub const FOUNDER_ENGINE_RATE: f32 = 0.8;
pub const FOUNDER_ENGINE_ENVAL_THROUGHPUT: f32 = 0.18;
const FOUNDER_ENGINE_HARVEST_FRACTION: f32 = 0.65;

const STOICHIOMETRY_EPSILON: f64 = 1.0e-6;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct LineageId(pub u64);

impl LineageId {
    pub const fn raw(self) -> u64 {
        self.0
    }
}

impl fmt::Display for LineageId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.0)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Enzyme {
    pub reactants: ElementAmounts,
    pub products: ElementAmounts,
    pub rate: f32,
    pub half_saturation: f32,
    pub energy_harvest_fraction: f32,
    pub secretion_fraction: f32,
    pub body_fraction: f32,
    pub boundary_fraction: f32,
    pub enval_optimum: f32,
    pub enval_sigma: f32,
    pub enval_throughput: f32,
    pub enval_energy_fraction: f32,
    pub enval_release_fraction: f32,
    pub enval_pump: f32,
    pub exposure: f32,
}

pub const ENZYME_GENE_NAMES: [&str; 13] = [
    "rate",
    "half_saturation",
    "energy_harvest_fraction",
    "secretion_fraction",
    "body_fraction",
    "boundary_fraction",
    "enval_optimum",
    "enval_sigma",
    "enval_throughput",
    "enval_energy_fraction",
    "enval_release_fraction",
    "enval_pump",
    "exposure",
];

impl Enzyme {
    pub fn gene_values(&self) -> [f32; 13] {
        [
            self.rate,
            self.half_saturation,
            self.energy_harvest_fraction,
            self.secretion_fraction,
            self.body_fraction,
            self.boundary_fraction,
            self.enval_optimum,
            self.enval_sigma,
            self.enval_throughput,
            self.enval_energy_fraction,
            self.enval_release_fraction,
            self.enval_pump,
            self.exposure,
        ]
    }

    pub fn metabolic(
        reactants: ElementAmounts,
        products: ElementAmounts,
        rate: f32,
        energy_harvest_fraction: f32,
        secretion_fraction: f32,
    ) -> Self {
        Self {
            reactants,
            products,
            rate,
            half_saturation: DEFAULT_HALF_SATURATION,
            energy_harvest_fraction,
            secretion_fraction,
            body_fraction: 0.0,
            boundary_fraction: 0.0,
            enval_optimum: 0.0,
            enval_sigma: 0.18,
            enval_throughput: 0.12,
            enval_energy_fraction: 2.0 / 3.0,
            enval_release_fraction: 1.0 / 3.0,
            enval_pump: 0.3,
            exposure: 0.0,
        }
    }

    pub fn founder_downhill() -> Self {
        let mut enzyme = Self::metabolic(
            ElementAmounts::new([0.0, 0.0, 0.0, 1.0, 0.0, 0.0]),
            ElementAmounts::new([1.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
            0.85,
            0.65,
            0.08,
        );
        enzyme.body_fraction = 0.2;
        enzyme.boundary_fraction = 0.2;
        enzyme
    }

    pub fn founder_engine_forward() -> Self {
        Self::founder_engine(
            ElementAmounts::new([0.0, 1.0, 0.0, 0.0, 0.0, 0.0]),
            ElementAmounts::new([0.0, 0.0, 1.0, 0.0, 0.0, 0.0]),
        )
    }

    pub fn founder_engine_reverse() -> Self {
        Self::founder_engine(
            ElementAmounts::new([0.0, 0.0, 1.0, 0.0, 0.0, 0.0]),
            ElementAmounts::new([0.0, 1.0, 0.0, 0.0, 0.0, 0.0]),
        )
    }

    fn founder_engine(reactants: ElementAmounts, products: ElementAmounts) -> Self {
        let mut enzyme = Self::metabolic(
            reactants,
            products,
            FOUNDER_ENGINE_RATE,
            FOUNDER_ENGINE_HARVEST_FRACTION,
            0.0,
        );
        enzyme.body_fraction = 0.12;
        enzyme.boundary_fraction = 0.12;
        enzyme.enval_throughput = FOUNDER_ENGINE_ENVAL_THROUGHPUT;
        enzyme.enval_pump = 0.0;
        enzyme
    }

    pub fn validate(&self) -> Result<(), CatalystError> {
        self.reactants
            .validate_nonnegative("reactants")
            .map_err(|error| CatalystError::new(error.to_string()))?;
        self.products
            .validate_nonnegative("products")
            .map_err(|error| CatalystError::new(error.to_string()))?;
        for (name, value) in [
            ("rate", self.rate),
            ("half_saturation", self.half_saturation),
            ("energy_harvest_fraction", self.energy_harvest_fraction),
            ("secretion_fraction", self.secretion_fraction),
            ("body_fraction", self.body_fraction),
            ("boundary_fraction", self.boundary_fraction),
            ("enval_optimum", self.enval_optimum),
            ("enval_sigma", self.enval_sigma),
            ("enval_throughput", self.enval_throughput),
            ("enval_energy_fraction", self.enval_energy_fraction),
            ("enval_release_fraction", self.enval_release_fraction),
            ("enval_pump", self.enval_pump),
            ("exposure", self.exposure),
        ] {
            if !value.is_finite() {
                return Err(CatalystError::new(format!("{name} must be finite")));
            }
        }
        if self.rate <= 0.0 {
            return Err(CatalystError::new("rate must be > 0"));
        }
        if self.half_saturation <= 0.0 {
            return Err(CatalystError::new("half_saturation must be > 0"));
        }
        if self.enval_sigma <= 0.0 {
            return Err(CatalystError::new("enval_sigma must be > 0"));
        }
        for (name, value) in [
            ("energy_harvest_fraction", self.energy_harvest_fraction),
            ("secretion_fraction", self.secretion_fraction),
            ("body_fraction", self.body_fraction),
            ("boundary_fraction", self.boundary_fraction),
            ("enval_energy_fraction", self.enval_energy_fraction),
            ("enval_release_fraction", self.enval_release_fraction),
            ("exposure", self.exposure),
        ] {
            if !(0.0..=1.0).contains(&value) {
                return Err(CatalystError::new(format!("{name} must be in [0, 1]")));
            }
        }
        if self.secretion_fraction + self.body_fraction + self.boundary_fraction > 1.0 + 1.0e-6 {
            return Err(CatalystError::new(
                "routing fractions must sum to at most 1",
            ));
        }
        if self.enval_throughput < 0.0 || self.enval_pump < 0.0 {
            return Err(CatalystError::new(
                "enval_throughput and enval_pump must be nonnegative",
            ));
        }
        if self.enval_energy_fraction + self.enval_release_fraction > 1.0 + 1.0e-6 {
            return Err(CatalystError::new(
                "enval energy and release fractions must sum to at most 1",
            ));
        }

        let reactant_total = self.reactants.total();
        let product_total = self.products.total();
        if reactant_total <= STOICHIOMETRY_EPSILON || product_total <= STOICHIOMETRY_EPSILON {
            return Err(CatalystError::new(
                "reactants and products must each have positive total stoichiometry",
            ));
        }
        let tolerance = STOICHIOMETRY_EPSILON * reactant_total.max(product_total).max(1.0);
        if (reactant_total - product_total).abs() > tolerance {
            return Err(CatalystError::new(
                "reactant and product scalar totals must be equal",
            ));
        }
        let distinct = ELEMENT_ORDER
            .iter()
            .any(|element| (self.reactants[*element] - self.products[*element]).abs() > 1.0e-6);
        if !distinct {
            return Err(CatalystError::new(
                "reactant and product stoichiometry must be distinct",
            ));
        }
        Ok(())
    }

    fn copied(&self, mutation: MutationConfig, rng: &mut Rng) -> Self {
        let MutationConfig { rate, step } = mutation;
        let mut copy = *self;
        for side in [&mut copy.reactants, &mut copy.products] {
            if rng.chance(rate) {
                swap_form(side, rng);
            }
        }
        for size in [
            &mut copy.rate,
            &mut copy.half_saturation,
            &mut copy.enval_sigma,
        ] {
            if rng.chance(rate) {
                *size = (f64::from(*size) * rng.gaussian(0.0, step).exp()) as f32;
            }
        }
        if rng.chance(rate) {
            copy.enval_optimum += rng.gaussian(0.0, step) as f32;
        }
        for amount in [&mut copy.enval_throughput, &mut copy.enval_pump] {
            if rng.chance(rate) {
                *amount = (*amount + rng.gaussian(0.0, step) as f32).max(0.0);
            }
        }
        for shares in [
            &mut [
                &mut copy.secretion_fraction,
                &mut copy.body_fraction,
                &mut copy.boundary_fraction,
            ][..],
            &mut [
                &mut copy.enval_energy_fraction,
                &mut copy.enval_release_fraction,
            ][..],
            &mut [&mut copy.energy_harvest_fraction][..],
            &mut [&mut copy.exposure][..],
        ] {
            if rng.chance(rate) {
                shift_share(shares, step, rng);
            }
        }
        if copy.validate().is_ok() { copy } else { *self }
    }
}

fn swap_form(side: &mut ElementAmounts, rng: &mut Rng) {
    let present = ELEMENT_ORDER.map(|element| side[element] > 0.0);
    let count = present.iter().filter(|present| **present).count();
    let Some(from) = (0..ELEMENT_COUNT)
        .filter(|index| present[*index])
        .nth(rng.usize(count))
    else {
        return;
    };
    let to = other_index(from, ELEMENT_COUNT, rng);
    let amounts = side.as_mut_array();
    amounts[to] += amounts[from];
    amounts[from] = 0.0;
}

fn shift_share(shares: &mut [&mut f32], step: f64, rng: &mut Rng) {
    let parts = shares.len() + 1;
    let from = rng.usize(parts);
    let to = other_index(from, parts, rng);
    let rest = 1.0 - shares.iter().map(|share| f64::from(**share)).sum::<f64>();
    let held = shares
        .get(from)
        .map_or(rest.max(0.0), |share| f64::from(**share));
    let moved = rng.gaussian(0.0, step).abs().min(held);
    if let Some(share) = shares.get_mut(from) {
        **share = (f64::from(**share) - moved) as f32;
    }
    if let Some(share) = shares.get_mut(to) {
        **share = (f64::from(**share) + moved).min(1.0) as f32;
    }
}

fn other_index(index: usize, count: usize, rng: &mut Rng) -> usize {
    let other = rng.usize(count - 1);
    if other >= index { other + 1 } else { other }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CatalystError {
    message: String,
}

impl CatalystError {
    fn new(message: impl Into<String>) -> Self {
        Self {
            message: message.into(),
        }
    }
}

impl fmt::Display for CatalystError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.message)
    }
}

impl Error for CatalystError {}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Genome {
    pub enzymes: Vec<Enzyme>,
    pub lineage_id: LineageId,
}

impl Genome {
    pub fn random_founder(rng: &mut Rng, average_enval: f32) -> Self {
        let enval_optimum = average_enval + (rng.next_f32() - 0.5) * 0.20;
        let mut enzymes = vec![
            Enzyme::founder_downhill(),
            Enzyme::founder_engine_forward(),
            Enzyme::founder_engine_reverse(),
        ];
        for enzyme in &mut enzymes {
            enzyme.enval_optimum = enval_optimum;
        }
        Self {
            enzymes,
            lineage_id: LineageId(rng.usize(1_000_000_000) as u64),
        }
    }

    pub fn mutate(&self, mutation: MutationConfig, rng: &mut Rng) -> Self {
        let mut enzymes = Vec::with_capacity(self.enzymes.len() + 1);
        for (index, enzyme) in self.enzymes.iter().enumerate() {
            let others = enzymes.len() + self.enzymes.len() - index - 1;
            let mut copies = 1;
            if rng.chance(mutation.rate) {
                copies = if rng.chance(0.5) { 0 } else { 2 };
                if !(MIN_CELL_ENZYMES..=MAX_CELL_ENZYMES).contains(&(others + copies)) {
                    copies = 1;
                }
            }
            for _ in 0..copies {
                enzymes.push(enzyme.copied(mutation, rng));
            }
        }
        Self {
            enzymes,
            lineage_id: self.lineage_id,
        }
    }

    pub fn mean_enval_optimum(&self) -> f32 {
        let mut weighted = 0.0_f64;
        let mut rate_total = 0.0_f64;
        for enzyme in &self.enzymes {
            let rate = f64::from(enzyme.rate);
            weighted += rate * f64::from(enzyme.enval_optimum);
            rate_total += rate;
        }
        if rate_total > 0.0 {
            (weighted / rate_total) as f32
        } else {
            0.0
        }
    }

    pub fn enval_optimum_spread(&self) -> f32 {
        let mut min = f32::INFINITY;
        let mut max = f32::NEG_INFINITY;
        for enzyme in &self.enzymes {
            min = min.min(enzyme.enval_optimum);
            max = max.max(enzyme.enval_optimum);
        }
        if min <= max { max - min } else { 0.0 }
    }

    pub fn validate(&self) -> Result<(), CatalystError> {
        if self.enzymes.len() < MIN_CELL_ENZYMES || self.enzymes.len() > MAX_CELL_ENZYMES {
            return Err(CatalystError::new("enzyme count is outside allowed bounds"));
        }
        for enzyme in &self.enzymes {
            enzyme.validate()?;
        }
        Ok(())
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GenomePatchError {
    message: String,
}

impl GenomePatchError {
    fn new(message: impl Into<String>) -> Self {
        Self {
            message: message.into(),
        }
    }
}

impl fmt::Display for GenomePatchError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.message)
    }
}

impl Error for GenomePatchError {}

#[derive(Clone, Debug, Default, PartialEq, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GenomePatch {
    pub schema: Option<String>,
    #[serde(default)]
    pub enzymes: Vec<EnzymePatchOperation>,
}

impl GenomePatch {
    pub fn apply_to_genome(&self, genome: &mut Genome) -> Result<Vec<String>, GenomePatchError> {
        if let Some(schema) = &self.schema
            && schema != GENOME_PATCH_SCHEMA
        {
            return Err(GenomePatchError::new(format!(
                "unsupported genome patch schema '{schema}'"
            )));
        }
        let mut changed_fields = Vec::new();
        for operation in &self.enzymes {
            operation.apply_to_enzymes(&mut genome.enzymes, &mut changed_fields)?;
        }
        genome
            .validate()
            .map_err(|error| GenomePatchError::new(error.to_string()))?;
        Ok(changed_fields)
    }
}

#[derive(Clone, Debug, Default, PartialEq, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct EnzymePatchOperation {
    pub op: String,
    pub index: Option<usize>,
    pub fields: Option<EnzymeFieldPatch>,
    pub enzyme: Option<EnzymeFieldPatch>,
}

impl EnzymePatchOperation {
    fn apply_to_enzymes(
        &self,
        enzymes: &mut Vec<Enzyme>,
        changed_fields: &mut Vec<String>,
    ) -> Result<(), GenomePatchError> {
        match self.op.as_str() {
            "update" => {
                let index = self.required_index()?;
                let fields = self.fields.as_ref().ok_or_else(|| {
                    GenomePatchError::new("enzyme update operation requires fields")
                })?;
                let enzyme = enzymes
                    .get_mut(index)
                    .ok_or_else(|| GenomePatchError::new(format!("no enzyme at index {index}")))?;
                fields.apply_to_enzyme(enzyme, &format!("enzyme[{index}]"), changed_fields)
            }
            "append" => {
                if enzymes.len() >= MAX_CELL_ENZYMES {
                    return Err(GenomePatchError::new(format!(
                        "cannot append enzyme: max enzyme count is {MAX_CELL_ENZYMES}"
                    )));
                }
                let fields = self
                    .enzyme
                    .as_ref()
                    .or(self.fields.as_ref())
                    .ok_or_else(|| {
                        GenomePatchError::new("enzyme append operation requires enzyme fields")
                    })?;
                let index = enzymes.len();
                let mut enzyme = fields.build_new_enzyme();
                fields.apply_to_enzyme(&mut enzyme, &format!("enzyme[{index}]"), changed_fields)?;
                enzymes.push(enzyme);
                changed_fields.push(format!("enzyme[{index}].append"));
                Ok(())
            }
            "replace" => {
                let index = self.required_index()?;
                let fields = self
                    .enzyme
                    .as_ref()
                    .or(self.fields.as_ref())
                    .ok_or_else(|| {
                        GenomePatchError::new("enzyme replace operation requires enzyme fields")
                    })?;
                if index >= enzymes.len() {
                    return Err(GenomePatchError::new(format!("no enzyme at index {index}")));
                }
                let mut enzyme = fields.build_new_enzyme();
                fields.apply_to_enzyme(&mut enzyme, &format!("enzyme[{index}]"), changed_fields)?;
                enzymes[index] = enzyme;
                changed_fields.push(format!("enzyme[{index}].replace"));
                Ok(())
            }
            "remove" => {
                let index = self.required_index()?;
                if enzymes.len() <= MIN_CELL_ENZYMES {
                    return Err(GenomePatchError::new(format!(
                        "cannot remove enzyme: min enzyme count is {MIN_CELL_ENZYMES}"
                    )));
                }
                if index >= enzymes.len() {
                    return Err(GenomePatchError::new(format!("no enzyme at index {index}")));
                }
                enzymes.remove(index);
                changed_fields.push(format!("enzyme[{index}].remove"));
                Ok(())
            }
            other => Err(GenomePatchError::new(format!(
                "unsupported enzyme patch op '{other}'"
            ))),
        }
    }

    fn required_index(&self) -> Result<usize, GenomePatchError> {
        self.index.ok_or_else(|| {
            GenomePatchError::new(format!("enzyme {} operation requires index", self.op))
        })
    }
}

#[derive(Clone, Debug, Default, PartialEq, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct EnzymeFieldPatch {
    pub reactants: Option<[f32; ELEMENT_COUNT]>,
    pub products: Option<[f32; ELEMENT_COUNT]>,
    pub rate: Option<f32>,
    pub half_saturation: Option<f32>,
    pub energy_harvest_fraction: Option<f32>,
    pub secretion_fraction: Option<f32>,
    pub body_fraction: Option<f32>,
    pub boundary_fraction: Option<f32>,
    pub enval_optimum: Option<f32>,
    pub enval_sigma: Option<f32>,
    pub enval_throughput: Option<f32>,
    pub enval_energy_fraction: Option<f32>,
    pub enval_release_fraction: Option<f32>,
    pub enval_pump: Option<f32>,
    pub exposure: Option<f32>,
}

impl EnzymeFieldPatch {
    fn build_new_enzyme(&self) -> Enzyme {
        Enzyme::founder_downhill()
    }

    fn apply_to_enzyme(
        &self,
        enzyme: &mut Enzyme,
        label: &str,
        changed_fields: &mut Vec<String>,
    ) -> Result<(), GenomePatchError> {
        if let Some(values) = self.reactants {
            enzyme.reactants = patch_element_amounts(&format!("{label}.reactants"), values)?;
            changed_fields.push(format!("{label}.reactants"));
        }
        if let Some(values) = self.products {
            enzyme.products = patch_element_amounts(&format!("{label}.products"), values)?;
            changed_fields.push(format!("{label}.products"));
        }
        macro_rules! set_enzyme_field {
            ($field:ident, $validator:ident) => {
                if let Some(value) = self.$field {
                    enzyme.$field = $validator(&format!("{label}.{}", stringify!($field)), value)?;
                    changed_fields.push(format!("{label}.{}", stringify!($field)));
                }
            };
        }
        set_enzyme_field!(rate, positive_f32);
        set_enzyme_field!(half_saturation, positive_f32);
        set_enzyme_field!(energy_harvest_fraction, probability_f32);
        set_enzyme_field!(secretion_fraction, probability_f32);
        set_enzyme_field!(body_fraction, probability_f32);
        set_enzyme_field!(boundary_fraction, probability_f32);
        set_enzyme_field!(enval_optimum, finite_f32);
        set_enzyme_field!(enval_sigma, positive_f32);
        set_enzyme_field!(enval_throughput, nonnegative_f32);
        set_enzyme_field!(enval_energy_fraction, probability_f32);
        set_enzyme_field!(enval_release_fraction, probability_f32);
        set_enzyme_field!(enval_pump, nonnegative_f32);
        set_enzyme_field!(exposure, probability_f32);
        enzyme
            .validate()
            .map_err(|error| GenomePatchError::new(format!("{label}: {error}")))
    }
}

fn patch_element_amounts(
    name: &str,
    values: [f32; ELEMENT_COUNT],
) -> Result<ElementAmounts, GenomePatchError> {
    for (index, value) in values.iter().enumerate() {
        if !value.is_finite() || *value < 0.0 {
            return Err(GenomePatchError::new(format!(
                "{name}[{index}] must be finite and nonnegative"
            )));
        }
    }
    Ok(ElementAmounts::new(values))
}

fn finite_f32(name: &str, value: f32) -> Result<f32, GenomePatchError> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(GenomePatchError::new(format!("{name} must be finite")))
    }
}

fn positive_f32(name: &str, value: f32) -> Result<f32, GenomePatchError> {
    let value = finite_f32(name, value)?;
    if value > 0.0 {
        Ok(value)
    } else {
        Err(GenomePatchError::new(format!("{name} must be > 0")))
    }
}

fn nonnegative_f32(name: &str, value: f32) -> Result<f32, GenomePatchError> {
    let value = finite_f32(name, value)?;
    if value >= 0.0 {
        Ok(value)
    } else {
        Err(GenomePatchError::new(format!("{name} must be >= 0")))
    }
}

fn probability_f32(name: &str, value: f32) -> Result<f32, GenomePatchError> {
    let value = finite_f32(name, value)?;
    if (0.0..=1.0).contains(&value) {
        Ok(value)
    } else {
        Err(GenomePatchError::new(format!("{name} must be in [0, 1]")))
    }
}
