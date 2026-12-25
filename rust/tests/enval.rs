mod common;

use common::*;
use microcosmcore::{Config, Enzyme, Genome, Position, TileId, World};

fn bits(values: &[f32]) -> Vec<u32> {
    values.iter().map(|value| value.to_bits()).collect()
}

#[test]
fn the_enval_ledger_closes_with_landscape_cells_recharge_and_edits() {
    let mut world = founded_world("enval-ledger-landscape", 64, 48, 12);
    for tick in 1..=2_000 {
        world.step();
        match tick {
            300 => world.adjust_tile_enval(TileId(5), 2.0).unwrap(),
            900 => world.set_tile_enval(TileId(3), -3.0).unwrap(),
            1_400 => {
                for x in 8..24 {
                    for y in 8..24 {
                        let tile = world.tile_id(x, y).unwrap();
                        world.set_tile_enval(tile, 0.05).unwrap();
                    }
                }
            }
            _ => {}
        }
        let residual = world.enval_ledger_residual().abs();
        let allowed = enval_tolerance(&world);
        assert!(
            residual <= allowed,
            "tick {tick}: enval ledger residual {residual} exceeds {allowed}"
        );
    }
    let ledger = world.enval_ledger();
    assert!(ledger.source_inflow != 0.0);
    assert!(ledger.recharge != 0.0);
    assert!(ledger.edits != 0.0);
    assert!(ledger.cell_uptake != 0.0);
    assert!(world.reaction_counters().successes > 0);
    assert!(world.cell_count() > 0);
    world.check_invariants().unwrap();
}

fn cell_free_config(seed: &str) -> Config {
    let mut config = small_config(seed, 64, 48);
    config.enval_landscape.relaxation_per_second = 0.0;
    config.enval_recharge.rate_per_second = 0.0;
    config
}

#[test]
fn diffusion_conserves_enval_and_leaves_a_uniform_field_unchanged() {
    let mut uniform = World::new(cell_free_config("enval-diffusion-uniform")).unwrap();
    for tile in tiles(&uniform) {
        uniform.set_tile_enval(tile, 0.25).unwrap();
    }
    let before = enval_field(&uniform);
    uniform.step_many(200);
    assert_eq!(bits(&enval_field(&uniform)), bits(&before));

    let mut landscape = World::new(cell_free_config("enval-diffusion-landscape")).unwrap();
    let before = enval_field(&landscape);
    let initial = total_enval(&landscape);
    landscape.step_many(200);
    assert_ne!(enval_field(&landscape), before);
    let drift = (total_enval(&landscape) - initial).abs();
    let allowed = enval_tolerance(&landscape);
    assert!(
        drift <= allowed,
        "enval drifted by {drift}, allowed {allowed}"
    );
    assert_ledgers_close(&landscape);
    landscape.check_invariants().unwrap();
}

#[test]
fn recharge_spends_enval_equal_to_the_energy_it_lifts_and_never_flips_a_sign() {
    for (seed, saturating, ticks) in [
        ("recharge-first-law", false, 500),
        ("recharge-saturated", true, 50),
    ] {
        let mut config = small_config(seed, 64, 48);
        config.enval_landscape.relaxation_per_second = 0.0;
        config.enval_diffusivity_per_second = 0.0;
        if saturating {
            uniform_fields(&mut config, [0.0, 0.0, 0.0, 0.0, 0.0, 2.0]);
            config.enval_recharge.rate_per_second = 1_000.0;
        }
        let mut world = World::new(config).unwrap();
        let initial = enval_field(&world);
        let intrinsic_before = field_intrinsic_energy(&world);
        let magnitude_before = total_abs_enval(&world);
        let matter_before = total_matter(&world);
        for tick in 1..=ticks {
            let before = enval_field(&world);
            world.step();
            for (tile, (old, new)) in before.iter().zip(enval_field(&world)).enumerate() {
                assert!(
                    new == 0.0 || new.signum() == old.signum(),
                    "{seed} tick {tick} tile {tile}: recharge flipped {old} to {new}"
                );
                assert!(
                    new.abs() <= old.abs(),
                    "{seed} tick {tick} tile {tile}: |enval| grew"
                );
            }
        }
        if saturating {
            let exhausted = initial
                .iter()
                .zip(enval_field(&world))
                .filter(|(old, new)| new.abs() <= 1.0e-6 * old.abs())
                .count();
            assert!(
                exhausted > world.tile_count() / 2,
                "only {exhausted} tiles exhausted"
            );
        }
        let ledger = world.enval_ledger();
        let lifted = field_intrinsic_energy(&world) - intrinsic_before;
        let spent = magnitude_before - total_abs_enval(&world);
        assert!(ledger.recharge_energy > 0.0);
        assert!(ledger.recharge_amount > 0.0);
        for (name, value) in [("lifted", lifted), ("spent", spent)] {
            let disagreement = relative_change(ledger.recharge_energy, value);
            assert!(
                disagreement <= RECHARGE_REL_TOL,
                "{seed}: {name} {value} vs recharge_energy {} ({disagreement:e})",
                ledger.recharge_energy
            );
        }
        assert!(relative_change(matter_before, total_matter(&world)) <= MATTER_REL_TOL);
        assert_ledgers_close(&world);
    }
}

#[test]
fn enval_edits_are_ledgered() {
    let mut config = cell_free_config("enval-edits");
    config.enval_diffusivity_per_second = 0.0;
    let mut world = World::new(config).unwrap();
    let tile = world.tile_id(10, 20).unwrap();

    let old = world.tile_enval(tile).unwrap();
    let edits = world.enval_ledger().edits;
    world.set_tile_enval(tile, 1.75).unwrap();
    assert_eq!(world.tile_enval(tile), Some(1.75));
    assert_eq!(world.enval_ledger().edits - edits, 1.75 - f64::from(old));

    let edits = world.enval_ledger().edits;
    world.adjust_tile_enval(tile, -0.5).unwrap();
    assert_eq!(world.tile_enval(tile), Some(1.25));
    assert_eq!(world.enval_ledger().edits - edits, -0.5);
    assert!(world.enval_ledger_residual().abs() <= 1.0e-12 * total_abs_enval(&world));

    world.step_many(10);
    assert_eq!(world.tile_enval(tile), Some(1.25));
    assert!(world.enval_ledger_residual().abs() <= 1.0e-12 * total_abs_enval(&world));

    let field = enval_field(&world);
    let ledger = world.enval_ledger();
    let outside = TileId(world.tile_count());
    assert!(world.set_tile_enval(outside, 1.0).is_err());
    assert!(world.adjust_tile_enval(outside, 1.0).is_err());
    assert!(world.set_tile_enval(tile, f32::NAN).is_err());
    assert!(world.set_tile_enval(tile, f32::INFINITY).is_err());
    let _ = world.adjust_tile_enval(tile, f32::NAN);
    assert_eq!(bits(&enval_field(&world)), bits(&field));
    assert_eq!(world.enval_ledger(), ledger);

    world.set_tile_enval(tile, f32::MAX).unwrap();
    let field = enval_field(&world);
    let ledger = world.enval_ledger();
    assert!(world.adjust_tile_enval(tile, f32::MAX).is_err());
    assert_eq!(bits(&enval_field(&world)), bits(&field));
    assert_eq!(world.enval_ledger(), ledger);
}

#[test]
fn enval_ledger_closes_within_its_tolerance() {
    let mut world = founded_world("enval-ledger-tolerance", 64, 48, 8);
    world.step_many(1_500);
    let ledger = world.enval_ledger();
    assert!(ledger.magnitude() > 0.0);
    let residual = world.enval_ledger_residual();
    assert!(
        residual.abs() <= ledger.closure_tolerance(),
        "enval ledger residual {residual:e} exceeds {:e}",
        ledger.closure_tolerance()
    );
}

const EXCHANGE_TOLERANCE: f64 = 1.0e-5;

fn exchange_world(seed: &str, field: impl Fn(usize, usize) -> f32) -> World {
    let mut config = small_config(seed, 8, 8);
    config.element_fields.heterogeneity = 0.0;
    config.enval_landscape.relaxation_per_second = 0.0;
    config.enval_recharge.rate_per_second = 0.0;
    config.enval_diffusivity_per_second = 0.0;
    config.cell_motion.diffusivity = 0.0;
    config.catalyst_upkeep_per_sec = 0.0;
    config.maintenance_per_area_per_sec = 0.0;
    let mut world = World::new(config).unwrap();
    for x in 0..8 {
        for y in 0..8 {
            let tile = world.tile_id(x, y).unwrap();
            world.set_tile_enval(tile, field(x, y)).unwrap();
        }
    }
    world
}

fn spawn_grid(world: &mut World, offset: f32, genome: impl Fn(usize) -> Genome) {
    for index in 0..16 {
        let position = Position::new(
            (index / 4) as f32 * 2.0 + offset,
            (index % 4) as f32 * 2.0 + offset,
        );
        world
            .spawn_cell_with_genome_at_position(position, genome(index))
            .unwrap();
    }
}

fn coupled(mut enzyme: Enzyme, enval_optimum: f32, enval_throughput: f32) -> Enzyme {
    enzyme.enval_optimum = enval_optimum;
    enzyme.enval_sigma = 10.0;
    enzyme.enval_throughput = enval_throughput;
    enzyme
}

fn genome_of(enzymes: Vec<Enzyme>) -> Genome {
    let mut genome = founder_genome("enval-exchange");
    genome.enzymes = enzymes;
    genome
}

fn step_and_check_exchange(world: &mut World, ticks: u64) {
    let initial = total_abs_enval(world);
    for tick in 1..=ticks {
        let before = enval_field(world);
        world.step();
        for (tile, (old, new)) in before.iter().zip(enval_field(world)).enumerate() {
            assert!(
                old * new >= 0.0,
                "tick {tick} tile {tile}: cells flipped {old} to {new}"
            );
        }
        let ledger = world.energy_ledger();
        let gained = ledger.enval_harvest - ledger.enval_cost;
        let lost = initial - total_abs_enval(world);
        assert!(
            gained - lost <= EXCHANGE_TOLERANCE,
            "tick {tick}: cells gained {gained}, the field lost only {lost}"
        );
    }
    assert_ledgers_close(world);
}

#[test]
fn cells_never_gain_more_enval_energy_than_the_field_loses() {
    for (offset, expected) in [(0.0, 0.32), (0.5, 1.2746)] {
        let mut world = exchange_world("enval-overdraw", |_, _| 0.02);
        spawn_grid(&mut world, offset, |_| {
            let mut genome = founder_genome("enval-overdraw");
            for enzyme in &mut genome.enzymes {
                *enzyme = coupled(*enzyme, 0.02, 5.0);
                enzyme.rate = 50.0;
            }
            genome
        });
        let initial = total_abs_enval(&world);
        step_and_check_exchange(&mut world, 20);
        let lost = initial - total_abs_enval(&world);
        assert!(
            (lost - expected).abs() <= 1.0e-3,
            "offset {offset}: the field lost {lost}, expected {expected}"
        );
    }

    let mut world = exchange_world(
        "enval-mixed",
        |x, y| {
            if (x + y) % 2 == 0 { 0.3 } else { -0.3 }
        },
    );
    spawn_grid(&mut world, 0.3, |index| {
        let sign = if index % 2 == 0 { 1.0 } else { -1.0 };
        genome_of(vec![
            coupled(Enzyme::founder_downhill(), 0.3 * sign, -0.2),
            coupled(Enzyme::founder_downhill(), -0.3 * sign, -0.1),
            coupled(Enzyme::founder_engine_forward(), -0.3 * sign, 0.12),
            coupled(Enzyme::founder_engine_reverse(), 0.3 * sign, 0.12),
        ])
    });
    step_and_check_exchange(&mut world, 300);
    let ledger = world.energy_ledger();
    assert!(ledger.enval_harvest > 0.0);
    assert!(ledger.enval_cost > 0.0);
}

#[test]
fn enval_yields_energy_in_proportion_to_the_field_strength() {
    for (field, expected) in [(0.2_f32, 0.2), (0.4, 0.4), (2.0, 1.0)] {
        for sign in [1.0, -1.0] {
            let mut world = exchange_world("enval-yield", |_, _| field * sign);
            spawn_grid(&mut world, 0.3, |_| {
                genome_of(vec![coupled(
                    Enzyme::founder_downhill(),
                    field * sign,
                    0.02,
                )])
            });
            let initial = total_abs_enval(&world);
            step_and_check_exchange(&mut world, 5);
            let taken = initial - total_abs_enval(&world);
            assert!(taken > 0.0);
            let measured = world.energy_ledger().enval_harvest / taken;
            assert!(
                (measured - expected).abs() <= 2.0e-3 * expected,
                "field {field}: {measured} energy per unit of enval, expected {expected}"
            );
        }
    }
}

#[test]
fn producing_enval_costs_exactly_what_it_adds() {
    let worlds = [1.0_f32, -1.0].map(|sign| {
        let mut world = exchange_world("enval-production", |_, _| 0.3 * sign);
        spawn_grid(&mut world, 0.3, |_| {
            genome_of(vec![coupled(Enzyme::founder_downhill(), 0.3 * sign, -0.2)])
        });
        let initial = total_abs_enval(&world);
        step_and_check_exchange(&mut world, 300);
        let ledger = world.energy_ledger();
        let added = total_abs_enval(&world) - initial;
        assert!(added > 0.0);
        assert!((added - ledger.enval_cost).abs() <= EXCHANGE_TOLERANCE);
        assert_eq!(ledger.enval_harvest, 0.0);
        world
    });
    let mirrored = enval_field(&worlds[1])
        .iter()
        .map(|value| -value)
        .collect::<Vec<_>>();
    assert_eq!(bits(&enval_field(&worlds[0])), bits(&mirrored));
    assert_eq!(worlds[0].energy_ledger(), worlds[1].energy_ledger());
}

#[test]
fn coupled_reactions_need_enval_of_their_own_sign() {
    for enval_optimum in [0.3_f32, -0.3] {
        for enval_throughput in [0.2, -0.2] {
            let run = |field: f32| {
                let mut world = exchange_world("enval-sign", |_, _| field);
                spawn_grid(&mut world, 0.3, |_| {
                    genome_of(vec![coupled(
                        Enzyme::founder_downhill(),
                        enval_optimum,
                        enval_throughput,
                    )])
                });
                let before = enval_field(&world);
                world.step_many(50);
                (world, before)
            };
            let (opposite, before) = run(-enval_optimum);
            assert!(opposite.reaction_counters().attempts > 0);
            assert_eq!(opposite.reaction_counters().successes, 0);
            assert_eq!(bits(&enval_field(&opposite)), bits(&before));
            let (matching, before) = run(enval_optimum);
            assert!(matching.reaction_counters().successes > 0);
            assert_ne!(bits(&enval_field(&matching)), bits(&before));
        }
    }
}
