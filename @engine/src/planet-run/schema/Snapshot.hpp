#pragma once
#include "planet-run/service/MaterialColumn.hpp"
#include "seeded-planet/schema/Initialization.hpp"
#include "surface-height/schema/SurfaceReference.hpp"

namespace derivean::engine::planetRun {
// Every column follows the S01 point order of this exact sample.
struct Snapshot {
    std::uint64_t runIdentity;
    seededPlanet::Store::View sample;
    MaterialColumn material;
    simulation::gravity::GravityMechanics mechanics;
    std::vector<std::size_t> layerByPoint;
    world::SurfaceReference reference;
    std::uint32_t version;

    Snapshot(std::uint64_t identity, seededPlanet::Store::View committed, MaterialColumn::States states,
             simulation::gravity::GravityMechanics gravity, std::vector<std::size_t> layers,
             world::SurfaceReference surface, std::uint32_t mixingVersion = simulation::initialMixing::algorithmVersion)
        : runIdentity(identity), sample(std::move(committed)),
          material(sample && sample->matter ? sample->matter->fields : nullptr, std::move(states)),
          mechanics(std::move(gravity)), layerByPoint(std::move(layers)), reference(std::move(surface)),
          version(mixingVersion) {
    }
};
} // namespace derivean::engine::planetRun
