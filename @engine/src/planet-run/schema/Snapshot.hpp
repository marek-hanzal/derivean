#pragma once

#include "calculation-execution/service/SampleStore.hpp"
#include "crustal-tectonics/schema/PlanetaryMorphologyMemory.hpp"
#include "crustal-tectonics/schema/TectonicSurfaceState.hpp"
#include "gravity/schema/GravityMechanics.hpp"
#include "matter/schema/SurfaceReference.hpp"
#include "planet-initialization/schema/PlanetInitializationConfiguration.hpp"
#include "planet-interval/schema/CommittedInterval.hpp"
#include "planet-run/service/MaterialColumn.hpp"
#include "sample-time/schema/SampleTime.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>

namespace derivean::engine::planetRun {

struct ProductionContinuation {
    std::shared_ptr<const simulation::crustalTectonics::PlanetaryMorphologyMemory> morphologyMemory;

    bool operator==(const ProductionContinuation& other) const {
        if (morphologyMemory == other.morphologyMemory) {
            return true;
        }
        if (!morphologyMemory || !other.morphologyMemory) {
            return false;
        }
        return *morphologyMemory == *other.morphologyMemory;
    }
};

using PlanetSampleStore = execution::SampleStore<simulation::time::SampleTime, ProductionContinuation>;

// Every column follows the Voronoi cell order (cell 0 = central core, cells 1..N = column layers).
struct Snapshot {
    std::uint64_t runIdentity = 0U;
    PlanetSampleStore::View sample;
    MaterialColumn material;
    simulation::gravity::GravityMechanics mechanics;
    world::SurfaceReference reference;
    std::uint32_t version = simulation::planetInitialization::initializationAlgorithmVersion;
    std::size_t initialPointCount = 0U;
    std::optional<planetInterval::CommittedInterval> lastInterval;
    std::shared_ptr<const simulation::crustalTectonics::TectonicSurfaceState> tectonicSurface;

    Snapshot(const Snapshot& previous, PlanetSampleStore::View committed)
        : runIdentity(previous.runIdentity), sample(std::move(committed)), material(previous.material),
          mechanics(previous.mechanics), reference(previous.reference), version(previous.version),
          initialPointCount(previous.initialPointCount), tectonicSurface(previous.tectonicSurface) {
    }

    Snapshot(std::uint64_t identity, PlanetSampleStore::View committed, MaterialColumn::States states,
             simulation::gravity::GravityMechanics gravity, world::SurfaceReference surface,
             std::uint32_t initializationVersion = simulation::planetInitialization::initializationAlgorithmVersion,
             std::optional<std::size_t> startingPoints = std::nullopt,
             std::shared_ptr<const simulation::crustalTectonics::TectonicSurfaceState> tectonicDiagnostics = nullptr)
        : runIdentity(identity), sample(std::move(committed)),
          material(sample && sample->matter ? sample->matter->fields : nullptr, std::move(states)),
          mechanics(std::move(gravity)), reference(surface), version(initializationVersion),
          initialPointCount(startingPoints.value_or(material.size())), tectonicSurface(std::move(tectonicDiagnostics)) {
    }
};

} // namespace derivean::engine::planetRun
