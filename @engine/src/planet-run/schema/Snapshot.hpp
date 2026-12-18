#pragma once

#include "calculation-execution/service/SampleStore.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "crustal-tectonics/schema/PlanetaryMorphologyMemory.hpp"
#include "crustal-tectonics/schema/TectonicSurfaceState.hpp"
#include "gravity/schema/GravityMechanics.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/schema/SurfaceReference.hpp"
#include "planet-initialization/schema/PhysicsStage.hpp"
#include "planet-initialization/schema/PlanetInitializationConfiguration.hpp"
#include "planet-interval/schema/CommittedInterval.hpp"
#include "planet-run/service/MaterialColumn.hpp"
#include "sample-time/schema/SampleTime.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <vector>

namespace derivean::engine::planetRun {

struct ProductionContinuation {
    std::shared_ptr<const simulation::crustalTectonics::PlanetaryMorphologyMemory> morphologyMemory;
    std::shared_ptr<const simulation::crustalSurface::CrustalSurfaceState> crustalSurface;

    bool operator==(const ProductionContinuation& other) const {
        const auto equalShared = [](const auto& left, const auto& right) {
            if (left == right) {
                return true;
            }
            if (!left || !right) {
                return false;
            }
            return *left == *right;
        };
        return equalShared(morphologyMemory, other.morphologyMemory) &&
               equalShared(crustalSurface, other.crustalSurface);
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
    std::shared_ptr<const simulation::crustalSurface::CrustalSurfaceState> crustalSurface;
    std::shared_ptr<const std::vector<double>> columnSurfaceSkinTemperaturesKelvin;
    std::uint64_t planetSeed = 0U;
    simulation::planetInitialization::PhysicsStage physicsStage =
        simulation::planetInitialization::PhysicsStage::FullImpacts;

    [[nodiscard]] double surfaceSkinTemperatureKelvin(std::uint32_t columnIndex) const noexcept {
        if (columnSurfaceSkinTemperaturesKelvin && columnIndex < columnSurfaceSkinTemperaturesKelvin->size()) {
            return (*columnSurfaceSkinTemperaturesKelvin)[columnIndex];
        }
        if (sample && sample->matter && sample->matter->fields && sample->matter->fields->radialLayerCount > 0U) {
            const std::uint32_t topCell =
                world::surfaceCellIndex(columnIndex, sample->matter->fields->radialLayerCount);
            if (topCell < material.size()) {
                return material[topCell].temperatureKelvin;
            }
        }
        return 0.0;
    }

    Snapshot(const Snapshot& previous, PlanetSampleStore::View committed)
        : runIdentity(previous.runIdentity), sample(std::move(committed)), material(previous.material),
          mechanics(previous.mechanics), reference(previous.reference), version(previous.version),
          initialPointCount(previous.initialPointCount), tectonicSurface(previous.tectonicSurface),
          crustalSurface(previous.crustalSurface),
          columnSurfaceSkinTemperaturesKelvin(previous.columnSurfaceSkinTemperaturesKelvin),
          planetSeed(previous.planetSeed), physicsStage(previous.physicsStage) {
    }

    Snapshot(std::uint64_t identity, PlanetSampleStore::View committed, MaterialColumn::States states,
             simulation::gravity::GravityMechanics gravity, world::SurfaceReference surface,
             std::uint32_t initializationVersion = simulation::planetInitialization::initializationAlgorithmVersion,
             std::optional<std::size_t> startingPoints = std::nullopt,
             std::shared_ptr<const simulation::crustalTectonics::TectonicSurfaceState> tectonicDiagnostics = nullptr,
             std::shared_ptr<const simulation::crustalSurface::CrustalSurfaceState> crustalSurfaceState = nullptr,
             std::shared_ptr<const std::vector<double>> surfaceSkinTemperatures = nullptr, std::uint64_t seed = 0U,
             simulation::planetInitialization::PhysicsStage stage =
                 simulation::planetInitialization::PhysicsStage::FullImpacts)
        : runIdentity(identity), sample(std::move(committed)),
          material(sample && sample->matter ? sample->matter->fields : nullptr, std::move(states)),
          mechanics(std::move(gravity)), reference(surface), version(initializationVersion),
          initialPointCount(startingPoints.value_or(material.size())), tectonicSurface(std::move(tectonicDiagnostics)),
          crustalSurface(std::move(crustalSurfaceState)),
          columnSurfaceSkinTemperaturesKelvin(std::move(surfaceSkinTemperatures)), planetSeed(seed),
          physicsStage(stage) {
    }
};

} // namespace derivean::engine::planetRun
