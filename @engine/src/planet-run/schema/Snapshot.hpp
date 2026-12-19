#pragma once

#include "matter/schema/SurfaceReference.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/PlanetColumnBalance.hpp"
#include "planet-interval/schema/CommittedInterval.hpp"
#include "planet-run/schema/PlanetSample.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <utility>

namespace derivean::engine::planetRun {

// Authoritative committed planetary snapshot over 2D specialized SoA columns.
struct Snapshot {
    std::uint64_t runIdentity = 0U;
    std::shared_ptr<const PlanetSample> sample;
    simulation::planetColumns::PlanetColumnBalance balance{};
    world::SurfaceReference reference{};
    std::uint32_t version = simulation::planetColumns::planetColumnsInitializationVersion;
    std::size_t initialPointCount = 0U;
    std::optional<planetInterval::CommittedInterval> lastInterval;
    std::uint64_t planetSeed = 0U;

    [[nodiscard]] const simulation::planetColumns::PlanetColumns* columns() const noexcept {
        return (sample && sample->columns) ? sample->columns.get() : nullptr;
    }

    [[nodiscard]] const world::voronoiSphere::VoronoiSphereGrid* surfaceGrid() const noexcept {
        const auto* state = columns();
        return (state != nullptr && state->grid) ? state->grid.get() : nullptr;
    }

    [[nodiscard]] std::uint64_t revision() const noexcept {
        const auto* state = columns();
        return state != nullptr ? state->revision : 0U;
    }

    [[nodiscard]] double surfaceSkinTemperatureKelvin(std::uint32_t columnIndex) const noexcept {
        const auto* state = columns();
        if (state != nullptr && columnIndex < state->surfaceTemperatureKelvin.size()) {
            return state->surfaceTemperatureKelvin[columnIndex];
        }
        return 0.0;
    }

    [[nodiscard]] double surfaceGravityMetersPerSecondSquared() const noexcept {
        const auto* state = columns();
        return (state != nullptr && state->parameters.surfaceGravityMetersPerSecondSquared > 0.0)
                   ? state->parameters.surfaceGravityMetersPerSecondSquared
                   : 9.81;
    }

    Snapshot() = default;

    Snapshot(const Snapshot& previous, std::shared_ptr<const PlanetSample> committed)
        : runIdentity(previous.runIdentity), sample(std::move(committed)), balance(previous.balance),
          reference(previous.reference), version(previous.version), initialPointCount(previous.initialPointCount),
          planetSeed(previous.planetSeed) {
    }

    Snapshot(std::uint64_t identity, std::shared_ptr<const PlanetSample> committed,
             simulation::planetColumns::PlanetColumnBalance columnBalance, world::SurfaceReference surfaceReference,
             std::uint32_t initializationVersion = simulation::planetColumns::planetColumnsInitializationVersion,
             std::optional<std::size_t> startingPoints = std::nullopt, std::uint64_t seed = 0U)
        : runIdentity(identity), sample(std::move(committed)), balance(columnBalance), reference(surfaceReference),
          version(initializationVersion),
          initialPointCount(startingPoints.value_or(sample && sample->columns ? sample->columns->columnCount() : 0U)),
          planetSeed(seed) {
    }
};

} // namespace derivean::engine::planetRun
