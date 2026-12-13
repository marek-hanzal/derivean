#pragma once

#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "planet-session/schema/GenerationBenchmarkMetrics.hpp"
#include "planet-session/schema/PlanetLaunchMode.hpp"
#include "planet-session/schema/PlanetSessionStage.hpp"
#include "planet-session/schema/ProbedPlanetCell.hpp"
#include "planet-surface-astronomy/schema/SurfaceSkyObservation.hpp"
#include "planet/schema/PlanetMaterials.hpp"
#include "thermal-history/schema/ThermalBudget.hpp"
#include "time/schema/SimulationClock.hpp"
#include "world-grid/schema/WorldGrid.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>

namespace derivean::application {

struct PlanetMcpStateInput {
    const simulation::astronomy::PlanetSkyAstronomyState& astronomy;
    const SurfaceSkyObservation& skyObservation;
    const simulation::time::SimulationClock& confirmedClock;
    const simulation::time::SimulationClock& reportedTargetClock;
    const GenerationBenchmarkMetrics& benchmark;
    const ProbedPlanetCell& probedCell;
    const world::WorldGrid& grid;
    const simulation::planet::PlanetMaterials& materials;
    const simulation::planet::ThermalBudget& thermalBudget;
    std::optional<double> solarEnergyIntervalSeconds{};
    PlanetLaunchMode launchMode = PlanetLaunchMode::Player;
    PlanetSessionStage sessionStage = PlanetSessionStage::Generating;
    std::uint64_t worldRunIdentifier = 1U;
    std::uint64_t snapshotRevision = 1U;
    std::uint64_t acceptedTicks = 0;
    std::uint64_t completedTicks = 0;
    std::optional<double> pendingStepProgressFraction;
    std::uint64_t seed = 0U;
    std::size_t playerCellIndex = 0U;
    double playerGroundElevationMeters = 0.0;
    double playerAltitudeMeters = 0.0;
    bool runningClock = false;
    bool computing = false;
    bool failed = false;
};

} // namespace derivean::application
