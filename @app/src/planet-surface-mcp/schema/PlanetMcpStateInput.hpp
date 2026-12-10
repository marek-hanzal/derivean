#pragma once

#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "planet-conservation/schema/PlanetConservationLedger.hpp"
#include "planet-generation-inspector/schema/SecularThermalDiagnosticsReading.hpp"
#include "planet-session/schema/GenerationBenchmarkMetrics.hpp"
#include "planet-session/schema/PlanetLaunchMode.hpp"
#include "planet-session/schema/PlanetSessionStage.hpp"
#include "planet-session/schema/ProbedPlanetCell.hpp"
#include "planet-surface-astronomy/schema/SurfaceSkyObservation.hpp"
#include "post-impact-planet/schema/PostImpactPlanetCooling.hpp"
#include "regional-surface-relief/schema/RegionalSurfaceRelief.hpp"
#include "time/type/SimulationClock.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::application {

struct PlanetMcpStateInput {
    const simulation::postImpact::PostImpactPlanetCooling& coolingReadings;
    const engine::surfaceExplorer::RegionalSurfaceRelief& regionalRelief;
    const simulation::planetConservation::PlanetConservationLedger& conservationLedger;
    const simulation::astronomy::PlanetSkyAstronomyState& astronomy;
    const SurfaceSkyObservation& skyObservation;
    const simulation::time::SimulationClock& confirmedClock;
    const simulation::time::SimulationClock& reportedTargetClock;
    const GenerationBenchmarkMetrics& benchmark;
    const ProbedPlanetCell& probedCell;
    const SecularThermalDiagnosticsReading* secularThermal = nullptr;
    PlanetLaunchMode launchMode = PlanetLaunchMode::Player;
    PlanetSessionStage sessionStage = PlanetSessionStage::Generating;
    std::uint64_t worldRunIdentifier = 1U;
    std::uint64_t snapshotRevision = 1U;
    std::uint64_t activeImpactSeed = 0U;
    std::size_t playerRegionIndex = 0U;
    double playerGroundElevationMeters = 0.0;
    double playerAltitudeMeters = 0.0;
    double radiusMeters = 0.0;
    bool runningClock = false;
    bool computing = false;
    bool failed = false;
};

} // namespace derivean::application
