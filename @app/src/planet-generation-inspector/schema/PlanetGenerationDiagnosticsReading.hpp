#pragma once

#include "planet-chronology/schema/GeologicalEon.hpp"
#include "planet-session/schema/GenerationBenchmarkMetrics.hpp"
#include "planet-session/schema/PlanetLaunchMode.hpp"
#include "planet-session/schema/PlanetSessionStage.hpp"
#include "planet-session/schema/ProbedPlanetCell.hpp"

#include <cstdint>
#include <optional>

namespace derivean::application {

struct PlanetGenerationDiagnosticsReading {
    PlanetLaunchMode launchMode = PlanetLaunchMode::Player;
    PlanetSessionStage sessionStage = PlanetSessionStage::Generating;
    simulation::chronology::GeologicalEon geologicalEon = simulation::chronology::GeologicalEon::Hadean;
    double elapsedYears = 0.0;
    double generationProgressFraction = 0.0;
    std::optional<double> pendingStepProgressFraction;
    std::uint64_t seed = 0U;
    bool navigationOpen = false;
    bool timelineIdle = true;
    bool failed = false;
    GenerationBenchmarkMetrics benchmark{};
    ProbedPlanetCell probedCell{};
};

} // namespace derivean::application
