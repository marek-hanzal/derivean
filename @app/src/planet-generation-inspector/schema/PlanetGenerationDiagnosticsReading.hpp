#pragma once

#include "planet-chronology/schema/GeologicalEon.hpp"
#include "planet-conservation/schema/PlanetConservationLedger.hpp"
#include "planet-generation-inspector/schema/SecularThermalDiagnosticsReading.hpp"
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
    std::uint64_t impactSeed = 0U;
    bool navigationOpen = false;
    bool computing = false;
    bool failed = false;
    simulation::planetConservation::PlanetConservationLedger conservationLedger{};
    GenerationBenchmarkMetrics benchmark{};
    ProbedPlanetCell probedCell{};
    std::optional<SecularThermalDiagnosticsReading> secularThermal;
};

} // namespace derivean::application
