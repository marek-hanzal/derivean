#pragma once

#include "camera/type/OrbitalDiagnosticOverlayMode.hpp"
#include "planet/type/PlanetCellSample.hpp"
#include "planet/type/PlanetDiagnostics.hpp"
#include "radial-cooling/schema/ConvectiveHeatReadings.hpp"
#include "radial-cooling/schema/InteriorTemperatureReadings.hpp"
#include "time/type/SimulationClock.hpp"

#include "world/time/type/OrbitalTimeJump.hpp"

#include <cstdint>
#include <optional>

namespace derivean::engine::world {

struct FrameDiagnosticReport {
    bool isSimulationPaused = false;
    std::optional<OrbitalTimeJump> orbitalTimeJump;
    bool isOrbitalFlatMapEnabled = false;
    camera::OrbitalDiagnosticOverlayMode activeOrbitalDiagnosticOverlayMode =
        camera::OrbitalDiagnosticOverlayMode::NaturalSurface;

    double frameRateFramesPerSecond = 0.0;
    double framePreparationAndSubmissionMilliseconds = 0.0; // Previous iteration on the CPU, including waits.
    std::uint32_t gpuPlanetCellCount = 0U;
    std::uint32_t performanceCoreWorkerCount = 0U;
    std::uint32_t efficiencyCoreWorkerCount = 0U;

    simulation::time::SimulationClock worldElapsedSimulationClock{};
    std::uint64_t worldCompletedSimulationSteps = 0ULL;
    std::optional<double> radiatingBodyMassKilograms;
    std::optional<double> radiatingSurfaceTemperatureKelvin;
    std::optional<double> radiatingSurfaceMeltFraction;
    std::optional<simulation::radialCooling::InteriorTemperatureReadings> interiorTemperatures;
    std::optional<simulation::radialCooling::ConvectiveHeatReadings> convectiveHeat;
    simulation::planet::PlanetDiagnostics planetDiagnostics;

    bool hasInspectedPlanetCell = false;
    simulation::planet::PlanetCellSample inspectedPlanetCell;

};

} // namespace derivean::engine::world
