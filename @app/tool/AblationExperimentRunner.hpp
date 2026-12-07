#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "planet/type/ElevationHistogram.hpp"
#include "planet/type/FieldDistributionSummary.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetDiagnostics.hpp"

#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

namespace derivean::application::tool {

struct PhysicsToggleOverride {
    std::string toggleName;
    bool enabled = true;
};

struct AblationExperimentSummary {
    std::string experimentLabel;
    std::uint64_t randomSeed = 42ULL;
    double requestedDurationYears = 0.0;
    double elapsedSimulationSeconds = 0.0;
    double elapsedDurationYears = 0.0;
    double unexecutedRemainderSeconds = 0.0;
    double unexecutedRemainderYears = 0.0;
    std::uint64_t executedMacroSteps = 0ULL;
    double gpuEvolutionMilliseconds = 0.0;
    bool solarInsolationEnabled = false;
    bool radiativeCoolingToSpaceEnabled = false;

    simulation::planet::FieldDistributionSummary chemicalCrustThicknessMeters;
    simulation::planet::FieldDistributionSummary lithosphereThicknessMeters;
    simulation::planet::FieldDistributionSummary surfaceTemperatureKelvin;
    simulation::planet::FieldDistributionSummary upperMantleTemperatureKelvin;
    simulation::planet::FieldDistributionSummary crustBulkDensityKilogramsPerCubicMeter;
    simulation::planet::FieldDistributionSummary crustAgeYears;
    simulation::planet::FieldDistributionSummary surfaceElevationMeters;
    simulation::planet::ElevationHistogram elevationHistogram;
    simulation::planet::PlanetDiagnostics planetDiagnostics;
};

bool applyNamedPhysicsToggle(
    simulation::planet::PlanetConfiguration& configuration,
    std::string_view toggleName,
    bool enabled
) noexcept;

bool parseToggleAssignmentToken(
    std::string_view token,
    PhysicsToggleOverride& outputOverride
);

bool runSingleGeologicalExperimentArm(
    const render::device::GraphicsDevice& graphicsDevice,
    std::string_view experimentLabel,
    std::uint64_t randomSeed,
    double targetCellSpacingKilometers,
    std::uint32_t lloydRelaxationIterations,
    double durationYears,
    const std::vector<PhysicsToggleOverride>& toggleOverrides,
    AblationExperimentSummary& outputSummary
);

bool verifyAblationSummaryDurationCompleted(const AblationExperimentSummary& summary) noexcept;

bool verifyAblationSummaryConservationHealthy(const AblationExperimentSummary& summary) noexcept;

void printAblationExperimentSummary(const AblationExperimentSummary& summary);

bool runBuiltInAblationExperimentSuite(
    const render::device::GraphicsDevice& graphicsDevice,
    std::uint64_t randomSeed,
    double targetCellSpacingKilometers,
    std::uint32_t lloydRelaxationIterations,
    double durationYears,
    const std::vector<PhysicsToggleOverride>& customToggleOverrides
);

} // namespace derivean::application::tool
