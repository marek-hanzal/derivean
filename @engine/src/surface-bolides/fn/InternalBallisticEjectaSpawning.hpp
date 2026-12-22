#pragma once

#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"
#include "surface-bolides/schema/ActiveSurfaceBolideState.hpp"
#include "surface-bolides/schema/BolideMeteoriteProfile.hpp"
#include "surface-bolides/schema/UpcomingBolideForecast.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"

#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <unordered_map>
#include <vector>

namespace derivean::engine::surfaceBolides::detail {

struct StratigraphicEjectaMaterial {
    float densityKilogramsPerCubicMeter = 2950.0f;
    float specificHeatJoulesPerKilogramKelvin = 1200.0f;
    float radiativeEmissivity = 0.90f;
    float initialTemperatureKelvin = 1600.0f;
    glm::vec3 matteAlbedoRgb{0.10f, 0.095f, 0.09f};
    glm::vec3 secondaryMatteAlbedoRgb{0.0f, 0.0f, 0.0f};
    float secondaryInitialTemperatureKelvin = 0.0f;
};

struct EjectaLaunchCandidate {
    std::size_t originalIndex = 0U;
    glm::dvec3 launchWorldPositionMeters{0.0, 0.0, 0.0};
    double launchDelaySeconds = 0.0;
    double approximateFlightSeconds = 2.0;
    double rawVerticalSpeedMetersPerSecond = 8.0;
    std::int32_t initialBaseCellX = 0;
    std::int32_t initialBaseCellY = 0;
    float voxelEdgeMeters = 0.25f;
    StratigraphicEjectaMaterial material{};
    std::uint32_t materialSeed = 0U;
};

struct ScheduledDepositedCellHeight {
    double baseHeightMeters = 0.0;
    double addedHeightMeters = 0.0;
    bool hasBaseHeight = false;
};

struct ObliqueEjectaCurtainInputs {
    std::uint64_t planetSeed = 0U;
    std::size_t desiredCount = 0U;
    const UpcomingBolideForecast& forecast;
    const glm::dvec3& impactGroundWorldPositionMeters;
    const surfaceExplorer::SurfaceExplorer& chartAnchor;
    double safeRadiusMeters = 6.371e6;
    double safeGravityMetersPerSecondSquared = 9.81;
    double rimRadiusMeters = 4.0;
    double safeAmbientKelvin = 290.0;
    const glm::vec3& targetMatteAlbedoRgb;
    const simulation::crustalImpacts::BolideSpeciesCatalog& speciesCatalog;
};

[[nodiscard]] StratigraphicEjectaMaterial resolveStratigraphicEjectaMaterial(
    double normalizedLaunchRadius, double safeAmbientKelvin, double peakShockKelvin,
    const glm::vec3& targetMatteAlbedoRgb, const simulation::crustalImpacts::BolideSpeciesCatalog& speciesCatalog,
    const BolideMeteoriteProfile& meteoriteProfile, std::uint64_t& hashState) noexcept;

[[nodiscard]] std::vector<EjectaLaunchCandidate> generateObliqueEjectaLaunchCandidates(
    const ObliqueEjectaCurtainInputs& inputs);

[[nodiscard]] std::size_t pruneExcessActiveBallisticEjecta(std::vector<ActiveBallisticEjectaVoxel>& ejectaVoxelsInOut,
                                                           std::size_t desiredCount,
                                                           std::vector<ActiveBallisticEjectaVoxel>* prunedEjectaOut);

void accumulateExistingScheduledFootprints(const std::vector<ActiveBallisticEjectaVoxel>& ejectaVoxels,
                                           const surfaceExplorer::SurfaceExplorer& chartAnchor,
                                           std::unordered_map<std::uint64_t, ScheduledDepositedCellHeight>& heightsOut);

} // namespace derivean::engine::surfaceBolides::detail
