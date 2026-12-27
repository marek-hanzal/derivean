#pragma once

#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/fn/RegionalCubeProjection.hpp"
#include "regional-landscape/fn/RegionalShellSiteCache.hpp"
#include "regional-landscape/fn/RegionalTileEarlyOut.hpp"
#include "regional-landscape/fn/SolveRegionalLandscapeTile.hpp"
#include "surface-relief/fn/EvaluateGlacialAndVolcanicRelief.hpp"
#include "surface-relief/fn/ResolveHydrosphereWetBasin.hpp"
#include "surface-relief/schema/SurfaceProcessPointSample.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>

namespace derivean::engine::regionalLandscape {

struct RegionalStructuralSiteCaches {
    RegionalTileShellSiteCache faultCache{};
    RegionalTileShellSiteCache foldCache{};
    RegionalTileShellSiteCache dikeCache{};
};

struct RegionalNodeClimateAndStructuralForcing {
    double orogenicStructuralGate = 0.0;
    double localRunoffWeight = 0.0;
    double dryMassWastingWeight = 1.0;
};

namespace detail {

inline void buildTileStructuralSiteCaches(const RegionalLandscapeTileKey& tileKey, double planetRadiusMeters,
                                          std::uint64_t planetSeed, std::uint32_t tilesPerCubeFace,
                                          RegionalStructuralSiteCaches& caches) {
    glm::dvec3 minimumWorld{std::numeric_limits<double>::infinity()};
    glm::dvec3 maximumWorld{-std::numeric_limits<double>::infinity()};
    constexpr std::array<double, 3U> sampleCoordinates{
        0.0,
        0.5 * static_cast<double>(regionalTileGridSide - 1U),
        static_cast<double>(regionalTileGridSide - 1U),
    };
    for (const double coordinateV : sampleCoordinates) {
        for (const double coordinateU : sampleCoordinates) {
            const glm::dvec3 worldPoint =
                regionalTileGridNodeToUnitDirection(tileKey, tilesPerCubeFace, coordinateU, coordinateV) *
                planetRadiusMeters;
            minimumWorld = glm::min(minimumWorld, worldPoint);
            maximumWorld = glm::max(maximumWorld, worldPoint);
        }
    }
    const glm::dvec3 curvatureMargin{3'000.0, 3'000.0, 3'000.0};
    minimumWorld -= curvatureMargin;
    maximumWorld += curvatureMargin;
    const std::uint64_t effectiveSeed = planetSeed != 0U ? planetSeed : defaultRegionalLandscapeSeed;
    caches.faultCache.build(minimumWorld, maximumWorld, faultLatticeSpacingMeters, planetRadiusMeters,
                            effectiveSeed ^ faultLatticeSeedSalt);
    caches.foldCache.build(minimumWorld, maximumWorld, foldHingeLatticeSpacingMeters, planetRadiusMeters,
                           effectiveSeed ^ foldLatticeSeedSalt);
    caches.dikeCache.build(minimumWorld, maximumWorld, igneousDikeLatticeSpacingMeters, planetRadiusMeters,
                           effectiveSeed ^ dikeLatticeSeedSalt);
}

[[nodiscard]] inline double computeActiveRegionalGlacierWeight(
    const surfaceExplorer::SurfaceProcessPointSample& processSample, double surfaceTemperatureKelvin) noexcept {
    const double activeGlacierWeight =
        regionalSmoothStep(0.02, 0.25, std::clamp<double>(processSample.equilibriumGlacierFraction, 0.0, 1.0));
    const double coldSubPolarRetention = 1.0 - regionalSmoothStep(266.0, 275.0, surfaceTemperatureKelvin);
    const double reliefSlope =
        std::max<double>(processSample.macroSlopeMagnitude, processSample.topographicReliefSlope);
    const double relicGlacialWeight =
        0.45 * coldSubPolarRetention * regionalSmoothStep(0.008, 0.028, reliefSlope) *
        regionalSmoothStep(35.0, 280.0, std::max<double>(0.0, processSample.glacialErosionDepthMeters));
    return std::max(activeGlacierWeight, relicGlacialWeight);
}

[[nodiscard]] inline RegionalNodeClimateAndStructuralForcing evaluateNodeClimateAndStructuralForcing(
    const RegionalTileSolveInputs& solveInputs, const surfaceExplorer::SurfaceProcessPointSample& processSample,
    const surfaceExplorer::detail::ResolvedHydrosphereWetBasin& wetBasin, double macroElevationMeters,
    double solidCrustMask, double glacierWeight, double coastalLowstandDepthMeters, bool hasWaterProcess,
    bool isDeepOceanOutlet) noexcept {
    RegionalNodeClimateAndStructuralForcing forcing{};
    const double convergenceRate = std::max<double>(0.0, processSample.signedConvergencePerSecond);
    const double shearRate = std::max<double>(0.0, processSample.deviatoricShearRatePerSecond);
    const double damageLevel = std::max<double>(processSample.brittleDamage, processSample.maximumIncidentEdgeDamage);
    const double slopeLevel = std::max<double>(processSample.macroSlopeMagnitude, processSample.topographicReliefSlope);
    const double tectonicDrive = std::max(regionalSmoothStep(0.8e-16, 1.1e-15, convergenceRate),
                                          0.70 * regionalSmoothStep(1.5e-16, 1.8e-15, shearRate));
    const double referenceBaseElevation =
        std::isfinite(solveInputs.queryContext->processFields->referenceBaseElevationMeters)
            ? solveInputs.queryContext->processFields->referenceBaseElevationMeters
            : 0.0;
    const double elevationAboveBase = wetBasin.valid
                                          ? (macroElevationMeters - wetBasin.localWaterSurfaceElevationMeters)
                                          : (macroElevationMeters - referenceBaseElevation);
    const double summitCrestDrive =
        regionalSmoothStep(700.0, 2'200.0, elevationAboveBase) * regionalSmoothStep(0.14, 0.45, damageLevel);
    const double coastalMarginReliefDrive = wetBasin.valid
                                                ? (regionalSmoothStep(-120.0, 120.0, elevationAboveBase) *
                                                   (1.0 - regionalSmoothStep(240.0, 720.0, elevationAboveBase)) *
                                                   regionalSmoothStep(0.003, 0.018, slopeLevel) *
                                                   (0.25 + 0.75 * regionalSmoothStep(0.10, 0.40, damageLevel)))
                                                : 0.0;
    const double reliefDrive = std::max({
        regionalSmoothStep(0.005, 0.022, slopeLevel) * regionalSmoothStep(0.08, 0.42, damageLevel),
        0.95 * summitCrestDrive,
        0.30 * coastalMarginReliefDrive,
    });
    const double shelfDepthTaper = wetBasin.valid ? (0.30 * regionalSmoothStep(-150.0, 60.0, elevationAboveBase) +
                                                     0.70 * regionalSmoothStep(40.0, 550.0, elevationAboveBase))
                                                  : 1.0;
    const double evaporiteSuppression =
        1.0 - 0.90 * std::clamp<double>(processSample.closedBasinEvaporiteIndex, 0.0, 1.0);
    forcing.orogenicStructuralGate =
        isDeepOceanOutlet
            ? 0.0
            : (solidCrustMask * shelfDepthTaper * evaporiteSuppression * std::max(tectonicDrive, 0.90 * reliefDrive));

    if (hasWaterProcess && !isDeepOceanOutlet) {
        const double precipitationRatio = std::max<double>(0.0, processSample.grossPrecipitationMetersPerSecond) /
                                          referencePrecipitationMetersPerSecond;
        const double aridity = std::max<double>(0.0, processSample.budykoAridityIndex);
        const double budykoRunoffRatio =
            aridity < 20.0 ? (1.0 - 1.0 / std::sqrt(1.0 + 1.0 / std::max(aridity * aridity, 0.04))) : 0.0;
        const double lowstandExposure =
            wetBasin.valid ? regionalSmoothStep(-coastalLowstandDepthMeters - 30.0, 10.0, elevationAboveBase) : 1.0;
        const double rawRunoff =
            (2.5 * precipitationRatio * budykoRunoffRatio + 0.55 * glacierWeight) * lowstandExposure;
        if (rawRunoff > 0.0) {
            forcing.localRunoffWeight = std::clamp(rawRunoff, 0.0, maximumClimateRunoffMultiplier);
        }
        forcing.dryMassWastingWeight = 1.0 - regionalSmoothStep(0.05, 0.40, forcing.localRunoffWeight);
    }
    return forcing;
}

} // namespace detail

} // namespace derivean::engine::regionalLandscape
