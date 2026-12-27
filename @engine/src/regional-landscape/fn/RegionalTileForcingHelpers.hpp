#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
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
    double tectonicUpliftRateMetersPerYear = 0.0;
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
    const surfaceExplorer::SurfaceProcessPointSample& processSample,
    const surfaceExplorer::detail::ResolvedHydrosphereWetBasin& wetBasin, double macroElevationMeters,
    double solidCrustMask, double glacierWeight, double coastalLowstandDepthMeters, bool hasWaterProcess,
    bool isDeepOceanOutlet) noexcept {
    RegionalNodeClimateAndStructuralForcing forcing{};
    const double convergenceRate = std::max<double>(0.0, processSample.signedConvergencePerSecond);
    const double crustalThicknessMeters = std::max<double>(0.0, processSample.crustalThicknessMeters);
    const double felsicFraction = std::clamp<double>(processSample.felsicSilicateFraction, 0.0, 1.0);
    const double crustalDensityKilogramsPerCubicMeter =
        simulation::planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * (1.0 - felsicFraction) +
        simulation::planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * felsicFraction;
    const double mantleDensityKilogramsPerCubicMeter =
        simulation::planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    const double airySurfaceUpliftBuoyancyFactor =
        mantleDensityKilogramsPerCubicMeter > 0.0
            ? std::max(0.0, (mantleDensityKilogramsPerCubicMeter - crustalDensityKilogramsPerCubicMeter) /
                                mantleDensityKilogramsPerCubicMeter)
            : 0.0;
    const double evaporiteSuppression =
        1.0 - 0.90 * std::clamp<double>(processSample.closedBasinEvaporiteIndex, 0.0, 1.0);
    // Airy-compensated Willett & Brandon (2002, Geology 30:175-178) orogenic surface rock uplift
    // U_surface = b_Airy * max(0, eps_conv) * H_crust [m/yr], where b_Airy = (rho_mantle - rho_crust) / rho_mantle
    // accounts for the ~81-89% isostatic root displacement (zero uplift when convergence <= 0).
    const double rawTectonicUpliftMetersPerYear =
        convergenceRate * crustalThicknessMeters * airySurfaceUpliftBuoyancyFactor * julianYearDurationSeconds;
    forcing.tectonicUpliftRateMetersPerYear =
        isDeepOceanOutlet ? 0.0
                          : (solidCrustMask * evaporiteSuppression *
                             std::min(rawTectonicUpliftMetersPerYear, maximumPhysicalOrogenicUpliftMetersPerYear));

    if (hasWaterProcess && !isDeepOceanOutlet) {
        const double precipitationRatio = std::max<double>(0.0, processSample.grossPrecipitationMetersPerSecond) /
                                          referencePrecipitationMetersPerSecond;
        const double aridity = std::max<double>(0.0, processSample.budykoAridityIndex);
        const double budykoRunoffRatio =
            aridity < 20.0 ? (1.0 - 1.0 / std::sqrt(1.0 + 1.0 / std::max(aridity * aridity, 0.04))) : 0.0;
        const double elevationAboveWater = macroElevationMeters - wetBasin.localWaterSurfaceElevationMeters;
        const double lowstandExposure =
            wetBasin.valid ? regionalSmoothStep(-coastalLowstandDepthMeters - 30.0, 10.0, elevationAboveWater) : 1.0;
        const double rawRunoff =
            (2.5 * precipitationRatio * budykoRunoffRatio + 1.35 * glacierWeight) * lowstandExposure;
        if (rawRunoff > 0.0) {
            forcing.localRunoffWeight = std::clamp(rawRunoff, 0.0, maximumClimateRunoffMultiplier);
        }
        forcing.dryMassWastingWeight = 1.0 - regionalSmoothStep(0.05, 0.40, forcing.localRunoffWeight);
    }
    return forcing;
}

} // namespace detail

} // namespace derivean::engine::regionalLandscape
