#pragma once

#include "multiscale-field/constant/MultiscaleFieldConstants.hpp"
#include "multiscale-field/fn/InternalMultiscaleFieldMath.hpp"
#include "multiscale-field/schema/PlanetaryTruthSample.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-relief/schema/SurfaceMaterialSample.hpp"
#include "surface-relief/schema/SurfaceProcessPointSample.hpp"
#include "terrain-archetypes/fn/InternalElevationAboveSeaLevel.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <glm/vec3.hpp>

namespace derivean::engine::multiscaleField {

[[nodiscard]] inline PlanetaryTruthSample buildPlanetaryTruthSampleFromWorldContext(
    const terrainArchetypes::WorldArchetypeContext& worldContext) noexcept {
    const core::Vector3Double unitNormal =
        detail::resolveSurfaceUnitNormal(worldContext.unitDirection, worldContext.worldPositionMeters);
    const double elevationAboveSeaLevelMeters =
        terrainArchetypes::detail::computeElevationAboveSeaLevelMeters(worldContext);
    const double surfaceSlopeTangent = detail::sanitizeNonNegativeScalar(worldContext.localSlopeGradient);
    const double regionalReliefMeters =
        std::max(0.0, elevationAboveSeaLevelMeters) * 0.45 + std::min(surfaceSlopeTangent * 12'000.0, 2'400.0);
    const double budykoAridityIndex =
        std::clamp(detail::sanitizeFiniteScalar(worldContext.budykoAridityIndex, 1.0), 0.05, 100.0);
    const double annualPrecipitationMeters = std::clamp(1.15 / std::max(budykoAridityIndex, 0.25), 0.0, 4.5);
    const double runoffDischargeCubicMetersPerSecond =
        detail::sanitizeNonNegativeScalar(worldContext.runoffDischargeCubicMetersPerSecond);
    const double surfaceRunoffIntensity = std::clamp(std::log1p(runoffDischargeCubicMetersPerSecond) / 6.0, 0.0, 1.0);
    const double sedimentThicknessMeters =
        detail::sanitizeNonNegativeScalar(worldContext.coarseSiliciclasticThicknessMeters) +
        detail::sanitizeNonNegativeScalar(worldContext.fineSiliciclasticThicknessMeters) +
        detail::sanitizeNonNegativeScalar(worldContext.carbonateThicknessMeters) +
        detail::sanitizeNonNegativeScalar(worldContext.evaporiteThicknessMeters);
    const double tectonicStrainRate =
        std::max(std::abs(detail::sanitizeFiniteScalar(worldContext.strainRatePerSecond)),
                 std::abs(detail::sanitizeFiniteScalar(worldContext.signedConvergencePerSecond)));

    bool validStrike = false;
    const core::Vector3Double macroStrikeTangent =
        worldContext.lithosphereFabricStrength > 1.0e-4
            ? detail::projectTangentUnitVector(worldContext.tectonicStrikeWorldUnit, unitNormal, validStrike)
            : core::Vector3Double{0.0, 0.0, 0.0};

    return PlanetaryTruthSample{
        .elevationAboveSeaLevelMeters = elevationAboveSeaLevelMeters,
        .surfaceSlopeTangent = surfaceSlopeTangent,
        .regionalReliefMeters = regionalReliefMeters,
        .tectonicStrainRate = tectonicStrainRate,
        .crustalThicknessMeters = detail::sanitizeNonNegativeScalar(worldContext.crustalTotalThicknessMeters),
        .annualPrecipitationMeters = annualPrecipitationMeters,
        .surfaceRunoffIntensity = surfaceRunoffIntensity,
        .sedimentThicknessMeters = sedimentThicknessMeters,
        .lithifiedStrataFraction = detail::sanitizeUnitScalar(worldContext.sedimentLithificationFraction),
        .surfaceTemperatureKelvin = detail::sanitizeFiniteScalar(worldContext.surfaceTemperatureKelvin, 288.15),
        .waterDepthMeters = detail::sanitizeNonNegativeScalar(worldContext.waterDepthMeters),
        .surfaceUnitNormal = unitNormal,
        .macroStrikeTangent = validStrike ? macroStrikeTangent : core::Vector3Double{0.0, 0.0, 0.0},
        .brittleDamageFraction = detail::sanitizeUnitScalar(worldContext.brittleDamage),
    };
}

[[nodiscard]] inline PlanetaryTruthSample buildPlanetaryTruthSampleFromProcessSample(
    const surfaceExplorer::SurfaceProcessPointSample& processSample, double elevationAboveSeaLevelMeters,
    double surfaceTemperatureKelvin, double waterDepthMeters, const core::Vector3Double& surfaceUnitNormal) noexcept {
    const core::Vector3Double unitNormal =
        detail::resolveSurfaceUnitNormal(surfaceUnitNormal, core::Vector3Double{0.0, 1.0, 0.0});
    const double surfaceSlopeTangent =
        std::max(detail::sanitizeNonNegativeScalar(processSample.macroSlopeMagnitude),
                 detail::sanitizeNonNegativeScalar(processSample.topographicReliefSlope));
    const double regionalReliefMeters =
        std::max(0.0, detail::sanitizeFiniteScalar(elevationAboveSeaLevelMeters)) * 0.45 +
        std::min(surfaceSlopeTangent * 12'000.0, 2'400.0);
    const double annualPrecipitationMeters =
        detail::sanitizeNonNegativeScalar(processSample.grossPrecipitationMetersPerSecond) * secondsPerJulianYear;
    const double surfaceRunoffIntensity = std::clamp(
        std::log1p(detail::sanitizeNonNegativeScalar(processSample.runoffDischargeCubicMetersPerSecond)) / 6.0, 0.0,
        1.0);
    const double sedimentThicknessMeters =
        detail::sanitizeNonNegativeScalar(processSample.coarseSiliciclasticThicknessMeters) +
        detail::sanitizeNonNegativeScalar(processSample.fineSiliciclasticThicknessMeters) +
        detail::sanitizeNonNegativeScalar(processSample.carbonateThicknessMeters) +
        detail::sanitizeNonNegativeScalar(processSample.evaporiteThicknessMeters);
    const double tectonicStrainRate =
        std::max(std::abs(detail::sanitizeFiniteScalar(processSample.signedConvergencePerSecond)),
                 detail::sanitizeNonNegativeScalar(processSample.deviatoricShearRatePerSecond));
    const double brittleDamageFraction = std::max(detail::sanitizeUnitScalar(processSample.brittleDamage),
                                                  detail::sanitizeUnitScalar(processSample.maximumIncidentEdgeDamage));

    core::Vector3Double macroStrikeTangent{0.0, 0.0, 0.0};
    if (processSample.principalStrikeCoherence > 1.0e-4f) {
        glm::dvec3 eastAxis{};
        glm::dvec3 northAxis{};
        surfaceExplorer::detail::computeSphericalEastNorthAxes(
            glm::dvec3{unitNormal.coordinateX, unitNormal.coordinateY, unitNormal.coordinateZ}, eastAxis, northAxis);
        const glm::dvec3 strikeWorld = static_cast<double>(processSample.principalStrikeEast) * eastAxis +
                                       static_cast<double>(processSample.principalStrikeNorth) * northAxis;
        bool validStrike = false;
        const core::Vector3Double projected = detail::projectTangentUnitVector(
            core::Vector3Double{strikeWorld.x, strikeWorld.y, strikeWorld.z}, unitNormal, validStrike);
        if (validStrike) {
            macroStrikeTangent = projected;
        }
    }

    return PlanetaryTruthSample{
        .elevationAboveSeaLevelMeters = detail::sanitizeFiniteScalar(elevationAboveSeaLevelMeters, 0.0),
        .surfaceSlopeTangent = surfaceSlopeTangent,
        .regionalReliefMeters = regionalReliefMeters,
        .tectonicStrainRate = tectonicStrainRate,
        .crustalThicknessMeters = detail::sanitizeNonNegativeScalar(processSample.crustalThicknessMeters),
        .annualPrecipitationMeters = annualPrecipitationMeters,
        .surfaceRunoffIntensity = surfaceRunoffIntensity,
        .sedimentThicknessMeters = sedimentThicknessMeters,
        .lithifiedStrataFraction = detail::sanitizeUnitScalar(processSample.sedimentLithificationFraction),
        .surfaceTemperatureKelvin = detail::sanitizeFiniteScalar(surfaceTemperatureKelvin, 288.15),
        .waterDepthMeters = detail::sanitizeNonNegativeScalar(waterDepthMeters),
        .surfaceUnitNormal = unitNormal,
        .macroStrikeTangent = macroStrikeTangent,
        .brittleDamageFraction = brittleDamageFraction,
    };
}

[[nodiscard]] inline PlanetaryTruthSample buildPlanetaryTruthSampleFromSurfaceMaterial(
    const surfaceExplorer::SurfaceMaterialSample& materialSample, const core::Vector3Double& surfaceUnitNormal,
    double seaLevelReferenceMeters = 0.0,
    const surfaceExplorer::SurfaceProcessPointSample* processSample = nullptr) noexcept {
    const double columnElevationMeters = surfaceExplorer::surfaceVoxelColumnElevationMeters(materialSample.column);
    const double elevationAboveSeaLevelMeters =
        columnElevationMeters - detail::sanitizeFiniteScalar(seaLevelReferenceMeters, 0.0);
    const double waterDepthMeters =
        materialSample.oceanSurfaceDecomposition.hasWater
            ? detail::sanitizeNonNegativeScalar(materialSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters)
            : detail::sanitizeNonNegativeScalar(materialSample.mobileFluidDepthMeters);
    const double surfaceTemperatureKelvin = materialSample.surfaceTemperatureKelvin > 0.0f
                                                ? static_cast<double>(materialSample.surfaceTemperatureKelvin)
                                                : 288.15;
    if (processSample != nullptr) {
        return buildPlanetaryTruthSampleFromProcessSample(*processSample, elevationAboveSeaLevelMeters,
                                                          surfaceTemperatureKelvin, waterDepthMeters,
                                                          surfaceUnitNormal);
    }

    const core::Vector3Double unitNormal =
        detail::resolveSurfaceUnitNormal(surfaceUnitNormal, core::Vector3Double{0.0, 1.0, 0.0});
    const double surfaceSlopeTangent =
        detail::sanitizeNonNegativeScalar(materialSample.landformEvaluation.combinedSlopeMagnitude);
    const double regionalReliefMeters =
        std::max(0.0, elevationAboveSeaLevelMeters) * 0.45 + std::min(surfaceSlopeTangent * 12'000.0, 2'400.0);
    const double runoffIntensity = std::clamp(
        detail::sanitizeNonNegativeScalar(materialSample.landformEvaluation.regionalDrainageAreaLog) / 10.0, 0.0, 1.0);
    return PlanetaryTruthSample{
        .elevationAboveSeaLevelMeters = elevationAboveSeaLevelMeters,
        .surfaceSlopeTangent = surfaceSlopeTangent,
        .regionalReliefMeters = regionalReliefMeters,
        .tectonicStrainRate = 0.0,
        .crustalThicknessMeters = 32'000.0,
        .annualPrecipitationMeters = materialSample.landformEvaluation.riparianWetnessBoost > 0.0f ? 1.2 : 0.6,
        .surfaceRunoffIntensity = runoffIntensity,
        .sedimentThicknessMeters =
            detail::sanitizeNonNegativeScalar(materialSample.landformEvaluation.regionalSedimentAlluviumDepthMeters),
        .lithifiedStrataFraction =
            detail::sanitizeUnitScalar(materialSample.landformEvaluation.sedimentaryBedResistance),
        .surfaceTemperatureKelvin = surfaceTemperatureKelvin,
        .waterDepthMeters = waterDepthMeters,
        .surfaceUnitNormal = unitNormal,
        .macroStrikeTangent = {0.0, 0.0, 0.0},
        .brittleDamageFraction =
            detail::sanitizeUnitScalar(materialSample.landformEvaluation.regionalFaultFractureWeight),
    };
}

} // namespace derivean::engine::multiscaleField
