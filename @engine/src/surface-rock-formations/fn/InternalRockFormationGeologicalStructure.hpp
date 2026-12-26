#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-relief/fn/EvaluateGeologicalSurfaceOptics.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceOpticalProperties.hpp"
#include "surface-relief/schema/SurfaceProcessPointSample.hpp"
#include "surface-rock-formations/fn/EvaluateRockFormationPotential.hpp"
#include "surface-rock-formations/schema/RockFormationTileMesh.hpp"

#include <algorithm>
#include <cmath>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::surfaceRockFormations::detail {

inline void evaluateRockFormationCliffOptics(const surfaceExplorer::PlanetarySurfaceRelief& planetary,
                                             const RockFormationPointLandformContext& pointContext,
                                             glm::dvec3 surfaceDirectionUnit, double floorElevationMeters,
                                             double surfaceTemperatureKelvin, double liquidMassFraction,
                                             double opticalFilterWidthMeters, glm::vec3& rockAlbedoInOut,
                                             surfaceExplorer::SurfaceOpticalProperties& rockOpticsInOut) noexcept {
    if (!pointContext.hasResolvedProcess || !pointContext.provinceWeights.hasActiveFormation()) {
        return;
    }
    surfaceExplorer::MultiscaleLandformEvaluation cliffLandform = pointContext.landformEvaluation;
    cliffLandform.exposedBedrockBoost = 1.0f;
    cliffLandform.canyonWallExposure = std::max({
        cliffLandform.canyonWallExposure,
        static_cast<float>(pointContext.provinceWeights.sandstoneRockCityWeight),
        static_cast<float>(pointContext.provinceWeights.escarpmentLedgeWeight),
    });
    cliffLandform.seaCliffExposureWeight = std::max(
        cliffLandform.seaCliffExposureWeight, static_cast<float>(pointContext.provinceWeights.seaCliffArchWeight));
    cliffLandform.glacialCirqueWallWeight =
        std::max(cliffLandform.glacialCirqueWallWeight,
                 static_cast<float>(0.55 * pointContext.provinceWeights.alpineCragWeight));
    const auto opticsSample =
        surfaceExplorer::evaluateGeologicalSurfaceOptics(surfaceExplorer::GeologicalSurfaceOpticsQuery{
            .surfaceDirectionUnit = surfaceDirectionUnit,
            .planetRadiusMeters = planetary.referenceRadiusMeters,
            .planetSeed = planetary.planetSeed,
            .localElevationMeters = floorElevationMeters + 4.0,
            .macroBaseElevationMeters = pointContext.macroElevationMeters,
            .seaLevelElevationMeters = pointContext.hasNearbyWater ? pointContext.waterSurfaceElevationMeters : 0.0,
            .surfaceTemperatureKelvin = surfaceTemperatureKelvin,
            .liquidMassFraction = liquidMassFraction,
            .filterWidthMeters = opticalFilterWidthMeters,
            .localSlopeMagnitudeOverride = 1.65,
            .hasAtmosphere = planetary.processFields.hasAtmosphere,
            .hasSurfaceHydrosphere = planetary.processFields.hasSurfaceHydrosphere,
            .hasNearbyWetBasin = pointContext.hasNearbyWater,
            .heightAboveWaterlineMeters = pointContext.hasNearbyWater
                                              ? (floorElevationMeters + 4.0 - pointContext.waterSurfaceElevationMeters)
                                              : 1.0e6,
            .wetDomainWeight = pointContext.hasNearbyWater ? 1.0 : 0.0,
            .process = pointContext.processSample,
            .landform = cliffLandform,
        });
    if (opticsSample.applied) {
        rockAlbedoInOut = opticsSample.matteAlbedoRgb;
        rockOpticsInOut = opticsSample.opticalProperties;
        rockOpticsInOut.exposedBedrockStrata = std::max(rockOpticsInOut.exposedBedrockStrata, 0.90f);
    }
}

inline void populateRockFormationTileGeologicalStructure(const surfaceExplorer::SurfaceProcessPointSample& process,
                                                         glm::dvec2 centerStrikeAxisChart,
                                                         RockFormationTileMesh& meshInOut) noexcept {
    const double totalSedimentMeters = std::max(0.0, static_cast<double>(process.coarseSiliciclasticThicknessMeters)) +
                                       std::max(0.0, static_cast<double>(process.fineSiliciclasticThicknessMeters)) +
                                       std::max(0.0, static_cast<double>(process.carbonateThicknessMeters));
    const double sedimentaryFraction =
        simulation::math::evaluateSmoothStep(20.0, 180.0, totalSedimentMeters) *
        (0.30 + 0.70 * std::clamp(static_cast<double>(process.sedimentLithificationFraction), 0.0, 1.0));
    const double basaltSignal =
        (1.0 - simulation::math::evaluateSmoothStep(0.15, 0.50, static_cast<double>(process.felsicSilicateFraction))) *
        std::max(0.45 + 0.55 * static_cast<double>(process.basaltFreshness),
                 simulation::math::evaluateSmoothStep(
                     50.0, 500.0, static_cast<double>(process.maficVolcanicEdificeThicknessMeters)));
    const double foliationSignal =
        simulation::math::evaluateSmoothStep(0.30, 0.75, static_cast<double>(process.felsicSilicateFraction)) *
        std::max(simulation::math::evaluateSmoothStep(30'000.0, 46'000.0,
                                                      static_cast<double>(process.crustalThicknessMeters)),
                 simulation::math::evaluateSmoothStep(0.25, 0.75, static_cast<double>(process.brittleDamage)));

    meshInOut.strikeEastChart = static_cast<float>(centerStrikeAxisChart.x);
    meshInOut.strikeSouthChart = static_cast<float>(centerStrikeAxisChart.y);
    meshInOut.strikeCoherence = std::clamp(process.principalStrikeCoherence, 0.0f, 1.0f);
    meshInOut.beddingDipRadians =
        static_cast<float>(std::clamp(std::atan(std::max(0.0, static_cast<double>(process.macroSlopeMagnitude))) +
                                          0.35 * std::clamp(static_cast<double>(process.brittleDamage), 0.0, 1.0),
                                      0.0, 0.5 * std::numbers::pi));
    meshInOut.sedimentaryBeddingWeight = static_cast<float>(sedimentaryFraction);
    meshInOut.columnarBasaltWeight =
        static_cast<float>(std::clamp(basaltSignal, 0.0, 1.0) * (1.0 - 0.85 * sedimentaryFraction));
    meshInOut.metamorphicFoliationWeight = static_cast<float>(foliationSignal * (1.0 - 0.80 * sedimentaryFraction));
    meshInOut.evaporitePolygonsWeight = static_cast<float>(simulation::math::evaluateSmoothStep(
        0.2, 4.0, std::max(0.0, static_cast<double>(process.evaporiteThicknessMeters))));
}

} // namespace derivean::engine::surfaceRockFormations::detail
