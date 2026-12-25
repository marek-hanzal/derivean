#include "surface-rock-formations/fn/EvaluateRockFormationPotential.hpp"

#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateMultiscaleLandformRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/LocateSurfaceReliefTriangle.hpp"
#include "surface-relief/fn/ResolveHydrosphereWetBasin.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-rock-formations/constant/RockFormationConstants.hpp"
#include "surface-rock-formations/fn/InternalRockFormationDistancePrimitives.hpp"

#include <algorithm>
#include <array>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceRockFormations {

bool triangleMayActivateRockFormations(const surfaceExplorer::PlanetarySurfaceRelief& planetary,
                                       const std::array<std::uint32_t, 3U>& vertexCellIndices) noexcept {
    if (!planetary.processFields.valid) {
        return false;
    }
    const auto& fields = planetary.processFields;
    const std::size_t cellCount = fields.columnCount();
    if (cellCount == 0U) {
        return false;
    }
    const auto triangleMaximum = [&](const std::vector<float>& values) noexcept -> double {
        if (values.size() != cellCount) {
            return 0.0;
        }
        return static_cast<double>(
            std::max({values[vertexCellIndices[0U]], values[vertexCellIndices[1U]], values[vertexCellIndices[2U]]}));
    };
    const auto triangleMinimum = [&](const std::vector<float>& values) noexcept -> double {
        if (values.size() != cellCount) {
            return 0.0;
        }
        return static_cast<double>(
            std::min({values[vertexCellIndices[0U]], values[vertexCellIndices[1U]], values[vertexCellIndices[2U]]}));
    };
    if (planetary.cellSurfaceTemperaturesKelvin.size() == cellCount &&
        (triangleMaximum(planetary.cellSurfaceTemperaturesKelvin) <= sandstoneTemperatureLowerKelvin ||
         triangleMinimum(planetary.cellSurfaceTemperaturesKelvin) >= rockFormationMoltenTemperatureCeilingKelvin)) {
        return false;
    }
    if (planetary.cellLiquidMassFractions.size() == cellCount &&
        triangleMinimum(planetary.cellLiquidMassFractions) >= rockFormationMoltenLiquidFractionCeiling) {
        return false;
    }
    const double maximumLithification = triangleMaximum(fields.cellSedimentLithificationFraction);
    if ((maximumLithification > sandstoneLithificationLowerFraction &&
         triangleMaximum(fields.cellCoarseSiliciclasticThicknessMeters) > sandstoneCoarseThicknessLowerMeters) ||
        (maximumLithification > karstLithificationLowerFraction &&
         triangleMaximum(fields.cellCarbonateThicknessMeters) > karstCarbonateThicknessLowerMeters)) {
        return true;
    }
    if (planetary.hasAuthoritativeSurfaceWater && planetary.hydrosphere.cellWaterDepthMeters.size() == cellCount) {
        bool anyWetCorner = false;
        bool allDeepSubmerged = true;
        for (const std::uint32_t cellIndex : vertexCellIndices) {
            const float depthMeters = planetary.hydrosphere.cellWaterDepthMeters[cellIndex];
            anyWetCorner = anyWetCorner || (depthMeters > 0.0f);
            allDeepSubmerged = allDeepSubmerged && (depthMeters > rockFormationAbyssalWaterDepthSkipMeters);
        }
        return anyWetCorner && !allDeepSubmerged;
    }
    return false;
}

RockFormationPointLandformContext evaluateRockFormationPointContext(
    const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    const surfaceExplorer::LocatedPlanetaryDelaunayTriangle& located, glm::dvec3 surfaceDirectionUnit,
    double overrideLocalElevationMeters) noexcept {
    RockFormationPointLandformContext context{};
    context.macroElevationMeters = located.barycentricWeights[0U] * located.vertexElevations[0U] +
                                   located.barycentricWeights[1U] * located.vertexElevations[1U] +
                                   located.barycentricWeights[2U] * located.vertexElevations[2U];
    double evaluatedElevation = context.macroElevationMeters;
    context.landformEvaluation = surfaceExplorer::applyMultiscaleLandformRelief(
        surfaceExplorer::MultiscaleLandformReliefInputs{
            .processFields = &planetary.processFields,
            .cellPlasticDamages = planetary.cellPlasticDamages,
            .cellLiquidMassFractions = planetary.cellLiquidMassFractions,
            .hydrosphere = &planetary.hydrosphere,
            .hasAuthoritativeSurfaceWater = planetary.hasAuthoritativeSurfaceWater,
            .vertexCellIndices = located.vertexCellIndices,
            .barycentricWeights = located.barycentricWeights,
            .surfaceDirectionUnit = surfaceDirectionUnit,
            .planetRadiusMeters = planetary.referenceRadiusMeters,
            .planetSeed = planetary.planetSeed,
            .surfaceTemperatureKelvin = static_cast<double>(located.surfaceTemperatureKelvin),
            .cachedProcessCorners = located.cachedProcessCorners,
            .cellDirections = planetary.grid ? std::span<const core::Vector3Double>(planetary.grid->cellDirections)
                                             : std::span<const core::Vector3Double>{},
        },
        evaluatedElevation, &context.processSample, &context.hasResolvedProcess);
    context.localElevationMeters =
        overrideLocalElevationMeters > -1.0e29 ? overrideLocalElevationMeters : evaluatedElevation;
    if (planetary.hasAuthoritativeSurfaceWater) {
        const auto wetBasin = surfaceExplorer::detail::resolveHydrosphereWetBasin(
            planetary.hydrosphere, located.vertexCellIndices, located.barycentricWeights, false);
        context.hasNearbyWater = wetBasin.valid;
        context.waterSurfaceElevationMeters = wetBasin.localWaterSurfaceElevationMeters;
    }
    if (context.hasResolvedProcess) {
        context.provinceWeights = evaluateRockFormationProvinceWeights(
            context.processSample, context.landformEvaluation, context.localElevationMeters,
            context.waterSurfaceElevationMeters, context.hasNearbyWater,
            static_cast<double>(located.surfaceTemperatureKelvin), static_cast<double>(located.liquidMassFraction));
    }
    return context;
}

glm::dvec2 projectStrikeDirectionToChartBasis(const surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                              glm::dvec2 chartPointMeters, glm::dvec3 surfaceDirectionUnit,
                                              double strikeEast, double strikeNorth) noexcept {
    glm::dvec3 geographicEast{}, geographicNorth{};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(surfaceDirectionUnit, geographicEast, geographicNorth);
    const glm::dvec3 worldStrike = strikeEast * geographicEast + strikeNorth * geographicNorth;
    const glm::dvec2 slope = chartPointMeters / radiusMeters;
    const glm::dvec3 radialUpChart = glm::normalize(glm::dvec3{slope.x, 1.0, slope.y});
    const glm::dvec3 eastLocalChart = glm::normalize(glm::dvec3{1.0, 0.0, 0.0} - radialUpChart * radialUpChart.x);
    const glm::dvec3 eastWorld = surfaceExplorer::surfaceDirectionToWorld(explorer, eastLocalChart);
    const glm::dvec3 southWorld =
        surfaceExplorer::surfaceDirectionToWorld(explorer, glm::normalize(glm::cross(eastLocalChart, radialUpChart)));
    return detail::canonicalizeStrikeAxisChart({glm::dot(worldStrike, eastWorld), glm::dot(worldStrike, southWorld)});
}

RockFormationProvinceWeights sampleRockFormationProvinceAtChartPoint(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, glm::dvec2 chartPointMeters, std::uint32_t& hintTriangleIndexInOut,
    const surfaceExplorer::SingleDelaunayTriangleRegion* singleTriangleRegion) noexcept {
    if (!surfaceExplorer::hasValidPlanetarySurfaceRelief(planetary) || !planetary.processFields.valid ||
        !(radiusMeters > 0.0)) {
        return {};
    }
    const glm::dvec2 slope = chartPointMeters / radiusMeters;
    const glm::dvec3 surfaceDirectionUnit =
        glm::normalize(surfaceExplorer::surfaceDirectionToWorld(explorer, {slope.x, 1.0, slope.y}));
    const auto located = surfaceExplorer::locatePlanetaryDelaunayTriangleWithHint(
        planetary, surfaceDirectionUnit, hintTriangleIndexInOut, true, singleTriangleRegion);
    if (!triangleMayActivateRockFormations(planetary, located.vertexCellIndices)) {
        return {};
    }
    double overrideElevation = -1.0e30;
    if (planetary.hasImpactCraters || planetary.hasSolidifiedBasaltCrust) {
        double sampledElevation = 0.0;
        const auto elevationSample = surfaceExplorer::samplePlanetarySurfaceWithHint(
            planetary, surfaceDirectionUnit, hintTriangleIndexInOut, &sampledElevation, nullptr, nullptr, true,
            singleTriangleRegion);
        overrideElevation = elevationSample.oceanSurfaceDecomposition.hasWater
                                ? elevationSample.oceanSurfaceDecomposition.solidBedElevationMeters
                                : sampledElevation;
    }
    return evaluateRockFormationPointContext(planetary, located, surfaceDirectionUnit, overrideElevation)
        .provinceWeights;
}

bool doesRockFormationTileActivate(const surfaceExplorer::SurfaceExplorer& explorer,
                                   const surfaceExplorer::PlanetarySurfaceRelief& planetary, double radiusMeters,
                                   glm::dvec2 tileOriginChartMeters, std::uint32_t* hintTriangleIndexInOut,
                                   const surfaceExplorer::SingleDelaunayTriangleRegion* sharedSingleTriangle) noexcept {
    if (!surfaceExplorer::hasValidPlanetarySurfaceRelief(planetary) || !planetary.processFields.valid ||
        !(radiusMeters > 0.0)) {
        return false;
    }
    if (sharedSingleTriangle != nullptr && sharedSingleTriangle->valid &&
        !triangleMayActivateRockFormations(planetary, sharedSingleTriangle->vertexCellIndices)) {
        return false;
    }
    std::uint32_t hint =
        hintTriangleIndexInOut != nullptr ? *hintTriangleIndexInOut : surfaceExplorer::invalidDelaunayTriangleHint;
    constexpr double halfTileSizeMeters = 0.5 * rockFormationTileSizeMeters;
    constexpr std::array<glm::dvec2, 9U> probeOffsets{{
        {halfTileSizeMeters, halfTileSizeMeters},
        {0.0, 0.0},
        {rockFormationTileSizeMeters, 0.0},
        {0.0, rockFormationTileSizeMeters},
        {rockFormationTileSizeMeters, rockFormationTileSizeMeters},
        {halfTileSizeMeters, 0.0},
        {halfTileSizeMeters, rockFormationTileSizeMeters},
        {0.0, halfTileSizeMeters},
        {rockFormationTileSizeMeters, halfTileSizeMeters},
    }};
    bool active = false;
    for (const glm::dvec2& offset : probeOffsets) {
        if (sampleRockFormationProvinceAtChartPoint(explorer, planetary, radiusMeters, tileOriginChartMeters + offset,
                                                    hint, sharedSingleTriangle)
                .hasActiveFormation()) {
            active = true;
            break;
        }
    }
    if (hintTriangleIndexInOut != nullptr) {
        *hintTriangleIndexInOut = hint;
    }
    return active;
}

} // namespace derivean::engine::surfaceRockFormations
