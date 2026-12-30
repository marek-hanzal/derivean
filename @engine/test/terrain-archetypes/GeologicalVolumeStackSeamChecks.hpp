#pragma once

#include "terrain-archetypes/constant/GeologicalStackPresets.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateGeologicalVolumeStack.hpp"
#include "terrain-archetypes/fn/InternalGeologicalBandBProjection.hpp"
#include "terrain-archetypes/fn/PrepareGeologicalColumnStack.hpp"
#include "terrain-archetypes/schema/ArchetypeCachedPointSample.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/vec3.hpp>
#include <utility>
#include <vector>

namespace derivean::engine::test::detail {

[[nodiscard]] inline bool verifyVolumeStackBandABSeamParity(core::WorkQueue& fourThreadQueue) {
    using namespace terrainArchetypes;

    WorldArchetypeContext seamContext{};
    seamContext.unitDirection = core::normalizeVector(core::Vector3Double{0.50, 0.72, 0.48});
    seamContext.planetRadiusMeters = defaultPlanetRadiusMeters;
    seamContext.elevationMeters = 320.0;
    seamContext.solidSeabedElevationMeters = 320.0;
    seamContext.worldPositionMeters = core::scaleVector(seamContext.unitDirection, defaultPlanetRadiusMeters + 320.0);
    seamContext.tectonicStrikeWorldUnit = core::Vector3Double{-0.60, 0.25, 0.76};
    seamContext.lithosphereFabricStrength = 0.75;
    seamContext.prevailingWindWorldVectorMetersPerSecond = core::Vector3Double{8.0, 0.0, -3.0};
    seamContext.coarseSiliciclasticThicknessMeters = 45.0;
    seamContext.fineSiliciclasticThicknessMeters = 30.0;
    seamContext.carbonateThicknessMeters = 25.0;
    seamContext.sedimentLithificationFraction = 0.88;
    seamContext.soilThicknessMeters = 0.45;
    seamContext.poreMoistureFraction = 0.42;
    seamContext.surfaceTemperatureKelvin = 286.0;
    seamContext.localSlopeGradient = 0.22;
    seamContext.brittleDamage = 0.40;
    seamContext.planetSeed = 601999ULL;
    seamContext.hasGeologicalStackRecipeOverride = true;
    seamContext.geologicalStackRecipeOverride = &foldedThrustBedrockRecipe;

    RegionalArchetypeWeights fallbackWeights{};
    fallbackWeights.primaryIdentifier = ArchetypeIdentifier::Fallback;
    fallbackWeights.isFallback = true;
    fallbackWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::Fallback)] = 1.0f;

    core::Vector3Double eastTangent{};
    core::Vector3Double northTangent{};
    core::computeLocalEastNorthTangents(seamContext.unitDirection, eastTangent, northTangent);
    constexpr double seamFilterWidthMeters = 2.0;
    constexpr std::size_t seamPointCount = 32U;

    const auto evaluateBandBPoint = [&](std::size_t index) noexcept -> std::pair<double, double> {
        const double offsetEastMeters = static_cast<double>(index) * 4.0 - 64.0;
        WorldArchetypeContext localContext = seamContext;
        localContext.unitDirection = core::normalizeVector(
            core::addVectors(seamContext.unitDirection,
                             core::scaleVector(eastTangent, offsetEastMeters / seamContext.planetRadiusMeters)));
        localContext.worldPositionMeters = core::scaleVector(
            localContext.unitDirection, localContext.planetRadiusMeters + localContext.elevationMeters);

        ArchetypeCachedPointSample cachedPoint{};
        const ArchetypeLandCornerElevationSample bandBElevation = evaluateArchetypeLandCornerElevationSample(
            localContext.unitDirection, localContext, fallbackWeights, 1.0, seamFilterWidthMeters, &cachedPoint);
        const core::Vector3Double surfaceWorldPosition = core::scaleVector(
            localContext.unitDirection, localContext.planetRadiusMeters + bandBElevation.solidBedElevationMeters);
        glm::vec3 albedo{};
        float roughness = 0.8f;
        float wetness = 0.0f;
        float snow = 0.0f;
        float temperature = 286.0f;
        float phase = 0.5f;
        std::uint8_t primaryClass = 0U;
        std::uint8_t secondaryClass = 0U;
        float secondaryBlend = 0.0f;
        const double cosineSlope =
            1.0 / std::sqrt(1.0 + localContext.localSlopeGradient * localContext.localSlopeGradient);
        const glm::vec3 normalChart{static_cast<float>(-localContext.localSlopeGradient * cosineSlope),
                                    static_cast<float>(cosineSlope), 0.0f};
        const auto overlay = terrainArchetypes::detail::applyBandBGeologicalSurfaceMatterToVertex(
            surfaceWorldPosition, bandBElevation.solidBedElevationMeters, normalChart, localContext, fallbackWeights,
            seamFilterWidthMeters, &cachedPoint, nullptr, albedo, roughness, wetness, snow, temperature, phase,
            primaryClass, secondaryClass, secondaryBlend);
        return {bandBElevation.solidBedElevationMeters,
                bandBElevation.solidBedElevationMeters + static_cast<double>(overlay.stratigraphicHeightOffsetMeters)};
    };

    std::vector<std::pair<double, double>> singleThreadBandB(seamPointCount);
    std::vector<std::pair<double, double>> fourThreadBandB(seamPointCount);
    for (std::size_t index = 0U; index < seamPointCount; ++index) {
        singleThreadBandB[index] = evaluateBandBPoint(index);
    }
    fourThreadQueue.runBatch(seamPointCount, [&](std::size_t index) {
        fourThreadBandB[index] = evaluateBandBPoint(index);
    });

    double maximumElevationSeamErrorMeters = 0.0;
    double maximumStratigraphicSeamErrorMeters = 0.0;
    double minimumStratigraphicOffsetMeters = 1.0e9;
    double maximumStratigraphicOffsetMeters = -1.0e9;
    const ArchetypeLodContext seamLodContext =
        terrainArchetypes::detail::makeBandBGeologicalLodContext(seamFilterWidthMeters);
    for (std::size_t index = 0U; index < seamPointCount; ++index) {
        if (std::bit_cast<std::uint64_t>(singleThreadBandB[index].first) !=
                std::bit_cast<std::uint64_t>(fourThreadBandB[index].first) ||
            std::bit_cast<std::uint64_t>(singleThreadBandB[index].second) !=
                std::bit_cast<std::uint64_t>(fourThreadBandB[index].second)) {
            std::fprintf(stderr, "[FAIL] GeologicalVolumeStack: Band B 1T != 4T at seam point %zu\n", index);
            return false;
        }
        const double offsetEastMeters = static_cast<double>(index) * 4.0 - 64.0;
        WorldArchetypeContext localContext = seamContext;
        localContext.unitDirection = core::normalizeVector(
            core::addVectors(seamContext.unitDirection,
                             core::scaleVector(eastTangent, offsetEastMeters / seamContext.planetRadiusMeters)));
        const OwnedGeologicalColumnStack ownedColumnStack = prepareGeologicalColumnStack(localContext);
        const PreparedGeologicalColumnStack& columnStack = ownedColumnStack.columnStack;
        const double cosineSlope =
            1.0 / std::sqrt(1.0 + localContext.localSlopeGradient * localContext.localSlopeGradient);
        const double sineSlope = localContext.localSlopeGradient * cosineSlope;
        const core::Vector3Double macroNormalUnit =
            core::normalizeVector(core::addVectors(core::scaleVector(columnStack.radialUpUnit, cosineSlope),
                                                   core::scaleVector(columnStack.dipAxisUnit, sineSlope)));

        double lowerElevation = localContext.elevationMeters - 8.0;
        double upperElevation = localContext.elevationMeters + 8.0;
        for (int iteration = 0; iteration < 32; ++iteration) {
            const double midpointElevation = 0.5 * (lowerElevation + upperElevation);
            const core::Vector3Double probeWorld =
                core::scaleVector(localContext.unitDirection, localContext.planetRadiusMeters + midpointElevation);
            const double baseSignedDistance = (midpointElevation - localContext.elevationMeters) * cosineSlope;
            const double distanceMeters = evaluateGeologicalVolumeStackSignedDistanceMeters(
                probeWorld, baseSignedDistance, macroNormalUnit, columnStack, foldedThrustBedrockRecipe,
                seamLodContext);
            if (distanceMeters < 0.0) {
                lowerElevation = midpointElevation;
            } else {
                upperElevation = midpointElevation;
            }
        }
        const double bandAElevationMeters = 0.5 * (lowerElevation + upperElevation);
        const core::Vector3Double bandAWorld =
            core::scaleVector(localContext.unitDirection, localContext.planetRadiusMeters + bandAElevationMeters);
        const GeologicalFieldSample bandASample = evaluateGeologicalVolumeStack3D(
            bandAWorld, (bandAElevationMeters - localContext.elevationMeters) * cosineSlope, macroNormalUnit,
            columnStack, foldedThrustBedrockRecipe, seamLodContext);

        maximumElevationSeamErrorMeters =
            std::max(maximumElevationSeamErrorMeters, std::abs(bandAElevationMeters - singleThreadBandB[index].first));
        maximumStratigraphicSeamErrorMeters =
            std::max(maximumStratigraphicSeamErrorMeters,
                     std::abs(bandASample.stratigraphicHeightMeters - singleThreadBandB[index].second));
        const double stratigraphicOffset = singleThreadBandB[index].second - singleThreadBandB[index].first;
        minimumStratigraphicOffsetMeters = std::min(minimumStratigraphicOffsetMeters, stratigraphicOffset);
        maximumStratigraphicOffsetMeters = std::max(maximumStratigraphicOffsetMeters, stratigraphicOffset);
    }

    const double stratigraphicSpanMeters = maximumStratigraphicOffsetMeters - minimumStratigraphicOffsetMeters;
    const bool valid = maximumElevationSeamErrorMeters < 0.12 && maximumStratigraphicSeamErrorMeters < 0.15 &&
                       stratigraphicSpanMeters > 3.0;
    std::fprintf(stdout,
                 "[INFO] GeologicalVolumeStack Band A<->B seam: maxElevErr=%.4f m maxStrataErr=%.4f m "
                 "dippingStrataSpan=%.2f m\n",
                 maximumElevationSeamErrorMeters, maximumStratigraphicSeamErrorMeters, stratigraphicSpanMeters);
    if (!valid) {
        std::fprintf(stderr, "[FAIL] GeologicalVolumeStack: Band A<->B seam parity failed\n");
    }
    return valid;
}

} // namespace derivean::engine::test::detail
