#pragma once

#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-archetypes/TerrainArchetypeTestHelpers.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeFluidFast.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalDetail.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "terrain-archetypes/schema/ArchetypeCachedPointSample.hpp"
#include "terrain-archetypes/schema/DirectColumnTriangleCache.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <memory>

namespace derivean::engine::test::detail {

[[nodiscard]] inline bool verifyTerrainArchetypeTileCaches(const planetRun::Snapshot& stepZeroSnapshot) {
    using namespace terrainArchetypes;

    // 1. DirectColumnTriangleCache bitwise parity vs uncached sampleWorldArchetypeContextDirect across triangles.
    const auto reliefData = surfaceExplorer::buildAuthoritativeCrustalReliefData(stepZeroSnapshot, nullptr, true, true);
    surfaceExplorer::SurfaceRelief relief{};
    relief.planetaryCells = std::make_shared<const surfaceExplorer::PlanetarySurfaceRelief>(reliefData.relief);
    relief.sourceMatterRevision = reliefData.relief.sourceMatterRevision;

    const core::Vector3Double originDirection = core::normalizeVector(core::Vector3Double{0.42, 0.78, 0.46});
    core::Vector3Double eastTangent{};
    core::Vector3Double northTangent{};
    core::computeLocalEastNorthTangents(originDirection, eastTangent, northTangent);
    const double radiusMeters = reliefData.relief.referenceRadiusMeters;

    auto triangleCache = std::make_unique<DirectColumnTriangleCache>();
    std::uint32_t cachedHint = surfaceExplorer::invalidDelaunayTriangleHint;
    std::uint32_t uncachedHint = surfaceExplorer::invalidDelaunayTriangleHint;
    for (int northStep = -2; northStep <= 2; ++northStep) {
        for (int eastStep = -2; eastStep <= 2; ++eastStep) {
            const core::Vector3Double queryDirection = core::normalizeVector(core::addVectors(
                originDirection,
                core::addVectors(
                    core::scaleVector(eastTangent, static_cast<double>(eastStep) * 180'000.0 / radiusMeters),
                    core::scaleVector(northTangent, static_cast<double>(northStep) * 180'000.0 / radiusMeters))));
            const WorldArchetypeContext uncached =
                sampleWorldArchetypeContextDirect(relief, queryDirection, radiusMeters, uncachedHint, {}, nullptr);
            const WorldArchetypeContext cached = sampleWorldArchetypeContextDirect(relief, queryDirection, radiusMeters,
                                                                                   cachedHint, {}, triangleCache.get());
            if (!(cached == uncached)) {
                std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: DirectColumnTriangleCache mismatch vs uncached\n");
                return false;
            }
            const RegionalArchetypeWeights fullWeights = evaluateRegionalArchetype(cached, {}, true);
            const RegionalArchetypeWeights fastWeights = evaluateRegionalArchetype(cached, {}, false);
            if (fullWeights.weights != fastWeights.weights ||
                fullWeights.primaryIdentifier != fastWeights.primaryIdentifier ||
                fullWeights.isFallback != fastWeights.isFallback ||
                fastWeights.revisionSignature.structuralSignature != 0U ||
                fastWeights.revisionSignature.surficialStateSignature != 0U) {
                std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: fast evaluateRegionalArchetype mismatch\n");
                return false;
            }
        }
    }

    // 2. Single-pass cached PointSample parity for both surface matter and terrestrial channel fluid.
    WorldArchetypeContext cascadeContext{};
    cascadeContext.unitDirection = originDirection;
    cascadeContext.planetRadiusMeters = defaultPlanetRadiusMeters;
    cascadeContext.elevationMeters = 360.0;
    cascadeContext.solidSeabedElevationMeters = 360.0;
    cascadeContext.worldPositionMeters = makeRadialQueryPosition(cascadeContext, 0.0);
    cascadeContext.crustalTotalThicknessMeters = 34'000.0;
    cascadeContext.surfaceTemperatureKelvin = 291.0;
    cascadeContext.carbonateThicknessMeters = 145.0;
    cascadeContext.carbonateFraction = 0.80;
    cascadeContext.sedimentLithificationFraction = 0.86;
    cascadeContext.poreMoistureFraction = 0.58;
    cascadeContext.runoffDischargeCubicMetersPerSecond = 68.0;
    cascadeContext.budykoAridityIndex = 0.68;
    cascadeContext.planetSeed = 202604U;
    const RegionalArchetypeWeights cascadeWeights = evaluateRegionalArchetype(cascadeContext);

    ArchetypeCachedPointSample cachedPoint{};
    const ArchetypeLandCornerElevationSample cornerElevation = evaluateArchetypeLandCornerElevationSample(
        cascadeContext.unitDirection, cascadeContext, cascadeWeights, 1.0, 4.0, &cachedPoint);
    const core::Vector3Double worldPosition = core::scaleVector(
        cascadeContext.unitDirection, cascadeContext.planetRadiusMeters + cornerElevation.solidBedElevationMeters);
    const ArchetypeThreeDimensionalDetailSample directMatter = evaluateArchetypeThreeDimensionalSurfaceMatter(
        worldPosition, cornerElevation.solidBedElevationMeters, cornerElevation.solidBedElevationMeters,
        cascadeContext.unitDirection, 0.92, cascadeContext, cascadeWeights, 4.0);
    const ArchetypeThreeDimensionalDetailSample cachedMatter =
        evaluateArchetypeThreeDimensionalSurfaceMatterFromCachedPoint(
            worldPosition, cornerElevation.solidBedElevationMeters, cornerElevation.solidBedElevationMeters,
            cascadeContext.unitDirection, 0.92, cascadeContext, cascadeWeights, 4.0, cachedPoint);
    const ArchetypeFluidSample directFluid = evaluateTerrestrialArchetypeFluidFast(
        cascadeContext.worldPositionMeters, cascadeContext, cascadeWeights, 0.25, 256);
    const ArchetypeFluidSample cachedFluid = evaluateTerrestrialArchetypeFluidFromCachedPoint(
        cascadeContext.worldPositionMeters, cascadeContext, cascadeWeights, 0.25, 256, &cachedPoint);
    if (!cachedPoint.valid || directMatter.primaryMatterClass != cachedMatter.primaryMatterClass ||
        std::abs(directMatter.linearAlbedoRgb.r - cachedMatter.linearAlbedoRgb.r) > 1.0e-5f ||
        directFluid != cachedFluid) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: cached PointSample matter/fluid parity failed\n");
        return false;
    }

    return true;
}

} // namespace derivean::engine::test::detail
