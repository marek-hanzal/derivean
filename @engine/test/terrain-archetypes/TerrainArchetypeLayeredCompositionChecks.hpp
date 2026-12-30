#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"
#include "terrain-archetypes/constant/RegionalArchetypeCompositionTable.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalDetail.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/InternalBedrockLithology.hpp"
#include "terrain-archetypes/fn/InternalPlanetaryLandformOperators.hpp"
#include "terrain-archetypes/fn/InternalSurficialHydrologyAndSoilOperators.hpp"
#include "terrain-archetypes/fn/InternalSurficialSubstrateOperators.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <bit>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::engine::test::detail {

struct BandBPackedVertexSnapshot {
    double elevationMeters = 0.0;
    float detailAmplitudeMeters = 0.0f;
    glm::vec3 albedoLinear{0.0f};
    float roughness = 0.0f;
    float wetness = 0.0f;
    float snowCover = 0.0f;
    float temperatureKelvin = 0.0f;
    float stratigraphicBandPhase = 0.0f;
    std::uint8_t primaryMatterClass = 0U;
    std::uint8_t secondaryMatterClass = 0U;
    float secondaryMatterBlend = 0.0f;
};

[[nodiscard]] inline bool areBandBVertexSnapshotsBitwiseEqual(const BandBPackedVertexSnapshot& first,
                                                              const BandBPackedVertexSnapshot& second) noexcept {
    return std::bit_cast<std::uint64_t>(first.elevationMeters) ==
               std::bit_cast<std::uint64_t>(second.elevationMeters) &&
           std::bit_cast<std::uint32_t>(first.detailAmplitudeMeters) ==
               std::bit_cast<std::uint32_t>(second.detailAmplitudeMeters) &&
           std::bit_cast<std::uint32_t>(first.albedoLinear.r) == std::bit_cast<std::uint32_t>(second.albedoLinear.r) &&
           std::bit_cast<std::uint32_t>(first.albedoLinear.g) == std::bit_cast<std::uint32_t>(second.albedoLinear.g) &&
           std::bit_cast<std::uint32_t>(first.albedoLinear.b) == std::bit_cast<std::uint32_t>(second.albedoLinear.b) &&
           std::bit_cast<std::uint32_t>(first.roughness) == std::bit_cast<std::uint32_t>(second.roughness) &&
           std::bit_cast<std::uint32_t>(first.wetness) == std::bit_cast<std::uint32_t>(second.wetness) &&
           std::bit_cast<std::uint32_t>(first.snowCover) == std::bit_cast<std::uint32_t>(second.snowCover) &&
           std::bit_cast<std::uint32_t>(first.temperatureKelvin) ==
               std::bit_cast<std::uint32_t>(second.temperatureKelvin) &&
           std::bit_cast<std::uint32_t>(first.stratigraphicBandPhase) ==
               std::bit_cast<std::uint32_t>(second.stratigraphicBandPhase) &&
           first.primaryMatterClass == second.primaryMatterClass &&
           first.secondaryMatterClass == second.secondaryMatterClass &&
           std::bit_cast<std::uint32_t>(first.secondaryMatterBlend) ==
               std::bit_cast<std::uint32_t>(second.secondaryMatterBlend);
}

// Verifies Issue #612 5-layer single-responsibility invariants (declarative composition registry, standalone Layer 1/4
// operators, and Band B 65x65 4,225-vertex tile timing & 1T == 4T bitwise determinism).
[[nodiscard]] inline bool verifyTerrainArchetypeLayeredCompositionAndBandBTiming(
    const simulation::planetColumns::PlanetColumns& planetColumns, core::WorkQueue& fourThreadQueue) {
    using namespace terrainArchetypes;
    using namespace surfaceExplorer;
    namespace archetypeDetail = terrainArchetypes::detail;

    // 1. Declarative RegionalArchetypeCompositionTable integrity across every ArchetypeIdentifier.
    std::size_t landVolumeStackCount = 0U;
    for (std::size_t index = 0U; index < regionalArchetypeCompositionTable.size(); ++index) {
        const RegionalArchetypeComposition& row = regionalArchetypeCompositionTable[index];
        if (archetypeIdentifierIndex(row.identifier) != index) {
            std::fprintf(stderr, "[FAIL] LayeredComposition: table index mismatch at %zu\n", index);
            return false;
        }
        if (row.isLandVolumeStackArchetype) {
            ++landVolumeStackCount;
            if (!row.hasSelfManagedSurficialOptics || row.baseGeologicalStackRecipe == nullptr ||
                !(row.stratigraphicReferenceTopOffsetBaseMeters > 0.0) ||
                !(row.threeDimensionalSurfaceWindowOuterMeters > row.threeDimensionalSurfaceWindowInnerMeters)) {
                std::fprintf(stderr, "[FAIL] LayeredComposition: incomplete land composition row %zu\n", index);
                return false;
            }
        } else if (row.hasSelfManagedSurficialOptics || row.baseGeologicalStackRecipe != nullptr) {
            std::fprintf(stderr, "[FAIL] LayeredComposition: non-land row %zu carries land recipe\n", index);
            return false;
        }
    }
    if (landVolumeStackCount != 7U) {
        std::fprintf(stderr, "[FAIL] LayeredComposition: expected 7 land composition rows, got %zu\n",
                     landVolumeStackCount);
        return false;
    }

    // 2. Standalone Layer 1 (Bedrock/Lapse) and Layer 4 (Shared Surficial Mantle) operator invariants.
    WorldArchetypeContext testContext{};
    testContext.unitDirection = core::normalizeVector(core::Vector3Double{0.58, 0.44, 0.68});
    testContext.planetRadiusMeters = defaultPlanetRadiusMeters;
    testContext.elevationMeters = 800.0;
    testContext.surfaceTemperatureKelvin = 285.0;
    testContext.felsicFraction = 0.20;
    testContext.basaltFraction = 0.15;
    testContext.carbonateFraction = 0.65;
    testContext.vegetationCarbonKilogramsPerSquareMeter = 0.80;
    testContext.snowMassKilogramsPerSquareMeter = 120.0;

    const archetypeDetail::BedrockMineralogyShares mineralogy =
        archetypeDetail::extractNormalizedBedrockMineralogy(testContext);
    const double lapseTemperatureKelvin = archetypeDetail::evaluateLapseRateTemperatureKelvin(testContext, 1'800.0);
    if (mineralogy.dominantVolumetricBedrockClass != surfaceMatterClassCarbonateLimestone ||
        std::abs(mineralogy.normalizedFelsic + mineralogy.normalizedMafic + mineralogy.normalizedCarbonate - 1.0) >
            1.0e-9 ||
        std::abs(lapseTemperatureKelvin - 278.5) > 1.0e-6) {
        std::fprintf(stderr, "[FAIL] LayeredComposition: Layer 1 bedrock mineralogy or lapse rate invariant failed\n");
        return false;
    }

    archetypeDetail::ArchetypeSurfaceMatterSample vegetatedSurface{};
    archetypeDetail::applyBiosphereGroundcoverMantle(
        vegetatedSurface,
        archetypeDetail::BiosphereMantleCoverSpecification{
            .coverWeight = 0.90,
            .vegetationSupplyFraction = archetypeDetail::evaluateBiosphereSupplyFraction(testContext, 0.05, 0.40),
            .useBarrenFallbackBlend = true,
            .vegetatedAlbedoLinear = glm::vec3{0.08f, 0.18f, 0.06f},
            .barrenFallbackAlbedoLinear = glm::vec3{0.48f, 0.42f, 0.30f},
        });
    archetypeDetail::ArchetypeSurfaceMatterSample barrenSurface{};
    archetypeDetail::applyBiosphereGroundcoverMantle(barrenSurface,
                                                     archetypeDetail::BiosphereMantleCoverSpecification{
                                                         .coverWeight = 0.90,
                                                         .vegetationSupplyFraction = 0.0,
                                                         .useBarrenFallbackBlend = true,
                                                         .vegetatedAlbedoLinear = glm::vec3{0.08f, 0.18f, 0.06f},
                                                         .barrenFallbackAlbedoLinear = glm::vec3{0.48f, 0.42f, 0.30f},
                                                     });
    archetypeDetail::applyCryosphereSnowIceMantle(
        barrenSurface, archetypeDetail::CryosphereMantleCoverSpecification{
                           .coverWeight = 0.85,
                           .underlyingBedrockMatterClass = surfaceMatterClassCarbonateLimestone,
                       });
    archetypeDetail::applySurficialWetZoneOverlay(vegetatedSurface,
                                                  archetypeDetail::SurficialWetZoneSpecification{
                                                      .coverWeight = 0.95,
                                                      .surfaceAlbedoLinear = glm::vec3{0.06f, 0.36f, 0.44f},
                                                      .targetRoughness = 0.06f,
                                                      .targetWetnessFraction = 1.0f,
                                                  });
    if (!(vegetatedSurface.wetnessFraction >= 0.90f && vegetatedSurface.roughness <= 0.12f &&
          barrenSurface.primaryMatterClass == surfaceMatterClassSnowFirn &&
          barrenSurface.snowIceCoverFraction >= 0.80f)) {
        std::fprintf(stderr, "[FAIL] LayeredComposition: Layer 4 shared surficial operator invariants failed\n");
        return false;
    }

    // 3. Band B 65x65 (4,225-vertex) tile benchmark + bitwise 1T == 4T determinism.
    constexpr std::size_t verticesPerSide = 65U;
    constexpr std::size_t totalVertices = verticesPerSide * verticesPerSide;
    constexpr double vertexSpacingMeters = 16.0;
    WorldArchetypeContext canyonContext{};
    canyonContext.unitDirection = core::normalizeVector(core::Vector3Double{0.62, 0.45, 0.64});
    canyonContext.planetRadiusMeters = defaultPlanetRadiusMeters;
    canyonContext.elevationMeters = 920.0;
    canyonContext.solidSeabedElevationMeters = 920.0;
    canyonContext.crustalTotalThicknessMeters = 35'000.0;
    canyonContext.surfaceTemperatureKelvin = 294.0;
    canyonContext.coarseSiliciclasticThicknessMeters = 130.0;
    canyonContext.fineSiliciclasticThicknessMeters = 120.0;
    canyonContext.carbonateThicknessMeters = 85.0;
    canyonContext.sedimentLithificationFraction = 0.88;
    canyonContext.felsicFraction = 0.52;
    canyonContext.basaltFraction = 0.28;
    canyonContext.carbonateFraction = 0.20;
    canyonContext.budykoAridityIndex = 2.4;
    canyonContext.planetSeed = 202604U;
    canyonContext.columnIndex = 0U;
    const RegionalArchetypeWeights canyonWeights = evaluateRegionalArchetype(canyonContext);

    core::Vector3Double eastTangent{};
    core::Vector3Double northTangent{};
    core::computeLocalEastNorthTangents(canyonContext.unitDirection, eastTangent, northTangent);
    const core::Vector3Double southTangent = core::scaleVector(northTangent, -1.0);
    const auto evaluateVertex = [&](std::size_t linearIndex) noexcept -> BandBPackedVertexSnapshot {
        const std::size_t indexX = linearIndex % verticesPerSide;
        const std::size_t indexZ = linearIndex / verticesPerSide;
        const double offsetEastMeters = (static_cast<double>(indexX) - 32.0) * vertexSpacingMeters;
        const double offsetSouthMeters = (static_cast<double>(indexZ) - 32.0) * vertexSpacingMeters;
        const core::Vector3Double unitDirection = core::normalizeVector(core::addVectors(
            canyonContext.unitDirection,
            core::addVectors(core::scaleVector(eastTangent, offsetEastMeters / canyonContext.planetRadiusMeters),
                             core::scaleVector(southTangent, offsetSouthMeters / canyonContext.planetRadiusMeters))));
        ArchetypeCachedPointSample cachedPoint{};
        const ArchetypeLandCornerElevationSample corner = evaluateArchetypeLandCornerElevationSample(
            unitDirection, canyonContext, canyonWeights, 1.0, vertexSpacingMeters, &cachedPoint, nullptr,
            &planetColumns.stratigraphy, true);
        BandBPackedVertexSnapshot snapshot{
            .elevationMeters = corner.solidBedElevationMeters,
            .detailAmplitudeMeters = corner.threeDimensionalDetailAmplitudeMeters,
        };
        const core::Vector3Double worldPosition =
            core::scaleVector(unitDirection, canyonContext.planetRadiusMeters + corner.solidBedElevationMeters);
        const ArchetypeThreeDimensionalDetailSample surfaceMatter =
            evaluateArchetypeThreeDimensionalSurfaceMatterFromCachedPoint(
                worldPosition, corner.solidBedElevationMeters, corner.solidBedElevationMeters, unitDirection, 0.99,
                canyonContext, canyonWeights, vertexSpacingMeters, cachedPoint);
        snapshot.albedoLinear = surfaceMatter.linearAlbedoRgb;
        snapshot.roughness = surfaceMatter.roughness;
        snapshot.wetness = surfaceMatter.wetnessFraction;
        snapshot.snowCover = surfaceMatter.snowIceCoverFraction;
        snapshot.temperatureKelvin = static_cast<float>(canyonContext.surfaceTemperatureKelvin);
        snapshot.stratigraphicBandPhase = surfaceMatter.stratigraphicBandPhase;
        snapshot.primaryMatterClass = surfaceMatter.primaryMatterClass;
        snapshot.secondaryMatterClass = surfaceMatter.secondaryMatterClass;
        snapshot.secondaryMatterBlend = surfaceMatter.secondaryMatterBlend;
        return snapshot;
    };

    std::vector<BandBPackedVertexSnapshot> singleThreadVertices(totalVertices);
    const auto singleStart = std::chrono::steady_clock::now();
    for (std::size_t index = 0U; index < totalVertices; ++index) {
        singleThreadVertices[index] = evaluateVertex(index);
    }
    const auto singleEnd = std::chrono::steady_clock::now();

    std::vector<BandBPackedVertexSnapshot> fourThreadVertices(totalVertices);
    const auto parallelStart = std::chrono::steady_clock::now();
    fourThreadQueue.runBatch(totalVertices, [&](std::size_t index) {
        fourThreadVertices[index] = evaluateVertex(index);
    });
    const auto parallelEnd = std::chrono::steady_clock::now();

    const double singleThreadMilliseconds = std::chrono::duration<double, std::milli>(singleEnd - singleStart).count();
    const double fourThreadMilliseconds =
        std::chrono::duration<double, std::milli>(parallelEnd - parallelStart).count();
    std::fprintf(stdout, "[INFO] Band B 65x65 (4,225 vertices) VolumeStack tile: 1T=%.3f ms, 4T=%.3f ms\n",
                 singleThreadMilliseconds, fourThreadMilliseconds);

    for (std::size_t index = 0U; index < totalVertices; ++index) {
        if (!areBandBVertexSnapshotsBitwiseEqual(singleThreadVertices[index], fourThreadVertices[index]) ||
            !std::isfinite(singleThreadVertices[index].elevationMeters)) {
            std::fprintf(stderr, "[FAIL] LayeredComposition: Band B 65x65 1T != 4T at vertex %zu\n", index);
            return false;
        }
    }
    return true;
}

} // namespace derivean::engine::test::detail
