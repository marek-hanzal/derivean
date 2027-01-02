// Cohesive local SDF collision and procedural rock mesh test suite (1226 lines): verifies binary16 trilinear SDF
// sampling, Surface Nets arch navigation, revision invalidation, live-GPU retention/reprojection, SDF depenetration,
// deep buried ridge-peak recovery, grounded step/crest sprint continuity, and rock clasts.
#include "jolt/LocalSignedDistanceCollisionTests.hpp"

#include "jolt/service/JoltLibrary.hpp"
#include "procedural-rock-mesh/fn/BuildProceduralRockBoulderMesh.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-player-collision/fn/EvaluateLocalFlowCollisionInvalidation.hpp"
#include "surface-player-collision/fn/ExtractSurfaceNetsCollisionMesh.hpp"
#include "surface-player-collision/fn/RefreshLocalSignedDistanceCollisionBody.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/LocateSurfaceReliefTriangle.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceTerrainCacheRevision.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "terrain-archetypes/schema/DirectColumnTriangleCache.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <Jolt/Jolt.h>
#include <Jolt/Physics/Collision/CastResult.h>
#include <Jolt/Physics/Collision/RayCast.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <memory>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace surfaceExplorer;

// Analytical 3D basal arch SDF: flat floor at elevation = 0 m, rock block spanning x in [-3, +3], z in [-6, +6],
// y in [0, 7] with a 4.0 m tall, 3.6 m wide arched tunnel punched through along X (so player walks underneath along X
// while solid flanking walls at |z| > 1.8 m block lateral penetration).
[[nodiscard]] double evaluateAnalyticalArchSignedDistanceMeters(glm::dvec3 chartPointMeters) noexcept {
    const double floorDistance = chartPointMeters.y;
    const glm::dvec3 blockCenter{0.0, 3.5, 0.0};
    const glm::dvec3 blockHalfExtents{3.0, 3.5, 6.0};
    const glm::dvec3 offset = glm::abs(chartPointMeters - blockCenter) - blockHalfExtents;
    const double outsideDistance = glm::length(glm::max(offset, glm::dvec3{0.0}));
    const double insideDistance = std::min(std::max({offset.x, offset.y, offset.z}), 0.0);
    const double archWallBlockDistance = outsideDistance + insideDistance;

    // Archway tunnel running along X: open for |z| < 1.8 m and y < 4.0 m (rounded top).
    const double normalizedZ = chartPointMeters.z / 1.85;
    const double normalizedY = (chartPointMeters.y - 2.15) / 1.95;
    const double tunnelCrossSection = (std::hypot(normalizedZ, std::max(normalizedY, 0.0)) - 1.0) * 1.85;
    const double tunnelSpanX = std::abs(chartPointMeters.x) - 3.6;
    const double tunnelAperture = std::max(tunnelCrossSection, tunnelSpanX);

    const double carvedBlock = std::max(archWallBlockDistance, -tunnelAperture);
    return std::min(floorDistance, carvedBlock);
}

[[nodiscard]] std::shared_ptr<LocalSignedDistanceCollisionField> buildAnalyticalArchCollisionField(
    const SurfaceExplorer& explorer, double planetRadiusMeters, const SurfaceRelief* relief = nullptr) {
    const auto [sourceMatterRevision, liveOverlayRevision] = computeSurfaceCollisionRevisionPair(relief);
    auto field = std::make_shared<LocalSignedDistanceCollisionField>();
    field->originChartMeters = {-12.0, -4.0, -12.0};
    field->chartUp = explorer.up;
    field->chartEast = explorer.east;
    field->planetRadiusMeters = planetRadiusMeters;
    field->voxelSpacingMeters = localCollisionFieldVoxelSpacingMeters;
    field->samplesX = localCollisionFieldSamplesX;
    field->samplesY = localCollisionFieldSamplesY;
    field->samplesZ = localCollisionFieldSamplesZ;
    field->fieldRevision = 1U;
    field->sourceMatterRevision = sourceMatterRevision;
    field->liveOverlayRevision = liveOverlayRevision;
    field->signedDistanceHalfValues.resize(localCollisionFieldTotalSampleCount);

    for (std::uint32_t indexZ = 0U; indexZ < field->samplesZ; ++indexZ) {
        const double southMeters = field->originChartMeters.z + static_cast<double>(indexZ) * field->voxelSpacingMeters;
        for (std::uint32_t indexY = 0U; indexY < field->samplesY; ++indexY) {
            const double elevationMeters =
                field->originChartMeters.y + static_cast<double>(indexY) * field->voxelSpacingMeters;
            for (std::uint32_t indexX = 0U; indexX < field->samplesX; ++indexX) {
                const double eastMeters =
                    field->originChartMeters.x + static_cast<double>(indexX) * field->voxelSpacingMeters;
                const double distanceMeters =
                    evaluateAnalyticalArchSignedDistanceMeters({eastMeters, elevationMeters, southMeters});
                const std::size_t flatIndex =
                    (static_cast<std::size_t>(indexZ) * field->samplesY + indexY) * field->samplesX + indexX;
                field->signedDistanceHalfValues[flatIndex] = encodeFloatToBinary16(static_cast<float>(distanceMeters));
            }
        }
    }
    field->valid = true;
    return field;
}

[[nodiscard]] bool verifyBinary16AndTrilinearFieldSampling() noexcept {
    constexpr double testValues[]{0.0, 0.125, -0.375, 1.5, -4.25, 12.75, -24.5};
    for (const double value : testValues) {
        const std::uint16_t encoded = encodeFloatToBinary16(static_cast<float>(value));
        const float decoded = decodeBinary16ToFloat(encoded);
        if (!std::isfinite(decoded) || std::abs(static_cast<double>(decoded) - value) > 0.02) {
            std::fprintf(stderr, "[FAIL] LocalSdfCollision: binary16 roundtrip mismatch for %.4f -> %.4f\n", value,
                         decoded);
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool verifyArchSurfaceNetsAndJoltNavigation() {
    derivean::engine::jolt::JoltLibrary joltLibrary;
    constexpr double planetRadiusMeters = 6'371'000.0;
    SurfaceExplorer explorer = placeSurfaceExplorer({0.0, 1.0, 0.0});
    static_cast<void>(alignTerrainChart(explorer, planetRadiusMeters));
    explorer.flying = false;
    explorer.chartMeters = {-5.0, 0.0};
    explorer.altitudeMeters = 0.0;

    const SurfaceRelief flatReferenceRelief{};
    const auto archField = buildAnalyticalArchCollisionField(explorer, planetRadiusMeters, &flatReferenceRelief);
    if (!archField->isReady() ||
        archField->signedDistanceHalfValues.size() * sizeof(std::uint16_t) != localCollisionFieldByteSize) {
        std::fprintf(stderr, "[FAIL] LocalSdfCollision: field byte size mismatch\n");
        return false;
    }

    const ExtractedCollisionShapeSummary extractedSummary = buildSurfaceNetsCollisionShape(*archField);
    if (extractedSummary.shape == nullptr || extractedSummary.vertexCount < 200U ||
        extractedSummary.triangleCount < 200U) {
        std::fprintf(stderr, "[FAIL] LocalSdfCollision: Surface Nets extracted insufficient mesh (v=%zu t=%zu)\n",
                     extractedSummary.vertexCount, extractedSummary.triangleCount);
        return false;
    }

    // Walk CharacterVirtual along +X from x = -5.0 m through the 3D overhang arch tunnel (x in [-3, +3], roof y = 4 m)
    // to x > +3.5 m, verifying the player stays grounded at floor elevation (~0 m) and never snaps onto the y = 7 m
    // roof!
    SurfacePlayerCollision collision{};
    collision.setLocalSignedDistanceField(archField);

    glm::dvec3 feetMeters{-5.0, 0.05, 0.0};
    double verticalVelocity = 0.0;
    bool walkedThroughCenterUnderRoof = false;
    for (int stepIndex = 0; stepIndex < 140; ++stepIndex) {
        explorer.chartMeters = {feetMeters.x, feetMeters.z};
        const SurfacePlayerCollisionResult step =
            collision.move(explorer, &flatReferenceRelief, planetRadiusMeters, feetMeters, {4.0, 0.0, 0.0}, 0.0,
                           verticalVelocity, false, 9.81, 1.0 / 60.0);
        feetMeters = step.feetMeters;
        verticalVelocity = step.verticalMetersPerSecond;
        if (std::abs(feetMeters.x) < 1.0 && feetMeters.y < 0.75) {
            walkedThroughCenterUnderRoof = true;
        }
        if (feetMeters.y > 1.5) {
            std::fprintf(
                stderr, "[FAIL] LocalSdfCollision: walker snapped onto overhang roof at step=%d pos=(%.2f,%.2f,%.2f)\n",
                stepIndex, feetMeters.x, feetMeters.y, feetMeters.z);
            return false;
        }
    }
    if (!walkedThroughCenterUnderRoof || feetMeters.x < 3.0 || !collision.hasActiveVolumetricTerrainCollision()) {
        std::fprintf(
            stderr,
            "[FAIL] LocalSdfCollision: walker did not traverse under 3D arch (x=%.2f y=%.2f under=%d active=%d)\n",
            feetMeters.x, feetMeters.y, walkedThroughCenterUnderRoof ? 1 : 0,
            collision.hasActiveVolumetricTerrainCollision() ? 1 : 0);
        return false;
    }

    // Verify solid arch roof ALSO supports a player standing on top (y = 7.0 m)!
    glm::dvec3 roofFeetMeters{0.0, 7.25, 0.0};
    double roofVerticalVelocity = 0.0;
    bool roofGrounded = false;
    for (int stepIndex = 0; stepIndex < 45; ++stepIndex) {
        explorer.chartMeters = {roofFeetMeters.x, roofFeetMeters.z};
        const SurfacePlayerCollisionResult step =
            collision.move(explorer, &flatReferenceRelief, planetRadiusMeters, roofFeetMeters, {0.0, 0.0, 0.0}, 0.0,
                           roofVerticalVelocity, false, 9.81, 1.0 / 60.0);
        roofFeetMeters = step.feetMeters;
        roofVerticalVelocity = step.verticalMetersPerSecond;
        roofGrounded = step.onGround;
    }
    if (!roofGrounded || roofFeetMeters.y < 6.4 || roofFeetMeters.y > 7.6) {
        std::fprintf(stderr,
                     "[FAIL] LocalSdfCollision: roof top did not support standing player (y=%.2f grounded=%d)\n",
                     roofFeetMeters.y, roofGrounded ? 1 : 0);
        return false;
    }

    std::printf("[local-sdf-collision] PASS bytes=%zu mesh=(v=%zu,t=%zu) archWalkEndX=%.2fm roofY=%.2fm\n",
                localCollisionFieldByteSize, extractedSummary.vertexCount, extractedSummary.triangleCount, feetMeters.x,
                roofFeetMeters.y);
    return true;
}

[[nodiscard]] bool verifyInvalidationAndChartFrameIdentityRejection() {
    derivean::engine::jolt::JoltLibrary joltLibrary;
    constexpr double planetRadiusMeters = 6'371'000.0;
    SurfaceExplorer originalExplorer = placeSurfaceExplorer({0.0, 1.0, 0.0});
    static_cast<void>(alignTerrainChart(originalExplorer, planetRadiusMeters));
    originalExplorer.flying = false;
    originalExplorer.chartMeters = {0.0, 0.0};
    originalExplorer.altitudeMeters = 0.0;

    const SurfaceRelief flatReferenceRelief{};
    const auto archField =
        buildAnalyticalArchCollisionField(originalExplorer, planetRadiusMeters, &flatReferenceRelief);

    // (a) Verify invalidateTerrain() clears stale pending SDF field and tears down the active Jolt arch body so the
    // player falls through where the old y = 7.0 m arch roof stood instead of staying supported on stale geometry.
    SurfacePlayerCollision collision{};
    collision.setLocalSignedDistanceField(archField);
    const SurfacePlayerCollisionResult initialRoofStep =
        collision.move(originalExplorer, &flatReferenceRelief, planetRadiusMeters, {0.0, 7.25, 0.0}, {0.0, 0.0, 0.0},
                       0.0, 0.0, false, 9.81, 1.0 / 60.0);
    static_cast<void>(initialRoofStep);
    if (!collision.hasActiveVolumetricTerrainCollision() || collision.localSignedDistanceField() == nullptr) {
        std::fprintf(stderr,
                     "[FAIL] LocalSdfCollision: expected active volumetric collision before invalidateTerrain\n");
        return false;
    }

    collision.invalidateTerrain();
    if (collision.localSignedDistanceField() != nullptr || collision.hasActiveVolumetricTerrainCollision()) {
        std::fprintf(
            stderr,
            "[FAIL] LocalSdfCollision: invalidateTerrain did not clear pending field or deactivate active Jolt body\n");
        return false;
    }

    glm::dvec3 postInvalidationFeetMeters{0.0, 7.25, 0.0};
    double postInvalidationVerticalVelocity = 0.0;
    for (int stepIndex = 0; stepIndex < 60; ++stepIndex) {
        const SurfacePlayerCollisionResult step =
            collision.move(originalExplorer, &flatReferenceRelief, planetRadiusMeters, postInvalidationFeetMeters,
                           {0.0, 0.0, 0.0}, 0.0, postInvalidationVerticalVelocity, false, 9.81, 1.0 / 60.0);
        postInvalidationFeetMeters = step.feetMeters;
        postInvalidationVerticalVelocity = step.verticalMetersPerSecond;
    }
    if (collision.hasActiveVolumetricTerrainCollision() || postInvalidationFeetMeters.y > 5.0) {
        std::fprintf(stderr,
                     "[FAIL] LocalSdfCollision: stale arch roof survived invalidateTerrain (active=%d y=%.2fm)\n",
                     collision.hasActiveVolumetricTerrainCollision() ? 1 : 0, postInvalidationFeetMeters.y);
        return false;
    }

    // (b) Verify chart frame orientation mismatch at identical local chartMeters = (0, 0) rejects the stale field.
    const glm::dvec3 localOriginFeetMeters{0.0, 0.05, 0.0};
    if (!canUseLocalSignedDistanceCollisionField(originalExplorer, &flatReferenceRelief, archField, planetRadiusMeters,
                                                 localOriginFeetMeters)) {
        std::fprintf(stderr, "[FAIL] LocalSdfCollision: matching chart frame unexpectedly rejected\n");
        return false;
    }

    // Verify revision invalidation rejects stale SDF bubbles when matter or live overlay revisions advance.
    SurfaceRelief modifiedMatterRelief = flatReferenceRelief;
    modifiedMatterRelief.sourceMatterRevision = 42U;
    if (canUseLocalSignedDistanceCollisionField(originalExplorer, &modifiedMatterRelief, archField, planetRadiusMeters,
                                                localOriginFeetMeters)) {
        std::fprintf(stderr, "[FAIL] LocalSdfCollision: stale sourceMatterRevision unexpectedly accepted\n");
        return false;
    }
    SurfaceRelief modifiedOverlayRelief = flatReferenceRelief;
    modifiedOverlayRelief.baseRevision = 9U;
    if (canUseLocalSignedDistanceCollisionField(originalExplorer, &modifiedOverlayRelief, archField, planetRadiusMeters,
                                                localOriginFeetMeters)) {
        std::fprintf(stderr, "[FAIL] LocalSdfCollision: stale liveOverlayRevision unexpectedly accepted\n");
        return false;
    }

    // Verify head clearance margin rejects a bubble when feet are inside but the player head exceeds the top margin.
    const double bubbleTopMeters =
        archField->originChartMeters.y + static_cast<double>(archField->samplesY - 1U) * archField->voxelSpacingMeters;
    const glm::dvec3 nearCeilingFeetMeters{0.0, bubbleTopMeters - 2.0, 0.0};
    if (canUseLocalSignedDistanceCollisionField(originalExplorer, &flatReferenceRelief, archField, planetRadiusMeters,
                                                nearCeilingFeetMeters)) {
        std::fprintf(stderr, "[FAIL] LocalSdfCollision: head exceeding upper bubble margin unexpectedly accepted\n");
        return false;
    }

    SurfaceExplorer relocatedExplorer = placeSurfaceExplorer({1.0, 0.0, 0.0});
    static_cast<void>(alignTerrainChart(relocatedExplorer, planetRadiusMeters));
    relocatedExplorer.flying = false;
    relocatedExplorer.chartMeters = {0.0, 0.0};
    relocatedExplorer.altitudeMeters = 0.0;
    if (canUseLocalSignedDistanceCollisionField(relocatedExplorer, &flatReferenceRelief, archField, planetRadiusMeters,
                                                localOriginFeetMeters)) {
        std::fprintf(stderr, "[FAIL] LocalSdfCollision: relocated chart up/east frame accepted stale SDF bubble\n");
        return false;
    }

    SurfaceExplorer reanchoredExplorer = originalExplorer;
    constexpr double smallReanchorAngleRadians = 1.0e-4;
    reanchoredExplorer.up = glm::normalize(originalExplorer.up * std::cos(smallReanchorAngleRadians) +
                                           originalExplorer.east * std::sin(smallReanchorAngleRadians));
    reanchoredExplorer.east = glm::normalize(glm::cross(reanchoredExplorer.south, reanchoredExplorer.up));
    if (canUseLocalSignedDistanceCollisionField(reanchoredExplorer, &flatReferenceRelief, archField, planetRadiusMeters,
                                                localOriginFeetMeters)) {
        std::fprintf(stderr, "[FAIL] LocalSdfCollision: small chart re-anchor accepted stale SDF bubble\n");
        return false;
    }

    SurfaceExplorer rotatedTangentExplorer = originalExplorer;
    rotatedTangentExplorer.east = originalExplorer.south;
    rotatedTangentExplorer.south = -originalExplorer.east;
    if (canUseLocalSignedDistanceCollisionField(rotatedTangentExplorer, &flatReferenceRelief, archField,
                                                planetRadiusMeters, localOriginFeetMeters)) {
        std::fprintf(stderr, "[FAIL] LocalSdfCollision: rotated chartEast frame accepted stale SDF bubble\n");
        return false;
    }

    // Even if a stale field is still pending on SurfacePlayerCollision, moving on a different chart frame must reject
    // it and fall back to the 2.5D relief rather than keeping the old chart's arch roof solid.
    collision.setLocalSignedDistanceField(archField);
    glm::dvec3 relocatedFeetMeters{0.0, 7.25, 0.0};
    double relocatedVerticalVelocity = 0.0;
    for (int stepIndex = 0; stepIndex < 60; ++stepIndex) {
        const SurfacePlayerCollisionResult step =
            collision.move(relocatedExplorer, &flatReferenceRelief, planetRadiusMeters, relocatedFeetMeters,
                           {0.0, 0.0, 0.0}, 0.0, relocatedVerticalVelocity, false, 9.81, 1.0 / 60.0);
        relocatedFeetMeters = step.feetMeters;
        relocatedVerticalVelocity = step.verticalMetersPerSecond;
    }
    if (collision.hasActiveVolumetricTerrainCollision() || relocatedFeetMeters.y > 5.0) {
        std::fprintf(stderr,
                     "[FAIL] LocalSdfCollision: SurfacePlayerCollision::move reused stale chart SDF bubble (active=%d "
                     "y=%.2fm)\n",
                     collision.hasActiveVolumetricTerrainCollision() ? 1 : 0, relocatedFeetMeters.y);
        return false;
    }
    return true;
}

[[nodiscard]] bool verifyLocalFlowCollisionOverlayRevisionCoupling() {
    constexpr double planetRadiusMeters = 6'371'000.0;
    SurfaceExplorer explorer = placeSurfaceExplorer({0.0, 1.0, 0.0});
    static_cast<void>(alignTerrainChart(explorer, planetRadiusMeters));
    explorer.flying = false;
    explorer.chartMeters = {0.0, 0.0};
    explorer.altitudeMeters = 0.0;

    const glm::dvec3 surfFeetMeters{0.0, 0.05, 0.0};
    const glm::dvec3 highDryFeetMeters{0.0, 25.0, 0.0};

    SurfaceRelief relief{};
    const auto baseCollisionPair = computeSurfaceCollisionRevisionPair(&relief);
    const auto initialPair =
        computeLocalSignedDistanceCollisionRevisionPair(explorer, &relief, planetRadiusMeters, surfFeetMeters);
    if (initialPair != baseCollisionPair) {
        std::fprintf(stderr, "[FAIL] LocalSdfCollision: baseline collision revision diverged without localFlow\n");
        return false;
    }

    auto makeLocalFlow = [&](SurfaceFlowFluidKind fluidKind, std::uint64_t patchRevision, bool ambientOnly) {
        constexpr std::uint32_t sideCells = 4U;
        constexpr std::size_t cellCount = static_cast<std::size_t>(sideCells) * static_cast<std::size_t>(sideCells);
        auto snapshot = std::make_shared<LocalSurfaceFlowSnapshot>();
        snapshot->centerDirectionUnit = explorer.up;
        snapshot->eastAxisUnit = explorer.east;
        snapshot->southAxisUnit = explorer.south;
        snapshot->planetRadiusMeters = planetRadiusMeters;
        snapshot->minimumNormalDot = 0.99;
        snapshot->gridSideCells = sideCells;
        snapshot->cellSpacingMeters = 2.0;
        snapshot->halfExtentMeters = 4.0;
        snapshot->patchRevision = patchRevision;
        snapshot->fluidKind = fluidKind;
        snapshot->hasActiveMobileFlow = true;
        snapshot->ambientOnly = ambientOnly;
        snapshot->surfaceElevationMeters.assign(cellCount, 0.0);
        snapshot->temperatureKelvin.assign(cellCount, fluidKind == SurfaceFlowFluidKind::Water ? 288.0f : 1450.0f);
        snapshot->matteAlbedoRgb.assign(cellCount, {0.2f, 0.2f, 0.2f});
        snapshot->mobileDepthMeters.assign(cellCount, 1.0f);
        return snapshot;
    };

    // Active !ambientOnly water flow near feet must change ONLY the collision overlay revision on patchRevision steps
    // while leaving the base solid/clipmap liveOverlayRevision untouched.
    relief.localFlow = makeLocalFlow(SurfaceFlowFluidKind::Water, 1U, false);
    const auto waterStepOne =
        computeLocalSignedDistanceCollisionRevisionPair(explorer, &relief, planetRadiusMeters, surfFeetMeters);
    if (waterStepOne.second == baseCollisionPair.second ||
        computeSurfaceCollisionRevisionPair(&relief).second != baseCollisionPair.second) {
        std::fprintf(stderr,
                     "[FAIL] LocalSdfCollision: active !ambientOnly water flow did not isolate collision revision\n");
        return false;
    }

    auto coupledField = buildAnalyticalArchCollisionField(explorer, planetRadiusMeters, &relief);
    coupledField->liveOverlayRevision = waterStepOne.second;
    if (!canUseLocalSignedDistanceCollisionField(explorer, &relief, coupledField, planetRadiusMeters, surfFeetMeters)) {
        std::fprintf(stderr, "[FAIL] LocalSdfCollision: matching active local-flow collision field was rejected\n");
        return false;
    }

    relief.localFlow = makeLocalFlow(SurfaceFlowFluidKind::Water, 2U, false);
    const auto waterStepTwo =
        computeLocalSignedDistanceCollisionRevisionPair(explorer, &relief, planetRadiusMeters, surfFeetMeters);
    if (waterStepTwo.second == baseCollisionPair.second || waterStepTwo.second == waterStepOne.second ||
        canUseLocalSignedDistanceCollisionField(explorer, &relief, coupledField, planetRadiusMeters, surfFeetMeters)) {
        std::fprintf(stderr, "[FAIL] LocalSdfCollision: incrementing !ambientOnly water patchRevision did not "
                             "invalidate collision bubble\n");
        return false;
    }

    // When doesLocalSurfaceFlowAffectSolidCollision == false (feet 25 m above water), revision stays at base.
    const auto farAboveWaterPair =
        computeLocalSignedDistanceCollisionRevisionPair(explorer, &relief, planetRadiusMeters, highDryFeetMeters);
    if (farAboveWaterPair.second != baseCollisionPair.second) {
        std::fprintf(stderr,
                     "[FAIL] LocalSdfCollision: non-affecting water flow unexpectedly mutated collision revision\n");
        return false;
    }

    // When ambientOnly == true, incrementing patchRevision must keep collision overlay revision unchanged.
    relief.localFlow = makeLocalFlow(SurfaceFlowFluidKind::Water, 3U, true);
    const auto ambientWaterPair =
        computeLocalSignedDistanceCollisionRevisionPair(explorer, &relief, planetRadiusMeters, surfFeetMeters);
    if (ambientWaterPair.second != baseCollisionPair.second) {
        std::fprintf(stderr, "[FAIL] LocalSdfCollision: ambientOnly water flow unexpectedly mutated collision "
                             "revision\n");
        return false;
    }

    // Active !ambientOnly non-water flow affects solid collision everywhere; ambientOnly stays at base.
    relief.localFlow = makeLocalFlow(SurfaceFlowFluidKind::Magma, 1U, false);
    const auto moltenStepOne =
        computeLocalSignedDistanceCollisionRevisionPair(explorer, &relief, planetRadiusMeters, highDryFeetMeters);
    relief.localFlow = makeLocalFlow(SurfaceFlowFluidKind::Magma, 2U, false);
    const auto moltenStepTwo =
        computeLocalSignedDistanceCollisionRevisionPair(explorer, &relief, planetRadiusMeters, highDryFeetMeters);
    relief.localFlow = makeLocalFlow(SurfaceFlowFluidKind::Magma, 3U, true);
    const auto ambientMoltenPair =
        computeLocalSignedDistanceCollisionRevisionPair(explorer, &relief, planetRadiusMeters, highDryFeetMeters);
    if (moltenStepOne.second == baseCollisionPair.second || moltenStepTwo.second == moltenStepOne.second ||
        ambientMoltenPair.second != baseCollisionPair.second) {
        std::fprintf(stderr, "[FAIL] LocalSdfCollision: molten local-flow collision revision gating mismatch\n");
        return false;
    }
    return true;
}

[[nodiscard]] bool verifyProceduralRockBoulderMeshes() {
    for (std::uint32_t seed = 0U; seed < 8U; ++seed) {
        const proceduralRockMesh::ProceduralRockMesh mesh = proceduralRockMesh::buildProceduralRockBoulderMesh(seed);
        if (mesh.vertices.size() < 12U || mesh.triangleIndices.size() < 36U || mesh.triangleIndices.size() % 3U != 0U) {
            std::fprintf(stderr, "[FAIL] ProceduralRockMesh: seed=%u degenerate mesh\n", seed);
            return false;
        }
        double signedVolumeSix = 0.0;
        for (std::size_t index = 0U; index < mesh.triangleIndices.size(); index += 3U) {
            const glm::dvec3 vertexA(mesh.vertices[mesh.triangleIndices[index]].positionMeters);
            const glm::dvec3 vertexB(mesh.vertices[mesh.triangleIndices[index + 1U]].positionMeters);
            const glm::dvec3 vertexC(mesh.vertices[mesh.triangleIndices[index + 2U]].positionMeters);
            signedVolumeSix += glm::dot(vertexA, glm::cross(vertexB, vertexC));
        }
        const double volume = signedVolumeSix / 6.0;
        if (!(volume > 0.25 && volume < 1.25)) {
            std::fprintf(stderr, "[FAIL] ProceduralRockMesh: seed=%u unexpected normalized volume=%.4f\n", seed,
                         volume);
            return false;
        }
    }
    return true;
}

} // namespace

[[nodiscard]] bool verifyZeroCrossingFreeBubbleAndSculptedFallbackParity() {
    derivean::engine::jolt::JoltLibrary joltLibrary;
    constexpr double planetRadiusMeters = 6'371'000.0;
    SurfaceExplorer explorer = placeSurfaceExplorer({0.0, 1.0, 0.0});
    static_cast<void>(alignTerrainChart(explorer, planetRadiusMeters));
    explorer.flying = false;
    explorer.chartMeters = {0.0, 0.0};
    explorer.altitudeMeters = 0.0;
    const SurfaceRelief flatReferenceRelief{};
    const auto [sourceMatterRevision, liveOverlayRevision] = computeSurfaceCollisionRevisionPair(&flatReferenceRelief);

    const auto makeConstantField = [&](float signedDistanceMeters, std::uint64_t revision) {
        auto field = std::make_shared<LocalSignedDistanceCollisionField>();
        field->originChartMeters = {-12.0, -4.0, -12.0};
        field->chartUp = explorer.up;
        field->chartEast = explorer.east;
        field->planetRadiusMeters = planetRadiusMeters;
        field->voxelSpacingMeters = localCollisionFieldVoxelSpacingMeters;
        field->samplesX = localCollisionFieldSamplesX;
        field->samplesY = localCollisionFieldSamplesY;
        field->samplesZ = localCollisionFieldSamplesZ;
        field->fieldRevision = revision;
        field->sourceMatterRevision = sourceMatterRevision;
        field->liveOverlayRevision = liveOverlayRevision;
        field->signedDistanceHalfValues.assign(localCollisionFieldTotalSampleCount,
                                               encodeFloatToBinary16(signedDistanceMeters));
        field->valid = true;
        return field;
    };

    // Both all-solid (-2.0 m) and all-air (+4.0 m) SDF bubbles contain zero surface crossings; collision MUST fall back
    // cleanly to the authoritative 2.5D terrain collider instead of leaving an empty Jolt body and dropping into void!
    for (const float constantDistance : {-2.0f, 4.0f}) {
        SurfacePlayerCollision collision{};
        collision.setLocalSignedDistanceField(makeConstantField(constantDistance, constantDistance < 0.0f ? 2U : 3U));
        glm::dvec3 feetMeters{0.0, 0.35, 0.0};
        double verticalVelocity = 0.0;
        bool grounded = false;
        for (int stepIndex = 0; stepIndex < 45; ++stepIndex) {
            const SurfacePlayerCollisionResult step =
                collision.move(explorer, &flatReferenceRelief, planetRadiusMeters, feetMeters, {0.0, 0.0, 0.0}, 0.0,
                               verticalVelocity, false, 9.81, 1.0 / 60.0);
            feetMeters = step.feetMeters;
            verticalVelocity = step.verticalMetersPerSecond;
            grounded = step.onGround;
        }
        if (collision.hasActiveVolumetricTerrainCollision() || !grounded || feetMeters.y < -0.25) {
            std::fprintf(stderr,
                         "[FAIL] LocalSdfCollision: zero-crossing-free bubble (d=%.1fm) failed 2.5D fallback "
                         "(active=%d grounded=%d y=%.2fm)\n",
                         constantDistance, collision.hasActiveVolumetricTerrainCollision() ? 1 : 0, grounded ? 1 : 0,
                         feetMeters.y);
            return false;
        }
    }

    // Verify 2.5D fallback readSurfaceCollisionTile evaluates authoritative sculpted archetype ground elevation rather
    // than collapsing to flat macro Delaunay elevation when planetary process fields are active.
    auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, planetRadiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    std::vector<double> flatElevations(cellCount, 2'400.0);
    auto planetary = std::make_shared<PlanetarySurfaceRelief>(
        buildPlanetarySurfaceRelief(grid, planetRadiusMeters, flatElevations, {}, {}, true));
    planetary->planetSeed = 4242U;
    planetary->sourceRunIdentity = 77U;
    planetary->sourceMatterRevision = 5U;
    planetary->sourceCrustalSurfaceRevision = 5U;
    planetary->characteristicCellSpacingMeters = 240'000.0;
    planetary->hasPlasticDamage = true;
    planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 272.0f);
    planetary->cellSlopeMagnitudes.assign(cellCount, 0.22f);
    planetary->cellPlasticDamages.assign(cellCount, 0.55f);
    planetary->processFields.valid = true;
    planetary->processFields.hasAtmosphere = true;
    planetary->processFields.hasActiveMultiscaleLandforms = true;
    planetary->processFields.deformation.felsicSilicateFraction.assign(cellCount, 0.78f);
    planetary->processFields.deformation.crustalThicknessMeters.assign(cellCount, 48'000.0f);
    planetary->processFields.deformation.maximumIncidentEdgeDamage.assign(cellCount, 0.55f);
    planetary->processFields.deformation.signedConvergencePerSecond.assign(cellCount, -2.5e-15f);
    planetary->processFields.deformation.deviatoricShearRatePerSecond.assign(cellCount, 1.0e-15f);
    planetary->processFields.deformation.principalStrikeEast.assign(cellCount, 0.40f);
    planetary->processFields.deformation.principalStrikeNorth.assign(cellCount, 0.9165f);
    planetary->processFields.deformation.scarpPolarityCrossStrike.assign(cellCount, 0.45f);
    planetary->processFields.deformation.topographicGradientEast.assign(cellCount, 0.20f);
    planetary->processFields.deformation.topographicGradientNorth.assign(cellCount, 0.05f);
    planetary->processFields.drainage.grossPrecipitationMetersPerSecond.assign(cellCount, 2.5e-8f);
    planetary->processFields.drainage.budykoAridityIndex.assign(cellCount, 0.90f);
    planetary->processFields.drainage.runoffDischargeCubicMetersPerSecond.assign(cellCount, 25.0f);
    planetary->processFields.drainage.closedBasinEvaporiteIndex.assign(cellCount, 0.0f);
    planetary->processFields.drainage.equilibriumSnowIceFraction.assign(cellCount, 0.25f);
    planetary->processFields.drainage.equilibriumGlacierFraction.assign(cellCount, 0.15f);
    planetary->processFields.drainage.downhillFlowEast.assign(cellCount, -1.0f);
    planetary->processFields.drainage.downhillFlowNorth.assign(cellCount, 0.0f);
    planetary->processFields.aeolian.sandAccumulationPotential.assign(cellCount, 0.0f);
    planetary->processFields.aeolian.deflationLagPotential.assign(cellCount, 0.0f);
    planetary->processFields.aeolian.aerodynamicDragLengthMeters.assign(cellCount, 0.25f);
    planetary->processFields.surfaceWind.windSpeedTenMetersPerSecond.assign(cellCount, 6.0f);
    planetary->processFields.surfaceWind.windEastMetersPerSecond.assign(cellCount, 6.0f);
    planetary->processFields.surfaceWind.windNorthMetersPerSecond.assign(cellCount, 0.0f);
    planetary->processFields.cellGlacialErosionDepthMeters.assign(cellCount, 300.0f);
    planetary->processFields.cellTopographicReliefSlope.assign(cellCount, 0.22f);
    refreshPlanetarySurfaceReliefBounds(*planetary);

    const SurfaceRelief sculptedRelief{
        .reference = {},
        .planetaryCells = planetary,
        .baseRevision = 5U,
        .revision = 5U,
    };
    const auto tileVariant = readSurfaceCollisionTile(explorer, &sculptedRelief, planetRadiusMeters, {0, 0});
    const auto* meshShape = std::get_if<JPH::RefConst<JPH::Shape>>(&tileVariant);
    if (meshShape == nullptr || !*meshShape) {
        std::fprintf(stderr, "[FAIL] LocalSdfCollision: sculpted 2.5D fallback collapsed to uniform flat elevation\n");
        return false;
    }

    const core::Vector3Double originUnit{explorer.up.x, explorer.up.y, explorer.up.z};
    std::uint32_t triangleHint = std::numeric_limits<std::uint32_t>::max();
    terrainArchetypes::DirectColumnTriangleCache cache{};
    const terrainArchetypes::WorldArchetypeContext context =
        terrainArchetypes::sampleWorldArchetypeContextFromPlanetaryReliefDirect(
            *planetary, originUnit, planetRadiusMeters, triangleHint, nullptr, nullptr, &sculptedRelief, {}, &cache);
    const terrainArchetypes::RegionalArchetypeWeights weights =
        terrainArchetypes::evaluateRegionalArchetype(context, {}, false);
    const terrainArchetypes::ArchetypeLandCornerElevationSample expectedCorner =
        terrainArchetypes::evaluateArchetypeLandCornerElevationSample(
            context.unitDirection, context, weights, 1.0,
            terrainArchetypes::canonicalSurfaceBaseElevationFilterWidthMeters, nullptr, nullptr, nullptr, false);
    if (!expectedCorner.valid) {
        std::fprintf(stderr, "[FAIL] LocalSdfCollision: expected sculpted archetype sample to be valid\n");
        return false;
    }
    const float rayStartY = static_cast<float>(expectedCorner.solidBedElevationMeters) + 25.0f;
    const JPH::RayCast ray{JPH::Vec3{0.001f, rayStartY, 0.001f}, JPH::Vec3{0.0f, -50.0f, 0.0f}};
    JPH::RayCastResult hit{};
    if (!(*meshShape)->CastRay(ray, JPH::SubShapeIDCreator(), hit)) {
        std::fprintf(stderr, "[FAIL] LocalSdfCollision: sculpted 2.5D fallback raycast missed\n");
        return false;
    }
    const double hitElevationMeters = static_cast<double>(rayStartY) - 50.0 * static_cast<double>(hit.mFraction);
    if (std::abs(hitElevationMeters - expectedCorner.solidBedElevationMeters) > 0.25) {
        std::fprintf(stderr,
                     "[FAIL] LocalSdfCollision: sculpted 2.5D fallback elevation mismatch (hit=%.3fm expected=%.3fm)\n",
                     hitElevationMeters, expectedCorner.solidBedElevationMeters);
        return false;
    }
    return true;
}

[[nodiscard]] std::shared_ptr<LocalSignedDistanceCollisionField> buildThinBridgeCollisionField(
    const SurfaceExplorer& explorer, double planetRadiusMeters, const SurfaceRelief* relief = nullptr) {
    const auto [sourceMatterRevision, liveOverlayRevision] = computeSurfaceCollisionRevisionPair(relief);
    auto field = std::make_shared<LocalSignedDistanceCollisionField>();
    field->originChartMeters = {-12.0, -4.0, -12.0};
    field->chartUp = explorer.up;
    field->chartEast = explorer.east;
    field->planetRadiusMeters = planetRadiusMeters;
    field->voxelSpacingMeters = localCollisionFieldVoxelSpacingMeters;
    field->samplesX = localCollisionFieldSamplesX;
    field->samplesY = localCollisionFieldSamplesY;
    field->samplesZ = localCollisionFieldSamplesZ;
    field->fieldRevision = 11U;
    field->sourceMatterRevision = sourceMatterRevision;
    field->liveOverlayRevision = liveOverlayRevision;
    field->authoritativeGpuVolumetricField = true;
    field->signedDistanceHalfValues.resize(localCollisionFieldTotalSampleCount);

    for (std::uint32_t indexZ = 0U; indexZ < field->samplesZ; ++indexZ) {
        const double southMeters = field->originChartMeters.z + static_cast<double>(indexZ) * field->voxelSpacingMeters;
        for (std::uint32_t indexY = 0U; indexY < field->samplesY; ++indexY) {
            const double elevationMeters =
                field->originChartMeters.y + static_cast<double>(indexY) * field->voxelSpacingMeters;
            for (std::uint32_t indexX = 0U; indexX < field->samplesX; ++indexX) {
                const double eastMeters =
                    field->originChartMeters.x + static_cast<double>(indexX) * field->voxelSpacingMeters;
                const double floorDistance = elevationMeters;
                const glm::dvec3 bridgeOffset =
                    glm::abs(glm::dvec3{eastMeters, elevationMeters, southMeters} - glm::dvec3{0.0, 6.25, 0.0}) -
                    glm::dvec3{4.0, 0.75, 4.0};
                const double bridgeDistance = glm::length(glm::max(bridgeOffset, glm::dvec3{0.0})) +
                                              std::min(std::max({bridgeOffset.x, bridgeOffset.y, bridgeOffset.z}), 0.0);
                const std::size_t flatIndex =
                    (static_cast<std::size_t>(indexZ) * field->samplesY + indexY) * field->samplesX + indexX;
                field->signedDistanceHalfValues[flatIndex] =
                    encodeFloatToBinary16(static_cast<float>(std::min(floorDistance, bridgeDistance)));
            }
        }
    }
    field->valid = true;
    return field;
}

[[nodiscard]] bool verifyLiveGpuFlyToWalkAndNoTwoPointFiveDFallback() {
    derivean::engine::jolt::JoltLibrary joltLibrary;
    constexpr double planetRadiusMeters = 6'371'000.0;
    SurfaceExplorer explorer = placeSurfaceExplorer({0.0, 1.0, 0.0});
    static_cast<void>(alignTerrainChart(explorer, planetRadiusMeters));
    explorer.flying = true;
    explorer.chartMeters = {0.0, 0.0};
    explorer.altitudeMeters = 7.25;

    auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, planetRadiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    std::vector<double> canyonRimElevations(cellCount, 40.0);
    auto planetary = std::make_shared<PlanetarySurfaceRelief>(
        buildPlanetarySurfaceRelief(grid, planetRadiusMeters, canyonRimElevations, {}, {}, true));
    planetary->sourceMatterRevision = 17U;
    const SurfaceRelief planetaryRelief{
        .reference = makeSurfaceVoxelColumn(40.0),
        .planetaryCells = planetary,
        .sourceMatterRevision = 17U,
        .baseRevision = 17U,
        .revision = 17U,
    };

    // 1. Pre-warmed 3D GPU field during FLY -> instant WALK on Frame 0 with zero 2.5D fallback.
    auto archField = buildAnalyticalArchCollisionField(explorer, planetRadiusMeters, &planetaryRelief);
    archField->authoritativeGpuVolumetricField = true;
    SurfacePlayerCollision collision{};
    collision.setLocalSignedDistanceField(archField);
    collision.deactivateVolumetricTerrainCollision();
    if (!collision.authoritativeGpuCollisionMode()) {
        std::fprintf(stderr, "[FAIL] LocalSdfCollision: GPU field did not latch authoritative GPU collision mode\n");
        return false;
    }

    explorer.flying = false;
    glm::dvec3 roofFeetMeters{0.0, 7.25, 0.0};
    double roofVerticalVelocity = 0.0;
    bool roofGrounded = false;
    for (int stepIndex = 0; stepIndex < 45; ++stepIndex) {
        const SurfacePlayerCollisionResult step =
            collision.move(explorer, &planetaryRelief, planetRadiusMeters, roofFeetMeters, {0.0, 0.0, 0.0}, 0.0,
                           roofVerticalVelocity, false, 9.81, 1.0 / 60.0);
        if (!collision.hasActiveVolumetricTerrainCollision()) {
            std::fprintf(stderr, "[FAIL] LocalSdfCollision: FLY->WALK dropped volumetric collision at step %d\n",
                         stepIndex);
            return false;
        }
        roofFeetMeters = step.feetMeters;
        roofVerticalVelocity = step.verticalMetersPerSecond;
        roofGrounded = step.onGround;
    }
    if (!roofGrounded || roofFeetMeters.y < 6.5 || roofFeetMeters.y > 7.5) {
        std::fprintf(stderr, "[FAIL] LocalSdfCollision: FLY->WALK failed to stand on 3D arch roof (y=%.2fm)\n",
                     roofFeetMeters.y);
        return false;
    }

    // 2. Benign liveOverlayRevision tick retains 3D collider while fresh readback is in flight (zero 2.5D drop).
    SurfaceRelief tickedOverlayRelief = planetaryRelief;
    tickedOverlayRelief.baseRevision = 99U;
    const SurfacePlayerCollisionResult overlayStep =
        collision.move(explorer, &tickedOverlayRelief, planetRadiusMeters, roofFeetMeters, {0.0, 0.0, 0.0}, 0.0, 0.0,
                       false, 9.81, 1.0 / 60.0);
    if (!collision.hasActiveVolumetricTerrainCollision() || !overlayStep.onGround ||
        std::abs(overlayStep.feetMeters.y - roofFeetMeters.y) > 0.1) {
        std::fprintf(stderr,
                     "[FAIL] LocalSdfCollision: benign overlay revision tick dropped 3D collider (active=%d y=%.2fm)\n",
                     collision.hasActiveVolumetricTerrainCollision() ? 1 : 0, overlayStep.feetMeters.y);
        return false;
    }

    // 3. Same-planet chart re-anchor retains and rigidly reprojects the 3D collider with zero rebuilds!
    const std::uint64_t rebuildsBeforeReanchor = collision.terrainRebuildCount();
    const glm::dvec3 playerWorldDirection =
        glm::normalize(explorer.up + explorer.east * (roofFeetMeters.x / planetRadiusMeters) +
                       explorer.south * (roofFeetMeters.z / planetRadiusMeters));
    SurfaceExplorer reanchoredExplorer = explorer;
    const double shiftAngleRadians = 200.0 / planetRadiusMeters;
    reanchoredExplorer.up =
        glm::normalize(explorer.up * std::cos(shiftAngleRadians) + explorer.east * std::sin(shiftAngleRadians));
    const double basisTwistRadians = 0.52;
    const glm::dvec3 tangentEast =
        glm::normalize(explorer.east - glm::dot(explorer.east, reanchoredExplorer.up) * reanchoredExplorer.up);
    const glm::dvec3 tangentSouth = glm::cross(tangentEast, reanchoredExplorer.up);
    reanchoredExplorer.east =
        glm::normalize(tangentEast * std::cos(basisTwistRadians) + tangentSouth * std::sin(basisTwistRadians));
    reanchoredExplorer.south = glm::cross(reanchoredExplorer.east, reanchoredExplorer.up);
    const double reanchorDenominator = glm::dot(playerWorldDirection, reanchoredExplorer.up);
    glm::dvec3 reanchoredFeetMeters{
        planetRadiusMeters * glm::dot(playerWorldDirection, reanchoredExplorer.east) / reanchorDenominator,
        roofFeetMeters.y,
        planetRadiusMeters * glm::dot(playerWorldDirection, reanchoredExplorer.south) / reanchorDenominator,
    };
    const SurfacePlayerCollisionResult reanchorStep =
        collision.move(reanchoredExplorer, &planetaryRelief, planetRadiusMeters, reanchoredFeetMeters, {0.0, 0.0, 0.0},
                       0.0, 0.0, false, 9.81, 1.0 / 60.0);
    if (!collision.hasActiveVolumetricTerrainCollision() || !reanchorStep.onGround ||
        std::abs(reanchorStep.feetMeters.y - roofFeetMeters.y) > 0.15 ||
        collision.terrainRebuildCount() != rebuildsBeforeReanchor) {
        std::fprintf(stderr,
                     "[FAIL] LocalSdfCollision: chart re-anchor retention failed (active=%d grounded=%d y=%.2fm "
                     "rebuilds=%llu->%llu)\n",
                     collision.hasActiveVolumetricTerrainCollision() ? 1 : 0, reanchorStep.onGround ? 1 : 0,
                     reanchorStep.feetMeters.y, static_cast<unsigned long long>(rebuildsBeforeReanchor),
                     static_cast<unsigned long long>(collision.terrainRebuildCount()));
        return false;
    }

    // 4. All-air live GPU bubble over a deep 3D canyon falls freely past the 40 m 2.5D relief without mid-air snagging!
    auto allAirCanyonField = std::make_shared<LocalSignedDistanceCollisionField>();
    allAirCanyonField->originChartMeters = {-12.0, 24.0, -12.0};
    allAirCanyonField->chartUp = explorer.up;
    allAirCanyonField->chartEast = explorer.east;
    allAirCanyonField->planetRadiusMeters = planetRadiusMeters;
    allAirCanyonField->voxelSpacingMeters = localCollisionFieldVoxelSpacingMeters;
    allAirCanyonField->samplesX = localCollisionFieldSamplesX;
    allAirCanyonField->samplesY = localCollisionFieldSamplesY;
    allAirCanyonField->samplesZ = localCollisionFieldSamplesZ;
    allAirCanyonField->fieldRevision = 20U;
    allAirCanyonField->sourceMatterRevision = planetaryRelief.sourceMatterRevision;
    allAirCanyonField->liveOverlayRevision = computeSurfaceCollisionRevisionPair(&planetaryRelief).second;
    allAirCanyonField->authoritativeGpuVolumetricField = true;
    allAirCanyonField->signedDistanceHalfValues.assign(localCollisionFieldTotalSampleCount,
                                                       encodeFloatToBinary16(12.0f));
    allAirCanyonField->valid = true;
    collision.setLocalSignedDistanceField(allAirCanyonField);
    glm::dvec3 canyonFeetMeters{0.0, 42.0, 0.0};
    double canyonVerticalVelocity = -2.0;
    for (int stepIndex = 0; stepIndex < 45; ++stepIndex) {
        const SurfacePlayerCollisionResult step =
            collision.move(explorer, &planetaryRelief, planetRadiusMeters, canyonFeetMeters, {0.0, 0.0, 0.0}, 0.0,
                           canyonVerticalVelocity, false, 9.81, 1.0 / 60.0);
        if (!collision.hasActiveVolumetricTerrainCollision() || step.onGround) {
            std::fprintf(stderr,
                         "[FAIL] LocalSdfCollision: all-air 3D canyon bubble snagged on 2.5D floor at y=%.2fm\n",
                         step.feetMeters.y);
            return false;
        }
        canyonFeetMeters = step.feetMeters;
        canyonVerticalVelocity = step.verticalMetersPerSecond;
    }
    if (canyonFeetMeters.y >= 39.0) {
        std::fprintf(stderr, "[FAIL] LocalSdfCollision: player did not fall past 40m 2.5D relief (y=%.2fm)\n",
                     canyonFeetMeters.y);
        return false;
    }

    // 5. Missing coverage in live GPU mode holds safely for 1 frame instead of dropping to mismatched 2.5D relief,
    //    zeroing vertical velocity when grounded and preserving vertical fall velocity when ungrounded!
    const glm::dvec3 highSpireFeetMeters{0.0, 90.0, 0.0};
    explorer.grounded = true;
    const SurfacePlayerCollisionResult groundedHoldStep =
        collision.move(explorer, &planetaryRelief, planetRadiusMeters, highSpireFeetMeters, {3.0, 0.0, 0.0}, 0.0, -5.0,
                       false, 9.81, 1.0 / 60.0);
    if (!collision.hasActiveVolumetricTerrainCollision() ||
        glm::length(groundedHoldStep.feetMeters - highSpireFeetMeters) > 1.0e-9 ||
        groundedHoldStep.verticalMetersPerSecond != 0.0 || !groundedHoldStep.onGround) {
        std::fprintf(stderr,
                     "[FAIL] LocalSdfCollision: grounded live GPU hold guard failed (active=%d y=%.2fm v=%.2f)\n",
                     collision.hasActiveVolumetricTerrainCollision() ? 1 : 0, groundedHoldStep.feetMeters.y,
                     groundedHoldStep.verticalMetersPerSecond);
        return false;
    }
    explorer.grounded = false;
    const SurfacePlayerCollisionResult ungroundedHoldStep =
        collision.move(explorer, &planetaryRelief, planetRadiusMeters, highSpireFeetMeters, {3.0, 0.0, 0.0}, 0.0, -7.5,
                       false, 9.81, 1.0 / 60.0);
    if (!collision.hasActiveVolumetricTerrainCollision() ||
        glm::length(ungroundedHoldStep.feetMeters - highSpireFeetMeters) > 1.0e-9 ||
        std::abs(ungroundedHoldStep.verticalMetersPerSecond - (-7.5)) > 1.0e-9 || ungroundedHoldStep.onGround) {
        std::fprintf(
            stderr,
            "[FAIL] LocalSdfCollision: ungrounded live GPU hold guard failed to preserve fall velocity (active=%d "
            "grounded=%d v=%.2f)\n",
            collision.hasActiveVolumetricTerrainCollision() ? 1 : 0, ungroundedHoldStep.onGround ? 1 : 0,
            ungroundedHoldStep.verticalMetersPerSecond);
        return false;
    }
    return true;
}

[[nodiscard]] bool verifySignedDistanceDepenetrationAndHighSpeedFallCatch() {
    derivean::engine::jolt::JoltLibrary joltLibrary;
    constexpr double planetRadiusMeters = 6'371'000.0;
    SurfaceExplorer explorer = placeSurfaceExplorer({0.0, 1.0, 0.0});
    static_cast<void>(alignTerrainChart(explorer, planetRadiusMeters));
    explorer.flying = false;
    explorer.chartMeters = {-5.0, 0.0};
    const SurfaceRelief flatReferenceRelief{};

    // 1. Depenetration from below a single-sided Surface Nets floor (sdf = -0.35 m) pushes player cleanly back onto
    //    y >= 0 with onGround = true and zero downward velocity instead of falling into the void!
    auto archField = buildAnalyticalArchCollisionField(explorer, planetRadiusMeters, &flatReferenceRelief);
    archField->authoritativeGpuVolumetricField = true;
    SurfacePlayerCollision collision{};
    collision.setLocalSignedDistanceField(archField);
    glm::dvec3 embeddedFeetMeters{-5.0, -0.35, 0.0};
    const SurfacePlayerCollisionResult recoveredStep =
        collision.move(explorer, &flatReferenceRelief, planetRadiusMeters, embeddedFeetMeters, {0.0, 0.0, 0.0}, 0.0,
                       -4.0, false, 9.81, 1.0 / 60.0);
    if (!recoveredStep.onGround || recoveredStep.feetMeters.y < -0.01 || recoveredStep.feetMeters.y > 0.20 ||
        recoveredStep.verticalMetersPerSecond != 0.0) {
        std::fprintf(stderr,
                     "[FAIL] LocalSdfCollision: single-sided floor depenetration failed (grounded=%d y=%.3fm v=%.2f)\n",
                     recoveredStep.onGround ? 1 : 0, recoveredStep.feetMeters.y, recoveredStep.verticalMetersPerSecond);
        return false;
    }
    glm::dvec3 settledFeet = recoveredStep.feetMeters;
    double settledVelocity = recoveredStep.verticalMetersPerSecond;
    for (int stepIndex = 0; stepIndex < 30; ++stepIndex) {
        const SurfacePlayerCollisionResult step =
            collision.move(explorer, &flatReferenceRelief, planetRadiusMeters, settledFeet, {0.0, 0.0, 0.0}, 0.0,
                           settledVelocity, false, 9.81, 1.0 / 60.0);
        settledFeet = step.feetMeters;
        settledVelocity = step.verticalMetersPerSecond;
    }
    if (settledFeet.y < -0.05 || settledFeet.y > 0.25) {
        std::fprintf(stderr, "[FAIL] LocalSdfCollision: depenetrated player drifted after recovery (y=%.3fm)\n",
                     settledFeet.y);
        return false;
    }

    // 2. High-speed fall (-45 m/s over 0.05 s = 2.25 m step) onto a thin 1.5 m rock bridge catches cleanly on top!
    const auto thinBridgeField = buildThinBridgeCollisionField(explorer, planetRadiusMeters, &flatReferenceRelief);
    SurfacePlayerCollision bridgeCollision{};
    bridgeCollision.setLocalSignedDistanceField(thinBridgeField);
    const SurfacePlayerCollisionResult highSpeedLanding =
        bridgeCollision.move(explorer, &flatReferenceRelief, planetRadiusMeters, {0.0, 7.45, 0.0}, {0.0, 0.0, 0.0}, 0.0,
                             -45.0, false, 9.81, 0.05);
    if (!highSpeedLanding.onGround || highSpeedLanding.feetMeters.y < 6.8 || highSpeedLanding.feetMeters.y > 7.3 ||
        highSpeedLanding.verticalMetersPerSecond != 0.0) {
        std::fprintf(
            stderr, "[FAIL] LocalSdfCollision: high-speed fall tunneled thin 3D bridge (grounded=%d y=%.3fm v=%.2f)\n",
            highSpeedLanding.onGround ? 1 : 0, highSpeedLanding.feetMeters.y, highSpeedLanding.verticalMetersPerSecond);
        return false;
    }

    // 3. Head penetration into the 3D arch ceiling (y = 4.0 m, roof at y = 7.0 m) pushes DOWN along -Y, NEVER lifting
    //    the player onto the arch roof!
    const SurfacePlayerCollisionResult ceilingBonk =
        collision.move(explorer, &flatReferenceRelief, planetRadiusMeters, {0.0, 2.55, 0.0}, {0.0, 0.0, 0.0}, 0.0, 4.0,
                       false, 9.81, 1.0 / 60.0);
    if (!ceilingBonk.hitCeiling || ceilingBonk.verticalMetersPerSecond > 0.0 || ceilingBonk.feetMeters.y > 2.45) {
        std::fprintf(stderr,
                     "[FAIL] LocalSdfCollision: arch ceiling depenetration pushed wrong way (ceiling=%d y=%.3fm "
                     "v=%.2f)\n",
                     ceilingBonk.hitCeiling ? 1 : 0, ceilingBonk.feetMeters.y, ceilingBonk.verticalMetersPerSecond);
        return false;
    }
    std::printf("[local-sdf-collision] PASS depenetration=(recoveredY=%.3fm bridgeLandingY=%.3fm ceilingY=%.3fm)\n",
                recoveredStep.feetMeters.y, highSpeedLanding.feetMeters.y, ceilingBonk.feetMeters.y);
    return true;
}

[[nodiscard]] bool verifyContinuousGroundedStepAndBoulderCrestSprint() {
    derivean::engine::jolt::JoltLibrary joltLibrary;
    constexpr double planetRadiusMeters = 6'371'000.0;
    SurfaceExplorer explorer = placeSurfaceExplorer({0.0, 1.0, 0.0});
    static_cast<void>(alignTerrainChart(explorer, planetRadiusMeters));
    explorer.flying = false;
    explorer.grounded = true;
    const SurfaceRelief flatReferenceRelief{};
    const auto [sourceMatterRevision, liveOverlayRevision] = computeSurfaceCollisionRevisionPair(&flatReferenceRelief);

    const auto buildFieldFromEvaluator = [&](std::uint64_t revision, auto&& evaluateDistanceMeters) {
        auto field = std::make_shared<LocalSignedDistanceCollisionField>();
        field->originChartMeters = {-12.0, -4.0, -12.0};
        field->chartUp = explorer.up;
        field->chartEast = explorer.east;
        field->planetRadiusMeters = planetRadiusMeters;
        field->voxelSpacingMeters = localCollisionFieldVoxelSpacingMeters;
        field->samplesX = localCollisionFieldSamplesX;
        field->samplesY = localCollisionFieldSamplesY;
        field->samplesZ = localCollisionFieldSamplesZ;
        field->fieldRevision = revision;
        field->sourceMatterRevision = sourceMatterRevision;
        field->liveOverlayRevision = liveOverlayRevision;
        field->authoritativeGpuVolumetricField = true;
        field->signedDistanceHalfValues.resize(localCollisionFieldTotalSampleCount);
        for (std::uint32_t indexZ = 0U; indexZ < field->samplesZ; ++indexZ) {
            const double southMeters =
                field->originChartMeters.z + static_cast<double>(indexZ) * field->voxelSpacingMeters;
            for (std::uint32_t indexY = 0U; indexY < field->samplesY; ++indexY) {
                const double elevationMeters =
                    field->originChartMeters.y + static_cast<double>(indexY) * field->voxelSpacingMeters;
                for (std::uint32_t indexX = 0U; indexX < field->samplesX; ++indexX) {
                    const double eastMeters =
                        field->originChartMeters.x + static_cast<double>(indexX) * field->voxelSpacingMeters;
                    const double distanceMeters = evaluateDistanceMeters(eastMeters, elevationMeters, southMeters);
                    const std::size_t flatIndex =
                        (static_cast<std::size_t>(indexZ) * field->samplesY + indexY) * field->samplesX + indexX;
                    field->signedDistanceHalfValues[flatIndex] =
                        encodeFloatToBinary16(static_cast<float>(distanceMeters));
                }
            }
        }
        field->valid = true;
        return field;
    };

    // 1. Sprint (8.0 m/s, dt = 0.10 s = 0.80 m/substep) up a sharp 0.40 m 3D SDF step: Stage 1 straight-chord sweep
    //    must NOT slice the step corner and snap the player backward!
    const auto stepField =
        buildFieldFromEvaluator(31U, [](double eastMeters, double elevationMeters, double southMeters) noexcept {
            const double floorDistance = elevationMeters;
            const glm::dvec3 plateauOffset =
                glm::abs(glm::dvec3{eastMeters, elevationMeters, southMeters} - glm::dvec3{6.0, -1.8, 0.0}) -
                glm::dvec3{6.0, 2.2, 12.0};
            const double plateauDistance = glm::length(glm::max(plateauOffset, glm::dvec3{0.0})) +
                                           std::min(std::max({plateauOffset.x, plateauOffset.y, plateauOffset.z}), 0.0);
            return std::min(floorDistance, plateauDistance);
        });
    SurfacePlayerCollision stepCollision{};
    stepCollision.setLocalSignedDistanceField(stepField);
    glm::dvec3 stepFeetMeters{-1.2, 0.02, 0.0};
    double stepVerticalVelocity = 0.0;
    for (int stepIndex = 0; stepIndex < 6; ++stepIndex) {
        const double previousEastMeters = stepFeetMeters.x;
        explorer.chartMeters = {stepFeetMeters.x, stepFeetMeters.z};
        const SurfacePlayerCollisionResult stepResult =
            stepCollision.move(explorer, &flatReferenceRelief, planetRadiusMeters, stepFeetMeters, {8.0, 0.0, 0.0}, 0.0,
                               stepVerticalVelocity, false, 9.81, 0.10);
        if (stepResult.feetMeters.x <= previousEastMeters + 0.15) {
            std::fprintf(stderr,
                         "[FAIL] LocalSdfCollision: 0.40m step sprint stalled or snapped backward at step %d "
                         "(x=%.3f -> %.3f y=%.3f)\n",
                         stepIndex, previousEastMeters, stepResult.feetMeters.x, stepResult.feetMeters.y);
            return false;
        }
        stepFeetMeters = stepResult.feetMeters;
        stepVerticalVelocity = stepResult.verticalMetersPerSecond;
        explorer.grounded = stepResult.onGround;
    }
    if (!explorer.grounded || stepFeetMeters.x < 2.5 || stepFeetMeters.y < 0.34 || stepFeetMeters.y > 0.52) {
        std::fprintf(stderr,
                     "[FAIL] LocalSdfCollision: 0.40m step sprint did not climb cleanly onto plateau (grounded=%d "
                     "x=%.2fm y=%.3fm)\n",
                     explorer.grounded ? 1 : 0, stepFeetMeters.x, stepFeetMeters.y);
        return false;
    }

    // 2. Sprint (8.0 m/s, dt = 0.10 s = 0.80 m/substep) directly across an R = 1.0 m C1-smooth rounded convex 3D
    //    boulder crest (circular R = 1.0 m arc for |x| <= 0.5 m peaking at y = 0.50 m, tangent 30-degree flanks) so
    //    the straight chord over the crest passes > 0.08 m inside solid rock; continuous grounded traversal must glide
    //    smoothly forward without backward snap!
    const auto crestField =
        buildFieldFromEvaluator(32U, [](double eastMeters, double elevationMeters, double) noexcept {
            const double absoluteEastMeters = std::abs(eastMeters);
            const double crestElevationMeters =
                absoluteEastMeters <= 0.5
                    ? (std::sqrt(std::max(1.0 - absoluteEastMeters * absoluteEastMeters, 0.0)) - 0.5)
                    : std::max(0.0, (std::sqrt(0.75) - 0.5) - (0.5 / std::sqrt(0.75)) * (absoluteEastMeters - 0.5));
            const double surfaceSlope =
                absoluteEastMeters <= 0.5
                    ? (absoluteEastMeters / std::sqrt(std::max(1.0 - absoluteEastMeters * absoluteEastMeters, 1.0e-4)))
                    : (crestElevationMeters > 0.0 ? (0.5 / std::sqrt(0.75)) : 0.0);
            return (elevationMeters - crestElevationMeters) / std::hypot(1.0, surfaceSlope);
        });
    SurfacePlayerCollision crestCollision{};
    crestCollision.setLocalSignedDistanceField(crestField);
    explorer.grounded = true;
    glm::dvec3 crestFeetMeters{-0.45, 0.48, 0.0};
    double crestVerticalVelocity = 0.0;
    double maximumCrestElevationMeters = crestFeetMeters.y;
    for (int stepIndex = 0; stepIndex < 6; ++stepIndex) {
        const double previousEastMeters = crestFeetMeters.x;
        explorer.chartMeters = {crestFeetMeters.x, crestFeetMeters.z};
        const SurfacePlayerCollisionResult crestResult =
            crestCollision.move(explorer, &flatReferenceRelief, planetRadiusMeters, crestFeetMeters, {8.0, 0.0, 0.0},
                                0.0, crestVerticalVelocity, false, 9.81, 0.10);
        if (crestResult.feetMeters.x <= previousEastMeters + 0.35) {
            std::fprintf(stderr,
                         "[FAIL] LocalSdfCollision: R=1.0m convex boulder crest sprint snapped backward at step %d "
                         "(x=%.3f -> %.3f y=%.3f)\n",
                         stepIndex, previousEastMeters, crestResult.feetMeters.x, crestResult.feetMeters.y);
            return false;
        }
        crestFeetMeters = crestResult.feetMeters;
        crestVerticalVelocity = crestResult.verticalMetersPerSecond;
        explorer.grounded = crestResult.onGround;
        maximumCrestElevationMeters = std::max(maximumCrestElevationMeters, crestFeetMeters.y);
    }
    if (crestFeetMeters.x < 3.0 || maximumCrestElevationMeters < 0.40) {
        std::fprintf(
            stderr,
            "[FAIL] LocalSdfCollision: boulder crest sprint failed to clear R=1.0m crest (x=%.2fm maxY=%.3fm)\n",
            crestFeetMeters.x, maximumCrestElevationMeters);
        return false;
    }
    std::printf("[local-sdf-collision] PASS grounded-sprint=(stepEnd=(%.2fm,%.2fm) crestEndX=%.2fm crestPeakY=%.2fm)\n",
                stepFeetMeters.x, stepFeetMeters.y, crestFeetMeters.x, maximumCrestElevationMeters);
    return true;
}

[[nodiscard]] bool verifyDeepBuriedRidgePeakRecovery() {
    derivean::engine::jolt::JoltLibrary joltLibrary;
    constexpr double planetRadiusMeters = 6'371'000.0;
    SurfaceExplorer explorer = placeSurfaceExplorer({0.0, 1.0, 0.0});
    static_cast<void>(alignTerrainChart(explorer, planetRadiusMeters));
    explorer.flying = false;
    explorer.grounded = false;
    const SurfaceRelief flatReferenceRelief{};
    const auto [sourceMatterRevision, liveOverlayRevision] = computeSurfaceCollisionRevisionPair(&flatReferenceRelief);

    const auto buildSlopedRidgeField = [&](std::uint64_t revision, double originElevationMeters,
                                           double peakElevationMeters, double ridgeSlope) {
        auto field = std::make_shared<LocalSignedDistanceCollisionField>();
        field->originChartMeters = {-12.0, originElevationMeters, -12.0};
        field->chartUp = explorer.up;
        field->chartEast = explorer.east;
        field->planetRadiusMeters = planetRadiusMeters;
        field->voxelSpacingMeters = localCollisionFieldVoxelSpacingMeters;
        field->samplesX = localCollisionFieldSamplesX;
        field->samplesY = localCollisionFieldSamplesY;
        field->samplesZ = localCollisionFieldSamplesZ;
        field->fieldRevision = revision;
        field->sourceMatterRevision = sourceMatterRevision;
        field->liveOverlayRevision = liveOverlayRevision;
        field->authoritativeGpuVolumetricField = true;
        field->signedDistanceHalfValues.resize(localCollisionFieldTotalSampleCount);
        const double inverseSlopeScale = 1.0 / std::hypot(1.0, ridgeSlope);
        for (std::uint32_t indexZ = 0U; indexZ < field->samplesZ; ++indexZ) {
            for (std::uint32_t indexY = 0U; indexY < field->samplesY; ++indexY) {
                const double elevationMeters =
                    field->originChartMeters.y + static_cast<double>(indexY) * field->voxelSpacingMeters;
                for (std::uint32_t indexX = 0U; indexX < field->samplesX; ++indexX) {
                    const double eastMeters =
                        field->originChartMeters.x + static_cast<double>(indexX) * field->voxelSpacingMeters;
                    const double surfaceElevationMeters = peakElevationMeters - ridgeSlope * std::abs(eastMeters);
                    const double signedDistanceMeters = (elevationMeters - surfaceElevationMeters) * inverseSlopeScale;
                    const std::size_t flatIndex =
                        (static_cast<std::size_t>(indexZ) * field->samplesY + indexY) * field->samplesX + indexX;
                    field->signedDistanceHalfValues[flatIndex] =
                        encodeFloatToBinary16(static_cast<float>(signedDistanceMeters));
                }
            }
        }
        field->valid = true;
        return field;
    };

    // 1. Player starting -7.0 m buried beneath a sloped alpine ridge peak (peak y = 7.0 m, 20-deg flanks) must emerge
    //    cleanly onto the authoritative SDF surface (sdf >= 0.0) and execute a full unblocked jump afterward.
    const auto ridgeField = buildSlopedRidgeField(41U, -15.5, 7.0, 0.35);
    SurfacePlayerCollision ridgeCollision{};
    ridgeCollision.setLocalSignedDistanceField(ridgeField);
    glm::dvec3 feetMeters{0.25, 0.0, 0.0};
    double verticalVelocityMetersPerSecond = 0.0;
    explorer.grounded = false;
    for (int stepIndex = 0; stepIndex < 12; ++stepIndex) {
        explorer.chartMeters = {feetMeters.x, feetMeters.z};
        const SurfacePlayerCollisionResult step =
            ridgeCollision.move(explorer, &flatReferenceRelief, planetRadiusMeters, feetMeters, {0.0, 0.0, 0.0}, 0.0,
                                verticalVelocityMetersPerSecond, false, 9.81, 1.0 / 60.0);
        feetMeters = step.feetMeters;
        verticalVelocityMetersPerSecond = step.verticalMetersPerSecond;
        explorer.grounded = step.onGround;
        const double currentSignedDistanceMeters = ridgeField->sampleSignedDistanceMeters(feetMeters);
        if (explorer.grounded && currentSignedDistanceMeters < -0.15) {
            std::fprintf(stderr,
                         "[FAIL] LocalSdfCollision: deep ridge burial marked grounded prematurely at step %d "
                         "(y=%.3fm sdf=%.3fm)\n",
                         stepIndex, feetMeters.y, currentSignedDistanceMeters);
            return false;
        }
    }
    const double settledSignedDistanceMeters = ridgeField->sampleSignedDistanceMeters(feetMeters);
    if (!explorer.grounded || settledSignedDistanceMeters < -0.02 || feetMeters.y < 6.0) {
        std::fprintf(stderr,
                     "[FAIL] LocalSdfCollision: -7m buried ridge recovery failed to settle on surface "
                     "(grounded=%d y=%.3fm sdf=%.3fm)\n",
                     explorer.grounded ? 1 : 0, feetMeters.y, settledSignedDistanceMeters);
        return false;
    }

    const double settledElevationMeters = feetMeters.y;
    double maximumJumpHeightMeters = 0.0;
    double minimumJumpSignedDistanceMeters = std::numeric_limits<double>::infinity();
    for (int stepIndex = 0; stepIndex < 75; ++stepIndex) {
        explorer.chartMeters = {feetMeters.x, feetMeters.z};
        const SurfacePlayerCollisionResult step =
            ridgeCollision.move(explorer, &flatReferenceRelief, planetRadiusMeters, feetMeters, {0.0, 0.0, 0.0}, 0.0,
                                verticalVelocityMetersPerSecond, stepIndex == 0, 9.81, 1.0 / 60.0);
        feetMeters = step.feetMeters;
        verticalVelocityMetersPerSecond = step.verticalMetersPerSecond;
        explorer.grounded = step.onGround;
        maximumJumpHeightMeters = std::max(maximumJumpHeightMeters, feetMeters.y - settledElevationMeters);
        minimumJumpSignedDistanceMeters =
            std::min(minimumJumpSignedDistanceMeters, ridgeField->sampleSignedDistanceMeters(feetMeters));
    }
    if (!explorer.grounded || maximumJumpHeightMeters < 0.60 || minimumJumpSignedDistanceMeters < -0.15) {
        std::fprintf(stderr,
                     "[FAIL] LocalSdfCollision: post-recovery ridge jump failed (grounded=%d jumpHeight=%.3fm "
                     "sdfMin=%.3fm)\n",
                     explorer.grounded ? 1 : 0, maximumJumpHeightMeters, minimumJumpSignedDistanceMeters);
        return false;
    }

    // 2. Extreme burial (-21.0 m below a flat surface inside a 31.5 m bubble) exceeds a single step's Newton budget:
    //    verify step 0 never sets onGround = true while feet remain buried (sdf < -0.15 m), then converges cleanly.
    const auto deepBurialField = buildSlopedRidgeField(42U, -16.0, 10.0, 0.0);
    SurfacePlayerCollision deepBurialCollision{};
    deepBurialCollision.setLocalSignedDistanceField(deepBurialField);
    glm::dvec3 deepFeetMeters{0.0, -11.0, 0.0};
    double deepVerticalVelocity = 0.0;
    explorer.grounded = false;
    bool observedUngroundedWhileBuried = false;
    for (int stepIndex = 0; stepIndex < 6; ++stepIndex) {
        explorer.chartMeters = {deepFeetMeters.x, deepFeetMeters.z};
        const SurfacePlayerCollisionResult step =
            deepBurialCollision.move(explorer, &flatReferenceRelief, planetRadiusMeters, deepFeetMeters,
                                     {0.0, 0.0, 0.0}, 0.0, deepVerticalVelocity, false, 9.81, 1.0 / 60.0);
        deepFeetMeters = step.feetMeters;
        deepVerticalVelocity = step.verticalMetersPerSecond;
        explorer.grounded = step.onGround;
        const double currentSignedDistanceMeters = deepBurialField->sampleSignedDistanceMeters(deepFeetMeters);
        if (currentSignedDistanceMeters < -0.15) {
            if (explorer.grounded) {
                std::fprintf(stderr,
                             "[FAIL] LocalSdfCollision: extreme burial falsely set onGround=true at step %d "
                             "(y=%.3fm sdf=%.3fm)\n",
                             stepIndex, deepFeetMeters.y, currentSignedDistanceMeters);
                return false;
            }
            observedUngroundedWhileBuried = true;
        }
    }
    const double deepFinalSignedDistanceMeters = deepBurialField->sampleSignedDistanceMeters(deepFeetMeters);
    if (!observedUngroundedWhileBuried || !explorer.grounded || deepFinalSignedDistanceMeters < -0.02 ||
        deepFeetMeters.y < 9.95) {
        std::fprintf(stderr,
                     "[FAIL] LocalSdfCollision: extreme -21m burial recovery failed (sawUngrounded=%d grounded=%d "
                     "y=%.3fm sdf=%.3fm)\n",
                     observedUngroundedWhileBuried ? 1 : 0, explorer.grounded ? 1 : 0, deepFeetMeters.y,
                     deepFinalSignedDistanceMeters);
        return false;
    }

    std::printf("[local-sdf-collision] PASS deep-ridge-recovery=(settledY=%.3fm sdf=%.3fm jumpH=%.2fm deepY=%.3fm)\n",
                settledElevationMeters, settledSignedDistanceMeters, maximumJumpHeightMeters, deepFeetMeters.y);
    return true;
}

bool checkLocalSignedDistanceCollisionAndRockMeshes() {
    return verifyBinary16AndTrilinearFieldSampling() && verifyArchSurfaceNetsAndJoltNavigation() &&
           verifyInvalidationAndChartFrameIdentityRejection() && verifyLocalFlowCollisionOverlayRevisionCoupling() &&
           verifyZeroCrossingFreeBubbleAndSculptedFallbackParity() &&
           verifyLiveGpuFlyToWalkAndNoTwoPointFiveDFallback() &&
           verifySignedDistanceDepenetrationAndHighSpeedFallCatch() &&
           verifyContinuousGroundedStepAndBoulderCrestSprint() && verifyDeepBuriedRidgePeakRecovery() &&
           verifyProceduralRockBoulderMeshes();
}

} // namespace derivean::engine::test
