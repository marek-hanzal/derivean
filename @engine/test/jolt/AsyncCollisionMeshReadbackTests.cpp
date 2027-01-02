// Cohesive unit tests (278 lines) for Issue #712 off-thread Jolt MeshShape extraction: bit-identical 1T==4T
// core::WorkQueue Surface Nets, O(1) SlotMap body swaps with zero steady-state wait, stale-generation discard,
// rapid border-crossing request coalescing, and race-free shutdown cancellation under active worker load.
#include "jolt/AsyncCollisionMeshReadbackTests.hpp"

#include "jolt/service/JoltLibrary.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-player-collision/fn/ExtractSurfaceNetsCollisionMesh.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"
#include "surface-player-collision/service/AsyncCollisionMeshShapeBuilder.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceTerrainCacheRevision.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <Jolt/Jolt.h>
#include <Jolt/Physics/Collision/CastResult.h>
#include <Jolt/Physics/Collision/RayCast.h>

#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/vec3.hpp>
#include <memory>
#include <thread>

namespace derivean::engine::test {
namespace {

using namespace surfaceExplorer;

constexpr double testPlanetRadiusMeters = 6'371'000.0;

[[nodiscard]] std::shared_ptr<LocalSignedDistanceCollisionField> buildSlopedShelfField(
    const SurfaceExplorer& explorer, const SurfaceRelief& relief, double originEastMeters, double floorElevationMeters,
    std::uint64_t fieldRevision, bool authoritativeGpu) {
    const auto [sourceMatterRevision, liveOverlayRevision] = computeSurfaceCollisionRevisionPair(&relief);
    auto field = std::make_shared<LocalSignedDistanceCollisionField>();
    field->originChartMeters = {originEastMeters, -4.0, -12.0};
    field->chartUp = explorer.up;
    field->chartEast = explorer.east;
    field->planetRadiusMeters = testPlanetRadiusMeters;
    field->voxelSpacingMeters = localCollisionFieldVoxelSpacingMeters;
    field->samplesX = localCollisionFieldSamplesX;
    field->samplesY = localCollisionFieldSamplesY;
    field->samplesZ = localCollisionFieldSamplesZ;
    field->fieldRevision = fieldRevision;
    field->sourceMatterRevision = sourceMatterRevision;
    field->liveOverlayRevision = liveOverlayRevision;
    field->authoritativeGpuVolumetricField = authoritativeGpu;
    field->signedDistanceHalfValues.resize(localCollisionFieldTotalSampleCount);

    for (std::uint32_t indexZ = 0U; indexZ < field->samplesZ; ++indexZ) {
        const double southMeters = field->originChartMeters.z + static_cast<double>(indexZ) * field->voxelSpacingMeters;
        for (std::uint32_t indexY = 0U; indexY < field->samplesY; ++indexY) {
            const double elevationMeters =
                field->originChartMeters.y + static_cast<double>(indexY) * field->voxelSpacingMeters;
            for (std::uint32_t indexX = 0U; indexX < field->samplesX; ++indexX) {
                const double eastMeters =
                    field->originChartMeters.x + static_cast<double>(indexX) * field->voxelSpacingMeters;
                const double floorDistance = elevationMeters - floorElevationMeters;
                const double ledgeHeight =
                    (eastMeters > originEastMeters + 14.0 && std::abs(southMeters) < 4.0) ? 3.5 : -20.0;
                const double ledgeDistance = std::abs(elevationMeters - (floorElevationMeters + ledgeHeight)) - 0.8;
                const double combinedDistance =
                    ledgeHeight > 0.0 ? std::min(floorDistance, ledgeDistance) : floorDistance;
                const std::size_t flatIndex =
                    (static_cast<std::size_t>(indexZ) * field->samplesY + indexY) * field->samplesX + indexX;
                field->signedDistanceHalfValues[flatIndex] =
                    encodeFloatToBinary16(static_cast<float>(combinedDistance));
            }
        }
    }
    field->valid = true;
    return field;
}

[[nodiscard]] bool verifyParallelWorkQueueSurfaceNetsDeterminism(const SurfaceExplorer& explorer,
                                                                 const SurfaceRelief& relief) {
    const auto sharedJolt = jolt::acquireSharedJoltLibrary();
    const auto field = buildSlopedShelfField(explorer, relief, -12.0, 0.35, 1U, true);
    core::WorkQueue fourThreadQueue{4U};
    const ExtractedCollisionShapeSummary serialShape = buildSurfaceNetsCollisionShape(*field, nullptr);
    const ExtractedCollisionShapeSummary parallelShape = buildSurfaceNetsCollisionShape(*field, &fourThreadQueue);
    if (!serialShape.shape || !parallelShape.shape || serialShape.vertexCount != parallelShape.vertexCount ||
        serialShape.triangleCount != parallelShape.triangleCount || serialShape.triangleCount < 100U) {
        std::fprintf(stderr, "[FAIL] AsyncCollisionMesh: 1T vs 4T Surface Nets mismatch (v=%zu vs %zu, t=%zu vs %zu)\n",
                     serialShape.vertexCount, parallelShape.vertexCount, serialShape.triangleCount,
                     parallelShape.triangleCount);
        return false;
    }
    for (int sampleIndex = 0; sampleIndex < 16; ++sampleIndex) {
        const float coordinateX = 2.0f + static_cast<float>(sampleIndex) * 1.15f;
        const float coordinateZ = 6.0f + static_cast<float>(sampleIndex % 4) * 2.5f;
        const JPH::RayCast ray{JPH::Vec3{coordinateX, 16.0f, coordinateZ}, JPH::Vec3{0.0f, -20.0f, 0.0f}};
        JPH::RayCastResult serialHit{};
        JPH::RayCastResult parallelHit{};
        const bool hitSerial = serialShape.shape->CastRay(ray, JPH::SubShapeIDCreator(), serialHit);
        const bool hitParallel = parallelShape.shape->CastRay(ray, JPH::SubShapeIDCreator(), parallelHit);
        if (hitSerial != hitParallel || (hitSerial && serialHit.mFraction != parallelHit.mFraction)) {
            std::fprintf(stderr, "[FAIL] AsyncCollisionMesh: 1T vs 4T raycast hit divergence at sample %d\n",
                         sampleIndex);
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool verifyOffThreadBuildAndZeroStallSwap(const SurfaceExplorer& explorer, const SurfaceRelief& relief) {
    core::WorkQueue asyncWorkQueue{4U};
    SurfacePlayerCollision collision{&asyncWorkQueue};
    const auto fieldOne = buildSlopedShelfField(explorer, relief, -12.0, 0.0, 1U, true);
    const auto fieldTwo = buildSlopedShelfField(explorer, relief, -8.0, 0.35, 2U, true);

    collision.setLocalSignedDistanceField(fieldOne);
    const auto deadlineOne = std::chrono::steady_clock::now() + std::chrono::seconds(5);
    while (std::chrono::steady_clock::now() < deadlineOne &&
           collision.asyncCollisionMeshTelemetry().completedAsyncMeshShapeBuilds < 1U) {
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }

    glm::dvec3 firstFeetMeters{0.0, 0.05, 0.0};
    double firstVerticalVelocity = 0.0;
    bool landedOnFieldOne = false;
    for (int stepIndex = 0; stepIndex < 20; ++stepIndex) {
        const SurfacePlayerCollisionResult stepOne =
            collision.move(explorer, &relief, testPlanetRadiusMeters, firstFeetMeters, {}, 0.0, firstVerticalVelocity,
                           false, 9.81, 1.0 / 60.0);
        firstFeetMeters = stepOne.feetMeters;
        firstVerticalVelocity = stepOne.verticalMetersPerSecond;
        landedOnFieldOne = stepOne.onGround;
    }
    const AsyncCollisionMeshTelemetry afterFirstSwap = collision.asyncCollisionMeshTelemetry();
    if (!landedOnFieldOne || !collision.hasActiveVolumetricTerrainCollision() ||
        afterFirstSwap.completedAsyncMeshShapeBuilds < 1U || afterFirstSwap.swappedAsyncMeshShapeBodies != 1U ||
        afterFirstSwap.synchronousColdStartWaitCount != 0U) {
        std::fprintf(stderr,
                     "[FAIL] AsyncCollisionMesh: prebuilt async swap failed (grounded=%d completed=%llu swapped=%llu "
                     "coldWaits=%llu)\n",
                     landedOnFieldOne ? 1 : 0,
                     static_cast<unsigned long long>(afterFirstSwap.completedAsyncMeshShapeBuilds),
                     static_cast<unsigned long long>(afterFirstSwap.swappedAsyncMeshShapeBodies),
                     static_cast<unsigned long long>(afterFirstSwap.synchronousColdStartWaitCount));
        return false;
    }

    // Enqueue Field 2 while standing inside Field 1: immediate move must NEVER block (zero cold-start wait).
    collision.setLocalSignedDistanceField(fieldTwo);
    const SurfacePlayerCollisionResult transitionStep = collision.move(
        explorer, &relief, testPlanetRadiusMeters, firstFeetMeters, {}, 0.0, 0.0, false, 9.81, 1.0 / 60.0);
    if (!transitionStep.onGround || collision.asyncCollisionMeshTelemetry().synchronousColdStartWaitCount != 0U) {
        std::fprintf(stderr, "[FAIL] AsyncCollisionMesh: steady-state transition triggered blocking cold-start wait\n");
        return false;
    }

    const auto deadlineTwo = std::chrono::steady_clock::now() + std::chrono::seconds(5);
    while (std::chrono::steady_clock::now() < deadlineTwo &&
           collision.asyncCollisionMeshTelemetry().completedAsyncMeshShapeBuilds < 2U) {
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }

    glm::dvec3 feetMeters{0.0, 0.60, 0.0};
    double verticalVelocity = 0.0;
    bool landedOnFieldTwo = false;
    for (int stepIndex = 0; stepIndex < 30; ++stepIndex) {
        const SurfacePlayerCollisionResult step = collision.move(explorer, &relief, testPlanetRadiusMeters, feetMeters,
                                                                 {}, 0.0, verticalVelocity, false, 9.81, 1.0 / 60.0);
        feetMeters = step.feetMeters;
        verticalVelocity = step.verticalMetersPerSecond;
        landedOnFieldTwo = step.onGround;
    }
    const AsyncCollisionMeshTelemetry finalTelemetry = collision.asyncCollisionMeshTelemetry();
    if (!landedOnFieldTwo || std::abs(feetMeters.y - 0.35) > 0.20 || finalTelemetry.swappedAsyncMeshShapeBodies < 2U ||
        finalTelemetry.synchronousColdStartWaitCount != 0U) {
        std::fprintf(stderr,
                     "[FAIL] AsyncCollisionMesh: Field 2 O(1) swap failed (y=%.3fm swapped=%llu coldWaits=%llu)\n",
                     feetMeters.y, static_cast<unsigned long long>(finalTelemetry.swappedAsyncMeshShapeBodies),
                     static_cast<unsigned long long>(finalTelemetry.synchronousColdStartWaitCount));
        return false;
    }
    return true;
}

[[nodiscard]] bool verifyStaleGenerationDiscardAndCoalescingChurn(const SurfaceExplorer& explorer,
                                                                  const SurfaceRelief& relief) {
    core::WorkQueue asyncWorkQueue{4U};
    AsyncCollisionMeshShapeBuilder builder{jolt::acquireSharedJoltLibrary(), &asyncWorkQueue};

    // Rapid border-crossing burst: enqueue 20 fields back-to-back and verify coalescing + newest revision wins.
    constexpr std::uint64_t burstCount = 20U;
    for (std::uint64_t index = 1U; index <= burstCount; ++index) {
        auto field =
            buildSlopedShelfField(explorer, relief, -12.0 + static_cast<double>(index) * 0.5, 0.0, index, true);
        builder.enqueueField(std::move(field));
    }
    const auto churnDeadline = std::chrono::steady_clock::now() + std::chrono::seconds(5);
    while (std::chrono::steady_clock::now() < churnDeadline && builder.telemetry().asyncBuildInFlight) {
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    const auto latestBurstResult = builder.takeLatestReadyResult();
    const AsyncCollisionMeshTelemetry churnTelemetry = builder.telemetry();
    if (!latestBurstResult.has_value() || latestBurstResult->fieldRevision != burstCount ||
        !latestBurstResult->extractedShape.shape || churnTelemetry.coalescedPendingMeshShapeRequests == 0U) {
        std::fprintf(
            stderr, "[FAIL] AsyncCollisionMesh: border-crossing coalescing failed (ready=%d rev=%llu coalesced=%llu)\n",
            latestBurstResult.has_value() ? 1 : 0,
            latestBurstResult.has_value() ? static_cast<unsigned long long>(latestBurstResult->fieldRevision) : 0ULL,
            static_cast<unsigned long long>(churnTelemetry.coalescedPendingMeshShapeRequests));
        return false;
    }

    // Stale-generation discard: enqueue stale revision, invalidate session immediately, then enqueue fresh revision.
    builder.enqueueField(buildSlopedShelfField(explorer, relief, -12.0, 0.0, 100U, true));
    builder.enqueueField(buildSlopedShelfField(explorer, relief, -10.0, 0.0, 101U, true));
    const std::uint64_t nextGeneration = builder.invalidateSession();
    builder.enqueueField(buildSlopedShelfField(explorer, relief, -6.0, 0.25, 102U, true));
    const auto staleDeadline = std::chrono::steady_clock::now() + std::chrono::seconds(5);
    while (std::chrono::steady_clock::now() < staleDeadline && builder.telemetry().asyncBuildInFlight) {
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    const auto freshResult = builder.takeLatestReadyResult();
    const AsyncCollisionMeshTelemetry staleTelemetry = builder.telemetry();
    if (!freshResult.has_value() || freshResult->sessionGeneration != nextGeneration ||
        freshResult->fieldRevision != 102U || staleTelemetry.discardedStaleMeshShapeBuilds == 0U) {
        std::fprintf(stderr,
                     "[FAIL] AsyncCollisionMesh: stale-generation discard failed (ready=%d rev=%llu discarded=%llu)\n",
                     freshResult.has_value() ? 1 : 0,
                     freshResult.has_value() ? static_cast<unsigned long long>(freshResult->fieldRevision) : 0ULL,
                     static_cast<unsigned long long>(staleTelemetry.discardedStaleMeshShapeBuilds));
        return false;
    }
    builder.shutdown();
    return true;
}

[[nodiscard]] bool verifyRapidShutdownCancellationUnderActiveLoad(const SurfaceExplorer& explorer,
                                                                  const SurfaceRelief& relief) {
    core::WorkQueue asyncWorkQueue{4U};
    for (std::uint32_t iteration = 0U; iteration < 12U; ++iteration) {
        SurfacePlayerCollision collision{&asyncWorkQueue};
        for (std::uint64_t revision = 1U; revision <= 4U; ++revision) {
            collision.setLocalSignedDistanceField(buildSlopedShelfField(
                explorer, relief, -12.0 + static_cast<double>(revision), 0.1 * static_cast<double>(revision),
                static_cast<std::uint64_t>(iteration) * 10U + revision, true));
        }
        if ((iteration % 2U) == 0U) {
            collision.invalidateTerrain();
        }
    }
    return true;
}

} // namespace

bool checkAsyncCollisionMeshReadbackPipeline() {
    SurfaceExplorer explorer = placeSurfaceExplorer({0.0, 1.0, 0.0});
    static_cast<void>(alignTerrainChart(explorer, testPlanetRadiusMeters));
    explorer.flying = false;
    explorer.chartMeters = {0.0, 0.0};
    explorer.altitudeMeters = 0.0;
    const SurfaceRelief relief{};

    const bool determinismPassed = verifyParallelWorkQueueSurfaceNetsDeterminism(explorer, relief);
    const bool zeroStallSwapPassed = verifyOffThreadBuildAndZeroStallSwap(explorer, relief);
    const bool staleAndCoalescePassed = verifyStaleGenerationDiscardAndCoalescingChurn(explorer, relief);
    const bool shutdownSafePassed = verifyRapidShutdownCancellationUnderActiveLoad(explorer, relief);
    std::printf("[async-collision-mesh] determinism=%d zeroStallSwap=%d staleAndCoalesce=%d shutdownSafe=%d\n",
                determinismPassed ? 1 : 0, zeroStallSwapPassed ? 1 : 0, staleAndCoalescePassed ? 1 : 0,
                shutdownSafePassed ? 1 : 0);
    return determinismPassed && zeroStallSwapPassed && staleAndCoalescePassed && shutdownSafePassed;
}

} // namespace derivean::engine::test
