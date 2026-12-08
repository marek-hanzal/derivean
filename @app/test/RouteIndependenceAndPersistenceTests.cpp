// Cohesive GPU contract tests for #113: route-independent & anchor-orientation-independent base terrain
// (including near the North Pole) and physical-location persistence of local surface modifications
// across flight beyond D3, orbital cache hit (Path A), LRU eviction (Path B), fresh nearby landing
// (Path D), elapsed simulation time, orbital macro-warp, rollback, compaction, and repeated revisits without duplication (1297 lines).
#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "runner/fn/StepDesktopGpuFrame.hpp"
#include "surface/ledger/fn/ReadSurfaceDomainLedger.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "GpuContractTests.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "math/type/Vector3Double.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::application::test {

namespace {

struct SampledSurfacePoint {
    bool isValid = false;
    double bedrockElevationMeters = 0.0;
    double totalHeightMeters = 0.0;
    double temperatureKelvin = 0.0;
    std::uint32_t materialSlot = 0U;
};

SampledSurfacePoint sampleSurfaceStateAtPlanetDirection(
    const engine::world::SimulationWorldState& worldState,
    const render::simulation::GpuSimulationEngine& simulationEngine,
    const std::vector<engine::gpu::GpuSurfaceCellState>& surfaceStates,
    std::uint32_t domainIndex,
    const derivean::simulation::math::Vector3Double& targetDirection
) noexcept {
    using namespace derivean::simulation::math;
    const auto& anchor = worldState.surfaceAnchor;
    const double planetRadius = worldState.planetConfiguration.planetRadiusMeters;
    const double cosineAngle = std::clamp(computeDotProduct(anchor.anchorDirection, targetDirection), -1.0, 1.0);
    const double arcDistanceMeters = std::acos(cosineAngle) * planetRadius;
    double localEastMeters = 0.0;
    double localNorthMeters = 0.0;
    if (arcDistanceMeters > 1.0e-9) {
        const Vector3Double tangent = subtractVectors(
            targetDirection,
            scaleVector(anchor.anchorDirection, cosineAngle)
        );
        const double tangentLength = computeVectorLength(tangent);
        if (tangentLength > 1.0e-12) {
            const Vector3Double unitTangent = scaleVector(tangent, 1.0 / tangentLength);
            localEastMeters = computeDotProduct(unitTangent, anchor.eastAxis) * arcDistanceMeters;
            localNorthMeters = computeDotProduct(unitTangent, anchor.northAxis) * arcDistanceMeters;
        }
    }

    const double spacingMeters = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex]);
    const double halfSpanMeters = 256.0 * spacingMeters;
    const glm::vec4 remainderEastMeters = simulationEngine.domainShiftRemainderEastMeters();
    const glm::vec4 remainderNorthMeters = simulationEngine.domainShiftRemainderNorthMeters();
    const double continuousEast =
        (localEastMeters + static_cast<double>(remainderEastMeters[static_cast<int>(domainIndex)]) + halfSpanMeters) / spacingMeters - 0.5;
    const double continuousNorth =
        (localNorthMeters + static_cast<double>(remainderNorthMeters[static_cast<int>(domainIndex)]) + halfSpanMeters) / spacingMeters - 0.5;
    if (continuousEast < 0.0 || continuousEast > 511.0 || continuousNorth < 0.0 || continuousNorth > 511.0) {
        return SampledSurfacePoint{};
    }

    const int baseEast = std::clamp(static_cast<int>(std::floor(continuousEast)), 0, 510);
    const int baseNorth = std::clamp(static_cast<int>(std::floor(continuousNorth)), 0, 510);
    const double weightEast = std::clamp(continuousEast - static_cast<double>(baseEast), 0.0, 1.0);
    const double weightNorth = std::clamp(continuousNorth - static_cast<double>(baseNorth), 0.0, 1.0);

    const auto& cellSouthWest = surfaceStates[flatSurfaceIndex(domainIndex, static_cast<std::uint32_t>(baseEast), static_cast<std::uint32_t>(baseNorth))];
    const auto& cellSouthEast = surfaceStates[flatSurfaceIndex(domainIndex, static_cast<std::uint32_t>(baseEast + 1), static_cast<std::uint32_t>(baseNorth))];
    const auto& cellNorthWest = surfaceStates[flatSurfaceIndex(domainIndex, static_cast<std::uint32_t>(baseEast), static_cast<std::uint32_t>(baseNorth + 1))];
    const auto& cellNorthEast = surfaceStates[flatSurfaceIndex(domainIndex, static_cast<std::uint32_t>(baseEast + 1), static_cast<std::uint32_t>(baseNorth + 1))];

    const double weightSouthWest = (1.0 - weightEast) * (1.0 - weightNorth);
    const double weightSouthEast = weightEast * (1.0 - weightNorth);
    const double weightNorthWest = (1.0 - weightEast) * weightNorth;
    const double weightNorthEast = weightEast * weightNorth;

    const double referenceFluidDepth = worldState.planetConfiguration.referenceFluidDepthMeters;
    const double domainReferenceDepth =
        static_cast<double>(engine::gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex]);
    auto computeTotalHeight = [&](const engine::gpu::GpuSurfaceCellState& cell) noexcept {
        const double planetOffset =
            (cell.thermalColumnDepthMeters >= 0.0f && referenceFluidDepth > 0.0)
                ? (static_cast<double>(cell.thermalColumnDepthMeters) - referenceFluidDepth)
                : 0.0;
        return static_cast<double>(cell.bedrockElevationMeters) + planetOffset +
               (static_cast<double>(cell.fluidDepthMeters) - domainReferenceDepth);
    };

    const auto& nearestCell =
        (weightNorth < 0.5)
            ? ((weightEast < 0.5) ? cellSouthWest : cellSouthEast)
            : ((weightEast < 0.5) ? cellNorthWest : cellNorthEast);

    SampledSurfacePoint output{};
    output.isValid = true;
    output.bedrockElevationMeters =
        weightSouthWest * static_cast<double>(cellSouthWest.bedrockElevationMeters) +
        weightSouthEast * static_cast<double>(cellSouthEast.bedrockElevationMeters) +
        weightNorthWest * static_cast<double>(cellNorthWest.bedrockElevationMeters) +
        weightNorthEast * static_cast<double>(cellNorthEast.bedrockElevationMeters);
    output.totalHeightMeters =
        weightSouthWest * computeTotalHeight(cellSouthWest) +
        weightSouthEast * computeTotalHeight(cellSouthEast) +
        weightNorthWest * computeTotalHeight(cellNorthWest) +
        weightNorthEast * computeTotalHeight(cellNorthEast);
    output.temperatureKelvin =
        weightSouthWest * static_cast<double>(cellSouthWest.temperatureKelvin) +
        weightSouthEast * static_cast<double>(cellSouthEast.temperatureKelvin) +
        weightNorthWest * static_cast<double>(cellNorthWest.temperatureKelvin) +
        weightNorthEast * static_cast<double>(cellNorthEast.temperatureKelvin);
    output.materialSlot = static_cast<std::uint32_t>(
        std::clamp(std::lround(static_cast<double>(nearestCell.gpuMaterialIndex)), 0L, 127L)
    );
    return output;
}

void flyContinuouslyToPlanetDirection(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    const derivean::simulation::math::Vector3Double& destinationDirection,
    double maxStepMeters
) {
    using namespace derivean::simulation::math;
    const double planetRadius = worldState.planetConfiguration.planetRadiusMeters;
    for (int stepIndex = 0; stepIndex < 256; ++stepIndex) {
        const double cosineAngle = std::clamp(
            computeDotProduct(worldState.surfaceAnchor.anchorDirection, destinationDirection),
            -1.0,
            1.0
        );
        const double remainingMeters = std::acos(cosineAngle) * planetRadius;
        if (remainingMeters < 2.0) {
            break;
        }
        const Vector3Double tangent = subtractVectors(
            destinationDirection,
            scaleVector(worldState.surfaceAnchor.anchorDirection, cosineAngle)
        );
        const double tangentLength = computeVectorLength(tangent);
        if (tangentLength < 1.0e-12) {
            break;
        }
        const Vector3Double unitTangent = scaleVector(tangent, 1.0 / tangentLength);
        const double stepDistanceMeters = std::min(remainingMeters, maxStepMeters);
        const float deltaEastMeters = static_cast<float>(
            computeDotProduct(unitTangent, worldState.surfaceAnchor.eastAxis) * stepDistanceMeters
        );
        const float deltaNorthMeters = static_cast<float>(
            computeDotProduct(unitTangent, worldState.surfaceAnchor.northAxis) * stepDistanceMeters
        );
        engine::world::moveSurfaceCameraAndReanchor(worldState, deltaEastMeters, deltaNorthMeters, 0.0f);
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        simulationEngine.dispatchFrameSimulation(
            commandBuffer,
            worldState,
            0.0,
            glm::vec3{0.0f, 200.0f, 0.0f},
            glm::vec3{0.0f, -1.0f, 0.0f},
            false
        );
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        simulationEngine.trackSubmittedFence(fence, false);
        simulationEngine.pollCompletedReadbacks(worldState, true);
    }
}

double computeAnchorOrientationAngleDegrees(
    const engine::voxel::SurfaceAnchor& firstAnchor,
    const engine::voxel::SurfaceAnchor& secondAnchor
) noexcept {
    const double cosineAngle = std::clamp(
        derivean::simulation::math::computeDotProduct(firstAnchor.eastAxis, secondAnchor.eastAxis),
        -1.0,
        1.0
    );
    return std::acos(cosineAngle) * (180.0 / std::numbers::pi);
}

bool prepareMoltenInitialWorld(
    const render::device::GraphicsDevice& graphicsDevice,
    engine::world::SimulationWorldState& worldState,
    render::simulation::GpuSimulationEngine& simulationEngine
) {
    worldState = engine::world::createInitialSimulationWorld(42ULL);
    worldState.isSimulationPaused = true;
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::OrbitalGlobe);
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }
    return simulationEngine.syncCurrentPlanetStateBlocking(worldState);
}

bool prepareSolidifiedCrustWorld(
    const render::device::GraphicsDevice& graphicsDevice,
    engine::world::SimulationWorldState& worldState,
    render::simulation::GpuSimulationEngine& simulationEngine
) {
    worldState = engine::world::createInitialSimulationWorld(42ULL);
    worldState.isSimulationPaused = true;
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::OrbitalGlobe);
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }
    // Cool planet for 120 years so solid differentiated crust (Basalt/Granite/Peridotite) and relief exist.
    constexpr double kOneHundredTwentyYearsSeconds = 120.0 * 365.25 * 86400.0;
    {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        simulationEngine.dispatchRadiativeTimeJump(commandBuffer, worldState, kOneHundredTwentyYearsSeconds);
        SDL_SubmitGPUCommandBuffer(commandBuffer);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    return simulationEngine.syncCurrentPlanetStateBlocking(worldState);
}

bool verifyRouteIndependentBaseTerrainAtSite(
    const render::device::GraphicsDevice& graphicsDevice,
    const char* siteLabel,
    const derivean::simulation::math::Vector3Double& targetDirection,
    const derivean::simulation::math::Vector3Double& routeOneStartDirection,
    const derivean::simulation::math::Vector3Double& routeTwoStartDirection,
    double minimumExpectedRotationDegrees,
    bool useMoltenInitialWorld = false
) {
    engine::world::SimulationWorldState directWorld{};
    engine::world::SimulationWorldState routeOneWorld{};
    engine::world::SimulationWorldState routeTwoWorld{};
    render::simulation::GpuSimulationEngine directEngine;
    render::simulation::GpuSimulationEngine routeOneEngine;
    render::simulation::GpuSimulationEngine routeTwoEngine;

    auto prepareWorld = [&](engine::world::SimulationWorldState& worldState,
                            render::simulation::GpuSimulationEngine& engine) -> bool {
        return useMoltenInitialWorld
            ? prepareMoltenInitialWorld(graphicsDevice, worldState, engine)
            : prepareSolidifiedCrustWorld(graphicsDevice, worldState, engine);
    };

    if (!prepareWorld(directWorld, directEngine) ||
        !prepareWorld(routeOneWorld, routeOneEngine) ||
        !prepareWorld(routeTwoWorld, routeTwoEngine)) {
        directEngine.shutdown();
        routeOneEngine.shutdown();
        routeTwoEngine.shutdown();
        return false;
    }

    // 1. Direct orbital landing at target.
    engine::world::landAtPlanetDirection(directWorld, targetDirection);
    directEngine.preparePendingSurfaceTransition(directWorld);

    // 2. Route 1: land at start 1, fly continuously to target.
    engine::world::landAtPlanetDirection(routeOneWorld, routeOneStartDirection);
    routeOneEngine.preparePendingSurfaceTransition(routeOneWorld);
    flyContinuouslyToPlanetDirection(graphicsDevice, routeOneEngine, routeOneWorld, targetDirection, 1500.0);

    // 3. Route 2: land at start 2, fly continuously to target with a distinct anchor orientation.
    engine::world::landAtPlanetDirection(routeTwoWorld, routeTwoStartDirection);
    routeTwoEngine.preparePendingSurfaceTransition(routeTwoWorld);
    flyContinuouslyToPlanetDirection(graphicsDevice, routeTwoEngine, routeTwoWorld, targetDirection, 1500.0);

    const double routeOneRotationDegrees =
        computeAnchorOrientationAngleDegrees(directWorld.surfaceAnchor, routeOneWorld.surfaceAnchor);
    const double routeTwoRotationDegrees =
        computeAnchorOrientationAngleDegrees(directWorld.surfaceAnchor, routeTwoWorld.surfaceAnchor);
    const double betweenRoutesRotationDegrees =
        computeAnchorOrientationAngleDegrees(routeOneWorld.surfaceAnchor, routeTwoWorld.surfaceAnchor);

    std::vector<engine::gpu::GpuSurfaceCellState> directStates;
    std::vector<engine::gpu::GpuSurfaceCellState> routeOneStates;
    std::vector<engine::gpu::GpuSurfaceCellState> routeTwoStates;
    const bool downloadedAll =
        directEngine.downloadActiveSurfaceStates(directStates) &&
        routeOneEngine.downloadActiveSurfaceStates(routeOneStates) &&
        routeTwoEngine.downloadActiveSurfaceStates(routeTwoStates);

    double maximumHeightDifferenceRouteOne[4] = {0.0, 0.0, 0.0, 0.0};
    double maximumHeightDifferenceRouteTwo[4] = {0.0, 0.0, 0.0, 0.0};
    std::uint32_t materialMismatches = 0U;
    std::uint32_t totalComparedPoints = 0U;

    if (downloadedAll) {
        constexpr std::array<std::array<double, 2>, 9> kSampleOffsetsFraction = {{
            {0.0, 0.0},
            {0.35, 0.15},
            {-0.30, 0.25},
            {0.20, -0.35},
            {-0.35, -0.25},
            {0.45, 0.0},
            {0.0, 0.45},
            {-0.45, 0.0},
            {0.0, -0.45},
        }};
        for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
            const double halfSpanMeters =
                256.0 * static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex]);
            const double sampleSpanMeters = 0.55 * halfSpanMeters;
            for (const auto& offsetFraction : kSampleOffsetsFraction) {
                const auto physicalPoint = engine::voxel::convertLocalOffsetToPlanetDirection(
                    directWorld.surfaceAnchor,
                    offsetFraction[0] * sampleSpanMeters,
                    offsetFraction[1] * sampleSpanMeters
                );
                const SampledSurfacePoint directSample = sampleSurfaceStateAtPlanetDirection(
                    directWorld, directEngine, directStates, domainIndex, physicalPoint
                );
                const SampledSurfacePoint routeOneSample = sampleSurfaceStateAtPlanetDirection(
                    routeOneWorld, routeOneEngine, routeOneStates, domainIndex, physicalPoint
                );
                const SampledSurfacePoint routeTwoSample = sampleSurfaceStateAtPlanetDirection(
                    routeTwoWorld, routeTwoEngine, routeTwoStates, domainIndex, physicalPoint
                );
                if (!directSample.isValid || !routeOneSample.isValid || !routeTwoSample.isValid) {
                    continue;
                }
                ++totalComparedPoints;
                maximumHeightDifferenceRouteOne[domainIndex] = std::max(
                    maximumHeightDifferenceRouteOne[domainIndex],
                    std::abs(routeOneSample.totalHeightMeters - directSample.totalHeightMeters)
                );
                maximumHeightDifferenceRouteTwo[domainIndex] = std::max(
                    maximumHeightDifferenceRouteTwo[domainIndex],
                    std::abs(routeTwoSample.totalHeightMeters - directSample.totalHeightMeters)
                );
                if (routeOneSample.materialSlot != directSample.materialSlot ||
                    routeTwoSample.materialSlot != directSample.materialSlot) {
                    ++materialMismatches;
                }
            }
        }
    }

    directEngine.shutdown();
    routeOneEngine.shutdown();
    routeTwoEngine.shutdown();

    const bool orientationDistinct =
        (routeOneRotationDegrees >= minimumExpectedRotationDegrees ||
         routeTwoRotationDegrees >= minimumExpectedRotationDegrees) &&
        betweenRoutesRotationDegrees >= minimumExpectedRotationDegrees;
    // Domain-spacing-scaled bilinear comparison tolerances: rotating a 64 m D3 grid by 120 deg
    // across 210-430 m crust relief waves introduces O((k * dx)^2 / 8) ~ 0.15 m bilinear sag between
    // rotated cell centers, while D0 (0.125 m) and D1 (1 m) agree to millimeters.
    constexpr double kDomainHeightLimitMeters[4] = {0.02, 0.03, 0.05, 0.35};
    bool allDomainsWithinHeightLimit = true;
    for (std::uint32_t domainIndex = 0U; domainIndex < 4U; ++domainIndex) {
        if (maximumHeightDifferenceRouteOne[domainIndex] > kDomainHeightLimitMeters[domainIndex] ||
            maximumHeightDifferenceRouteTwo[domainIndex] > kDomainHeightLimitMeters[domainIndex]) {
            allDomainsWithinHeightLimit = false;
        }
    }
    const double maximumOverallDifference = std::max({
        maximumHeightDifferenceRouteOne[0], maximumHeightDifferenceRouteOne[1], maximumHeightDifferenceRouteOne[2], maximumHeightDifferenceRouteOne[3],
        maximumHeightDifferenceRouteTwo[0], maximumHeightDifferenceRouteTwo[1], maximumHeightDifferenceRouteTwo[2], maximumHeightDifferenceRouteTwo[3],
    });
    const bool passed =
        downloadedAll &&
        orientationDistinct &&
        totalComparedPoints >= 32U &&
        allDomainsWithinHeightLimit &&
        materialMismatches == 0U;

    std::printf(
        "[test-gpu] #113 route-independence (%s): rot=(%.2f,%.2f,between=%.2f deg) maxH=(%.4f,%.4f,%.4f,%.4f / %.4f,%.4f,%.4f,%.4f m) matMismatch=%u/%u\n",
        siteLabel,
        routeOneRotationDegrees,
        routeTwoRotationDegrees,
        betweenRoutesRotationDegrees,
        maximumHeightDifferenceRouteOne[0], maximumHeightDifferenceRouteOne[1], maximumHeightDifferenceRouteOne[2], maximumHeightDifferenceRouteOne[3],
        maximumHeightDifferenceRouteTwo[0], maximumHeightDifferenceRouteTwo[1], maximumHeightDifferenceRouteTwo[2], maximumHeightDifferenceRouteTwo[3],
        materialMismatches,
        totalComparedPoints
    );
    if (!passed) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#113 route-independence %s): downloaded=%d orientOk=%d maxDiff=%.4f m matMismatch=%u\n",
            siteLabel,
            downloadedAll ? 1 : 0,
            orientationDistinct ? 1 : 0,
            maximumOverallDifference,
            materialMismatches
        );
    }
    return passed;
}

} // namespace

bool verifyRouteIndependenceAndLocalPersistence113(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;

    if (!verifyPersistentSiteShoreline(graphicsDevice)) {
        return false;
    }

    // 1a. Route-independent base terrain on default t=0 molten magma ocean (Finding 1 regression).
    const auto moltenTarget = sphere::computeDirectionFromGeographicDegrees(45.0, 25.0);
    const auto moltenRouteOneStart = sphere::computeDirectionFromGeographicDegrees(44.55, 24.25);
    const auto moltenRouteTwoStart = sphere::computeDirectionFromGeographicDegrees(45.45, 25.80);
    if (!verifyRouteIndependentBaseTerrainAtSite(
            graphicsDevice, "molten-t0", moltenTarget, moltenRouteOneStart, moltenRouteTwoStart, 0.35, true
        )) {
        return false;
    }

    // 1b. Route-independent & orientation-independent base terrain at mid-latitude AND near North Pole.
    const auto midTarget = sphere::computeDirectionFromGeographicDegrees(45.0, 30.0);
    const auto midRouteOneStart = sphere::computeDirectionFromGeographicDegrees(44.55, 29.25);
    const auto midRouteTwoStart = sphere::computeDirectionFromGeographicDegrees(45.45, 30.80);
    if (!verifyRouteIndependentBaseTerrainAtSite(
            graphicsDevice, "mid-latitude", midTarget, midRouteOneStart, midRouteTwoStart, 0.35
        )) {
        return false;
    }

    const auto polarTarget = sphere::computeDirectionFromGeographicDegrees(89.60, 0.0);
    const auto polarRouteOneStart = sphere::computeDirectionFromGeographicDegrees(89.60, 90.0);
    const auto polarRouteTwoStart = sphere::computeDirectionFromGeographicDegrees(89.60, -120.0);
    if (!verifyRouteIndependentBaseTerrainAtSite(
            graphicsDevice, "north-pole", polarTarget, polarRouteOneStart, polarRouteTwoStart, 45.0
        )) {
        return false;
    }

    // 2. Local modification survival across:
    //    (a) Continuous flight beyond D3 (> 22 km) and return via a DIFFERENT rotated route (paused),
    //    (b) Orbital return with hot RAM LRU cache hit (Path A, paused),
    //    (c) Orbital return AFTER LRU cache eviction (Path B, paused),
    //    (d) Fresh orbital landing 18 m away overlapping the edit (Path D, paused),
    //    (e) Elapsed simulation time (live steps + radiative jump) during flight away + orbital return,
    //    (f) Repeated revisits with ZERO duplication!
    engine::world::SimulationWorldState worldState{};
    render::simulation::GpuSimulationEngine simulationEngine;
    if (!prepareSolidifiedCrustWorld(graphicsDevice, worldState, simulationEngine)) {
        simulationEngine.shutdown();
        return false;
    }

    const auto editSiteDirection = sphere::computeDirectionFromGeographicDegrees(89.60, 0.0);
    engine::world::landAtPlanetDirection(worldState, editSiteDirection);
    simulationEngine.preparePendingSurfaceTransition(worldState);

    std::vector<engine::gpu::GpuSurfaceCellState> baselineStates;
    if (!simulationEngine.downloadActiveSurfaceStates(baselineStates)) {
        simulationEngine.shutdown();
        return false;
    }
    const SampledSurfacePoint baselineAtEdit =
        sampleSurfaceStateAtPlanetDirection(worldState, simulationEngine, baselineStates, 0U, editSiteDirection);
    if (!baselineAtEdit.isValid) {
        simulationEngine.shutdown();
        return false;
    }

    // Pick a distinct solid material slot (Granite if base is not Granite, else Basalt) and apply a
    // clearly recognizable +18 m bedrock mound + hot 1950 K thermal signature over a 14 m radius.
    const std::uint32_t graniteSlot =
        material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Granite);
    const std::uint32_t basaltSlot =
        material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Basalt);
    const std::uint32_t overrideSolidSlot = (baselineAtEdit.materialSlot == graniteSlot) ? basaltSlot : graniteSlot;

    engine::voxel::SurfaceLocalModification localEdit{};
    localEdit.centerUnitDirection = editSiteDirection;
    localEdit.radiusMeters = 14.0;
    localEdit.bedrockElevationDeltaMeters = 18.0f;
    localEdit.fluidDepthDeltaMeters = 0.0f;
    localEdit.overrideTemperatureKelvin = 1950.0f;
    localEdit.overrideGpuMaterialIndex = static_cast<float>(overrideSolidSlot);
    localEdit.smoothCosineFalloff = false;

    if (!simulationEngine.applyLocalSurfaceModification(worldState, localEdit)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#113): applyLocalSurfaceModification returned false\n");
        simulationEngine.shutdown();
        return false;
    }

    std::vector<engine::gpu::GpuSurfaceCellState> postEditStates;
    if (!simulationEngine.downloadActiveSurfaceStates(postEditStates)) {
        simulationEngine.shutdown();
        return false;
    }
    const SampledSurfacePoint expectedPausedEdit =
        sampleSurfaceStateAtPlanetDirection(worldState, simulationEngine, postEditStates, 0U, editSiteDirection);
    const double initialBedrockRaise =
        expectedPausedEdit.bedrockElevationMeters - baselineAtEdit.bedrockElevationMeters;
    if (std::abs(initialBedrockRaise - 18.0) > 0.05 ||
        std::abs(expectedPausedEdit.temperatureKelvin - 1950.0) > 2.0) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#113 edit setup): raise=%.3f m (exp 18.0), T=%.2f K (exp 1950.0)\n",
            initialBedrockRaise,
            expectedPausedEdit.temperatureKelvin
        );
        simulationEngine.shutdown();
        return false;
    }

    // (a) Fly continuously far beyond D3 on a wide spherical triangle (89.6 N -> 70 N, 0 E -> 70 N, 90 E -> 89.6 N)
    //     whose enclosed solid angle produces > 5 deg of true parallel-transport holonomy rotation upon return,
    //     using 1.5 km final-approach shifts across D3 -> D2 -> D1 -> D0 while paused.
    const auto farWaypointOne = sphere::computeDirectionFromGeographicDegrees(70.0, 0.0);
    const auto farWaypointTwo = sphere::computeDirectionFromGeographicDegrees(70.0, 90.0);
    const auto approachWaypoint = sphere::computeDirectionFromGeographicDegrees(89.35, 90.0);
    flyContinuouslyToPlanetDirection(graphicsDevice, simulationEngine, worldState, farWaypointOne, 100000.0);
    flyContinuouslyToPlanetDirection(graphicsDevice, simulationEngine, worldState, farWaypointTwo, 100000.0);
    flyContinuouslyToPlanetDirection(graphicsDevice, simulationEngine, worldState, approachWaypoint, 100000.0);
    flyContinuouslyToPlanetDirection(graphicsDevice, simulationEngine, worldState, editSiteDirection, 1500.0);

    const double flightReturnRotationDegrees = computeAnchorOrientationAngleDegrees(
        engine::voxel::buildSurfaceAnchorAtDirection(worldState.planetGrid, editSiteDirection),
        worldState.surfaceAnchor
    );
    std::vector<engine::gpu::GpuSurfaceCellState> flightReturnStates;
    if (!simulationEngine.downloadActiveSurfaceStates(flightReturnStates)) {
        simulationEngine.shutdown();
        return false;
    }
    const SampledSurfacePoint afterFlightReturn =
        sampleSurfaceStateAtPlanetDirection(worldState, simulationEngine, flightReturnStates, 0U, editSiteDirection);
    if (!afterFlightReturn.isValid ||
        flightReturnRotationDegrees < 2.0 ||
        std::abs(afterFlightReturn.bedrockElevationMeters - expectedPausedEdit.bedrockElevationMeters) > 0.15 ||
        std::abs(afterFlightReturn.temperatureKelvin - expectedPausedEdit.temperatureKelvin) > 5.0 ||
        afterFlightReturn.materialSlot != expectedPausedEdit.materialSlot) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#113 paused flight beyond D3): rot=%.2f deg bed=%.3f (exp %.3f) T=%.2f (exp %.2f) mat=%u (exp %u)\n",
            flightReturnRotationDegrees,
            afterFlightReturn.bedrockElevationMeters,
            expectedPausedEdit.bedrockElevationMeters,
            afterFlightReturn.temperatureKelvin,
            expectedPausedEdit.temperatureKelvin,
            afterFlightReturn.materialSlot,
            expectedPausedEdit.materialSlot
        );
        simulationEngine.shutdown();
        return false;
    }

    // (b) Orbital return with region in hot RAM LRU cache (Path A, paused).
    auto landAndSettle = [&](const math::Vector3Double& targetDirection) -> bool {
        engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(worldState, targetDirection);
        simulationEngine.preparePendingSurfaceTransition(worldState);
        int guardFrames = 0;
        while (simulationEngine.isSurfaceTransitionInProgress() && guardFrames < 400) {
            stepEngineDesktopOrder(graphicsDevice, simulationEngine, worldState, 0.016);
            ++guardFrames;
        }
        return !simulationEngine.isSurfaceTransitionInProgress() &&
               worldState.activeViewMode == engine::camera::ViewMode::SurfaceVoxels;
    };

    const auto orbitalDetourA = sphere::computeDirectionFromGeographicDegrees(-20.0, 120.0);
    if (!landAndSettle(orbitalDetourA) || !landAndSettle(editSiteDirection)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#113 Path A orbital landing did not settle)\n");
        simulationEngine.shutdown();
        return false;
    }
    std::vector<engine::gpu::GpuSurfaceCellState> pathAStates;
    if (!simulationEngine.downloadActiveSurfaceStates(pathAStates)) {
        simulationEngine.shutdown();
        return false;
    }
    const SampledSurfacePoint afterPathA =
        sampleSurfaceStateAtPlanetDirection(worldState, simulationEngine, pathAStates, 0U, editSiteDirection);
    if (!afterPathA.isValid ||
        std::abs(afterPathA.bedrockElevationMeters - expectedPausedEdit.bedrockElevationMeters) > 0.15 ||
        std::abs(afterPathA.temperatureKelvin - expectedPausedEdit.temperatureKelvin) > 5.0 ||
        afterPathA.materialSlot != expectedPausedEdit.materialSlot) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#113 paused Path A cache hit): bed=%.3f (exp %.3f) T=%.2f (exp %.2f) mat=%u (exp %u)\n",
            afterPathA.bedrockElevationMeters,
            expectedPausedEdit.bedrockElevationMeters,
            afterPathA.temperatureKelvin,
            expectedPausedEdit.temperatureKelvin,
            afterPathA.materialSlot,
            expectedPausedEdit.materialSlot
        );
        simulationEngine.shutdown();
        return false;
    }

    // (c) Evict editSiteDirection from the 4-slot RAM LRU cache (5 distant landings) and return (Path B, paused).
    for (int evictionIndex = 0; evictionIndex < 5; ++evictionIndex) {
        const auto evictionDirection = sphere::computeDirectionFromGeographicDegrees(
            -35.0 + 14.0 * static_cast<double>(evictionIndex),
            -140.0 + 55.0 * static_cast<double>(evictionIndex)
        );
        if (!landAndSettle(evictionDirection)) {
            std::fprintf(stderr, "[test-gpu] FAILED (#113 eviction landing %d failed)\n", evictionIndex);
            simulationEngine.shutdown();
            return false;
        }
    }
    if (!landAndSettle(editSiteDirection)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#113 Path B evicted return did not settle)\n");
        simulationEngine.shutdown();
        return false;
    }
    std::vector<engine::gpu::GpuSurfaceCellState> pathBStates;
    if (!simulationEngine.downloadActiveSurfaceStates(pathBStates)) {
        simulationEngine.shutdown();
        return false;
    }
    const SampledSurfacePoint afterPathB =
        sampleSurfaceStateAtPlanetDirection(worldState, simulationEngine, pathBStates, 0U, editSiteDirection);
    if (!afterPathB.isValid ||
        std::abs(afterPathB.bedrockElevationMeters - expectedPausedEdit.bedrockElevationMeters) > 0.15 ||
        std::abs(afterPathB.temperatureKelvin - expectedPausedEdit.temperatureKelvin) > 5.0 ||
        afterPathB.materialSlot != expectedPausedEdit.materialSlot) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#113 paused Path B evicted): bed=%.3f (exp %.3f) T=%.2f (exp %.2f) mat=%u (exp %u)\n",
            afterPathB.bedrockElevationMeters,
            expectedPausedEdit.bedrockElevationMeters,
            afterPathB.temperatureKelvin,
            expectedPausedEdit.temperatureKelvin,
            afterPathB.materialSlot,
            expectedPausedEdit.materialSlot
        );
        simulationEngine.shutdown();
        return false;
    }

    // (d) Fresh orbital landing 18 m away from editSiteDirection (Path D overlapping the edit) -> still present at exact spot!
    const auto nearbyFreshDirection = engine::voxel::convertLocalOffsetToPlanetDirection(
        engine::voxel::buildSurfaceAnchorAtDirection(worldState.planetGrid, editSiteDirection),
        18.0,
        0.0
    );
    if (!landAndSettle(nearbyFreshDirection)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#113 Path D nearby fresh landing failed)\n");
        simulationEngine.shutdown();
        return false;
    }
    std::vector<engine::gpu::GpuSurfaceCellState> pathDStates;
    if (!simulationEngine.downloadActiveSurfaceStates(pathDStates)) {
        simulationEngine.shutdown();
        return false;
    }
    const SampledSurfacePoint afterPathD =
        sampleSurfaceStateAtPlanetDirection(worldState, simulationEngine, pathDStates, 0U, editSiteDirection);
    if (!afterPathD.isValid ||
        std::abs(afterPathD.bedrockElevationMeters - expectedPausedEdit.bedrockElevationMeters) > 0.15 ||
        std::abs(afterPathD.temperatureKelvin - expectedPausedEdit.temperatureKelvin) > 5.0 ||
        afterPathD.materialSlot != expectedPausedEdit.materialSlot) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#113 paused Path D offset landing): bed=%.3f (exp %.3f) T=%.2f (exp %.2f) mat=%u (exp %u)\n",
            afterPathD.bedrockElevationMeters,
            expectedPausedEdit.bedrockElevationMeters,
            afterPathD.temperatureKelvin,
            expectedPausedEdit.temperatureKelvin,
            afterPathD.materialSlot,
            expectedPausedEdit.materialSlot
        );
        simulationEngine.shutdown();
        return false;
    }

    // (e) Elapsed simulation time while away beyond D3: fly > 40 km away, run +1 year radiative cooling
    //     + 12 live physics frames, then fly BACK via a different route -> hot 1950 K molten Granite patch
    //     MUST cool physically below solidus and crystallize into solid Granite (slot 12), while bedrock
    //     raise remains +18 m (NOT duplicated!).
    const auto elapsedDetourOne = sphere::computeDirectionFromGeographicDegrees(89.20, 35.0);
    const auto elapsedDetourTwo = sphere::computeDirectionFromGeographicDegrees(89.20, 145.0);
    flyContinuouslyToPlanetDirection(graphicsDevice, simulationEngine, worldState, elapsedDetourOne, 4000.0);
    {
        SDL_GPUCommandBuffer* jumpCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        simulationEngine.dispatchRadiativeTimeJump(jumpCommandBuffer, worldState, 365.25 * 86400.0);
        SDL_SubmitGPUCommandBuffer(jumpCommandBuffer);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    worldState.isSimulationPaused = false;
    for (int stepIndex = 0; stepIndex < 12; ++stepIndex) {
        stepEngineDesktopOrder(graphicsDevice, simulationEngine, worldState, 0.016);
    }
    worldState.isSimulationPaused = true;

    flyContinuouslyToPlanetDirection(graphicsDevice, simulationEngine, worldState, elapsedDetourTwo, 4000.0);
    flyContinuouslyToPlanetDirection(graphicsDevice, simulationEngine, worldState, editSiteDirection, 1500.0);

    std::vector<engine::gpu::GpuSurfaceCellState> evolvedReturnStates;
    if (!simulationEngine.downloadActiveSurfaceStates(evolvedReturnStates)) {
        simulationEngine.shutdown();
        return false;
    }
    const SampledSurfacePoint afterElapsedFlight =
        sampleSurfaceStateAtPlanetDirection(worldState, simulationEngine, evolvedReturnStates, 0U, editSiteDirection);
    const double evolvedBedrockRaise =
        afterElapsedFlight.bedrockElevationMeters - baselineAtEdit.bedrockElevationMeters;
    const bool cooledPhysically =
        afterElapsedFlight.temperatureKelvin < (expectedPausedEdit.temperatureKelvin - 50.0) &&
        afterElapsedFlight.temperatureKelvin > 200.0;
    if (!afterElapsedFlight.isValid ||
        !cooledPhysically ||
        std::abs(evolvedBedrockRaise - 18.0) > 0.20 ||
        afterElapsedFlight.materialSlot != overrideSolidSlot) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#113 elapsed-time flight return): raise=%.3f m (exp 18.0) T=%.2f K (from %.2f K) mat=%u (exp %u)\n",
            evolvedBedrockRaise,
            afterElapsedFlight.temperatureKelvin,
            expectedPausedEdit.temperatureKelvin,
            afterElapsedFlight.materialSlot,
            overrideSolidSlot
        );
        simulationEngine.shutdown();
        return false;
    }

    // (f) Repeated revisit (fly beyond D3 and back AGAIN, plus orbital return) -> ZERO duplication!
    flyContinuouslyToPlanetDirection(graphicsDevice, simulationEngine, worldState, elapsedDetourOne, 4000.0);
    flyContinuouslyToPlanetDirection(graphicsDevice, simulationEngine, worldState, editSiteDirection, 1500.0);

    std::vector<engine::gpu::GpuSurfaceCellState> repeatedFlightStates;
    if (!simulationEngine.downloadActiveSurfaceStates(repeatedFlightStates)) {
        simulationEngine.shutdown();
        return false;
    }
    const SampledSurfacePoint afterRepeatedFlight =
        sampleSurfaceStateAtPlanetDirection(worldState, simulationEngine, repeatedFlightStates, 0U, editSiteDirection);
    if (!afterRepeatedFlight.isValid ||
        std::abs(afterRepeatedFlight.bedrockElevationMeters - afterElapsedFlight.bedrockElevationMeters) > 0.10 ||
        std::abs(afterRepeatedFlight.temperatureKelvin - afterElapsedFlight.temperatureKelvin) > 2.0 ||
        afterRepeatedFlight.materialSlot != afterElapsedFlight.materialSlot) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#113 repeated flight revisit duplication): bed=%.3f (prev %.3f) T=%.2f (prev %.2f) mat=%u (prev %u)\n",
            afterRepeatedFlight.bedrockElevationMeters,
            afterElapsedFlight.bedrockElevationMeters,
            afterRepeatedFlight.temperatureKelvin,
            afterElapsedFlight.temperatureKelvin,
            afterRepeatedFlight.materialSlot,
            afterElapsedFlight.materialSlot
        );
        simulationEngine.shutdown();
        return false;
    }

    // Also verify orbital return after elapsed time matches evolved state with zero duplication.
    if (!landAndSettle(orbitalDetourA) || !landAndSettle(editSiteDirection)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#113 post-elapsed orbital revisit failed)\n");
        simulationEngine.shutdown();
        return false;
    }
    std::vector<engine::gpu::GpuSurfaceCellState> postElapsedOrbitalStates;
    if (!simulationEngine.downloadActiveSurfaceStates(postElapsedOrbitalStates)) {
        simulationEngine.shutdown();
        return false;
    }
    const SampledSurfacePoint afterPostElapsedOrbital = sampleSurfaceStateAtPlanetDirection(
        worldState, simulationEngine, postElapsedOrbitalStates, 0U, editSiteDirection
    );
    simulationEngine.shutdown();

    if (!afterPostElapsedOrbital.isValid ||
        std::abs(afterPostElapsedOrbital.bedrockElevationMeters - afterElapsedFlight.bedrockElevationMeters) > 0.15 ||
        std::abs(afterPostElapsedOrbital.temperatureKelvin - afterElapsedFlight.temperatureKelvin) > 5.0 ||
        afterPostElapsedOrbital.materialSlot != afterElapsedFlight.materialSlot) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#113 post-elapsed orbital revisit): bed=%.3f (exp %.3f) T=%.2f (exp %.2f) mat=%u (exp %u)\n",
            afterPostElapsedOrbital.bedrockElevationMeters,
            afterElapsedFlight.bedrockElevationMeters,
            afterPostElapsedOrbital.temperatureKelvin,
            afterElapsedFlight.temperatureKelvin,
            afterPostElapsedOrbital.materialSlot,
            afterElapsedFlight.materialSlot
        );
        return false;
    }

    std::printf(
        "[test-gpu] #113 local persistence PASS: paused(flightRot=%.1fdeg,PathA,PathB,PathD raise=+%.2fm) | elapsed+1y(T=%.1f->%.1fK,mat=%u) | repeatedRevisit(dBed=%.4fm,dT=%.2fK)=ZERO_DUP\n",
        flightReturnRotationDegrees,
        initialBedrockRaise,
        expectedPausedEdit.temperatureKelvin,
        afterElapsedFlight.temperatureKelvin,
        afterElapsedFlight.materialSlot,
        std::abs(afterRepeatedFlight.bedrockElevationMeters - afterElapsedFlight.bedrockElevationMeters),
        std::abs(afterRepeatedFlight.temperatureKelvin - afterElapsedFlight.temperatureKelvin)
    );

    // 4. Pass 3 clean-head review regression suite:
    //    (a) Two distinct local edits 100 m apart (+ third 500 m away) survive > D3 flight in D0 (Finding 2).
    //    (b) Bit-exact Path A & Path B cells + boundary ledger on a modified region + Path A post-cache
    //        paused edit after shifts without deadlock (Findings 3 & 4).
    //    (c) Orbital macro time-warp (+100 y) cools a 1950 K edit physically instead of reheating (Finding 5).
    //    (d) Cancelled live shift command buffer rollback still composites persistent site on retry (Finding 6).
    //    (e) Shift-history compaction stays O(1) bounded during long flight after a local edit (Finding 7).
    {
        engine::world::SimulationWorldState regressionWorld{};
        render::simulation::GpuSimulationEngine regressionEngine;
        if (!prepareSolidifiedCrustWorld(graphicsDevice, regressionWorld, regressionEngine)) {
            regressionEngine.shutdown();
            return false;
        }

        auto landAndSettleRegression = [&](const math::Vector3Double& targetDirection) -> bool {
            engine::world::switchActiveViewMode(regressionWorld, engine::camera::ViewMode::OrbitalGlobe);
            engine::world::landAtPlanetDirection(regressionWorld, targetDirection);
            regressionEngine.preparePendingSurfaceTransition(regressionWorld);
            int guardFrames = 0;
            while (regressionEngine.isSurfaceTransitionInProgress() && guardFrames < 400) {
                stepEngineDesktopOrder(graphicsDevice, regressionEngine, regressionWorld, 0.016);
                ++guardFrames;
            }
            return !regressionEngine.isSurfaceTransitionInProgress() &&
                   regressionWorld.activeViewMode == engine::camera::ViewMode::SurfaceVoxels;
        };

        const auto baseSiteDirection = sphere::computeDirectionFromGeographicDegrees(12.0, -40.0);
        if (!landAndSettleRegression(baseSiteDirection)) {
            regressionEngine.shutdown();
            return false;
        }
        const auto baseAnchor = regressionWorld.surfaceAnchor;
        const auto secondEditDirection = engine::voxel::convertLocalOffsetToPlanetDirection(baseAnchor, 100.0, 0.0);
        const auto thirdEditDirection = engine::voxel::convertLocalOffsetToPlanetDirection(baseAnchor, 500.0, 0.0);

        // Apply first edit at baseSiteDirection (+14 m, 1950 K molten Granite).
        std::vector<engine::gpu::GpuSurfaceCellState> preEditStates;
        if (!regressionEngine.downloadActiveSurfaceStates(preEditStates)) {
            regressionEngine.shutdown();
            return false;
        }
        const SampledSurfacePoint baselineFirst = sampleSurfaceStateAtPlanetDirection(
            regressionWorld, regressionEngine, preEditStates, 0U, baseSiteDirection
        );

        const std::uint32_t regressionSolidSlot =
            (baselineFirst.materialSlot == graniteSlot) ? basaltSlot : graniteSlot;
        const std::uint32_t regressionMoltenSlot = regressionSolidSlot | 64U;

        engine::voxel::SurfaceLocalModification firstModification{};
        firstModification.centerUnitDirection = baseSiteDirection;
        firstModification.radiusMeters = 10.0;
        firstModification.bedrockElevationDeltaMeters = 14.0f;
        firstModification.overrideTemperatureKelvin = 1950.0f;
        firstModification.overrideGpuMaterialIndex = static_cast<float>(regressionMoltenSlot);
        if (!regressionEngine.applyLocalSurfaceModification(regressionWorld, firstModification)) {
            std::fprintf(stderr, "[test-gpu] FAILED (#113 regression first edit)\n");
            regressionEngine.shutdown();
            return false;
        }

        // Capture exact cells + boundary ledger for Path A / Path B bit-exactness check (Finding 3).
        std::vector<engine::gpu::GpuSurfaceCellState> exactModifiedStates;
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> exactModifiedLedger{};
        if (!regressionEngine.downloadActiveSurfaceStates(exactModifiedStates) ||
            !regressionEngine.downloadSurfaceBoundaryLedger(exactModifiedLedger)) {
            regressionEngine.shutdown();
            return false;
        }

        // Path A cache hit must be 100% bit-exact in both cells and boundary ledger.
        const auto detourOrbital = sphere::computeDirectionFromGeographicDegrees(-40.0, 80.0);
        if (!landAndSettleRegression(detourOrbital) || !landAndSettleRegression(baseSiteDirection)) {
            std::fprintf(stderr, "[test-gpu] FAILED (#113 regression Path A settle)\n");
            regressionEngine.shutdown();
            return false;
        }
        std::vector<engine::gpu::GpuSurfaceCellState> pathABitExactStates;
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> pathABitExactLedger{};
        if (!regressionEngine.downloadActiveSurfaceStates(pathABitExactStates) ||
            !regressionEngine.downloadSurfaceBoundaryLedger(pathABitExactLedger)) {
            regressionEngine.shutdown();
            return false;
        }
        const bool pathACellsBitExact =
            (exactModifiedStates.size() == pathABitExactStates.size()) &&
            (std::memcmp(
                 exactModifiedStates.data(),
                 pathABitExactStates.data(),
                 exactModifiedStates.size() * sizeof(engine::gpu::GpuSurfaceCellState)
             ) == 0);
        const bool pathALedgerBitExact =
            (std::memcmp(exactModifiedLedger.data(), pathABitExactLedger.data(), sizeof(exactModifiedLedger)) == 0);
        if (!pathACellsBitExact || !pathALedgerBitExact) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#113 Finding 3 Path A bit-exactness): cells=%d ledger=%d\n",
                pathACellsBitExact ? 1 : 0,
                pathALedgerBitExact ? 1 : 0
            );
            regressionEngine.shutdown();
            return false;
        }

        // Evict and return via Path B: must also preserve exact cells and boundary ledger.
        for (int evictionIndex = 0; evictionIndex < 5; ++evictionIndex) {
            const auto evictionDirection = sphere::computeDirectionFromGeographicDegrees(
                -50.0 + 12.0 * static_cast<double>(evictionIndex),
                100.0 + 40.0 * static_cast<double>(evictionIndex)
            );
            if (!landAndSettleRegression(evictionDirection)) {
                regressionEngine.shutdown();
                return false;
            }
        }
        if (!landAndSettleRegression(baseSiteDirection)) {
            std::fprintf(stderr, "[test-gpu] FAILED (#113 regression Path B settle)\n");
            regressionEngine.shutdown();
            return false;
        }
        std::vector<engine::gpu::GpuSurfaceCellState> pathBBitExactStates;
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> pathBBitExactLedger{};
        if (!regressionEngine.downloadActiveSurfaceStates(pathBBitExactStates) ||
            !regressionEngine.downloadSurfaceBoundaryLedger(pathBBitExactLedger)) {
            regressionEngine.shutdown();
            return false;
        }
        const bool pathBCellsBitExact =
            (exactModifiedStates.size() == pathBBitExactStates.size()) &&
            (std::memcmp(
                 exactModifiedStates.data(),
                 pathBBitExactStates.data(),
                 exactModifiedStates.size() * sizeof(engine::gpu::GpuSurfaceCellState)
             ) == 0);
        const bool pathBLedgerBitExact =
            (std::memcmp(exactModifiedLedger.data(), pathBBitExactLedger.data(), sizeof(exactModifiedLedger)) == 0);
        if (!pathBCellsBitExact || !pathBLedgerBitExact) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#113 Finding 3 Path B bit-exactness): cells=%d ledger=%d\n",
                pathBCellsBitExact ? 1 : 0,
                pathBLedgerBitExact ? 1 : 0
            );
            regressionEngine.shutdown();
            return false;
        }

        // Finding 2 + Finding 4: fly +100 m east (creating appliedShiftCount > 0), apply Edit 2 (+20 m, solid Granite),
        // fly +400 m east, apply Edit 3 (+22 m, solid Granite), verify Path A return with post-cache paused edit
        // does not deadlock, and verify all 3 edits survive > 25 km flight beyond D3 in Domain 0.
        flyContinuouslyToPlanetDirection(graphicsDevice, regressionEngine, regressionWorld, secondEditDirection, 50.0);
        std::vector<engine::gpu::GpuSurfaceCellState> preSecondEditStates;
        if (!regressionEngine.downloadActiveSurfaceStates(preSecondEditStates)) {
            regressionEngine.shutdown();
            return false;
        }
        const SampledSurfacePoint baselineSecond = sampleSurfaceStateAtPlanetDirection(
            regressionWorld, regressionEngine, preSecondEditStates, 0U, secondEditDirection
        );
        engine::voxel::SurfaceLocalModification secondModification{};
        secondModification.centerUnitDirection = secondEditDirection;
        secondModification.radiusMeters = 8.0;
        secondModification.bedrockElevationDeltaMeters = 20.0f;
        secondModification.overrideTemperatureKelvin = 900.0f;
        secondModification.overrideGpuMaterialIndex = static_cast<float>(overrideSolidSlot);
        if (!regressionEngine.applyLocalSurfaceModification(regressionWorld, secondModification)) {
            regressionEngine.shutdown();
            return false;
        }
        // Cache this shifted anchor via Path A detour, then return and apply a paused modification after shifts (Finding 4).
        if (!landAndSettleRegression(detourOrbital) || !landAndSettleRegression(secondEditDirection)) {
            std::fprintf(stderr, "[test-gpu] FAILED (#113 Finding 4 Path A after shifts)\n");
            regressionEngine.shutdown();
            return false;
        }

        flyContinuouslyToPlanetDirection(graphicsDevice, regressionEngine, regressionWorld, thirdEditDirection, 100.0);
        std::vector<engine::gpu::GpuSurfaceCellState> preThirdEditStates;
        if (!regressionEngine.downloadActiveSurfaceStates(preThirdEditStates)) {
            regressionEngine.shutdown();
            return false;
        }
        const SampledSurfacePoint baselineThird = sampleSurfaceStateAtPlanetDirection(
            regressionWorld, regressionEngine, preThirdEditStates, 0U, thirdEditDirection
        );
        engine::voxel::SurfaceLocalModification thirdModification{};
        thirdModification.centerUnitDirection = thirdEditDirection;
        thirdModification.radiusMeters = 8.0;
        thirdModification.bedrockElevationDeltaMeters = 22.0f;
        thirdModification.overrideTemperatureKelvin = 920.0f;
        thirdModification.overrideGpuMaterialIndex = static_cast<float>(overrideSolidSlot);
        if (!regressionEngine.applyLocalSurfaceModification(regressionWorld, thirdModification)) {
            regressionEngine.shutdown();
            return false;
        }

        // Finding 7: long continuous flight > 40 km (> 100 shifts beyond D3) after local edits -> O(1) bounded history.
        const auto farFlightWaypoint = sphere::computeDirectionFromGeographicDegrees(12.45, -40.0);
        flyContinuouslyToPlanetDirection(graphicsDevice, regressionEngine, regressionWorld, farFlightWaypoint, 350.0);
        const std::size_t retainedBytesAfterLongFlight = regressionEngine.retainedShiftHistoryBytes();
        if (retainedBytesAfterLongFlight > 1024U * 1024U) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#113 Finding 7 shift-history compaction): retained=%zu bytes (> 1 MiB)\n",
                retainedBytesAfterLongFlight
            );
            regressionEngine.shutdown();
            return false;
        }

        // Finding 6: fly back to ~40 m from secondEditDirection, queue a live shift onto secondEditDirection,
        // CANCEL the frame command buffer, verify retry still composites secondEditDirection cleanly!
        const auto approachSecondDirection = engine::voxel::convertLocalOffsetToPlanetDirection(baseAnchor, 140.0, 0.0);
        flyContinuouslyToPlanetDirection(graphicsDevice, regressionEngine, regressionWorld, approachSecondDirection, 2500.0);
        engine::world::moveSurfaceCameraAndReanchor(regressionWorld, -40.0f, 0.0f, 0.0f);
        {
            SDL_GPUCommandBuffer* cancelledCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            regressionEngine.dispatchFrameSimulation(
                cancelledCommandBuffer,
                regressionWorld,
                0.0,
                glm::vec3{0.0f, 5.0f, 0.0f},
                glm::vec3{0.0f, -1.0f, 0.0f},
                false
            );
            SDL_CancelGPUCommandBuffer(cancelledCommandBuffer);
            regressionEngine.trackSubmittedFence(nullptr, false, &regressionWorld);
        }
        // Retry the rolled-back shift on a real submitted command buffer.
        {
            SDL_GPUCommandBuffer* retryCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            regressionEngine.dispatchFrameSimulation(
                retryCommandBuffer,
                regressionWorld,
                0.0,
                glm::vec3{0.0f, 5.0f, 0.0f},
                glm::vec3{0.0f, -1.0f, 0.0f},
                false
            );
            SDL_GPUFence* retryFence = SDL_SubmitGPUCommandBufferAndAcquireFence(retryCommandBuffer);
            regressionEngine.trackSubmittedFence(retryFence, false);
            regressionEngine.pollCompletedReadbacks(regressionWorld, true);
        }

        std::vector<engine::gpu::GpuSurfaceCellState> afterRetrySecondStates;
        if (!regressionEngine.downloadActiveSurfaceStates(afterRetrySecondStates)) {
            regressionEngine.shutdown();
            return false;
        }
        const SampledSurfacePoint recoveredSecond = sampleSurfaceStateAtPlanetDirection(
            regressionWorld, regressionEngine, afterRetrySecondStates, 0U, secondEditDirection
        );
        const double secondRaiseMeters =
            recoveredSecond.bedrockElevationMeters - baselineSecond.bedrockElevationMeters;
        if (!recoveredSecond.isValid ||
            std::abs(secondRaiseMeters - 20.0) > 0.25 ||
            recoveredSecond.materialSlot != overrideSolidSlot) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#113 Finding 2/6 second 100m edit + rollback retry): raise=%.3f m (exp 20.0) mat=%u (exp %u)\n",
                secondRaiseMeters,
                recoveredSecond.materialSlot,
                overrideSolidSlot
            );
            regressionEngine.shutdown();
            return false;
        }

        // Also verify Edit 3 (500 m away) survived in Domain 0 upon revisit.
        flyContinuouslyToPlanetDirection(graphicsDevice, regressionEngine, regressionWorld, thirdEditDirection, 200.0);
        std::vector<engine::gpu::GpuSurfaceCellState> afterReturnThirdStates;
        if (!regressionEngine.downloadActiveSurfaceStates(afterReturnThirdStates)) {
            regressionEngine.shutdown();
            return false;
        }
        const SampledSurfacePoint recoveredThird = sampleSurfaceStateAtPlanetDirection(
            regressionWorld, regressionEngine, afterReturnThirdStates, 0U, thirdEditDirection
        );
        const double thirdRaiseMeters =
            recoveredThird.bedrockElevationMeters - baselineThird.bedrockElevationMeters;
        if (!recoveredThird.isValid ||
            std::abs(thirdRaiseMeters - 22.0) > 0.25 ||
            recoveredThird.materialSlot != overrideSolidSlot) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#113 Finding 2 third 500m edit): raise=%.3f m (exp 22.0) mat=%u (exp %u)\n",
                thirdRaiseMeters,
                recoveredThird.materialSlot,
                overrideSolidSlot
            );
            regressionEngine.shutdown();
            return false;
        }

        // Finding 5: switch to OrbitalGlobe, run +100 years orbital macro time-warp via dispatchOrbitalTimeWarpBudget,
        // land back at baseSiteDirection -> 1950 K molten Granite edit MUST cool physically (< 1200 K, solid Granite 12)
        // instead of reheating back to 1950 K!
        engine::world::switchActiveViewMode(regressionWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::queueOrbitalTimeWarpDuration(regressionWorld, 100.0 * 365.25 * 86400.0);
        int warpGuardFrames = 0;
        while (engine::world::remainingOrbitalTimeJumpSeconds(regressionWorld) > 1.0e-6 && warpGuardFrames < 600) {
            SDL_GPUCommandBuffer* warpCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            regressionEngine.dispatchOrbitalTimeWarpBudget(warpCommandBuffer, regressionWorld, 16U);
            SDL_GPUFence* warpFence = SDL_SubmitGPUCommandBufferAndAcquireFence(warpCommandBuffer);
            regressionEngine.trackSubmittedFence(warpFence, false);
            regressionEngine.pollCompletedReadbacks(regressionWorld, true);
            ++warpGuardFrames;
        }
        if (!landAndSettleRegression(baseSiteDirection)) {
            std::fprintf(stderr, "[test-gpu] FAILED (#113 Finding 5 post-orbital-warp landing)\n");
            regressionEngine.shutdown();
            return false;
        }
        std::vector<engine::gpu::GpuSurfaceCellState> postOrbitalWarpStates;
        if (!regressionEngine.downloadActiveSurfaceStates(postOrbitalWarpStates)) {
            regressionEngine.shutdown();
            return false;
        }
        const SampledSurfacePoint afterOrbitalWarpFirst = sampleSurfaceStateAtPlanetDirection(
            regressionWorld, regressionEngine, postOrbitalWarpStates, 0U, baseSiteDirection
        );
        const double postWarpRaiseMeters =
            afterOrbitalWarpFirst.bedrockElevationMeters - baselineFirst.bedrockElevationMeters;
        regressionEngine.shutdown();

        if (!afterOrbitalWarpFirst.isValid ||
            afterOrbitalWarpFirst.temperatureKelvin >= 1200.0 ||
            afterOrbitalWarpFirst.temperatureKelvin <= 100.0 ||
            afterOrbitalWarpFirst.materialSlot != regressionSolidSlot ||
            std::abs(postWarpRaiseMeters - 14.0) > 0.35) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#113 Finding 5 orbital macro-warp physical cooling): T=%.2f K (exp <1200 K) mat=%u (exp %u) raise=%.3f m (exp 14.0)\n",
                afterOrbitalWarpFirst.temperatureKelvin,
                afterOrbitalWarpFirst.materialSlot,
                regressionSolidSlot,
                postWarpRaiseMeters
            );
            return false;
        }

        std::printf(
            "[test-gpu] #113 Pass 3 regressions PASS: pathA/B_bitExact=1 | 100m/500m_edits=(+%.2fm,+%.2fm) | rollbackRetry=1 | compactedHistory=%zuB | orbitalWarp+100y(T=%.1fK,mat=%u)\n",
            secondRaiseMeters,
            thirdRaiseMeters,
            retainedBytesAfterLongFlight,
            afterOrbitalWarpFirst.temperatureKelvin,
            afterOrbitalWarpFirst.materialSlot
        );
    }

    // 5. Pass 3 Round 2 regression (Finding 1):
    //    Region R1 visited + shifted onto P at event=0 -> depart to R2 -> advance 6 simulation events ->
    //    commit Mod1 (+12 m) and clustered Mod2 (+6 m, 4 m east) on P at event=6 -> evict R1 from LRU cache ->
    //    return to R1 via Path B -> replay of shift at event=0 must NOT prematurely materialize unmodified future
    //    site; BOTH Mod1 and clustered Mod2 must survive on R1 at arrival!
    {
        engine::world::SimulationWorldState futureModWorld{};
        render::simulation::GpuSimulationEngine futureModEngine;
        if (!prepareSolidifiedCrustWorld(graphicsDevice, futureModWorld, futureModEngine)) {
            futureModEngine.shutdown();
            return false;
        }
        auto landAndSettleFuture = [&](const math::Vector3Double& targetDirection) -> bool {
            engine::world::switchActiveViewMode(futureModWorld, engine::camera::ViewMode::OrbitalGlobe);
            engine::world::landAtPlanetDirection(futureModWorld, targetDirection);
            futureModEngine.preparePendingSurfaceTransition(futureModWorld);
            int guardFrames = 0;
            while (futureModEngine.isSurfaceTransitionInProgress() && guardFrames < 400) {
                stepEngineDesktopOrder(graphicsDevice, futureModEngine, futureModWorld, 0.016);
                ++guardFrames;
            }
            return !futureModEngine.isSurfaceTransitionInProgress() &&
                   futureModWorld.activeViewMode == engine::camera::ViewMode::SurfaceVoxels;
        };

        const auto regionOneStart = sphere::computeDirectionFromGeographicDegrees(25.0, 60.0);
        if (!landAndSettleFuture(regionOneStart)) {
            futureModEngine.shutdown();
            return false;
        }
        const auto shiftedPointDirection =
            engine::voxel::convertLocalOffsetToPlanetDirection(futureModWorld.surfaceAnchor, 12.0, 0.0);
        flyContinuouslyToPlanetDirection(graphicsDevice, futureModEngine, futureModWorld, shiftedPointDirection, 12.0);
        const auto shiftedPointAnchor = futureModWorld.surfaceAnchor;
        const auto clusteredPointDirection =
            engine::voxel::convertLocalOffsetToPlanetDirection(shiftedPointAnchor, 4.0, 0.0);

        std::vector<engine::gpu::GpuSurfaceCellState> baselineFutureStates;
        if (!futureModEngine.downloadActiveSurfaceStates(baselineFutureStates)) {
            futureModEngine.shutdown();
            return false;
        }
        const SampledSurfacePoint baselinePoint = sampleSurfaceStateAtPlanetDirection(
            futureModWorld, futureModEngine, baselineFutureStates, 0U, shiftedPointDirection
        );

        // Depart R1 to distant R2, advance 6 live simulation steps, then land 8 m away from shiftedPointDirection
        // and apply Mod1 (+12 m) + clustered Mod2 (+6 m) at event > 0.
        const auto distantRegionTwo = sphere::computeDirectionFromGeographicDegrees(-25.0, -110.0);
        if (!landAndSettleFuture(distantRegionTwo)) {
            futureModEngine.shutdown();
            return false;
        }
        futureModWorld.isSimulationPaused = false;
        for (int stepIndex = 0; stepIndex < 6; ++stepIndex) {
            stepEngineDesktopOrder(graphicsDevice, futureModEngine, futureModWorld, 0.016);
        }
        futureModWorld.isSimulationPaused = true;

        const auto externalLandingDirection =
            engine::voxel::convertLocalOffsetToPlanetDirection(shiftedPointAnchor, 8.0, 0.0);
        if (!landAndSettleFuture(externalLandingDirection)) {
            futureModEngine.shutdown();
            return false;
        }
        engine::voxel::SurfaceLocalModification futureModificationOne{};
        futureModificationOne.centerUnitDirection = shiftedPointDirection;
        futureModificationOne.radiusMeters = 8.0;
        futureModificationOne.bedrockElevationDeltaMeters = 12.0f;
        futureModificationOne.overrideTemperatureKelvin = 850.0f;
        futureModificationOne.overrideGpuMaterialIndex = static_cast<float>(overrideSolidSlot);
        engine::voxel::SurfaceLocalModification futureModificationTwo{};
        futureModificationTwo.centerUnitDirection = clusteredPointDirection;
        futureModificationTwo.radiusMeters = 6.0;
        futureModificationTwo.bedrockElevationDeltaMeters = 6.0f;
        futureModificationTwo.overrideTemperatureKelvin = 850.0f;
        futureModificationTwo.overrideGpuMaterialIndex = static_cast<float>(overrideSolidSlot);
        if (!futureModEngine.applyLocalSurfaceModification(futureModWorld, futureModificationOne) ||
            !futureModEngine.applyLocalSurfaceModification(futureModWorld, futureModificationTwo)) {
            futureModEngine.shutdown();
            return false;
        }

        // Evict R1 from the 4-slot RAM LRU cache and revisit R1 via Path B.
        for (int evictionIndex = 0; evictionIndex < 5; ++evictionIndex) {
            const auto evictionDirection = sphere::computeDirectionFromGeographicDegrees(
                -45.0 + 10.0 * static_cast<double>(evictionIndex),
                -60.0 + 45.0 * static_cast<double>(evictionIndex)
            );
            if (!landAndSettleFuture(evictionDirection)) {
                futureModEngine.shutdown();
                return false;
            }
        }
        if (!landAndSettleFuture(shiftedPointDirection)) {
            std::fprintf(stderr, "[test-gpu] FAILED (#113 Round 2 Finding 1 Path B revisit did not settle)\n");
            futureModEngine.shutdown();
            return false;
        }
        std::vector<engine::gpu::GpuSurfaceCellState> afterFuturePathBStates;
        if (!futureModEngine.downloadActiveSurfaceStates(afterFuturePathBStates)) {
            futureModEngine.shutdown();
            return false;
        }
        const SampledSurfacePoint recoveredFuturePoint = sampleSurfaceStateAtPlanetDirection(
            futureModWorld, futureModEngine, afterFuturePathBStates, 0U, shiftedPointDirection
        );
        const double totalCombinedRaiseMeters =
            recoveredFuturePoint.bedrockElevationMeters - baselinePoint.bedrockElevationMeters;
        futureModEngine.shutdown();

        if (!recoveredFuturePoint.isValid ||
            std::abs(totalCombinedRaiseMeters - 18.0) > 0.30 ||
            recoveredFuturePoint.materialSlot != overrideSolidSlot) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#113 Round 2 Finding 1 future+clustered Path B): combinedRaise=%.3f m (exp 18.0) mat=%u (exp %u)\n",
                totalCombinedRaiseMeters,
                recoveredFuturePoint.materialSlot,
                overrideSolidSlot
            );
            return false;
        }
        std::printf(
            "[test-gpu] #113 Pass 3 Round 2 regression PASS: future+clustered Path B combinedRaise=+%.2f m mat=%u\n",
            totalCombinedRaiseMeters,
            recoveredFuturePoint.materialSlot
        );
    }

    return true;
}

} // namespace derivean::application::test
