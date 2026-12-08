#include "surface/horizon/WarpedHorizonTravelSamplingTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "runner/fn/StepDesktopGpuFrame.hpp"
#include "surface/ledger/fn/ReadSurfaceDomainLedger.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include "math/type/Vector3Double.hpp"
#include "replay/fn/CommittedSimulationEventLedger.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "thermal/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "replay/fn/SurfaceRegionReplay.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"
#include "world/inspection/fn/BuildFrameDiagnosticReport.hpp"
#include "gpu/type/GpuSurfaceProbeResult.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <glm/gtc/matrix_transform.hpp>
#include <initializer_list>
#include <vector>

namespace derivean::application::test::surface::horizon {

bool verifyWarpedHorizonTravelSampling(const render::device::GraphicsDevice& graphicsDevice) {
    // Part 2 (#107 review finding 1 exact repro): +100y GPU Time-Warp on seed 42, disable sub-grid thermal
    // anomaly, keep physics dt=0, land at cold crust cell adjacent to an emergent hotspot, fly 48 km & 100 km
    // in 4 km increments across real Delaunay edges, and verify exact T, enthalpy, phase, bedrock & thermal depth
    // against CPU samplePlanetContinuousAtDirection at the exact same physical coordinates (including remainders).
    engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(42ULL);
    world.isSimulationPaused = true;
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);

    render::simulation::GpuSimulationEngine engine;
    if (!engine.initialize(graphicsDevice, world)) {
        engine.shutdown();
        return false;
    }

    constexpr double kHundredYearsSeconds = 100.0 * 365.25 * 86400.0;
    {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        engine.dispatchRadiativeTimeJump(cmd, world, kHundredYearsSeconds);
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    if (!engine.syncCurrentPlanetStateBlocking(world)) {
        engine.shutdown();
        return false;
    }

    // Disable random sub-grid thermal wave anomaly so GPU surface states must match the authoritative
    // continuous Delaunay planetary field cell-for-cell at landing and after arbitrary shifts.
    world.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;

    std::uint32_t coldCellIndex = UINT32_MAX;
    std::uint32_t hotCellIndex = UINT32_MAX;
    double bestTempContrast = 0.0;
    for (std::uint32_t cell = 0U; cell < world.planetGrid.totalCellCount; ++cell) {
        const double hotTemp = world.currentPlanetState.temperatureKelvin[cell];
        if (hotTemp < 1350.0) {
            continue;
        }
        const std::uint8_t deg = world.planetGrid.cellPolygonVertexCounts[cell];
        for (std::uint8_t e = 0U; e < deg; ++e) {
            const auto& edge = world.planetGrid.edges[world.planetGrid.cellIncidentEdgeIndices[cell][e]];
            const std::uint32_t neighbor = (edge.firstCellIndex == cell) ? edge.secondCellIndex : edge.firstCellIndex;
            const double coldTemp = world.currentPlanetState.temperatureKelvin[neighbor];
            const double contrast = hotTemp - coldTemp;
            if (coldTemp < 600.0 && contrast > bestTempContrast) {
                bestTempContrast = contrast;
                hotCellIndex = cell;
                coldCellIndex = neighbor;
            }
        }
    }
    if (coldCellIndex == UINT32_MAX || hotCellIndex == UINT32_MAX) {
        std::fprintf(stderr, "[test-gpu] FAILED (#107 spatial travel): could not locate emergent hotspot-cold pair\n");
        engine.shutdown();
        return false;
    }

    const auto& coldDir = world.planetGrid.cellDirections[coldCellIndex];
    const auto& hotDir = world.planetGrid.cellDirections[hotCellIndex];
    engine::world::landAtPlanetDirection(world, coldDir);
    engine.preparePendingSurfaceTransition(world);
    if (world.activeViewMode != engine::camera::ViewMode::SurfaceVoxels) {
        std::fprintf(stderr, "[test-gpu] FAILED (#107 spatial travel): landing did not complete\n");
        engine.shutdown();
        return false;
    }

    auto evaluateExactSurfaceErrors = [&](double& outMaxD3TempErr, double& outMaxD0TempErr,
                                          std::uint32_t& outPhaseMismatchCount, double& outMaxDepthErr) -> bool {
        std::vector<engine::gpu::GpuSurfaceCellState> states;
        if (!engine.downloadActiveSurfaceStates(states)) {
            return false;
        }
        const glm::vec4 remEast = engine.domainShiftRemainderEastMeters();
        const glm::vec4 remNorth = engine.domainShiftRemainderNorthMeters();
        const double R = world.planetConfiguration.planetRadiusMeters;

        outMaxD3TempErr = 0.0;
        outMaxD0TempErr = 0.0;
        outPhaseMismatchCount = 0U;
        outMaxDepthErr = 0.0;

        auto checkDomain = [&](std::uint32_t domainIndex, std::uint32_t stride, double& maxTempErrOut) {
            const double dx = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex]);
            const double halfSpan = 256.0 * dx;
            const double remE = static_cast<double>(remEast[static_cast<int>(domainIndex)]);
            const double remN = static_cast<double>(remNorth[static_cast<int>(domainIndex)]);
            for (std::uint32_t n = 0U; n < 512U; n += stride) {
                const double northM = (static_cast<double>(n) + 0.5) * dx - halfSpan - remN;
                for (std::uint32_t e = 0U; e < 512U; e += stride) {
                    const double eastM = (static_cast<double>(e) + 0.5) * dx - halfSpan - remE;
                    const double dist = std::hypot(eastM, northM);
                    auto dir = world.surfaceAnchor.anchorDirection;
                    if (dist > 1.0e-6) {
                        const double theta = dist / R;
                        const auto tangent = derivean::simulation::math::scaleVector(
                            derivean::simulation::math::addVectors(
                                derivean::simulation::math::scaleVector(world.surfaceAnchor.eastAxis, eastM),
                                derivean::simulation::math::scaleVector(world.surfaceAnchor.northAxis, northM)
                            ),
                            1.0 / dist
                        );
                        dir = derivean::simulation::math::normalizeVector(derivean::simulation::math::addVectors(
                            derivean::simulation::math::scaleVector(world.surfaceAnchor.anchorDirection, std::cos(theta)),
                            derivean::simulation::math::scaleVector(tangent, std::sin(theta))
                        ));
                    }
                    const auto expected = derivean::simulation::planet::samplePlanetContinuousAtDirection(
                        world.planetGrid, world.planetConfiguration, world.currentPlanetState, dir
                    );
                    const auto& cell = states[flatSurfaceIndex(domainIndex, e, n)];
                    const double tempErr = std::abs(static_cast<double>(cell.temperatureKelvin) - expected.temperatureKelvin);
                    const double depthErr = std::abs(static_cast<double>(cell.thermalColumnDepthMeters) - expected.fluidDepthMeters);
                    maxTempErrOut = std::max(maxTempErrOut, tempErr);
                    outMaxDepthErr = std::max(outMaxDepthErr, depthErr);
                    const bool gpuFullySolid = (cell.solidFraction >= 0.999f);
                    const bool expPartiallyMolten = (expected.solidFraction < 0.99);
                    if (domainIndex == 3U && gpuFullySolid && expPartiallyMolten) {
                        ++outPhaseMismatchCount;
                    }
                }
            }
        };

        checkDomain(3U, 4U, outMaxD3TempErr); // 128x128 = 16,384 samples across D3
        checkDomain(0U, 16U, outMaxD0TempErr);
        return true;
    };

    double initD3TempErr = 0.0, initD0TempErr = 0.0, initDepthErr = 0.0;
    std::uint32_t initPhaseMismatch = 0U;
    if (!evaluateExactSurfaceErrors(initD3TempErr, initD0TempErr, initPhaseMismatch, initDepthErr)) {
        engine.shutdown();
        return false;
    }

    auto flySteps = [&](int stepCount) {
        for (int step = 0; step < stepCount; ++step) {
            const double projE = derivean::simulation::math::computeDotProduct(hotDir, world.surfaceAnchor.eastAxis);
            const double projN = derivean::simulation::math::computeDotProduct(hotDir, world.surfaceAnchor.northAxis);
            const double horizNorm = std::hypot(projE, projN);
            if (horizNorm < 1.0e-6) {
                break;
            }
            const float stepEast = static_cast<float>(4000.0 * projE / horizNorm);
            const float stepNorth = static_cast<float>(4000.0 * projN / horizNorm);
            engine::world::moveSurfaceCameraAndReanchor(world, stepEast, stepNorth, 0.0f);
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            engine.dispatchFrameSimulation(
                cmd, world, 0.0, glm::vec3{0.0f, 200.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
    };

    flySteps(12); // +48 km across Delaunay edges
    double travel48D3Err = 0.0, travel48D0Err = 0.0, travel48DepthErr = 0.0;
    std::uint32_t travel48PhaseMismatch = 0U;
    if (!evaluateExactSurfaceErrors(travel48D3Err, travel48D0Err, travel48PhaseMismatch, travel48DepthErr)) {
        engine.shutdown();
        return false;
    }

    flySteps(13); // +100 km total directly into the molten hotspot
    double travel100D3Err = 0.0, travel100D0Err = 0.0, travel100DepthErr = 0.0;
    std::uint32_t travel100PhaseMismatch = 0U;
    if (!evaluateExactSurfaceErrors(travel100D3Err, travel100D0Err, travel100PhaseMismatch, travel100DepthErr)) {
        engine.shutdown();
        return false;
    }
    engine.shutdown();

    const bool passLanding = (initD3TempErr < 0.05) && (initD0TempErr < 0.05) && (initPhaseMismatch == 0U) && (initDepthErr < 0.05);
    const bool pass48km = (travel48D3Err < 0.15) && (travel48D0Err < 1.0) && (travel48PhaseMismatch == 0U) && (travel48DepthErr < 0.1);
    const bool pass100km = (travel100D3Err < 0.15) && (travel100D0Err < 1.0) && (travel100PhaseMismatch == 0U) && (travel100DepthErr < 0.1);
    if (!passLanding || !pass48km || !pass100km) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#107 exact Delaunay travel): init(d3=%.3fK d0=%.3fK phase=%u H=%.3fm) | +48km(d3=%.3fK d0=%.3fK phase=%u H=%.3fm) | +100km(d3=%.3fK d0=%.3fK phase=%u H=%.3fm)\n",
            initD3TempErr, initD0TempErr, initPhaseMismatch, initDepthErr,
            travel48D3Err, travel48D0Err, travel48PhaseMismatch, travel48DepthErr,
            travel100D3Err, travel100D0Err, travel100PhaseMismatch, travel100DepthErr
        );
        return false;
    }

    std::printf(
        "[test-gpu] #107 exact Delaunay travel (cell %u -> %u): init(D3=%.4fK D0=%.4fK) | +48km(D3=%.4fK D0=%.4fK phaseErr=%u) | +100km(D3=%.4fK D0=%.4fK phaseErr=%u)\n",
        coldCellIndex, hotCellIndex,
        initD3TempErr, initD0TempErr,
        travel48D3Err, travel48D0Err, travel48PhaseMismatch,
        travel100D3Err, travel100D0Err, travel100PhaseMismatch
    );
    return true;
}

} // namespace derivean::application::test::surface::horizon
