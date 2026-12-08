// The same crust relief fixture follows two anchor routes and compares their mass and high-altitude probe results (514 lines).
#include "surface/horizon/HorizonSeamChecks.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "simulation/fn/CommittedSimulationEventLedger.hpp"
#include "simulation/fn/GpuResourceFactory.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/PlanetComputeDispatch.hpp"
#include "simulation/fn/SurfaceComputeDispatch.hpp"
#include "simulation/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "simulation/fn/SurfaceRegionPersistence.hpp"
#include "simulation/fn/SurfaceRegionReplay.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"
#include "world/service/WorldRenderer.hpp"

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

bool verifyCrustReliefPathIndependenceVolumeAndHighProbe108(const render::device::GraphicsDevice& graphicsDevice) {
    auto computeNonOverlappingWaveVolumeError =
        [](const std::vector<engine::gpu::GpuSurfaceCellState>& states, double& outD0MeanDepth) -> double {
            double d0DepthSum = 0.0;
            double totalVolumeDelta = 0.0;
            for (std::uint32_t d = 0U; d < engine::gpu::gpuSurfaceDomainCount; ++d) {
                const double dx = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[d]);
                const double cellArea = dx * dx;
                const double refDepth = static_cast<double>(engine::gpu::gpuSurfaceDomainReferenceDepthMeters[d]);
                for (std::uint32_t n = 0U; n < 512U; ++n) {
                    for (std::uint32_t e = 0U; e < 512U; ++e) {
                        const double h = static_cast<double>(states[flatSurfaceIndex(d, e, n)].fluidDepthMeters);
                        if (d == 0U) {
                            d0DepthSum += h;
                        }
                        if (d > 0U && e >= 224U && e < 288U && n >= 224U && n < 288U) {
                            continue; // Covered by finer domain d - 1.
                        }
                        totalVolumeDelta += (h - refDepth) * cellArea;
                    }
                }
            }
            outD0MeanDepth = d0DepthSum / static_cast<double>(engine::gpu::gpuSurfaceCellsPerDomain);
            return totalVolumeDelta;
        };

    // 1. Finding 2 (molten t=0): exact zero-volume odd-symmetric local waves on D0..D3 (GPU-initialized, #112).
    {
        engine::world::SimulationWorldState moltenWorld = engine::world::createInitialSimulationWorld(42ULL);
        render::simulation::GpuSimulationEngine moltenEngine;
        if (!moltenEngine.initialize(graphicsDevice, moltenWorld)) {
            std::fprintf(stderr, "[test-gpu] FAILED (#108 Finding 2 molten): GpuSimulationEngine::initialize failed\n");
            return false;
        }
        std::vector<engine::gpu::GpuSurfaceCellState> moltenStates;
        const bool downloaded = moltenEngine.downloadActiveSurfaceStates(moltenStates);
        moltenEngine.shutdown();
        if (!downloaded) {
            std::fprintf(stderr, "[test-gpu] FAILED (#108 Finding 2 molten): downloadActiveSurfaceStates failed\n");
            return false;
        }
        double d0MeanMolten = 0.0;
        const double volErrMolten = computeNonOverlappingWaveVolumeError(moltenStates, d0MeanMolten);
        double perDomainNonOverlapVolumeError[engine::gpu::gpuSurfaceDomainCount] = {0.0, 0.0, 0.0, 0.0};
        double maximumAntipodalPairResidualMeters = 0.0;
        for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
            const double spacingMeters = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex]);
            const double cellAreaSquareMeters = spacingMeters * spacingMeters;
            const double referenceDepthMeters =
                static_cast<double>(engine::gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex]);
            for (std::uint32_t northIndex = 0U; northIndex < 512U; ++northIndex) {
                for (std::uint32_t eastIndex = 0U; eastIndex < 512U; ++eastIndex) {
                    if (domainIndex > 0U && eastIndex >= 224U && eastIndex < 288U && northIndex >= 224U && northIndex < 288U) {
                        continue;
                    }
                    const double depthMeters =
                        static_cast<double>(moltenStates[flatSurfaceIndex(domainIndex, eastIndex, northIndex)].fluidDepthMeters);
                    perDomainNonOverlapVolumeError[domainIndex] += (depthMeters - referenceDepthMeters) * cellAreaSquareMeters;
                    if (northIndex < 256U) {
                        const double mirrorDepthMeters = static_cast<double>(
                            moltenStates[flatSurfaceIndex(domainIndex, 511U - eastIndex, 511U - northIndex)].fluidDepthMeters
                        );
                        const double antipodalResidualMeters =
                            (depthMeters - referenceDepthMeters) + (mirrorDepthMeters - referenceDepthMeters);
                        maximumAntipodalPairResidualMeters =
                            std::max(maximumAntipodalPairResidualMeters, std::abs(antipodalResidualMeters));
                    }
                }
            }
        }
        std::printf(
            "[test-gpu] #108/#129 initial molten wave volume: D0Mean=%.6f m nonOverlapVolErr=%+.6f m^3 (D0=%+.6f D1=%+.6f D2=%+.6f D3=%+.6f) maxAntipodalPair=%.3e m\n",
            d0MeanMolten,
            volErrMolten,
            perDomainNonOverlapVolumeError[0],
            perDomainNonOverlapVolumeError[1],
            perDomainNonOverlapVolumeError[2],
            perDomainNonOverlapVolumeError[3],
            maximumAntipodalPairResidualMeters
        );
        const bool perDomainBalanced =
            std::abs(perDomainNonOverlapVolumeError[0]) <= 0.5 &&
            std::abs(perDomainNonOverlapVolumeError[1]) <= 0.5 &&
            std::abs(perDomainNonOverlapVolumeError[2]) <= 0.5 &&
            std::abs(perDomainNonOverlapVolumeError[3]) <= 0.5;
        if (std::abs(d0MeanMolten - 4.0) > 1.0e-4 || std::abs(volErrMolten) > 5.0 ||
            !perDomainBalanced || maximumAntipodalPairResidualMeters > 1.0e-6) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#108/#129 molten volume): D0Mean=%.6f m (exp 4.0) nonOverlapVolErr=%+.6f m^3 (D0=%+.6f D1=%+.6f D2=%+.6f D3=%+.6f) maxPair=%.3e m\n",
                d0MeanMolten,
                volErrMolten,
                perDomainNonOverlapVolumeError[0],
                perDomainNonOverlapVolumeError[1],
                perDomainNonOverlapVolumeError[2],
                perDomainNonOverlapVolumeError[3],
                maximumAntipodalPairResidualMeters
            );
            return false;
        }
    }

    // 2. Findings 1, 2 (frozen), & 3: seed 42, +41.17 y, land at (-21.45, +97.12), fly 188 x (256 E, 192 N) = 60.16 km,
    //    verify path-independent crust relief matching fresh landing at the exact same final anchor,
    //    zero frozen wave volume drift, and downward GPU probe hits at 10 km, 17 km, 22 km, and 35 km.
    engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(42ULL);
    world.isSimulationPaused = true;
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);

    render::simulation::GpuSimulationEngine engine;
    if (!engine.initialize(graphicsDevice, world)) {
        engine.shutdown();
        return false;
    }

    constexpr double kFortyOneYearsSeconds = 41.17 * 365.25 * 86400.0;
    {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        engine.dispatchRadiativeTimeJump(cmd, world, kFortyOneYearsSeconds);
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    if (!engine.syncCurrentPlanetStateBlocking(world)) {
        engine.shutdown();
        return false;
    }

    const auto startDir = derivean::simulation::sphere::computeDirectionFromGeographicDegrees(-21.45, 97.12);
    engine::world::landAtPlanetDirection(world, startDir);
    engine.preparePendingSurfaceTransition(world);

    std::vector<engine::gpu::GpuSurfaceCellState> initialFrozenStates;
    if (!engine.downloadActiveSurfaceStates(initialFrozenStates)) {
        engine.shutdown();
        return false;
    }
    double d0MeanFrozen = 0.0;
    const double volErrFrozen = computeNonOverlappingWaveVolumeError(initialFrozenStates, d0MeanFrozen);
    if (std::abs(d0MeanFrozen - 4.0) > 1.0e-5 || std::abs(volErrFrozen) > 1.0) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#108 Finding 2 frozen volume): D0Mean=%.6f m (exp 4.0) nonOverlapVolErr=%+.3f m^3\n",
            d0MeanFrozen, volErrFrozen
        );
        engine.shutdown();
        return false;
    }

    // Perform 188 shifts of (256 m E, 192 m N) = 320 m per frame (60.16 km total, paused time).
    for (int step = 0; step < 188; ++step) {
        engine::world::moveSurfaceCameraAndReanchor(world, 256.0f, 192.0f, 0.0f);
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        engine.dispatchFrameSimulation(
            cmd, world, 0.0, glm::vec3{0.0f, 200.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
        );
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
        engine.trackSubmittedFence(fence, false);
        engine.pollCompletedReadbacks(world, true);
    }

    std::vector<engine::gpu::GpuSurfaceCellState> flewStates;
    if (!engine.downloadActiveSurfaceStates(flewStates)) {
        engine.shutdown();
        return false;
    }

    // Build direct fresh GPU landing at the exact same final anchor & planet snapshot (#112).
    std::vector<engine::gpu::GpuSurfaceCellState> directStates;
    {
        engine::world::SimulationWorldState directWorld{};
        directWorld.planetConfiguration = world.planetConfiguration;
        directWorld.planetGrid = world.planetGrid;
        directWorld.initialPlanetState = world.currentPlanetState;
        directWorld.currentPlanetState = world.currentPlanetState;
        directWorld.surfaceAnchor = world.surfaceAnchor;
        directWorld.elapsedSimulationSeconds = world.elapsedSimulationSeconds;
        render::simulation::GpuSimulationEngine directEngine;
        if (!directEngine.initialize(graphicsDevice, directWorld) ||
            !directEngine.downloadActiveSurfaceStates(directStates)) {
            directEngine.shutdown();
            engine.shutdown();
            return false;
        }
        directEngine.shutdown();
    }

    const glm::vec4 remEast = engine.domainShiftRemainderEastMeters();
    const glm::vec4 remNorth = engine.domainShiftRemainderNorthMeters();
    const double planetRefDepth = world.planetConfiguration.referenceFluidDepthMeters;

    auto cellTotalHeight = [&](const engine::gpu::GpuSurfaceCellState& c, std::uint32_t d) {
        const double planetOffset =
            (c.thermalColumnDepthMeters >= 0.0f && planetRefDepth > 0.0)
                ? (static_cast<double>(c.thermalColumnDepthMeters) - planetRefDepth)
                : 0.0;
        return static_cast<double>(c.bedrockElevationMeters) + planetOffset +
               (static_cast<double>(c.fluidDepthMeters) -
                static_cast<double>(engine::gpu::gpuSurfaceDomainReferenceDepthMeters[d]));
    };

    double maxDiffPerDomain[4] = {0.0, 0.0, 0.0, 0.0};
    double d0MinBed = 1.0e9, d0MaxBed = -1.0e9;
    double d2MinBed = 1.0e9, d2MaxBed = -1.0e9;
    for (std::uint32_t d = 0U; d < 4U; ++d) {
        const double dx = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[d]);
        const double halfSpan = 256.0 * dx;
        const double rE = static_cast<double>(remEast[static_cast<int>(d)]);
        const double rN = static_cast<double>(remNorth[static_cast<int>(d)]);
        const std::uint32_t stride = (d == 0U) ? 8U : 4U;
        for (std::uint32_t n = 4U; n < 508U; n += stride) {
            const double physNorth = (static_cast<double>(n) + 0.5) * dx - halfSpan - rN;
            const double directNorthF = (physNorth + halfSpan) / dx - 0.5;
            const int dn0 = std::clamp(static_cast<int>(std::floor(directNorthF)), 0, 510);
            const double wn = std::clamp(directNorthF - static_cast<double>(dn0), 0.0, 1.0);
            for (std::uint32_t e = 4U; e < 508U; e += stride) {
                const double physEast = (static_cast<double>(e) + 0.5) * dx - halfSpan - rE;
                const double directEastF = (physEast + halfSpan) / dx - 0.5;
                const int de0 = std::clamp(static_cast<int>(std::floor(directEastF)), 0, 510);
                const double we = std::clamp(directEastF - static_cast<double>(de0), 0.0, 1.0);

                const auto& flewCell = flewStates[flatSurfaceIndex(d, e, n)];
                if (d == 0U) {
                    d0MinBed = std::min(d0MinBed, static_cast<double>(flewCell.bedrockElevationMeters));
                    d0MaxBed = std::max(d0MaxBed, static_cast<double>(flewCell.bedrockElevationMeters));
                } else if (d == 2U) {
                    d2MinBed = std::min(d2MinBed, static_cast<double>(flewCell.bedrockElevationMeters));
                    d2MaxBed = std::max(d2MaxBed, static_cast<double>(flewCell.bedrockElevationMeters));
                }

                const double hFlew = cellTotalHeight(flewCell, d);
                const double hSW = cellTotalHeight(directStates[flatSurfaceIndex(d, static_cast<std::uint32_t>(de0), static_cast<std::uint32_t>(dn0))], d);
                const double hSE = cellTotalHeight(directStates[flatSurfaceIndex(d, static_cast<std::uint32_t>(de0 + 1), static_cast<std::uint32_t>(dn0))], d);
                const double hNW = cellTotalHeight(directStates[flatSurfaceIndex(d, static_cast<std::uint32_t>(de0), static_cast<std::uint32_t>(dn0 + 1))], d);
                const double hNE = cellTotalHeight(directStates[flatSurfaceIndex(d, static_cast<std::uint32_t>(de0 + 1), static_cast<std::uint32_t>(dn0 + 1))], d);
                const double hDirect =
                    (1.0 - we) * (1.0 - wn) * hSW + we * (1.0 - wn) * hSE +
                    (1.0 - we) * wn * hNW + we * wn * hNE;
                maxDiffPerDomain[d] = std::max(maxDiffPerDomain[d], std::abs(hFlew - hDirect));
            }
        }
    }

    // 3. Finding 3: verify downward GPU raymarch probe hits actual D0 center height from 10 km, 17 km, 22 km, and 35 km.
    const double actualCenterH = cellTotalHeight(flewStates[flatSurfaceIndex(0U, 256U, 256U)], 0U);
    constexpr float kProbeAltitudes[4] = {10000.0f, 17000.0f, 22000.0f, 35000.0f};
    double maxHighProbeErr = 0.0;
    for (float alt : kProbeAltitudes) {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        engine.dispatchFrameSimulation(
            cmd, world, 0.0, glm::vec3{0.0f, alt, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
        );
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
        engine.trackSubmittedFence(fence, false);
        engine.pollCompletedReadbacks(world, true);
        const auto probe = engine.latestProbeResult();
        const double err = std::abs(static_cast<double>(probe.hitSurfaceHeightMeters) - actualCenterH);
        maxHighProbeErr = std::max(maxHighProbeErr, err);
        if (probe.hitFoundFlag < 0.5f || err > 0.5) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#108 Finding 3 high-altitude probe at %.0f m): hit=%.1f probeH=%.3f actualH=%.3f err=%.3f\n",
                alt, probe.hitFoundFlag, probe.hitSurfaceHeightMeters, actualCenterH, err
            );
            engine.shutdown();
            return false;
        }
    }

    // 4. Follow-up review P2 exact repro: top-down Metal D32_FLOAT ortho render straddling D3's outer east edge
    //    (512 m E x 32,000 m N on 128 x 512 texture from (16320, 6000, 0)) verifying zero holes & < 2.5 m height step
    //    across the D3/Horizon handoff (was 35.21 m before N=48 near collar + live Delaunay D3 outer morph).
    double maxD3HorizonStepMeters = 0.0;
    std::uint32_t d3HorizonHolePixels = 0U;
    {
        render::world::WorldRenderer renderer;
        if (!renderer.initialize(graphicsDevice)) {
            engine.shutdown();
            return false;
        }
        constexpr std::uint32_t kOrthoW = 128U;
        constexpr std::uint32_t kOrthoH = 512U;
        SDL_GPUTextureCreateInfo colorInfo{};
        colorInfo.type = SDL_GPU_TEXTURETYPE_2D;
        colorInfo.format = graphicsDevice.swapchainFormat();
        colorInfo.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET;
        colorInfo.width = kOrthoW;
        colorInfo.height = kOrthoH;
        colorInfo.layer_count_or_depth = 1U;
        colorInfo.num_levels = 1U;
        colorInfo.sample_count = SDL_GPU_SAMPLECOUNT_1;

        SDL_GPUTextureCreateInfo depthInfo{};
        depthInfo.type = SDL_GPU_TEXTURETYPE_2D;
        depthInfo.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
        depthInfo.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET;
        depthInfo.width = kOrthoW;
        depthInfo.height = kOrthoH;
        depthInfo.layer_count_or_depth = 1U;
        depthInfo.num_levels = 1U;
        depthInfo.sample_count = SDL_GPU_SAMPLECOUNT_1;

        SDL_GPUTexture* orthoColor = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &colorInfo);
        SDL_GPUTexture* orthoDepth = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &depthInfo);
        const std::uint32_t depthBytes = kOrthoW * kOrthoH * sizeof(float);
        SDL_GPUTransferBufferCreateInfo dlInfo{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, depthBytes, 0U};
        SDL_GPUTransferBuffer* depthTransfer = SDL_CreateGPUTransferBuffer(graphicsDevice.deviceHandle(), &dlInfo);
        if (orthoColor == nullptr || orthoDepth == nullptr || depthTransfer == nullptr) {
            if (depthTransfer != nullptr) SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), depthTransfer);
            if (orthoDepth != nullptr) SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), orthoDepth);
            if (orthoColor != nullptr) SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), orthoColor);
            renderer.shutdown();
            engine.shutdown();
            return false;
        }

        const glm::vec3 camPos{16320.0f, 6000.0f, 0.0f};
        const glm::mat4 view = glm::lookAt(camPos, glm::vec3{16320.0f, 0.0f, 0.0f}, glm::vec3{0.0f, 0.0f, -1.0f});
        // Reversed-Z ortho [z_ndc = 1 at near=0 m, z_ndc = 0 at far=12000 m]: worldY = camPos.y - (1 - z_ndc) * 12000.
        constexpr float kOrthoNear = 0.0f;
        constexpr float kOrthoFar = 12000.0f;
        glm::mat4 proj(0.0f);
        proj[0][0] = 2.0f / 512.0f;
        proj[1][1] = 2.0f / 32000.0f;
        proj[2][2] = 1.0f / (kOrthoFar - kOrthoNear);
        proj[3][2] = kOrthoFar / (kOrthoFar - kOrthoNear);
        proj[3][3] = 1.0f;
        const glm::mat4 vp = proj * view;

        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        renderer.drawWorld(
            cmd, orthoColor, orthoDepth, {kOrthoW, kOrthoH}, engine, world, vp, camPos, glm::normalize(glm::vec3{0.4f, 0.85f, 0.3f})
        );
        SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(cmd);
        SDL_GPUTextureRegion srcRegion{};
        srcRegion.texture = orthoDepth;
        srcRegion.w = kOrthoW;
        srcRegion.h = kOrthoH;
        srcRegion.d = 1U;
        SDL_GPUTextureTransferInfo dstInfo{};
        dstInfo.transfer_buffer = depthTransfer;
        dstInfo.pixels_per_row = kOrthoW;
        dstInfo.rows_per_layer = kOrthoH;
        SDL_DownloadFromGPUTexture(copyPass, &srcRegion, &dstInfo);
        SDL_EndGPUCopyPass(copyPass);
        renderer.resolveHorizonSubmission(cmd, SDL_SubmitGPUCommandBuffer(cmd));
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

        std::vector<float> depthPixels(kOrthoW * kOrthoH, 0.0f);
        if (const void* mapped = SDL_MapGPUTransferBuffer(graphicsDevice.deviceHandle(), depthTransfer, false)) {
            std::memcpy(depthPixels.data(), mapped, depthBytes);
            SDL_UnmapGPUTransferBuffer(graphicsDevice.deviceHandle(), depthTransfer);
        }
        SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), depthTransfer);
        SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), orthoDepth);
        SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), orthoColor);
        renderer.shutdown();

        for (std::uint32_t row = 4U; row < kOrthoH - 4U; ++row) {
            for (std::uint32_t col = 4U; col < kOrthoW - 5U; ++col) {
                const float z0 = depthPixels[row * kOrthoW + col];
                const float z1 = depthPixels[row * kOrthoW + col + 1U];
                if (z0 <= 0.0f || z1 <= 0.0f) {
                    ++d3HorizonHolePixels;
                    continue;
                }
                const double y0 = static_cast<double>(camPos.y) - (1.0 - static_cast<double>(z0)) * static_cast<double>(kOrthoFar);
                const double y1 = static_cast<double>(camPos.y) - (1.0 - static_cast<double>(z1)) * static_cast<double>(kOrthoFar);
                maxD3HorizonStepMeters = std::max(maxD3HorizonStepMeters, std::abs(y1 - y0));
            }
        }

        // #108 P2 follow-up: Verify GPU SurfaceProbe matches the rendered D32_FLOAT height BOTH vertically
        // and along an oblique perspective ray from (0, 6000, 0) inside D3's outer morph collar (E=16338, N=-10531.25).
        const double probeTargetE = 16338.0;
        const double probeTargetN = -10531.25;
        // Ortho covers X in [16320 - 256, 16320 + 256] (col) and Z in [-16000, +16000] (row, +Z = -North = down).
        const std::uint32_t targetCol = static_cast<std::uint32_t>(std::clamp(
            std::lround(((probeTargetE - (16320.0 - 256.0)) / 512.0) * static_cast<double>(kOrthoW) - 0.5),
            0L, static_cast<long>(kOrthoW - 1U)
        ));
        const std::uint32_t targetRow = static_cast<std::uint32_t>(std::clamp(
            std::lround((((-probeTargetN) + 16000.0) / 32000.0) * static_cast<double>(kOrthoH) - 0.5),
            0L, static_cast<long>(kOrthoH - 1U)
        ));
        const float renderedZ = depthPixels[targetRow * kOrthoW + targetCol];
        const double renderedY =
            static_cast<double>(camPos.y) - (1.0 - static_cast<double>(renderedZ)) * static_cast<double>(kOrthoFar);

        auto runProbeRay = [&](const glm::vec3& origin, const glm::vec3& dir) {
            SDL_GPUCommandBuffer* pcmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            engine.dispatchFrameSimulation(pcmd, world, 0.0, origin, dir, false);
            SDL_GPUFence* pfence = SDL_SubmitGPUCommandBufferAndAcquireFence(pcmd);
            engine.trackSubmittedFence(pfence, false);
            engine.pollCompletedReadbacks(world, true);
            return engine.latestProbeResult();
        };
        const double rPlanet = world.planetConfiguration.planetRadiusMeters;
        const double d2Target = probeTargetE * probeTargetE + probeTargetN * probeTargetN;
        const double curvDropTarget =
            (d2Target / (2.0 * rPlanet)) * (1.0 - d2Target / (12.0 * rPlanet * rPlanet));

        const auto vertProbe = runProbeRay(
            glm::vec3{static_cast<float>(probeTargetE), 6000.0f, static_cast<float>(-probeTargetN)},
            glm::vec3{0.0f, -1.0f, 0.0f}
        );
        const double vertProbeY = static_cast<double>(vertProbe.hitSurfaceHeightMeters) - curvDropTarget;
        const double vertDiffMeters = std::abs(vertProbeY - renderedY);

        const glm::vec3 obliqueOrigin{0.0f, 6000.0f, 0.0f};
        const glm::vec3 obliqueTarget{
            static_cast<float>(probeTargetE),
            static_cast<float>(renderedY),
            static_cast<float>(-probeTargetN),
        };
        const glm::vec3 obliqueDir = glm::normalize(obliqueTarget - obliqueOrigin);
        const auto obliqueProbe = runProbeRay(obliqueOrigin, obliqueDir);
        const double d2Oblique =
            static_cast<double>(obliqueProbe.hitEastMeters) * obliqueProbe.hitEastMeters +
            static_cast<double>(obliqueProbe.hitNorthMeters) * obliqueProbe.hitNorthMeters;
        const double curvDropOblique =
            (d2Oblique / (2.0 * rPlanet)) * (1.0 - d2Oblique / (12.0 * rPlanet * rPlanet));
        const glm::vec3 obliqueHitPos{
            obliqueProbe.hitEastMeters,
            static_cast<float>(static_cast<double>(obliqueProbe.hitSurfaceHeightMeters) - curvDropOblique),
            -obliqueProbe.hitNorthMeters,
        };
        const double obliquePosErrMeters = glm::length(obliqueHitPos - obliqueTarget);
        if (vertProbe.hitFoundFlag < 0.5f || obliqueProbe.hitFoundFlag < 0.5f ||
            vertDiffMeters > 2.5 || obliquePosErrMeters > 10.0) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#108 P2 D3 morph collar probe/render parity): renderedY=%.2f vertProbeY=%.2f (diff=%.2f m) | obliqueErr=%.2f m\n",
                renderedY, vertProbeY, vertDiffMeters, obliquePosErrMeters
            );
            engine.shutdown();
            return false;
        }
        std::printf(
            "[test-gpu] #108 P2 D3 outer-collar probe/render parity (E=16338, N=-10531): renderedY=%.2f m vertProbeY=%.2f m (diff=%.2f m) | obliqueErr=%.2f m\n",
            renderedY, vertProbeY, vertDiffMeters, obliquePosErrMeters
        );
    }

    engine.shutdown();

    const bool hasRealRelief = ((d2MaxBed - d2MinBed) > 4.0) && ((d0MaxBed - d0MinBed) > 0.25);
    const bool pathIndependent =
        maxDiffPerDomain[0] < 0.05 && maxDiffPerDomain[1] < 0.05 &&
        maxDiffPerDomain[2] < 0.05 && maxDiffPerDomain[3] < 0.05;
    const bool d3HorizonSeamless = (d3HorizonHolePixels == 0U) && (maxD3HorizonStepMeters < 2.5);
    std::printf(
        "[test-gpu] #108 60km travel relief/volume/45km-probe/D3-seam: D0bed=[%.2f..%.2f] D2bed=[%.2f..%.2f] | max|flew-direct|=(%.4f,%.4f,%.4f,%.4f) m | frozenVolErr=%+.3f m^3 | 35kmProbeErr=%.3f m | D3EdgeStep=%.3f m (holes=%u)\n",
        d0MinBed, d0MaxBed, d2MinBed, d2MaxBed,
        maxDiffPerDomain[0], maxDiffPerDomain[1], maxDiffPerDomain[2], maxDiffPerDomain[3],
        volErrFrozen, maxHighProbeErr, maxD3HorizonStepMeters, d3HorizonHolePixels
    );
    if (!hasRealRelief || !pathIndependent || !d3HorizonSeamless) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#108): hasRealRelief=%d pathIndep=%d d3Seam=%d (step=%.3f m holes=%u) maxDiff=(%.4f,%.4f,%.4f,%.4f)\n",
            hasRealRelief ? 1 : 0, pathIndependent ? 1 : 0, d3HorizonSeamless ? 1 : 0,
            maxD3HorizonStepMeters, d3HorizonHolePixels,
            maxDiffPerDomain[0], maxDiffPerDomain[1], maxDiffPerDomain[2], maxDiffPerDomain[3]
        );
        return false;
    }
    return true;
}

} // namespace derivean::application::test::surface::horizon
