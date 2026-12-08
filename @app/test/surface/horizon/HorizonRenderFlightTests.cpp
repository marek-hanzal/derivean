// The same camera path and offscreen scene measure horizon overlap, depth continuity, and flight to space (345 lines).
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

bool verifyDistantHorizonsSmoothLod108(const render::device::GraphicsDevice& graphicsDevice) {
    // Part 1: Verify zero vertical domain-seam box-cliffs on t=0 molten ocean, t=41.17y solid crust,
    // and after fast high-speed flight (1600 m/step x 30 = 48 km) + Fly->Walk landing.
    auto checkSeamContinuity = [&](const std::vector<engine::gpu::GpuSurfaceCellState>& states,
                                   double planetRefDepth, double maxAllowedMeanBiasMeters, double maxAllowedLocalSlopeStepMeters,
                                   const char* stageLabel) -> bool {
        auto evalRawHeight = [&](std::uint32_t d, std::uint32_t e, std::uint32_t n) {
            const auto& c = states[flatSurfaceIndex(d, e, n)];
            const double planetOffset = (c.thermalColumnDepthMeters >= 0.0f)
                ? (static_cast<double>(c.thermalColumnDepthMeters) - planetRefDepth)
                : 0.0;
            return static_cast<double>(c.bedrockElevationMeters) + planetOffset +
                   (static_cast<double>(c.fluidDepthMeters) - static_cast<double>(engine::gpu::gpuSurfaceDomainReferenceDepthMeters[d]));
        };
        double worstMeanBias = 0.0;
        double worstLocalStep = 0.0;
        for (std::uint32_t fine = 0U; fine < 3U; ++fine) {
            const std::uint32_t coarse = fine + 1U;
            // Average signed (fineRim - coarseAdj) around all 4 edges: a vertical box-cliff produces a huge
            // systematic bias (~1-2 m), while genuine rolling topography cancels to ~0 with bounded local slope.
            double signedSum = 0.0;
            int sampleCount = 0;
            for (std::uint32_t k = 0U; k < 64U; ++k) {
                const std::uint32_t fIdx = k * 8U + 4U;
                const std::uint32_t cIdx = 224U + k;
                // Fine rim cell center lies at 9/16 of the way from coarse outer neighbor (223/288)
                // to coarse inner neighbor (224/287), so linear interpolation compares heights at the
                // exact same physical coordinate (zero false slope error on genuine hillsides!).
                constexpr double kInnerW = 9.0 / 16.0;
                constexpr double kOuterW = 7.0 / 16.0;
                const double cW = kOuterW * evalRawHeight(coarse, 223U, cIdx) + kInnerW * evalRawHeight(coarse, 224U, cIdx);
                const double cE = kOuterW * evalRawHeight(coarse, 288U, cIdx) + kInnerW * evalRawHeight(coarse, 287U, cIdx);
                const double cS = kOuterW * evalRawHeight(coarse, cIdx, 223U) + kInnerW * evalRawHeight(coarse, cIdx, 224U);
                const double cN = kOuterW * evalRawHeight(coarse, cIdx, 288U) + kInnerW * evalRawHeight(coarse, cIdx, 287U);
                const double dW = evalRawHeight(fine, 0U, fIdx) - cW;
                const double dE = evalRawHeight(fine, 511U, fIdx) - cE;
                const double dS = evalRawHeight(fine, fIdx, 0U) - cS;
                const double dN = evalRawHeight(fine, fIdx, 511U) - cN;
                signedSum += (dW + dE + dS + dN);
                sampleCount += 4;
                worstLocalStep = std::max(worstLocalStep, std::max(std::max(std::abs(dW), std::abs(dE)), std::max(std::abs(dS), std::abs(dN))));
            }
            worstMeanBias = std::max(worstMeanBias, std::abs(signedSum / static_cast<double>(sampleCount)));
        }
        if (worstMeanBias > maxAllowedMeanBiasMeters || worstLocalStep > maxAllowedLocalSlopeStepMeters) {
            std::fprintf(stderr, "[test-gpu] FAILED (#108 seam continuity %s): meanBias=%.4f m (lim %.4f) localStep=%.4f m (lim %.4f)\n",
                         stageLabel, worstMeanBias, maxAllowedMeanBiasMeters, worstLocalStep, maxAllowedLocalSlopeStepMeters);
            return false;
        }
        return true;
    };

    {
        engine::world::SimulationWorldState w = engine::world::createInitialSimulationWorld(42ULL);
        w.isSimulationPaused = true;
        render::simulation::GpuSimulationEngine eng;
        if (!eng.initialize(graphicsDevice, w)) {
            eng.shutdown();
            return false;
        }
        std::vector<engine::gpu::GpuSurfaceCellState> moltenInit;
        if (!eng.downloadActiveSurfaceStates(moltenInit) ||
            !checkSeamContinuity(moltenInit, w.planetConfiguration.referenceFluidDepthMeters, 0.08, 0.85, "t0-molten")) {
            eng.shutdown();
            return false;
        }

        // Fast-forward 41.17 years to 100% solid crust, land at cell 10091, fly 48 km fast (1600 m/step).
        engine::world::switchActiveViewMode(w, engine::camera::ViewMode::OrbitalGlobe);
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            eng.dispatchRadiativeTimeJump(cmd, w, 41.17 * 365.25 * 86400.0);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        eng.syncCurrentPlanetStateBlocking(w);
        const auto dir10091 = derivean::simulation::sphere::computeDirectionFromGeographicDegrees(-21.45, 97.12);
        engine::world::landAtPlanetDirection(w, dir10091);
        eng.preparePendingSurfaceTransition(w);

        std::vector<engine::gpu::GpuSurfaceCellState> solidInit;
        if (!eng.downloadActiveSurfaceStates(solidInit) ||
            !checkSeamContinuity(solidInit, w.planetConfiguration.referenceFluidDepthMeters, 0.12, 2.0, "41y-solid-init")) {
            eng.shutdown();
            return false;
        }

        w.cameraState.isWalkModeEnabled = false;
        for (int step = 0; step < 30; ++step) {
            engine::world::moveSurfaceCameraAndReanchor(w, 1600.0f, 960.0f, 0.0f);
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            eng.dispatchFrameSimulation(cmd, w, 0.0, glm::vec3{0.0f, 500.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        std::vector<engine::gpu::GpuSurfaceCellState> afterFastFly;
        if (!eng.downloadActiveSurfaceStates(afterFastFly) ||
            !checkSeamContinuity(afterFastFly, w.planetConfiguration.referenceFluidDepthMeters, 0.12, 2.0, "41y-after-48km-fast-fly")) {
            eng.shutdown();
            return false;
        }
        eng.shutdown();
    }

    // Part 2: Distant Horizons continuous smooth terrain slope lighting & zero-hole mountaintop vista test.
    engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(42ULL);
    world.isSimulationPaused = true;
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::SurfaceVoxels);

    render::simulation::GpuSimulationEngine engine;
    render::world::WorldRenderer renderer;
    if (!engine.initialize(graphicsDevice, world) || !renderer.initialize(graphicsDevice)) {
        renderer.shutdown();
        engine.shutdown();
        return false;
    }

    std::vector<engine::gpu::GpuSurfaceCellState> states;
    if (!engine.downloadActiveSurfaceStates(states)) {
        renderer.shutdown();
        engine.shutdown();
        return false;
    }

    // Construct a continuous multi-scale mountain range (peaks up to +260 m, valleys, and a warm caldera)
    // across all 4 domains D0..D3 to verify seamless voxel-to-smooth morphing and slope-normal relief shading.
    const float solidPeridotiteSlot = 19.0f;
    const float planetRefDepth = static_cast<float>(world.planetConfiguration.referenceFluidDepthMeters);
    for (std::uint32_t d = 0U; d < engine::gpu::gpuSurfaceDomainCount; ++d) {
        const double dx = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[d]);
        const float refDepth = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[d];
        const double halfSpan = 256.0 * dx;
        for (std::uint32_t n = 0U; n < 512U; ++n) {
            const double northM = (static_cast<double>(n) + 0.5) * dx - halfSpan;
            for (std::uint32_t e = 0U; e < 512U; ++e) {
                const double eastM = (static_cast<double>(e) + 0.5) * dx - halfSpan;
                // Foreground foothill under camera + large sunlit/shaded twin mountain peaks across D1..D3.
                const double hill0 = 22.0 * std::exp(-((eastM) * (eastM) + (northM + 10.0) * (northM + 10.0)) / (2.0 * 90.0 * 90.0));
                const double peak1 = 220.0 * std::exp(-((eastM - 420.0) * (eastM - 420.0) + (northM - 780.0) * (northM - 780.0)) / (2.0 * 320.0 * 320.0));
                const double peak2 = 340.0 * std::exp(-((eastM + 900.0) * (eastM + 900.0) + (northM - 2400.0) * (northM - 2400.0)) / (2.0 * 750.0 * 750.0));
                const double ridge = 140.0 * std::exp(-((eastM - 2800.0) * (eastM - 2800.0) + (northM - 5200.0) * (northM - 5200.0)) / (2.0 * 1400.0 * 1400.0));
                const double gentleWaves = 4.5 * std::sin(eastM * 0.012) * std::cos(northM * 0.010) +
                                           1.8 * std::sin(eastM * 0.055 + northM * 0.04);
                const double bedrockM = hill0 + peak1 + peak2 + ridge + gentleWaves;

                auto& cell = states[flatSurfaceIndex(d, e, n)];
                cell.fluidDepthMeters = refDepth;
                cell.bedrockElevationMeters = static_cast<float>(bedrockM);
                cell.thermalColumnDepthMeters = planetRefDepth;
                cell.temperatureKelvin = 320.0f;
                cell.solidFraction = 1.0f;
                cell.gpuMaterialIndex = solidPeridotiteSlot;
            }
        }
    }
    if (!engine.uploadSurfaceStatesBlocking(states)) {
        renderer.shutdown();
        engine.shutdown();
        return false;
    }

    constexpr std::uint32_t kW = 640U, kH = 400U;
    SDL_GPUTextureCreateInfo ci{};
    ci.type = SDL_GPU_TEXTURETYPE_2D;
    ci.format = graphicsDevice.swapchainFormat();
    ci.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET;
    ci.width = kW; ci.height = kH; ci.layer_count_or_depth = 1U; ci.num_levels = 1U; ci.sample_count = SDL_GPU_SAMPLECOUNT_1;
    SDL_GPUTextureCreateInfo di = ci;
    di.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    di.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET;
    SDL_GPUTexture* colorTex = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &ci);
    SDL_GPUTexture* depthTex = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &di);
    SDL_GPUTransferBufferCreateInfo ti{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, kW * kH * 4U, 0U};
    SDL_GPUTransferBuffer* downloadBuf = SDL_CreateGPUTransferBuffer(graphicsDevice.deviceHandle(), &ti);
    if (colorTex == nullptr || depthTex == nullptr || downloadBuf == nullptr) {
        if (downloadBuf != nullptr) SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf);
        if (depthTex != nullptr) SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), depthTex);
        if (colorTex != nullptr) SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), colorTex);
        renderer.shutdown();
        engine.shutdown();
        return false;
    }

    const glm::mat4 proj = engine::camera::computeReversedZProjectionMatrix(0.95f, float(kW) / float(kH), 0.08f, 20000000.0f);
    const glm::vec3 camPos{0.0f, 55.0f, 0.0f};
    const glm::vec3 target{200.0f, 20.0f, -1200.0f};
    const glm::mat4 view = glm::lookAtRH(camPos, target, glm::vec3{0.0f, 1.0f, 0.0f});
    // Low eastern morning sun highlights sunlit east slopes vs shaded west slopes across D1..D3.
    const glm::vec3 sunDir = glm::normalize(glm::vec3{0.82f, 0.42f, 0.20f});

    SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    renderer.drawWorld(cmd, colorTex, depthTex, {kW, kH}, engine, world, proj * view, camPos, sunDir);
    SDL_GPUCopyPass* cp = SDL_BeginGPUCopyPass(cmd);
    SDL_GPUTextureRegion sr{colorTex, 0U, 0U, 0U, 0U, 0U, kW, kH, 1U};
    SDL_GPUTextureTransferInfo dstInfo{downloadBuf, 0U, kW, kH};
    SDL_DownloadFromGPUTexture(cp, &sr, &dstInfo);
    SDL_EndGPUCopyPass(cp);
    renderer.resolveHorizonSubmission(cmd, SDL_SubmitGPUCommandBuffer(cmd));
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

    std::uint32_t lowerClearPixels = 0U;
    double minLitLuma = 255.0;
    double maxLitLuma = 0.0;
    const auto* px = static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf, false));
    if (px != nullptr) {
        const bool isBgra = (graphicsDevice.swapchainFormat() == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM ||
                             graphicsDevice.swapchainFormat() == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM_SRGB);
        for (std::uint32_t row = 0U; row < kH; ++row) {
            for (std::uint32_t col = 0U; col < kW; ++col) {
                const std::size_t idx = (static_cast<std::size_t>(row) * kW + col) * 4U;
                const std::uint8_t r = isBgra ? px[idx + 2U] : px[idx + 0U];
                const std::uint8_t g = px[idx + 1U];
                const std::uint8_t b = isBgra ? px[idx + 0U] : px[idx + 2U];
                if (r <= 12U && g <= 12U && b <= 12U) {
                    if (row >= kH / 2U) {
                        ++lowerClearPixels;
                    }
                } else {
                    const double luma = 0.2126 * r + 0.7152 * g + 0.0722 * b;
                    minLitLuma = std::min(minLitLuma, luma);
                    maxLitLuma = std::max(maxLitLuma, luma);
                }
            }
        }
        SDL_UnmapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf);
    }

    // Part 3: Verify flying seamlessly up into space (12,000 km altitude) renders the entire 360-deg Earth globe
    // surrounded by space with zero holes inside the planetary disk (#108).
    {
        const glm::mat4 spaceProj =
            engine::camera::computeReversedZProjectionMatrix(0.95f, float(kW) / float(kH), 6000.0f, 60000000.0f);
        const glm::vec3 spaceEye{0.0f, 12000000.0f, 0.0f};
        const glm::vec3 earthCenter{0.0f, -6371000.0f, 0.0f};
        const glm::mat4 spaceView = glm::lookAtRH(spaceEye, earthCenter, glm::vec3{0.0f, 0.0f, -1.0f});
        SDL_GPUCommandBuffer* spaceCmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        renderer.drawWorld(spaceCmd, colorTex, depthTex, {kW, kH}, engine, world, spaceProj * spaceView, spaceEye,
                           glm::normalize(glm::vec3{0.6f, 0.7f, 0.35f}));
        SDL_GPUCopyPass* scp = SDL_BeginGPUCopyPass(spaceCmd);
        SDL_GPUTextureRegion ssr{colorTex, 0U, 0U, 0U, 0U, 0U, kW, kH, 1U};
        SDL_GPUTextureTransferInfo sdst{downloadBuf, 0U, kW, kH};
        SDL_DownloadFromGPUTexture(scp, &ssr, &sdst);
        SDL_EndGPUCopyPass(scp);
        renderer.resolveHorizonSubmission(spaceCmd, SDL_SubmitGPUCommandBuffer(spaceCmd));
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

        std::uint32_t centerDiskHoles = 0U;
        std::uint32_t borderSpacePixels = 0U;
        const auto* spx = static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf, false));
        if (spx != nullptr) {
            for (std::uint32_t row = 0U; row < kH; ++row) {
                for (std::uint32_t col = 0U; col < kW; ++col) {
                    const std::size_t idx = (static_cast<std::size_t>(row) * kW + col) * 4U;
                    const bool isClear = (spx[idx + 0U] <= 12U && spx[idx + 1U] <= 12U && spx[idx + 2U] <= 12U);
                    const float dr = float(row) - 0.5f * float(kH);
                    const float dc = float(col) - 0.5f * float(kW);
                    if (dr * dr + dc * dc < 110.0f * 110.0f && isClear) {
                        ++centerDiskHoles;
                    }
                    if ((row < 8U || row >= kH - 8U || col < 8U || col >= kW - 8U) && isClear) {
                        ++borderSpacePixels;
                    }
                }
            }
            SDL_UnmapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf);
        }
        if (centerDiskHoles > 0U || borderSpacePixels < 8000U) {
            std::fprintf(stderr, "[test-gpu] FAILED (#108 continuous flight to space): centerDiskHoles=%u borderSpace=%u\n",
                         centerDiskHoles, borderSpacePixels);
            SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf);
            SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), depthTex);
            SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), colorTex);
            renderer.shutdown();
            engine.shutdown();
            return false;
        }
    }

    SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuf);
    SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), depthTex);
    SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), colorTex);
    renderer.shutdown();
    engine.shutdown();

    const bool hasReliefContrast = (maxLitLuma > minLitLuma * 1.35) && (maxLitLuma - minLitLuma > 25.0);
    if (lowerClearPixels > 0U || !hasReliefContrast) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#108 Distant Horizons smooth LOD): lowerClear=%u luma=[%.1f..%.1f]\n",
            lowerClearPixels, minLitLuma, maxLitLuma
        );
        return false;
    }
    std::printf(
        "[test-gpu] #108 Distant Horizons smooth LOD & fast-flight seams: lowerClear=%u | slopeLuma=[%.1f..%.1f] (ratio=%.2fx) | 48km fast-fly seams=PASS\n",
        lowerClearPixels, minLitLuma, maxLitLuma, maxLitLuma / std::max(minLitLuma, 1.0)
    );
    return true;
}

} // namespace derivean::application::test::surface::horizon
