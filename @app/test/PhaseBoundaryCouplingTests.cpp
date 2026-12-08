// Cohesive GPU contract test suite for #77 mixed melt/crust AMR coupling, conservative restriction equilibration, and reflux (791 lines).
#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "surface/transport/SurfaceBudgetMeasurements.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "GpuContractTests.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "gpu/fn/TransferGpuBuffer.hpp"
#include "surface/fn/TransferSurfaceBuffers.hpp"
#include "surface/fn/DispatchSurfaceCoupling.hpp"
#include "surface/coupling/type/SurfaceCouplingRefluxUniforms.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"

#include <SDL3/SDL_timer.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <vector>

namespace derivean::application::test {

namespace {

engine::gpu::GpuSurfaceCellState makeRefluxWaterColumn(float depthMeters, float eastSpeedMetersPerSecond) {
    constexpr auto waterMaterial = simulation::material::MaterialIdentifier::Water;
    constexpr float temperatureKelvin = 290.0f;
    const double enthalpy = depthMeters *
        simulation::material::computeSpecificEnthalpyEquivalentKelvin(temperatureKelvin, waterMaterial);
    engine::gpu::GpuSurfaceCellState column{};
    column.fluidDepthMeters = depthMeters;
    column.temperatureKelvin = temperatureKelvin;
    column.momentumEastMetersSquaredPerSecond = depthMeters * eastSpeedMetersPerSecond;
    column.gpuMaterialIndex = static_cast<float>(simulation::material::computeGpuMaterialTableIndex(waterMaterial));
    column.thermodynamicMaterialIndex = column.gpuMaterialIndex;
    column.depthTemperatureProduct = static_cast<float>(enthalpy);
    column.depthTemperatureProductLow = static_cast<float>(enthalpy - column.depthTemperatureProduct);
    return column;
}

bool waitForReflux(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commands, double& elapsedMilliseconds) {
    const auto submittedNanoseconds = SDL_GetTicksNS();
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
    if (fence == nullptr) {
        return false;
    }
    const bool finished = SDL_WaitForGPUFences(device, true, &fence, 1U);
    elapsedMilliseconds = static_cast<double>(SDL_GetTicksNS() - submittedNanoseconds) * 1.0e-6;
    SDL_ReleaseGPUFence(device, fence);
    return finished;
}

bool verifyRefluxPhaseLock(
    const render::device::GraphicsDevice& graphicsDevice,
    const render::simulation::GpuSimulationResources& resources,
    std::vector<engine::gpu::GpuSurfaceCellState>& initialStates,
    float receivingDepthMeters
) {
    using namespace render::simulation;
    constexpr auto iceMaterial = simulation::material::MaterialIdentifier::Ice;
    constexpr float columnDepthMeters = 1.0f;
    constexpr float frozenTemperatureKelvin = 260.0f;
    constexpr float pairedEastMomentum = 0.125f;
    constexpr float pairedNorthMomentum = -0.0625f;
    constexpr float maximumFineSpeedMetersPerSecond = 2.0f;
    constexpr std::uint32_t minimumRingIndex = 223U;
    constexpr std::uint32_t maximumRingIndex = 288U;
    constexpr std::uint32_t middleRingIndex = 256U;
    constexpr std::uint32_t ringWidth = maximumRingIndex - minimumRingIndex + 1U;
    constexpr std::uint32_t coldSegmentIndex = middleRingIndex - minimumRingIndex;
    constexpr std::uint32_t warmSegmentIndex = ringWidth + coldSegmentIndex;
    const auto freezingCellIndex = flatSurfaceIndex(1U, middleRingIndex, minimumRingIndex);
    const auto mobileCellIndex = flatSurfaceIndex(1U, middleRingIndex, maximumRingIndex);
    initialStates.assign(engine::gpu::gpuSurfaceTotalCellCount, makeRefluxWaterColumn(0.0f, 0.0f));
    initialStates[freezingCellIndex] = makeRefluxWaterColumn(columnDepthMeters, 0.0f);
    initialStates[mobileCellIndex] = makeRefluxWaterColumn(receivingDepthMeters, 0.0f);

    // Seed one facing transfer directly so the kernel must allocate a known impulse after one of
    // two initially stationary receivers freezes. Positive scratch heat goes to the fine side.
    constexpr std::uint32_t ringCellCount = 4U * (ringWidth - 1U);
    // Clear the scratch space used by the transfer and donor-inflow slices.
    constexpr std::uint32_t maximumExteriorRingCellCount = 264U;
    constexpr std::uint32_t coarseInflowScratchStart = maximumExteriorRingCellCount + engine::gpu::gpuSurfaceDomainCount;
    std::array<glm::vec4, coarseInflowScratchStart + ringCellCount> transfer;
    transfer.fill(glm::vec4{0.0f});
    const auto& original = initialStates[freezingCellIndex];
    const double frozenEnthalpy = columnDepthMeters *
        simulation::material::computeSpecificEnthalpyEquivalentKelvin(frozenTemperatureKelvin, iceMaterial);
    transfer[coldSegmentIndex].y = static_cast<float>(
        static_cast<double>(original.depthTemperatureProduct) + original.depthTemperatureProductLow - frozenEnthalpy
    );
    transfer[warmSegmentIndex].z = -pairedEastMomentum;
    transfer[warmSegmentIndex].w = -pairedNorthMomentum;
    transfer[coarseInflowScratchStart + warmSegmentIndex].w =
        maximumFineSpeedMetersPerSecond * maximumFineSpeedMetersPerSecond;

    SDL_GPUDevice* device = graphicsDevice.deviceHandle();
    const auto releaseTransfer = [device](SDL_GPUTransferBuffer* buffer) { SDL_ReleaseGPUTransferBuffer(device, buffer); };
    const SDL_GPUTransferBufferCreateInfo transferDescription{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, sizeof(transfer), 0U};
    const std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseTransfer)> upload(
        SDL_CreateGPUTransferBuffer(device, &transferDescription), releaseTransfer
    );
    if (!upload || !uploadActiveSurfaceStatesBlocking(resources, initialStates) ||
        !uploadBufferBlocking(device, resources.groupFluxScratchBuffer, upload.get(), transfer.data(), sizeof(transfer))) {
        return false;
    }

    auto* commands = SDL_AcquireGPUCommandBuffer(device);
    if (commands == nullptr) {
        return false;
    }
    const SDL_GPUStorageBufferReadWriteBinding outputBuffers[]{
        {resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex], false},
        {activeDomainBoundaryLedgerBuffer(resources), false},
    };
    auto* pass = SDL_BeginGPUComputePass(commands, nullptr, 0U, outputBuffers, 2U);
    if (pass == nullptr) {
        SDL_CancelGPUCommandBuffer(commands);
        return false;
    }
    SDL_BindGPUComputePipeline(pass, resources.surfaceCouplingRefluxPipeline);
    SDL_GPUBuffer* inputBuffers[]{resources.groupFluxScratchBuffer, resources.materialTableBuffer};
    SDL_BindGPUComputeStorageBuffers(pass, 0U, inputBuffers, 2U);
    SurfaceCouplingRefluxUniforms uniforms{};
    uniforms.scratchEntryCount = ringCellCount;
    SDL_PushGPUComputeUniformData(commands, 0U, &uniforms, sizeof(uniforms));
    SDL_DispatchGPUCompute(pass, 1U, 1U, 1U);
    SDL_EndGPUComputePass(pass);
    std::vector<engine::gpu::GpuSurfaceCellState> actual;
    double elapsedMilliseconds = 0.0;
    if (!waitForReflux(device, commands, elapsedMilliseconds) || !downloadActiveSurfaceStates(resources, actual)) {
        return false;
    }

    const auto& frozen = actual[freezingCellIndex];
    const auto& mobile = actual[mobileCellIndex];
    const double measuredEnthalpy = static_cast<double>(frozen.depthTemperatureProduct) + frozen.depthTemperatureProductLow;
    const float pairedMomentumMagnitude = std::hypot(pairedEastMomentum, pairedNorthMomentum);
    const float transferFraction = std::min(1.0f, maximumFineSpeedMetersPerSecond * receivingDepthMeters / pairedMomentumMagnitude);
    const float expectedEastMomentum = pairedEastMomentum * transferFraction;
    const float expectedNorthMomentum = pairedNorthMomentum * transferFraction;
    const bool passed = frozen.solidFraction == 1.0f && frozen.fluidDepthMeters == columnDepthMeters &&
        std::abs(measuredEnthalpy - frozenEnthalpy) < 1.0e-4 &&
        frozen.momentumEastMetersSquaredPerSecond == 0.0f && frozen.momentumNorthMetersSquaredPerSecond == 0.0f &&
        std::abs(mobile.momentumEastMetersSquaredPerSecond - expectedEastMomentum) < 1.0e-8f &&
        std::abs(mobile.momentumNorthMetersSquaredPerSecond - expectedNorthMomentum) < 1.0e-8f;
    std::printf(
        "[test-303] frozen fraction=%.3f, heat residual=%+.3e K*m, receiver depth=%.7f m, mobile momentum=(%.6f,%.6f), "
        "expected=(%.6f,%.6f) m^2/s, submit-to-fence=%.3f ms (%s)\n",
        frozen.solidFraction, measuredEnthalpy - frozenEnthalpy, receivingDepthMeters,
        mobile.momentumEastMetersSquaredPerSecond, mobile.momentumNorthMetersSquaredPerSecond,
        expectedEastMomentum, expectedNorthMomentum, elapsedMilliseconds, passed ? "PASS" : "FAIL"
    );
    return passed;
}

bool verifyRefluxThinFilm(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationResources& resources,
    std::vector<engine::gpu::GpuSurfaceCellState>& initialStates
) {
    using namespace engine::gpu;
    for (std::uint32_t domain = 0U; domain < gpuSurfaceDomainCount; ++domain) {
        std::fill_n(initialStates.begin() + domain * gpuSurfaceCellsPerDomain, gpuSurfaceCellsPerDomain,
            makeRefluxWaterColumn(gpuSurfaceDomainReferenceDepthMeters[domain], 0.0f));
    }
    for (std::uint32_t coordinate = 223U; coordinate <= 288U; ++coordinate) {
        for (const std::size_t index : {flatSurfaceIndex(1U, 223U, coordinate), flatSurfaceIndex(1U, 288U, coordinate),
                                       flatSurfaceIndex(1U, coordinate, 223U), flatSurfaceIndex(1U, coordinate, 288U)}) {
            initialStates[index] = makeRefluxWaterColumn(0.0f, 0.0f);
        }
    }
    constexpr float filmDepthMeters = 1.0f / 4096.0f;
    constexpr float filmSpeedMetersPerSecond = 2.0f;
    const auto movingCellIndex = flatSurfaceIndex(1U, 223U, 256U);
    const auto standingCellIndex = flatSurfaceIndex(1U, 288U, 256U);
    initialStates[movingCellIndex] = makeRefluxWaterColumn(filmDepthMeters, filmSpeedMetersPerSecond);
    initialStates[standingCellIndex] = makeRefluxWaterColumn(10.0f, 0.0f);

    if (!render::simulation::uploadActiveSurfaceStatesBlocking(resources, initialStates)) {
        return false;
    }
    auto* commands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commands == nullptr) {
        return false;
    }
    render::simulation::dispatchTwoWaySurfaceCoupling(commands, resources);
    std::vector<GpuSurfaceCellState> actual;
    double elapsedMilliseconds = 0.0;
    if (!waitForReflux(graphicsDevice.deviceHandle(), commands, elapsedMilliseconds) ||
        !render::simulation::downloadActiveSurfaceStates(resources, actual)) {
        return false;
    }

    double integratedEastMomentum = 0.0;
    double integratedNorthMomentum = 0.0;
    double energyPerDensity = 0.0;
    for (std::uint32_t domain = 0U; domain < gpuSurfaceDomainCount; ++domain) {
        const double spacingMeters = gpuSurfaceDomainSpacingMeters[domain];
        const double cellArea = spacingMeters * spacingMeters;
        for (std::uint32_t north = 0U; north < gpuSurfaceDomainDimension; ++north) {
            for (std::uint32_t east = 0U; east < gpuSurfaceDomainDimension; ++east) {
                if (domain > 0U && east >= 224U && east < 288U && north >= 224U && north < 288U) {
                    continue;
                }
                const auto& column = actual[flatSurfaceIndex(domain, east, north)];
                if (column.fluidDepthMeters > 0.0f) {
                    const double eastMomentum = column.momentumEastMetersSquaredPerSecond;
                    const double northMomentum = column.momentumNorthMetersSquaredPerSecond;
                    integratedEastMomentum += eastMomentum * cellArea;
                    integratedNorthMomentum += northMomentum * cellArea;
                    energyPerDensity += 0.5 * (eastMomentum * eastMomentum + northMomentum * northMomentum) *
                        cellArea / column.fluidDepthMeters;
                }
            }
        }
    }
    constexpr double initialMomentum = filmDepthMeters * filmSpeedMetersPerSecond; // D1 cell area is 1 m^2.
    constexpr double initialEnergyPerDensity = 0.5 * initialMomentum * filmSpeedMetersPerSecond;
    const double standingVelocity = actual[standingCellIndex].momentumEastMetersSquaredPerSecond /
        actual[standingCellIndex].fluidDepthMeters;
    const double filmSpeed = actual[movingCellIndex].momentumEastMetersSquaredPerSecond / actual[movingCellIndex].fluidDepthMeters;
    const double momentumResidual = std::hypot(integratedEastMomentum - initialMomentum, integratedNorthMomentum);
    const bool passed = actual[movingCellIndex].fluidDepthMeters > filmDepthMeters &&
        energyPerDensity <= initialEnergyPerDensity + 1.0e-7 &&
        momentumResidual < 1.0e-7 && standingVelocity >= -1.0e-8 &&
        filmSpeed >= 0.0 && filmSpeed < filmSpeedMetersPerSecond;
    std::printf("[test-303] wet film depth %.7f -> %.7f m, velocity %.5f m/s, standing %.3e m/s, "
        "composite dK/rho=%+.6e m^5/s^2, residualP=%.3e m^4/s, submit-to-fence=%.3f ms (%s)\n",
        filmDepthMeters, actual[movingCellIndex].fluidDepthMeters, filmSpeed, standingVelocity,
        energyPerDensity - initialEnergyPerDensity, momentumResidual,
        elapsedMilliseconds, passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace

bool verifyRefluxMomentum303(const render::device::GraphicsDevice& graphicsDevice) {
    const auto world = engine::world::createInitialSimulationWorld(42ULL);
    using namespace render::simulation;
    GpuSimulationResources resources{};
    if (!initializeGpuSimulationResources(graphicsDevice, world, resources)) {
        return false;
    }
    const auto releaseResources = [](GpuSimulationResources* state) { releaseGpuSimulationResources(*state); };
    const std::unique_ptr<GpuSimulationResources, decltype(releaseResources)> owner(&resources, releaseResources);
    std::vector<engine::gpu::GpuSurfaceCellState> initialStates(engine::gpu::gpuSurfaceTotalCellCount);
    const bool filmPassed = verifyRefluxThinFilm(graphicsDevice, resources, initialStates);
    const bool phasePassed = verifyRefluxPhaseLock(graphicsDevice, resources, initialStates, 1.0f);
    const bool phaseWithThinReceiverPassed = verifyRefluxPhaseLock(graphicsDevice, resources, initialStates, 1.0f / 4096.0f);
    return filmPassed && phasePassed && phaseWithThinReceiverPassed;
}

bool verifyMixedPhaseBoundaryCouplingConservation77(const render::device::GraphicsDevice& graphicsDevice) {
    using derivean::simulation::material::MaterialIdentifier;
    using derivean::simulation::material::computeGpuMaterialTableIndex;
    using derivean::simulation::material::makeMoltenMaterial;

    const MaterialIdentifier moltenPeridotite = makeMoltenMaterial(MaterialIdentifier::Peridotite);
    const float moltenSlot = static_cast<float>(computeGpuMaterialTableIndex(moltenPeridotite));
    const float solidSlot = static_cast<float>(computeGpuMaterialTableIndex(MaterialIdentifier::Peridotite));
    const float moltenTheta = static_cast<float>(
        derivean::simulation::material::computeSpecificEnthalpyEquivalentKelvin(2250.0, moltenPeridotite)
    );
    const float solidTheta = static_cast<float>(
        derivean::simulation::material::computeSpecificEnthalpyEquivalentKelvin(1000.0, moltenPeridotite)
    );

    auto buildCenteredMixedFixture = [&](float coveredDomain1DepthMeters) {
        std::vector<engine::gpu::GpuSurfaceCellState> fixture(engine::gpu::gpuSurfaceTotalCellCount);
        for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
            const float refDepth = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
            for (std::uint32_t north = 0U; north < engine::gpu::gpuSurfaceDomainDimension; ++north) {
                for (std::uint32_t east = 0U; east < engine::gpu::gpuSurfaceDomainDimension; ++east) {
                    const bool isMolten =
                        (domainIndex == 0U) ||
                        (domainIndex == 1U && east >= 224U && east < 288U && north >= 224U && north < 288U);
                    const float depth = (domainIndex == 1U && isMolten) ? coveredDomain1DepthMeters : refDepth;
                    const float temp = isMolten ? 2250.0f : 1000.0f;
                    const float theta = isMolten ? moltenTheta : solidTheta;
                    const float solid = isMolten ? 0.0f : 1.0f;
                    const float slot = isMolten ? moltenSlot : solidSlot;
                    fixture[flatSurfaceIndex(domainIndex, east, north)] = engine::gpu::GpuSurfaceCellState{
                        depth, 0.0f, 0.0f, temp, depth * theta, 0.0f, 0.0f, solid, 0.0f, slot, 0.0f, 0.0f
                    };
                }
            }
        }
        return fixture;
    };

    auto integrateDomain0Totals = [](const std::vector<engine::gpu::GpuSurfaceCellState>& states,
                                     double& outVolume,
                                     double& outEnthalpy) {
        outVolume = 0.0;
        outEnthalpy = 0.0;
        const double cellArea =
            static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[0]) *
            static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[0]);
        for (std::size_t idx = 0U; idx < engine::gpu::gpuSurfaceCellsPerDomain; ++idx) {
            outVolume += static_cast<double>(states[idx].fluidDepthMeters) * cellArea;
            outEnthalpy += static_cast<double>(states[idx].depthTemperatureProduct) * cellArea;
        }
    };

    auto runCouplingFixture = [&](const char* label,
                                  const std::vector<engine::gpu::GpuSurfaceCellState>& initialStates,
                                  double configuredMaxTempKelvin,
                                  bool expectZeroVolumeExchange,
                                  bool expectZeroEnthalpyExchange,
                                  std::vector<engine::gpu::GpuSurfaceCellState>& outAfterStates) -> bool {
        engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(77ULL);
        world.planetConfiguration.maximumTemperatureKelvin = configuredMaxTempKelvin;
        render::simulation::GpuSimulationEngine engine;
        if (!engine.initialize(graphicsDevice, world) || !engine.uploadSurfaceStatesBlocking(initialStates)) {
            engine.shutdown();
            return false;
        }
        SDL_GPUCommandBuffer* coupleCmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        engine.dispatchTwoWaySurfaceCoupling(coupleCmd);
        SDL_SubmitGPUCommandBuffer(coupleCmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        const bool downloaded = engine.downloadActiveSurfaceStates(outAfterStates);
        engine.shutdown();
        if (!downloaded) {
            return false;
        }

        double fineVolBefore = 0.0, fineEnthBefore = 0.0;
        double fineVolAfter = 0.0, fineEnthAfter = 0.0;
        integrateDomain0Totals(initialStates, fineVolBefore, fineEnthBefore);
        integrateDomain0Totals(outAfterStates, fineVolAfter, fineEnthAfter);
        const double fineDeltaV = fineVolAfter - fineVolBefore;
        const double fineDeltaH = fineEnthAfter - fineEnthBefore;

        // Integrate exact cell-by-cell exposed composite deltas to avoid FP64 cancellation against Domain 3's ~2.75e14 K*m^3 total.
        double compositeDeltaV = 0.0;
        double compositeDeltaH = 0.0;
        for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
            const double spacing = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex]);
            const double cellArea = spacing * spacing;
            for (std::uint32_t north = 0U; north < engine::gpu::gpuSurfaceDomainDimension; ++north) {
                for (std::uint32_t east = 0U; east < engine::gpu::gpuSurfaceDomainDimension; ++east) {
                    if (domainIndex > 0U && east >= 224U && east < 288U && north >= 224U && north < 288U) {
                        continue;
                    }
                    const std::size_t idx = flatSurfaceIndex(domainIndex, east, north);
                    compositeDeltaV +=
                        (static_cast<double>(outAfterStates[idx].fluidDepthMeters) -
                         static_cast<double>(initialStates[idx].fluidDepthMeters)) *
                        cellArea;
                    compositeDeltaH +=
                        (static_cast<double>(outAfterStates[idx].depthTemperatureProduct) -
                         static_cast<double>(initialStates[idx].depthTemperatureProduct)) *
                        cellArea;
                }
            }
        }

        if (expectZeroVolumeExchange) {
            if (std::abs(fineDeltaV) > 1.0e-5 || std::abs(compositeDeltaV) > 1.0e-5) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#77 %s zero-vol): fineDeltaV=%+.6f compositeDeltaV=%+.6f\n",
                    label, fineDeltaV, compositeDeltaV
                );
                return false;
            }
        } else {
            if (std::abs(fineDeltaV) < 1.0e-4) {
                std::fprintf(stderr, "[test-gpu] FAILED (#77 %s): expected non-zero fine volume exchange, got %+.6e m^3\n", label, fineDeltaV);
                return false;
            }
            const double localRelVolErr = std::abs(compositeDeltaV) / std::abs(fineDeltaV);
            if (localRelVolErr > 1.0e-4) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#77 %s vol): fineDeltaV=%+.6f m^3 compositeDeltaV=%+.6f m^3 (localRel=%.3e)\n",
                    label, fineDeltaV, compositeDeltaV, localRelVolErr
                );
                return false;
            }
        }

        if (expectZeroEnthalpyExchange) {
            if (std::abs(fineDeltaH) > 1.0e-2 || std::abs(compositeDeltaH) > 1.0e-2) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#77 %s zero-enth): fineDeltaH=%+.4f compositeDeltaH=%+.4f\n",
                    label, fineDeltaH, compositeDeltaH
                );
                return false;
            }
        } else {
            if (std::abs(fineDeltaH) < 1.0e-2) {
                std::fprintf(stderr, "[test-gpu] FAILED (#77 %s): expected non-zero fine enthalpy exchange, got %+.6e K*m^3\n", label, fineDeltaH);
                return false;
            }
            const double localRelEnthErr = std::abs(compositeDeltaH) / std::abs(fineDeltaH);
            if (localRelEnthErr > 1.0e-4) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#77 %s enth): fineDeltaH=%+.4f compositeDeltaH=%+.4f (localRel=%.3e)\n",
                    label, fineDeltaH, compositeDeltaH, localRelEnthErr
                );
                return false;
            }
        }

        // Verify every initially locked exposed cell stayed strictly unchanged.
        for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
            for (std::uint32_t north = 0U; north < engine::gpu::gpuSurfaceDomainDimension; ++north) {
                for (std::uint32_t east = 0U; east < engine::gpu::gpuSurfaceDomainDimension; ++east) {
                    if (domainIndex > 0U && east >= 224U && east < 288U && north >= 224U && north < 288U) {
                        continue;
                    }
                    const std::size_t idx = flatSurfaceIndex(domainIndex, east, north);
                    if (initialStates[idx].solidFraction >= 0.60f &&
                        std::abs(outAfterStates[idx].fluidDepthMeters - initialStates[idx].fluidDepthMeters) > 0.0f) {
                        std::fprintf(
                            stderr,
                            "[test-gpu] FAILED (#77 %s): locked cell D%u(%u,%u) moved from %.6f to %.6f m\n",
                            label, domainIndex, east, north,
                            initialStates[idx].fluidDepthMeters, outAfterStates[idx].fluidDepthMeters
                        );
                        return false;
                    }
                }
            }
        }
        return true;
    };

    // 1. Sealed solid ring around molten interior -> exact zero exchange and zero composite drift.
    {
        const auto sealedFixture = buildCenteredMixedFixture(17.0f);
        std::vector<engine::gpu::GpuSurfaceCellState> afterStates;
        if (!runCouplingFixture("sealed-frozen-ring", sealedFixture, 3200.0, true, true, afterStates)) {
            return false;
        }
    }

    // 2. Partially open ring with severely unequal donor capacities (#77 review):
    {
        auto unequalFixture = buildCenteredMixedFixture(25.0f);
        auto setMoltenRingCell = [&](std::uint32_t east, std::uint32_t north, float depth) {
            unequalFixture[flatSurfaceIndex(1U, east, north)] = engine::gpu::GpuSurfaceCellState{
                depth, 0.0f, 0.0f, 2250.0f, depth * moltenTheta, 0.0f, 0.0f, 0.0f, 0.0f, moltenSlot, 0.0f, 0.0f
            };
        };
        setMoltenRingCell(223U, 256U, 3.20001f);
        setMoltenRingCell(288U, 256U, 20.0f);

        std::vector<engine::gpu::GpuSurfaceCellState> afterStates;
        if (!runCouplingFixture("partially-open-unequal-donors", unequalFixture, 3200.0, false, false, afterStates)) {
            return false;
        }
        const float shallowAfter = afterStates[flatSurfaceIndex(1U, 223U, 256U)].fluidDepthMeters;
        const float deepAfter = afterStates[flatSurfaceIndex(1U, 288U, 256U)].fluidDepthMeters;
        const CompositePhysicalBudget beforeUnequal = integrateCompositeNonOverlappingBudget(unequalFixture);
        const CompositePhysicalBudget afterUnequal = integrateCompositeNonOverlappingBudget(afterStates);
        double fBeforeV = 0.0, fBeforeH = 0.0, fAfterV = 0.0, fAfterH = 0.0;
        integrateDomain0Totals(unequalFixture, fBeforeV, fBeforeH);
        integrateDomain0Totals(afterStates, fAfterV, fAfterH);
        std::printf(
            "[test-gpu] #77 partially-open unequal donors: fineDeltaV=%+.6f m^3 compositeDeltaV=%+.3e m^3 (localRel=%.3e) shallow=%.6f m deep=%.6f m\n",
            fAfterV - fBeforeV,
            afterUnequal.volumeCubicMeters - beforeUnequal.volumeCubicMeters,
            std::abs(afterUnequal.volumeCubicMeters - beforeUnequal.volumeCubicMeters) / std::abs(fAfterV - fBeforeV),
            shallowAfter,
            deepAfter
        );
        if (shallowAfter < 2.4f || deepAfter < 2.4f || deepAfter >= 20.0f) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#77 unequal-donors depths): shallow=%.6f m deep=%.6f m\n",
                shallowAfter, deepAfter
            );
            return false;
        }
    }

    // 3. Single shallow open donor at (288,256) with 2.41 m depth (0.01 m above 2.4 m floor).
    {
        auto shallowOnlyFixture = buildCenteredMixedFixture(25.0f);
        shallowOnlyFixture[flatSurfaceIndex(1U, 288U, 256U)] = engine::gpu::GpuSurfaceCellState{
            2.41f, 0.0f, 0.0f, 2250.0f, 2.41f * moltenTheta, 0.0f, 0.0f, 0.0f, 0.0f, moltenSlot, 0.0f, 0.0f
        };
        std::vector<engine::gpu::GpuSurfaceCellState> afterStates;
        if (!runCouplingFixture("single-shallow-donor", shallowOnlyFixture, 3200.0, false, false, afterStates)) {
            return false;
        }
    }

    // 4. Shallow receiver below old 3.2 m reflux floor (#77 review):
    //    Domain 0 molten 4 m, covered Domain 1 molten 16 m, exposed solid except (288,256) at 2.5 m ->
    //    fine loses ~0.373 m^3, receiver grows to ~2.873 m (NOT lifted to 3.2 m), composite dV == 0.
    {
        auto shallowReceiverFixture = buildCenteredMixedFixture(16.0f);
        shallowReceiverFixture[flatSurfaceIndex(1U, 288U, 256U)] = engine::gpu::GpuSurfaceCellState{
            2.5f, 0.0f, 0.0f, 2250.0f, 2.5f * moltenTheta, 0.0f, 0.0f, 0.0f, 0.0f, moltenSlot, 0.0f, 0.0f
        };
        std::vector<engine::gpu::GpuSurfaceCellState> afterStates;
        if (!runCouplingFixture("shallow-receiver-2.5m", shallowReceiverFixture, 3200.0, false, false, afterStates)) {
            return false;
        }
        const float receiverAfter = afterStates[flatSurfaceIndex(1U, 288U, 256U)].fluidDepthMeters;
        std::printf("[test-gpu] #77 shallow receiver 2.5m: receiverAfter=%.6f m\n", receiverAfter);
        if (receiverAfter <= 2.5f || receiverAfter >= 3.1f) {
            std::fprintf(stderr, "[test-gpu] FAILED (#77 shallow-receiver-2.5m): receiverAfter=%.6f m\n", receiverAfter);
            return false;
        }
    }

    // 5. Heat-only near-cap receiver (#77 review):
    //    cap = 3400 K, Domain 0 molten 3200 K / 4 m, covered Domain 1 molten 2250 K / 16 m,
    //    exposed solid except (288,256) molten 3399.95 K / 16 m (0.80 K*m^3 headroom).
    {
        auto heatCapFixture = buildCenteredMixedFixture(16.0f);
        const float hot3200Theta = static_cast<float>(
            derivean::simulation::material::computeSpecificEnthalpyEquivalentKelvin(3200.0, moltenPeridotite)
        );
        const float near3400Theta = static_cast<float>(
            derivean::simulation::material::computeSpecificEnthalpyEquivalentKelvin(3399.95, moltenPeridotite)
        );
        for (std::size_t idx = 0U; idx < engine::gpu::gpuSurfaceCellsPerDomain; ++idx) {
            heatCapFixture[idx].temperatureKelvin = 3200.0f;
            heatCapFixture[idx].depthTemperatureProduct = heatCapFixture[idx].fluidDepthMeters * hot3200Theta;
        }
        heatCapFixture[flatSurfaceIndex(1U, 288U, 256U)] = engine::gpu::GpuSurfaceCellState{
            16.0f, 0.0f, 0.0f, 3399.95f, 16.0f * near3400Theta, 0.0f, 0.0f, 0.0f, 0.0f, moltenSlot, 0.0f, 0.0f
        };
        std::vector<engine::gpu::GpuSurfaceCellState> afterStates;
        if (!runCouplingFixture("heat-only-near-cap-3400K", heatCapFixture, 3400.0, true, false, afterStates)) {
            return false;
        }
        const float receiverTempAfter = afterStates[flatSurfaceIndex(1U, 288U, 256U)].temperatureKelvin;
        std::printf("[test-gpu] #77 heat-only near-cap 3400K: receiverTempAfter=%.5f K\n", receiverTempAfter);
        if (receiverTempAfter < 3399.95f || receiverTempAfter > 3400.001f) {
            std::fprintf(stderr, "[test-gpu] FAILED (#77 heat-only-near-cap): T=%.4f K\n", receiverTempAfter);
            return false;
        }
    }

    // 6. Heat-only at-cap receiver (#77 review):
    //    default 3200 K cap, Domain 0 3200 K / 32 m, covered Domain 1 2000 K / 44 m, (288,256) 3200 K / 44 m ->
    //    zero receiver headroom -> exact zero unbacked heat loss.
    {
        auto atCapFixture = buildCenteredMixedFixture(44.0f);
        const float hot3200Theta = static_cast<float>(
            derivean::simulation::material::computeSpecificEnthalpyEquivalentKelvin(3200.0, moltenPeridotite)
        );
        const float hot2000Theta = static_cast<float>(
            derivean::simulation::material::computeSpecificEnthalpyEquivalentKelvin(2000.0, moltenPeridotite)
        );
        for (std::size_t idx = 0U; idx < engine::gpu::gpuSurfaceCellsPerDomain; ++idx) {
            atCapFixture[idx].fluidDepthMeters = 32.0f;
            atCapFixture[idx].temperatureKelvin = 3200.0f;
            atCapFixture[idx].depthTemperatureProduct = 32.0f * hot3200Theta;
        }
        for (std::uint32_t north = 224U; north < 288U; ++north) {
            for (std::uint32_t east = 224U; east < 288U; ++east) {
                auto& cell = atCapFixture[flatSurfaceIndex(1U, east, north)];
                cell.fluidDepthMeters = 44.0f;
                cell.temperatureKelvin = 2000.0f;
                cell.depthTemperatureProduct = 44.0f * hot2000Theta;
            }
        }
        atCapFixture[flatSurfaceIndex(1U, 288U, 256U)] = engine::gpu::GpuSurfaceCellState{
            44.0f, 0.0f, 0.0f, 3200.0f, 44.0f * hot3200Theta, 0.0f, 0.0f, 0.0f, 0.0f, moltenSlot, 0.0f, 0.0f
        };
        std::vector<engine::gpu::GpuSurfaceCellState> afterStates;
        if (!runCouplingFixture("heat-only-at-cap-3200K", atCapFixture, 3200.0, true, true, afterStates)) {
            return false;
        }
    }

    // 7. Unequal-depth mixed solid/liquid 8x8 fine-to-coarse restriction equilibration (#77 review):
    //    Domain 1 (256, 256) starts at 16 m / 1000 K solid Peridotite; its 8x8 Domain 0 children
    //    x=256..263, y=256..263 have western half = 2 m / 1000 K (solid) and eastern half = 6 m / 2250 K (molten).
    //    Depth-weighted fine specific enthalpy = 2187.5 K -> 35% restriction yields theta = 1415.625 K,
    //    and derived T, solidFraction, and material slot must exactly match CPU phase equilibrium.
    {
        auto restrictionFixture = buildCenteredMixedFixture(16.0f);
        const auto solidEq = derivean::simulation::material::equilibratePhaseFromEnthalpy(
            static_cast<double>(solidTheta), MaterialIdentifier::Peridotite
        );
        const auto moltenEq = derivean::simulation::material::equilibratePhaseFromEnthalpy(
            static_cast<double>(moltenTheta), MaterialIdentifier::Peridotite
        );
        const float solidMatSlot = static_cast<float>(computeGpuMaterialTableIndex(solidEq.effectiveMaterialIdentifier));
        const float moltenMatSlot = static_cast<float>(computeGpuMaterialTableIndex(moltenEq.effectiveMaterialIdentifier));

        restrictionFixture[flatSurfaceIndex(1U, 256U, 256U)] = engine::gpu::GpuSurfaceCellState{
            16.0f, 0.0f, 0.0f, static_cast<float>(solidEq.temperatureKelvin),
            16.0f * solidTheta, 0.0f, 0.0f, static_cast<float>(solidEq.solidFraction),
            0.0f, solidMatSlot, 0.0f, 0.0f, 0.0f, 0.0f, solidSlot, 2000.0f
        };
        for (std::uint32_t north = 256U; north < 264U; ++north) {
            for (std::uint32_t east = 256U; east < 264U; ++east) {
                const bool isWestHalf = (east < 260U);
                const float childDepth = isWestHalf ? 2.0f : 6.0f;
                const float childTheta = isWestHalf ? solidTheta : moltenTheta;
                const auto& eq = isWestHalf ? solidEq : moltenEq;
                const float slot = isWestHalf ? solidMatSlot : moltenMatSlot;
                const float velEast = isWestHalf ? 0.0f : 1.5f;
                restrictionFixture[flatSurfaceIndex(0U, east, north)] = engine::gpu::GpuSurfaceCellState{
                    childDepth, childDepth * velEast, 0.0f, static_cast<float>(eq.temperatureKelvin),
                    childDepth * childTheta, 0.0f, 0.0f, static_cast<float>(eq.solidFraction),
                    0.0f, slot, 0.0f, 0.0f, 0.0f, 0.0f, solidSlot, 2000.0f
                };
            }
        }

        std::vector<engine::gpu::GpuSurfaceCellState> afterStates;
        if (!runCouplingFixture("unequal-depth-mixed-restriction", restrictionFixture, 3200.0, true, true, afterStates)) {
            return false;
        }
        const auto& coarseCell = afterStates[flatSurfaceIndex(1U, 256U, 256U)];
        const double actualTheta =
            (static_cast<double>(coarseCell.depthTemperatureProduct) +
             static_cast<double>(coarseCell.depthTemperatureProductLow)) /
            std::max(static_cast<double>(coarseCell.fluidDepthMeters), 1.0e-3);
        const double expectedFineTheta =
            (2.0 * static_cast<double>(solidTheta) + 6.0 * static_cast<double>(moltenTheta)) / 8.0;
        const double expectedCoarseTheta =
            static_cast<double>(solidTheta) + 0.35 * (expectedFineTheta - static_cast<double>(solidTheta));
        const auto expectedEq = derivean::simulation::material::equilibratePhaseFromEnthalpy(
            expectedCoarseTheta, MaterialIdentifier::Peridotite
        );
        const std::uint32_t expectedSlot = computeGpuMaterialTableIndex(expectedEq.effectiveMaterialIdentifier);
        const std::uint32_t actualSlot = static_cast<std::uint32_t>(std::lround(coarseCell.gpuMaterialIndex));

        std::printf(
            "[test-gpu] #77 mixed restriction D1(256,256): theta=%.4f (exp %.4f) T=%.4f (exp %.4f) solid=%.5f (exp %.5f) slot=%u (exp %u)\n",
            actualTheta, expectedCoarseTheta,
            coarseCell.temperatureKelvin, expectedEq.temperatureKelvin,
            coarseCell.solidFraction, expectedEq.solidFraction,
            actualSlot, expectedSlot
        );
        if (std::abs(actualTheta - expectedCoarseTheta) > 0.05 ||
            std::abs(static_cast<double>(coarseCell.temperatureKelvin) - expectedEq.temperatureKelvin) > 0.05 ||
            std::abs(static_cast<double>(coarseCell.solidFraction) - expectedEq.solidFraction) > 1.0e-4 ||
            actualSlot != expectedSlot ||
            (expectedEq.isRheologicallyLocked &&
             (std::abs(coarseCell.momentumEastMetersSquaredPerSecond) > 0.0f ||
              std::abs(coarseCell.momentumNorthMetersSquaredPerSecond) > 0.0f))) {
            std::fprintf(stderr, "[test-gpu] FAILED (#77 unequal-depth-mixed-restriction phase/enthalpy mismatch)\n");
            return false;
        }
    }

    // 8. Conserved-state (h, h*theta, h*u, h*v) 8x8 restriction when BOTH projected depth and specific enthalpy change (#77 review):
    //    Domain 1 (256, 256) starts at 16 m / theta = 1440 K (locked mushy crust, momentum = 0); its 8x8 Domain 0 children
    //    x=256..263, y=256..263 have western half = 2 m / 1000 K (solid, u=0) and eastern half = 14 m / 2250 K (molten, u=1.5 m/s).
    //    Child projection gives targetH = 20 m, targetEnthalpy = 47,708.333 K*m, targetMomEast = 26.25 m^2/s.
    //    Direct conserved-state 35% blend yields depth = 17.4 m, columnEnthalpy = 31,673.917 K*m,
    //    theta = 1820.340 K -> solidFraction = 54.9636% (mobile molten slot), momentumEast = 9.1875 m^2/s,
    //    whereas separate intensive blending would wrongly freeze the cell at 60.26% solid with zero momentum.
    {
        auto depthChangeFixture = buildCenteredMixedFixture(16.0f);
        const float initialCoarseTheta = 1440.0f;
        const auto initialCoarseEq = derivean::simulation::material::equilibratePhaseFromEnthalpy(
            static_cast<double>(initialCoarseTheta), MaterialIdentifier::Peridotite
        );
        const auto solidEq = derivean::simulation::material::equilibratePhaseFromEnthalpy(
            static_cast<double>(solidTheta), MaterialIdentifier::Peridotite
        );
        const auto moltenEq = derivean::simulation::material::equilibratePhaseFromEnthalpy(
            static_cast<double>(moltenTheta), MaterialIdentifier::Peridotite
        );
        const float initialCoarseSlot =
            static_cast<float>(computeGpuMaterialTableIndex(initialCoarseEq.effectiveMaterialIdentifier));
        const float solidMatSlot = static_cast<float>(computeGpuMaterialTableIndex(solidEq.effectiveMaterialIdentifier));
        const float moltenMatSlot = static_cast<float>(computeGpuMaterialTableIndex(moltenEq.effectiveMaterialIdentifier));

        depthChangeFixture[flatSurfaceIndex(1U, 256U, 256U)] = engine::gpu::GpuSurfaceCellState{
            16.0f, 0.0f, 0.0f, static_cast<float>(initialCoarseEq.temperatureKelvin),
            16.0f * initialCoarseTheta, 0.0f, 0.0f, static_cast<float>(initialCoarseEq.solidFraction),
            0.0f, initialCoarseSlot, 0.0f, 0.0f, 0.0f, 0.0f, solidSlot, 2000.0f
        };
        for (std::uint32_t north = 256U; north < 264U; ++north) {
            for (std::uint32_t east = 256U; east < 264U; ++east) {
                const bool isWestHalf = (east < 260U);
                const float childDepth = isWestHalf ? 2.0f : 14.0f;
                const float childTheta = isWestHalf ? solidTheta : moltenTheta;
                const auto& eq = isWestHalf ? solidEq : moltenEq;
                const float slot = isWestHalf ? solidMatSlot : moltenMatSlot;
                const float velEast = isWestHalf ? 0.0f : 1.5f;
                depthChangeFixture[flatSurfaceIndex(0U, east, north)] = engine::gpu::GpuSurfaceCellState{
                    childDepth, childDepth * velEast, 0.0f, static_cast<float>(eq.temperatureKelvin),
                    childDepth * childTheta, 0.0f, 0.0f, static_cast<float>(eq.solidFraction),
                    0.0f, slot, 0.0f, 0.0f, 0.0f, 0.0f, solidSlot, 2000.0f
                };
            }
        }

        std::vector<engine::gpu::GpuSurfaceCellState> afterStates;
        if (!runCouplingFixture("conserved-state-depth-changing-restriction", depthChangeFixture, 3200.0, true, true, afterStates)) {
            return false;
        }

        // Verify exact exposed exterior-ring totals around Domain 1's [224..287] footprint.
        double ringDeltaV = 0.0;
        double ringDeltaH = 0.0;
        const double domain1CellArea =
            static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[1]) *
            static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[1]);
        for (std::uint32_t north = 223U; north <= 288U; ++north) {
            for (std::uint32_t east = 223U; east <= 288U; ++east) {
                if (east >= 224U && east <= 287U && north >= 224U && north <= 287U) {
                    continue;
                }
                const std::size_t idx = flatSurfaceIndex(1U, east, north);
                ringDeltaV +=
                    (static_cast<double>(afterStates[idx].fluidDepthMeters) -
                     static_cast<double>(depthChangeFixture[idx].fluidDepthMeters)) *
                    domain1CellArea;
                ringDeltaH +=
                    ((static_cast<double>(afterStates[idx].depthTemperatureProduct) +
                      static_cast<double>(afterStates[idx].depthTemperatureProductLow)) -
                     (static_cast<double>(depthChangeFixture[idx].depthTemperatureProduct) +
                      static_cast<double>(depthChangeFixture[idx].depthTemperatureProductLow))) *
                    domain1CellArea;
            }
        }

        const auto& coarseCell = afterStates[flatSurfaceIndex(1U, 256U, 256U)];
        const double actualDepth = static_cast<double>(coarseCell.fluidDepthMeters);
        const double actualColumnEnthalpy =
            static_cast<double>(coarseCell.depthTemperatureProduct) +
            static_cast<double>(coarseCell.depthTemperatureProductLow);
        const double actualTheta = actualColumnEnthalpy / std::max(actualDepth, 1.0e-3);
        const double actualMomEast = static_cast<double>(coarseCell.momentumEastMetersSquaredPerSecond);
        const double actualMomNorth = static_cast<double>(coarseCell.momentumNorthMetersSquaredPerSecond);

        const double expectedFineTheta =
            (2.0 * static_cast<double>(solidTheta) + 14.0 * static_cast<double>(moltenTheta)) / 16.0;
        const double expectedFineVelEast = (14.0 * 1.5) / 16.0;
        const double expectedTargetDepth = 16.0 + (((2.0 + 14.0) * 0.5) - 4.0);
        const double expectedDepth = 0.65 * 16.0 + 0.35 * expectedTargetDepth;
        const double expectedColumnEnthalpy =
            0.65 * (16.0 * static_cast<double>(initialCoarseTheta)) + 0.35 * (expectedTargetDepth * expectedFineTheta);
        const double expectedTheta = expectedColumnEnthalpy / expectedDepth;
        const double expectedMomEast = 0.35 * (expectedTargetDepth * expectedFineVelEast);
        const auto expectedEq = derivean::simulation::material::equilibratePhaseFromEnthalpy(
            expectedTheta, MaterialIdentifier::Peridotite
        );
        const std::uint32_t expectedSlot = computeGpuMaterialTableIndex(expectedEq.effectiveMaterialIdentifier);
        const std::uint32_t actualSlot = static_cast<std::uint32_t>(std::lround(coarseCell.gpuMaterialIndex));

        std::printf(
            "[test-gpu] #77 conserved restriction D1(256,256): h=%.6f (exp %.6f) H=%.3f (exp %.3f) theta=%.4f (exp %.4f) "
            "solid=%.6f (exp %.6f) slot=%u (exp %u) hu=%.6f (exp %.6f) ringDeltaV=%+.3e ringDeltaH=%+.3e\n",
            actualDepth, expectedDepth,
            actualColumnEnthalpy, expectedColumnEnthalpy,
            actualTheta, expectedTheta,
            coarseCell.solidFraction, expectedEq.solidFraction,
            actualSlot, expectedSlot,
            actualMomEast, expectedMomEast,
            ringDeltaV, ringDeltaH
        );
        if (std::abs(actualDepth - expectedDepth) > 1.0e-4 ||
            std::abs(actualColumnEnthalpy - expectedColumnEnthalpy) > 0.05 ||
            std::abs(actualTheta - expectedTheta) > 0.05 ||
            std::abs(static_cast<double>(coarseCell.temperatureKelvin) - expectedEq.temperatureKelvin) > 0.05 ||
            std::abs(static_cast<double>(coarseCell.solidFraction) - expectedEq.solidFraction) > 1.0e-4 ||
            expectedEq.isRheologicallyLocked ||
            actualSlot != expectedSlot ||
            actualSlot != static_cast<std::uint32_t>(std::lround(moltenMatSlot)) ||
            std::abs(actualMomEast - expectedMomEast) > 1.0e-3 ||
            std::abs(actualMomNorth) > 1.0e-5 ||
            std::abs(ringDeltaV) > 1.0e-5 ||
            std::abs(ringDeltaH) > 1.0e-2) {
            std::fprintf(stderr, "[test-gpu] FAILED (#77 conserved-state-depth-changing-restriction mismatch)\n");
            return false;
        }
    }

    return verifyRefluxMomentum303(graphicsDevice);
}

} // namespace derivean::application::test
