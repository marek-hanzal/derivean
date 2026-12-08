#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "GpuContractTests.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "surface/fn/TransferSurfaceBuffers.hpp"
#include "surface/fn/DispatchSurfaceStep.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test {

bool verifySurfaceEnthalpyTransport(const render::device::GraphicsDevice& graphicsDevice) {
    using simulation::material::MaterialIdentifier;
    constexpr auto waterMaterial = MaterialIdentifier::Water;
    constexpr float depthMeters = 4.0f;
    constexpr float temperatureKelvin = 290.0f;
    constexpr float speedMetersPerSecond = 1.0f;
    constexpr double stepSeconds = 1.0 / 60.0;
    constexpr double spacingMeters = engine::gpu::gpuSurfaceDomainSpacingMeters[0];
    constexpr std::uint32_t sourceEastIndex = engine::gpu::gpuSurfaceDomainHalfDimension;
    constexpr std::array<double, 6> binomialCoefficients{1.0, 5.0, 10.0, 10.0, 5.0, 1.0};
    constexpr int substepCount = static_cast<int>(binomialCoefficients.size()) - 1;
    constexpr double courantNumber = speedMetersPerSecond * stepSeconds / (substepCount * spacingMeters);
    constexpr float subResolutionEnthalpyKelvinMeters = 0x1p-17f;

    auto world = engine::world::createInitialSimulationWorld(42ULL);
    world.planetConfiguration.surfaceGravityMetersPerSecondSquared = 0.0;
    world.planetConfiguration.turbulentBasalDragCoefficient = 0.0;
    world.planetConfiguration.astronomyConfiguration.enableCoriolisForce = false;
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::SurfaceVoxels);

    engine::gpu::GpuSurfaceCellState waterCell{};
    waterCell.fluidDepthMeters = depthMeters;
    waterCell.momentumEastMetersSquaredPerSecond = depthMeters * speedMetersPerSecond;
    waterCell.temperatureKelvin = temperatureKelvin;
    waterCell.depthTemperatureProduct = static_cast<float>(
        depthMeters * simulation::material::computeSpecificEnthalpyEquivalentKelvin(temperatureKelvin, waterMaterial)
    );
    waterCell.gpuMaterialIndex = static_cast<float>(simulation::material::computeGpuMaterialTableIndex(waterMaterial));
    waterCell.thermodynamicMaterialIndex = waterCell.gpuMaterialIndex;
    std::vector<engine::gpu::GpuSurfaceCellState> surfaceStates(engine::gpu::gpuSurfaceTotalCellCount, waterCell);

    // With no northward speed or gravity, the east- and west-going rows are independent tracers.
    constexpr std::uint32_t westwardStartNorthIndex = engine::gpu::gpuSurfaceDomainHalfDimension;
    for (std::uint32_t northIndex = westwardStartNorthIndex; northIndex < engine::gpu::gpuSurfaceDomainDimension; ++northIndex) {
        for (std::uint32_t eastIndex = 0; eastIndex < engine::gpu::gpuSurfaceDomainDimension; ++eastIndex) {
            surfaceStates[flatSurfaceIndex(0, eastIndex, northIndex)].momentumEastMetersSquaredPerSecond =
                -waterCell.momentumEastMetersSquaredPerSecond;
        }
    }

    struct EnthalpyPulse {
        std::uint32_t northIndex;
        int downwindDirection;
        float upperEnthalpyKelvinMeters;
        float lowerEnthalpyKelvinMeters;
    };
    constexpr std::array pulses{
        EnthalpyPulse{westwardStartNorthIndex - 32, 1, 0.0f, subResolutionEnthalpyKelvinMeters},
        EnthalpyPulse{westwardStartNorthIndex + 32, -1, 0.0f, -subResolutionEnthalpyKelvinMeters},
        EnthalpyPulse{westwardStartNorthIndex - 64, 1, 0.25f, 0.0f},
    };
    for (const auto& pulse : pulses) {
        auto& source = surfaceStates[flatSurfaceIndex(0, sourceEastIndex, pulse.northIndex)];
        source.depthTemperatureProduct += pulse.upperEnthalpyKelvinMeters;
        source.depthTemperatureProductLow = pulse.lowerEnthalpyKelvinMeters;
    }

    render::simulation::GpuSimulationResources resources{};
    if (!render::simulation::initializeGpuSimulationResources(graphicsDevice, world, resources)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#226): surface resources unavailable\n");
        return false;
    }
    double surfaceStepMilliseconds = 0.0;
    const bool downloadedTransport = [&] {
        if (!render::simulation::uploadActiveSurfaceStatesBlocking(resources, surfaceStates)) {
            return false;
        }
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            return false;
        }
        // The production all-domain step and paired D0 dual passes perform five substeps without thermal sources.
        render::simulation::dispatchSurfacePhysicsSubsteps(commandBuffer, resources, world, world.surfaceAnchor, 0.0, stepSeconds);
        const auto submissionNanoseconds = SDL_GetTicksNS();
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        if (fence == nullptr) {
            return false;
        }
        const bool completed = SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1);
        surfaceStepMilliseconds = static_cast<double>(SDL_GetTicksNS() - submissionNanoseconds) * 1.0e-6;
        SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);
        return completed && render::simulation::downloadActiveSurfaceStates(resources, surfaceStates);
    }();
    render::simulation::releaseGpuSimulationResources(resources);
    if (!downloadedTransport || surfaceStates.size() != engine::gpu::gpuSurfaceTotalCellCount) {
        std::fprintf(stderr, "[test-gpu] FAILED (#226): surface step or readback failed\n");
        return false;
    }
    std::printf("[test-gpu] #226 surface step submit-to-fence %.3f ms\n", surfaceStepMilliseconds);

    bool passed = true;
    for (const auto& pulse : pulses) {
        const double initialPulseKelvinMeters = pulse.upperEnthalpyKelvinMeters + pulse.lowerEnthalpyKelvinMeters;
        const auto& undisturbed = surfaceStates[flatSurfaceIndex(0, sourceEastIndex - 16, pulse.northIndex)];
        double retained = 0.0;
        double firstNeighbor = 0.0;
        double downwindTotal = 0.0;
        double maximumProfileError = 0.0;
        for (int downwindOffset = -1; downwindOffset <= substepCount + 1; ++downwindOffset) {
            const auto eastIndex = static_cast<std::uint32_t>(
                static_cast<int>(sourceEastIndex) + downwindOffset * pulse.downwindDirection
            );
            const auto& cell = surfaceStates[flatSurfaceIndex(0, eastIndex, pulse.northIndex)];
            const double perturbationKelvinMeters =
                (static_cast<double>(cell.depthTemperatureProduct) - undisturbed.depthTemperatureProduct) +
                (static_cast<double>(cell.depthTemperatureProductLow) - undisturbed.depthTemperatureProductLow);
            const double observed = perturbationKelvinMeters / initialPulseKelvinMeters;
            if (!std::isfinite(observed)) {
                std::fprintf(stderr, "[test-gpu] FAILED (#226): non-finite transported enthalpy\n");
                return false;
            }
            // Analytic binomial profile of a passive pulse in uniform 1-D upwind advection.
            const double expected = downwindOffset >= 0 && downwindOffset <= substepCount
                ? binomialCoefficients[static_cast<std::size_t>(downwindOffset)] *
                    std::pow(courantNumber, downwindOffset) *
                    std::pow(1.0 - courantNumber, substepCount - downwindOffset)
                : 0.0;
            maximumProfileError = std::max(maximumProfileError, std::abs(observed - expected));
            if (downwindOffset == 0) {
                retained = observed;
            } else if (downwindOffset > 0) {
                downwindTotal += observed;
                if (downwindOffset == 1) {
                    firstNeighbor = observed;
                }
            }
        }
        const double balanceError = std::abs((1.0 - retained) - downwindTotal);
        // The short run leaves a small physical basal drag; it does not explain an absent transported pulse.
        const bool pulsePassed = maximumProfileError < 2.0e-4 && balanceError < 2.0e-5;
        std::printf(
            "[test-gpu] #226 %s %.9g K*m: donor=%.6f first=%.6f downstream=%.6f profileErr=%.3e balanceErr=%.3e (%s)\n",
            pulse.downwindDirection > 0 ? "east" : "west", initialPulseKelvinMeters, retained,
            firstNeighbor, downwindTotal, maximumProfileError, balanceError, pulsePassed ? "PASS" : "FAIL"
        );
        passed = pulsePassed && passed;
    }
    return passed;
}

} // namespace derivean::application::test
