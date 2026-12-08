#include "SurfaceDragHeatingTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "surface/fn/TransferSurfaceBuffers.hpp"
#include "surface/fn/DispatchSurfaceStep.hpp"

#include <SDL3/SDL.h>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test {

bool verifySurfaceDragHeating(const render::device::GraphicsDevice& graphicsDevice) {
    using simulation::material::MaterialIdentifier;
    constexpr float depthMeters = 4.0f;
    constexpr float temperatureKelvin = 290.0f;
    constexpr std::uint32_t eastCenterIndex = engine::gpu::gpuSurfaceDomainHalfDimension;
    constexpr std::uint32_t movingNorthIndex = engine::gpu::gpuSurfaceDomainDimension / 8;
    constexpr std::uint32_t restingNorthStart = engine::gpu::gpuSurfaceDomainDimension / 4;
    constexpr std::uint32_t cappedNorthStart = 3 * restingNorthStart;
    constexpr std::uint32_t cappedNorthIndex = cappedNorthStart + movingNorthIndex;

    auto world = engine::world::createInitialSimulationWorld(42ULL);
    auto& configuration = world.planetConfiguration;
    configuration.astronomyConfiguration.enableCoriolisForce = false;
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::SurfaceVoxels);

    render::simulation::GpuSimulationResources resources{};
    if (!render::simulation::initializeGpuSimulationResources(graphicsDevice, world, resources)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#175): surface resources unavailable\n");
        return false;
    }

    std::vector<engine::gpu::GpuSurfaceCellState> surfaceStates;
    auto verifyResistance = [&](MaterialIdentifier identifier, float eastSpeed, double gravity, double stepSeconds) {
        const bool isWater = identifier == MaterialIdentifier::Water;
        const char* materialName = isWater ? "water" : "sand";
        const auto material = simulation::material::getMaterialProperties(identifier);
        configuration.surfaceGravityMetersPerSecondSquared = gravity;

        engine::gpu::GpuSurfaceCellState moving{};
        moving.fluidDepthMeters = depthMeters;
        moving.momentumEastMetersSquaredPerSecond = depthMeters * eastSpeed;
        moving.temperatureKelvin = temperatureKelvin;
        moving.depthTemperatureProduct = static_cast<float>(
            depthMeters * simulation::material::computeSpecificEnthalpyEquivalentKelvin(temperatureKelvin, identifier)
        );
        moving.gpuMaterialIndex = static_cast<float>(simulation::material::computeGpuMaterialTableIndex(identifier));
        moving.thermodynamicMaterialIndex = moving.gpuMaterialIndex;
        moving.cumulativeRadiatedDepthTemperature = 0.25f;
        moving.cumulativeRadiatedDepthTemperatureLow = 0x1p-30f;
        auto resting = moving;
        resting.momentumEastMetersSquaredPerSecond = 0.0f;
        resting.momentumNorthMetersSquaredPerSecond = 0.0f;
        auto capped = moving;
        capped.temperatureKelvin = static_cast<float>(configuration.maximumTemperatureKelvin);
        capped.depthTemperatureProduct = static_cast<float>(
            depthMeters * simulation::material::computeSpecificEnthalpyEquivalentKelvin(capped.temperatureKelvin, identifier)
        );

        surfaceStates.assign(engine::gpu::gpuSurfaceTotalCellCount, moving);
        for (std::uint32_t northIndex = restingNorthStart; northIndex < engine::gpu::gpuSurfaceDomainDimension; ++northIndex) {
            const auto& initial = isWater && northIndex >= cappedNorthStart ? capped : resting;
            for (std::uint32_t eastIndex = 0; eastIndex < engine::gpu::gpuSurfaceDomainDimension; ++eastIndex) {
                surfaceStates[flatSurfaceIndex(0, eastIndex, northIndex)] = initial;
            }
        }
        if (!render::simulation::uploadActiveSurfaceStatesBlocking(resources, surfaceStates)) {
            return false;
        }

        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            return false;
        }
        // The live continuum dispatch exercises resistance with the radiative and interior passes isolated.
        render::simulation::dispatchSurfacePhysicsSubsteps(commandBuffer, resources, world, world.surfaceAnchor, 0.0, stepSeconds);
        const auto submissionNanoseconds = SDL_GetTicksNS();
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        if (fence == nullptr) {
            return false;
        }
        const bool completed = SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1);
        const double stepMilliseconds = static_cast<double>(SDL_GetTicksNS() - submissionNanoseconds) * 1.0e-6;
        SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);
        if (!completed || !render::simulation::downloadActiveSurfaceStates(resources, surfaceStates) ||
            surfaceStates.size() != engine::gpu::gpuSurfaceTotalCellCount) {
            return false;
        }

        auto kineticEnergyPerArea = [&](const engine::gpu::GpuSurfaceCellState& cell) {
            const double eastMomentum = cell.momentumEastMetersSquaredPerSecond;
            const double northMomentum = cell.momentumNorthMetersSquaredPerSecond;
            return 0.5 * material.referenceDensityKilogramsPerCubicMeter *
                (eastMomentum * eastMomentum + northMomentum * northMomentum) / cell.fluidDepthMeters;
        };
        auto thermalEnergyChangePerArea = [&](const auto& initial, const auto& final) {
            const double enthalpyChange =
                (static_cast<double>(final.depthTemperatureProduct) - initial.depthTemperatureProduct) +
                (static_cast<double>(final.depthTemperatureProductLow) - initial.depthTemperatureProductLow);
            return material.referenceDensityKilogramsPerCubicMeter *
                material.specificHeatCapacityJoulesPerKilogramKelvin * enthalpyChange;
        };
        auto radiationUnchanged = [&](const auto& final) {
            return final.cumulativeRadiatedDepthTemperature == moving.cumulativeRadiatedDepthTemperature &&
                final.cumulativeRadiatedDepthTemperatureLow == moving.cumulativeRadiatedDepthTemperatureLow;
        };

        const auto& moved = surfaceStates[flatSurfaceIndex(0, eastCenterIndex, movingNorthIndex)];
        const auto& stayed = surfaceStates[flatSurfaceIndex(0, eastCenterIndex, engine::gpu::gpuSurfaceDomainHalfDimension)];
        const double kineticLossJoulesPerSquareMeter = kineticEnergyPerArea(moving) - kineticEnergyPerArea(moved);
        const double thermalGainJoulesPerSquareMeter = thermalEnergyChangePerArea(moving, moved);
        const double closureError = thermalGainJoulesPerSquareMeter - kineticLossJoulesPerSquareMeter;
        // The fixture uses uniform columns and reads both energy changes independently from GPU state.
        const bool movingPassed = moved.fluidDepthMeters == depthMeters &&
            kineticLossJoulesPerSquareMeter > 1.0 && std::abs(closureError) < 0.001 && radiationUnchanged(moved) &&
            (isWater || kineticEnergyPerArea(moved) == 0.0);
        const bool restingPassed = stayed.fluidDepthMeters == depthMeters && kineticEnergyPerArea(stayed) == 0.0 &&
            thermalEnergyChangePerArea(resting, stayed) == 0.0 && radiationUnchanged(stayed);
        const auto& atLimit = surfaceStates[flatSurfaceIndex(0, eastCenterIndex, cappedNorthIndex)];
        const bool capPassed = !isWater ||
            (atLimit.fluidDepthMeters == depthMeters && atLimit.temperatureKelvin == capped.temperatureKelvin &&
             kineticEnergyPerArea(capped) - kineticEnergyPerArea(atLimit) > 1.0 &&
             std::abs(thermalEnergyChangePerArea(capped, atLimit)) < 0.001 && radiationUnchanged(atLimit));

        const bool passed = movingPassed && restingPassed && capPassed;
        std::printf(
            "[test-gpu] #175 %s: kinetic loss=%.6f J/m^2 thermal gain=%.6f J/m^2 closure=%+.3e J/m^2 "
            "rest=%s cap=%s submit-to-fence %.3f ms (%s)\n",
            materialName, kineticLossJoulesPerSquareMeter, thermalGainJoulesPerSquareMeter, closureError,
            restingPassed ? "PASS" : "FAIL", capPassed ? "PASS" : "FAIL", stepMilliseconds, passed ? "PASS" : "FAIL"
        );
        return passed;
    };

    const bool waterPassed = verifyResistance(MaterialIdentifier::Water, 5.0f, 0.0, 1.0 / 60.0);
    // At 16 m/s² the four-metre column has an exact 8 m/s gravity-wave speed and stops in one 4 ms substep.
    const bool sandPassed = verifyResistance(MaterialIdentifier::Sand, 0.03125f, 16.0, 0.004);
    render::simulation::releaseGpuSimulationResources(resources);
    if (!waterPassed || !sandPassed) {
        std::fprintf(stderr, "[test-gpu] FAILED (#175): drag heating or a control failed\n");
    }
    return waterPassed && sandPassed;
}

} // namespace derivean::application::test
