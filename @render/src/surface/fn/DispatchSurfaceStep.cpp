// Cohesive production surface-step plan recording its continuum, AMR coupling, and thermal pass order (270 lines).
#include "surface/fn/DispatchSurfaceStep.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "time/type/SimulationClock.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "pipeline/type/SimulationPassIdentifier.hpp"
#include "surface/fn/PrepareSurfaceBufferWrites.hpp"
#include "frame/fn/SimulationExecutionPlanDispatch.hpp"
#include "thermal/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "surface/fn/DispatchSurfaceCoupling.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "surface/type/SurfaceStepUniforms.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::render::simulation {

namespace {

std::uint64_t dispatchValidatedSurfaceContinuumAndCouplingPasses(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    double startElapsedSeconds,
    double stepDeltaSeconds
) noexcept {
    const derivean::simulation::pipeline::CompiledSimulationGraph& surfaceStepGraph =
        resources.executionPlan.surfaceStepGraph;
    if (!surfaceStepGraph.isValid) {
        return 0ULL;
    }

    bool continuumStepActive = false;
    bool continuumEquilibrationActive = false;
    bool coriolisRotationActive = false;
    bool rheologyDragActive = false;
    bool twoWayCouplingActive = false;
    bool couplingEquilibrationActive = false;
    bool couplingRefluxActive = false;
    bool refluxEquilibrationActive = false;
    std::uint64_t executedPassMask = 0ULL;

    for (std::size_t passIndex = 0U; passIndex < surfaceStepGraph.orderedPasses.size(); ++passIndex) {
        if (surfaceStepGraph.activeDispatchFlags[passIndex] == 0U) {
            continue;
        }
        const derivean::simulation::pipeline::SimulationPassIdentifier passIdentifier =
            surfaceStepGraph.orderedPasses[passIndex].passIdentifier;
        switch (passIdentifier) {
            case derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceContinuumStep:
                continuumStepActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceThermodynamicEquilibration:
                continuumEquilibrationActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceCoriolisRotation:
                coriolisRotationActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceRheologyDrag:
                rheologyDragActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceTwoWayCoupling:
                twoWayCouplingActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceCouplingThermodynamicEquilibration:
                couplingEquilibrationActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceCouplingReflux:
                couplingRefluxActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceRefluxThermodynamicEquilibration:
                refluxEquilibrationActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            default:
                break;
        }
    }

    if (!continuumStepActive || !continuumEquilibrationActive || !rheologyDragActive ||
        !twoWayCouplingActive || !couplingEquilibrationActive ||
        !couplingRefluxActive || !refluxEquilibrationActive) {
        return 0ULL;
    }

    // Domain 1 (dx = 1.0 m, h = 16 m, c = 12.53 m/s) requires dt <= 0.024 s for 2D explicit Rusanov CFL <= 0.30.
    // Subdivide coarse passes whenever frame delta exceeds 0.024 s (e.g. <= 40 FPS), keeping 60 FPS single-pass.
    const std::uint32_t coarseSubstepCount =
        std::clamp(static_cast<std::uint32_t>(std::ceil(stepDeltaSeconds / 0.024)), 1U, 4U);
    const double perCoarseDeltaSeconds = stepDeltaSeconds / static_cast<double>(coarseSubstepCount);

    std::uint32_t domainZeroSubsteps =
        std::clamp(static_cast<std::uint32_t>(std::ceil(perCoarseDeltaSeconds / 0.0048)), 1U, 11U);
    if ((domainZeroSubsteps & 1U) == 0U) {
        domainZeroSubsteps += 1U;
    }
    const float domainZeroDeltaSeconds =
        static_cast<float>(perCoarseDeltaSeconds / static_cast<double>(domainZeroSubsteps));
    const float coarseDomainDeltaSeconds = static_cast<float>(perCoarseDeltaSeconds);

    SurfaceStepUniforms stepUniforms{};
    stepUniforms.domainSpacingsMeters = glm::vec4{
        engine::gpu::gpuSurfaceDomainSpacingMeters[0],
        engine::gpu::gpuSurfaceDomainSpacingMeters[1],
        engine::gpu::gpuSurfaceDomainSpacingMeters[2],
        engine::gpu::gpuSurfaceDomainSpacingMeters[3],
    };
    stepUniforms.domainReferenceDepthsMeters = glm::vec4{
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0],
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[1],
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[2],
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[3],
    };
    stepUniforms.domainStepDeltaSeconds = glm::vec4{
        domainZeroDeltaSeconds,
        coarseDomainDeltaSeconds,
        coarseDomainDeltaSeconds,
        coarseDomainDeltaSeconds,
    };
    const auto& orbitConfiguration = worldState.planetConfiguration.astronomyConfiguration;
    const auto midAstronomy = derivean::simulation::astronomy::evaluatePlanetaryAstronomy(
        orbitConfiguration, startElapsedSeconds + 0.5 * stepDeltaSeconds
    );
    const float localCoriolisParameterF =
        coriolisRotationActive
            ? static_cast<float>(
                  2.0 * midAstronomy.spinAngularVelocityRadiansPerSecond *
                  surfaceAnchor.anchorDirection.coordinateY
              )
            : 0.0f;

    stepUniforms.physicsParameters = glm::vec4{
        static_cast<float>(worldState.planetConfiguration.surfaceGravityMetersPerSecondSquared),
        static_cast<float>(worldState.planetConfiguration.turbulentBasalDragCoefficient),
        localCoriolisParameterF,
        0.0f,
    };

    auto dispatchContinuumPass = [&](SDL_GPUComputePipeline* pipeline,
                                     std::uint32_t groupCountX,
                                     std::uint32_t groupCountY,
                                     std::uint32_t dispatchDomainCount) noexcept {
        const std::uint32_t nextSurfaceIndex = selectWritableSurfaceBufferIndex(resources);
        SDL_GPUStorageBufferReadWriteBinding outputBinding{resources.surfaceCellStateBuffers[nextSurfaceIndex], false};
        SDL_GPUComputePass* stepPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &outputBinding, 1U);
        SDL_BindGPUComputePipeline(stepPass, pipeline);
        SDL_GPUBuffer* readOnlyBuffers[2] = {
            resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex],
            resources.materialTableBuffer,
        };
        SDL_BindGPUComputeStorageBuffers(stepPass, 0U, readOnlyBuffers, 2U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &stepUniforms, sizeof(stepUniforms));
        SDL_DispatchGPUCompute(stepPass, groupCountX, groupCountY, dispatchDomainCount);
        SDL_EndGPUComputePass(stepPass);
        resources.activeSurfaceBufferIndex = nextSurfaceIndex;
    };

    // Dual-substep Domain 0 passes always execute in pairs (4 substeps = 2 buffer flips) so Domain 0
    // returns to the exact same ping-pong buffer as Domains 1..3 updated in substep 0 (#130).
    constexpr std::uint32_t kDualSubstepOutputTileDimension = 12U;
    constexpr std::uint32_t kDualSubstepGroupCount =
        (engine::gpu::gpuSurfaceDomainDimension + kDualSubstepOutputTileDimension - 1U) /
        kDualSubstepOutputTileDimension;

    for (std::uint32_t coarsePass = 0U; coarsePass < coarseSubstepCount; ++coarsePass) {
        dispatchContinuumPass(resources.surfaceFluidStepPipeline, 32U, 32U, engine::gpu::gpuSurfaceDomainCount);
        std::uint32_t remainingDomainZeroSubsteps = domainZeroSubsteps - 1U;
        while (remainingDomainZeroSubsteps >= 4U && resources.surfaceFluidStepDualPipeline != nullptr) {
            dispatchContinuumPass(
                resources.surfaceFluidStepDualPipeline, kDualSubstepGroupCount, kDualSubstepGroupCount, 1U
            );
            dispatchContinuumPass(
                resources.surfaceFluidStepDualPipeline, kDualSubstepGroupCount, kDualSubstepGroupCount, 1U
            );
            remainingDomainZeroSubsteps -= 4U;
        }
        while (remainingDomainZeroSubsteps > 0U) {
            dispatchContinuumPass(resources.surfaceFluidStepPipeline, 32U, 32U, 1U);
            remainingDomainZeroSubsteps -= 1U;
        }
    }

    dispatchTwoWaySurfaceCoupling(commandBuffer, resources);
    return executedPassMask;
}

} // namespace

void dispatchSurfacePhysicsSubsteps(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    double startElapsedSeconds,
    double stepDeltaSeconds
) noexcept {
    if (stepDeltaSeconds <= 0.0 ||
        !synchronizeProductionSimulationPlan(resources, worldState.planetConfiguration)) {
        return;
    }
    const std::uint64_t executedMask = dispatchValidatedSurfaceContinuumAndCouplingPasses(
        commandBuffer,
        resources,
        worldState,
        surfaceAnchor,
        startElapsedSeconds,
        stepDeltaSeconds
    );
    if (executedMask != 0ULL) {
        resources.executionDispatchTrace.lastSurfaceStepPassMask = executedMask;
    }
}

void dispatchSurfaceStep(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    const derivean::simulation::time::SimulationClock& startElapsedClock,
    double stepDeltaSeconds
) noexcept {
    if (stepDeltaSeconds <= 0.0 ||
        !synchronizeProductionSimulationPlan(resources, worldState.planetConfiguration)) {
        return;
    }
    // The continuum pass produces a new surface slot. The ledger and anchor pass mutate their inputs.
    const bool advancesAnchorInterior = resources.executionPlan.surfaceStepGraph.isPassIdentifierActiveForDispatch(
        derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceAnchorInteriorStep
    );
    if (!prepareSurfaceBufferWrites(commandBuffer, resources, {
            .boundaryLedger = true,
            .anchorInterior = advancesAnchorInterior,
        })) {
        return;
    }
    const double startElapsedSeconds = derivean::simulation::time::toTotalSeconds(startElapsedClock);
    const std::uint64_t continuumAndCouplingMask = dispatchValidatedSurfaceContinuumAndCouplingPasses(
        commandBuffer,
        resources,
        worldState,
        surfaceAnchor,
        startElapsedSeconds,
        stepDeltaSeconds
    );
    if (continuumAndCouplingMask == 0ULL) {
        return;
    }
    const std::uint64_t thermalMask = dispatchSurfaceRadiativeCoolingPassWithClock(
        commandBuffer,
        resources,
        worldState,
        surfaceAnchor,
        startElapsedClock,
        stepDeltaSeconds,
        &resources.executionPlan.surfaceStepGraph
    );
    resources.executionDispatchTrace.lastSurfaceStepPassMask = continuumAndCouplingMask | thermalMask;
}

} // namespace derivean::render::simulation
