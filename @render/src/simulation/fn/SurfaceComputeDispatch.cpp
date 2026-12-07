// Cohesive GPU surface compute pass dispatchers: substepped physics, two-way coupling, reflux, shift, cooling/geothermal, and probe (651 lines).
#include "simulation/fn/SurfaceComputeDispatch.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/fn/BuildHorizonSeamPatch.hpp"
#include "interior/fn/InteriorThermalEngine.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "material/fn/RadiativeTransfer.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/PlanetComputeDispatch.hpp"
#include "simulation/type/RadiativeJumpUniforms.hpp"
#include "simulation/type/SurfaceCouplingRefluxUniforms.hpp"
#include "simulation/type/SurfaceCouplingUniforms.hpp"
#include "simulation/type/SurfaceLedgerAccumulateUniforms.hpp"
#include "simulation/type/SurfaceProbeUniforms.hpp"
#include "simulation/type/SurfaceShiftUniforms.hpp"
#include "simulation/type/SurfaceStepUniforms.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <glm/geometric.hpp>

namespace derivean::render::simulation {

namespace {

constexpr std::uint32_t kGroupsPerDomain = 64U * 64U;
constexpr std::uint32_t kHaloPerimeterGroupCount = 496U;

void dispatchLedgerAccumulation(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    std::uint32_t targetDomainIndex,
    std::uint32_t scratchStartOffset,
    std::uint32_t scratchEntryCount
) noexcept {
    SDL_GPUStorageBufferReadWriteBinding ledgerBinding{resources.domainBoundaryLedgerBuffer, false};
    SDL_GPUComputePass* accumulatePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &ledgerBinding, 1U);
    SDL_BindGPUComputePipeline(accumulatePass, resources.surfaceLedgerAccumulatePipeline);
    SDL_GPUBuffer* scratchInput = resources.groupFluxScratchBuffer;
    SDL_BindGPUComputeStorageBuffers(accumulatePass, 0U, &scratchInput, 1U);

    SurfaceLedgerAccumulateUniforms accumulateUniforms{};
    accumulateUniforms.targetDomainIndex = targetDomainIndex;
    accumulateUniforms.scratchStartOffset = scratchStartOffset;
    accumulateUniforms.scratchEntryCount = scratchEntryCount;
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &accumulateUniforms, sizeof(accumulateUniforms));
    SDL_DispatchGPUCompute(accumulatePass, 1U, 1U, 1U);
    SDL_EndGPUComputePass(accumulatePass);
}

void dispatchCouplingReflux(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    std::uint32_t fineDomainIndex,
    std::uint32_t coarseDomainIndex,
    std::uint32_t scratchStartOffset,
    std::uint32_t scratchEntryCount,
    double relativeOffsetEastCoarseCells,
    double relativeOffsetNorthCoarseCells
) noexcept {
    SDL_GPUStorageBufferReadWriteBinding rwBindings[2] = {
        SDL_GPUStorageBufferReadWriteBinding{resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex], false},
        SDL_GPUStorageBufferReadWriteBinding{resources.domainBoundaryLedgerBuffer, false},
    };
    SDL_GPUComputePass* refluxPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, rwBindings, 2U);
    SDL_BindGPUComputePipeline(refluxPass, resources.surfaceCouplingRefluxPipeline);
    SDL_GPUBuffer* readOnlyBuffers[2] = {resources.groupFluxScratchBuffer, resources.materialTableBuffer};
    SDL_BindGPUComputeStorageBuffers(refluxPass, 0U, readOnlyBuffers, 2U);

    constexpr double kBoundaryEpsilon = 1.0e-5;
    const double fineBoxMinEast = 224.0 + relativeOffsetEastCoarseCells;
    const double fineBoxMaxEast = 288.0 + relativeOffsetEastCoarseCells;
    const double fineBoxMinNorth = 224.0 + relativeOffsetNorthCoarseCells;
    const double fineBoxMaxNorth = 288.0 + relativeOffsetNorthCoarseCells;

    const float coarseSpacing = engine::gpu::gpuSurfaceDomainSpacingMeters[coarseDomainIndex];
    SurfaceCouplingRefluxUniforms refluxUniforms{};
    refluxUniforms.fineDomainIndex = fineDomainIndex;
    refluxUniforms.coarseDomainIndex = coarseDomainIndex;
    refluxUniforms.scratchStartOffset = scratchStartOffset;
    refluxUniforms.scratchEntryCount = scratchEntryCount;
    refluxUniforms.coarseReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[coarseDomainIndex];
    refluxUniforms.coarseCellAreaSquareMeters = coarseSpacing * coarseSpacing;
    refluxUniforms.ringMinimumEastIndex =
        static_cast<std::uint32_t>(std::floor(fineBoxMinEast + kBoundaryEpsilon) - 1.0);
    refluxUniforms.ringMaximumEastIndex =
        static_cast<std::uint32_t>(std::ceil(fineBoxMaxEast - kBoundaryEpsilon));
    refluxUniforms.ringMinimumNorthIndex =
        static_cast<std::uint32_t>(std::floor(fineBoxMinNorth + kBoundaryEpsilon) - 1.0);
    refluxUniforms.ringMaximumNorthIndex =
        static_cast<std::uint32_t>(std::ceil(fineBoxMaxNorth - kBoundaryEpsilon));
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &refluxUniforms, sizeof(refluxUniforms));
    SDL_DispatchGPUCompute(refluxPass, 1U, 1U, 1U);
    SDL_EndGPUComputePass(refluxPass);
}

void dispatchSurfaceCouplingPair(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    std::uint32_t fineDomainIndex,
    std::uint32_t coarseDomainIndex,
    std::uint32_t couplingDirection
) noexcept {
    const std::uint32_t targetDomainIndex = (couplingDirection == 0U) ? fineDomainIndex : coarseDomainIndex;
    const std::uint32_t dispatchGroupsX = (couplingDirection == 0U) ? kHaloPerimeterGroupCount : 8U;
    const std::uint32_t dispatchGroupsY = (couplingDirection == 0U) ? 1U : 8U;
    const float targetSpacing = engine::gpu::gpuSurfaceDomainSpacingMeters[targetDomainIndex];
    const double coarseSpacing = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[coarseDomainIndex]);
    const double relativeOffsetEastCoarseCells =
        (resources.domainShiftRemainderEastMeters[coarseDomainIndex] -
         resources.domainShiftRemainderEastMeters[fineDomainIndex]) /
        coarseSpacing;
    const double relativeOffsetNorthCoarseCells =
        (resources.domainShiftRemainderNorthMeters[coarseDomainIndex] -
         resources.domainShiftRemainderNorthMeters[fineDomainIndex]) /
        coarseSpacing;

    SDL_GPUStorageBufferReadWriteBinding rwBindings[2] = {
        SDL_GPUStorageBufferReadWriteBinding{resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex], false},
        SDL_GPUStorageBufferReadWriteBinding{resources.groupFluxScratchBuffer, false},
    };
    SDL_GPUComputePass* pass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, rwBindings, 2U);
    SDL_BindGPUComputePipeline(pass, resources.surfaceFluidCouplePipeline);
    SDL_GPUBuffer* materialBuffer = resources.materialTableBuffer;
    SDL_BindGPUComputeStorageBuffers(pass, 0U, &materialBuffer, 1U);

    constexpr double kBoundaryEpsilon = 1.0e-5;
    const double fineBoxMinEast = 224.0 + relativeOffsetEastCoarseCells;
    const double fineBoxMaxEast = 288.0 + relativeOffsetEastCoarseCells;
    const double fineBoxMinNorth = 224.0 + relativeOffsetNorthCoarseCells;
    const double fineBoxMaxNorth = 288.0 + relativeOffsetNorthCoarseCells;
    const std::uint32_t ringMinEast =
        static_cast<std::uint32_t>(std::floor(fineBoxMinEast + kBoundaryEpsilon) - 1.0);
    const std::uint32_t ringMaxEast =
        static_cast<std::uint32_t>(std::ceil(fineBoxMaxEast - kBoundaryEpsilon));
    const std::uint32_t ringMinNorth =
        static_cast<std::uint32_t>(std::floor(fineBoxMinNorth + kBoundaryEpsilon) - 1.0);
    const std::uint32_t ringMaxNorth =
        static_cast<std::uint32_t>(std::ceil(fineBoxMaxNorth - kBoundaryEpsilon));

    SurfaceCouplingUniforms uniforms{};
    uniforms.fineDomainIndex = fineDomainIndex;
    uniforms.coarseDomainIndex = coarseDomainIndex;
    uniforms.couplingDirection = couplingDirection;
    uniforms.dispatchGroupCountX = dispatchGroupsX;
    uniforms.fineReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[fineDomainIndex];
    uniforms.coarseReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[coarseDomainIndex];
    uniforms.boundaryBlendWeight = 0.45f;
    uniforms.restrictionBlendWeight = 0.35f;
    uniforms.targetDomainCellAreaSquareMeters = targetSpacing * targetSpacing;
    uniforms.relativeOffsetEastCoarseCells = static_cast<float>(relativeOffsetEastCoarseCells);
    uniforms.relativeOffsetNorthCoarseCells = static_cast<float>(relativeOffsetNorthCoarseCells);
    uniforms.ringMinimumEastIndex = ringMinEast;
    uniforms.ringMaximumEastIndex = ringMaxEast;
    uniforms.ringMinimumNorthIndex = ringMinNorth;
    uniforms.ringMaximumNorthIndex = ringMaxNorth;
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
    SDL_DispatchGPUCompute(pass, dispatchGroupsX, dispatchGroupsY, 1U);
    SDL_EndGPUComputePass(pass);

    if (couplingDirection == 0U) {
        dispatchCouplingReflux(
            commandBuffer,
            resources,
            fineDomainIndex,
            coarseDomainIndex,
            0U,
            dispatchGroupsX * dispatchGroupsY,
            relativeOffsetEastCoarseCells,
            relativeOffsetNorthCoarseCells
        );
    } else {
        dispatchLedgerAccumulation(commandBuffer, resources, targetDomainIndex, 0U, dispatchGroupsX * dispatchGroupsY);
    }
}

} // namespace

void dispatchTwoWaySurfaceCoupling(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources
) noexcept {
    for (std::uint32_t offset = engine::gpu::gpuSurfaceDomainCount - 1U; offset > 0U; --offset) {
        dispatchSurfaceCouplingPair(commandBuffer, resources, offset - 1U, offset, 0U);
    }
    for (std::uint32_t fineDomain = 0U; fineDomain + 1U < engine::gpu::gpuSurfaceDomainCount; ++fineDomain) {
        dispatchSurfaceCouplingPair(commandBuffer, resources, fineDomain, fineDomain + 1U, 1U);
    }
}

void dispatchSurfacePhysicsSubsteps(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    double startElapsedSeconds,
    double stepDeltaSeconds
) noexcept {
    if (stepDeltaSeconds <= 0.0) {
        return;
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
    const auto& orbitConfig = worldState.planetConfiguration.astronomyConfiguration;
    const auto midAstronomy = derivean::simulation::astronomy::evaluatePlanetaryAstronomy(
        orbitConfig, startElapsedSeconds + 0.5 * stepDeltaSeconds
    );
    const float localCoriolisParameterF =
        orbitConfig.enableCoriolisForce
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

    for (std::uint32_t coarsePass = 0U; coarsePass < coarseSubstepCount; ++coarsePass) {
        for (std::uint32_t substepIndex = 0U; substepIndex < domainZeroSubsteps; ++substepIndex) {
            const std::uint32_t nextSurfaceIndex = 1U - resources.activeSurfaceBufferIndex;
            const std::uint32_t dispatchDomainCount =
                (substepIndex == 0U) ? engine::gpu::gpuSurfaceDomainCount : 1U;
            SDL_GPUStorageBufferReadWriteBinding outputBinding{resources.surfaceCellStateBuffers[nextSurfaceIndex], false};
            SDL_GPUComputePass* stepPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &outputBinding, 1U);
            SDL_BindGPUComputePipeline(stepPass, resources.surfaceFluidStepPipeline);
            SDL_GPUBuffer* readOnlyBuffers[2] = {
                resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex],
                resources.materialTableBuffer,
            };
            SDL_BindGPUComputeStorageBuffers(stepPass, 0U, readOnlyBuffers, 2U);
            SDL_PushGPUComputeUniformData(commandBuffer, 0U, &stepUniforms, sizeof(stepUniforms));
            SDL_DispatchGPUCompute(stepPass, 64U, 64U, dispatchDomainCount);
            SDL_EndGPUComputePass(stepPass);
            resources.activeSurfaceBufferIndex = nextSurfaceIndex;
        }
    }

    dispatchTwoWaySurfaceCoupling(commandBuffer, resources);
}

void dispatchSurfaceShift(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    double shiftDeltaEastMeters,
    double shiftDeltaNorthMeters,
    const glm::vec4& planetFallbackState,
    double fallbackSpecificEnthalpyEquivalentKelvin,
    double fallbackThermalColumnDepthMeters,
    const engine::gpu::SurfacePlanetSpatialPatch* planetSpatialPatch,
    const engine::gpu::GpuCrustReliefParams* crustReliefParams
) noexcept {
    SurfaceShiftUniforms shiftUniforms{};
    shiftUniforms.domainSpacingsMeters = glm::vec4{
        engine::gpu::gpuSurfaceDomainSpacingMeters[0],
        engine::gpu::gpuSurfaceDomainSpacingMeters[1],
        engine::gpu::gpuSurfaceDomainSpacingMeters[2],
        engine::gpu::gpuSurfaceDomainSpacingMeters[3],
    };
    shiftUniforms.domainReferenceDepthsMeters = glm::vec4{
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0],
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[1],
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[2],
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[3],
    };

    bool anyDomainShifted = false;
    for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
        shiftUniforms.preShiftRemainderEastMeters[static_cast<int>(domainIndex)] =
            static_cast<float>(resources.domainShiftRemainderEastMeters[domainIndex]);
        shiftUniforms.preShiftRemainderNorthMeters[static_cast<int>(domainIndex)] =
            static_cast<float>(resources.domainShiftRemainderNorthMeters[domainIndex]);

        resources.domainShiftRemainderEastMeters[domainIndex] += shiftDeltaEastMeters;
        resources.domainShiftRemainderNorthMeters[domainIndex] += shiftDeltaNorthMeters;
        const double spacing = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex]);
        const std::int32_t shiftEast =
            static_cast<std::int32_t>(std::llround(resources.domainShiftRemainderEastMeters[domainIndex] / spacing));
        const std::int32_t shiftNorth =
            static_cast<std::int32_t>(std::llround(resources.domainShiftRemainderNorthMeters[domainIndex] / spacing));
        resources.domainShiftRemainderEastMeters[domainIndex] -= static_cast<double>(shiftEast) * spacing;
        resources.domainShiftRemainderNorthMeters[domainIndex] -= static_cast<double>(shiftNorth) * spacing;
        shiftUniforms.shiftColumnsEastPerDomain[static_cast<int>(domainIndex)] = shiftEast;
        shiftUniforms.shiftColumnsNorthPerDomain[static_cast<int>(domainIndex)] = shiftNorth;
        shiftUniforms.postShiftRemainderEastMeters[static_cast<int>(domainIndex)] =
            static_cast<float>(resources.domainShiftRemainderEastMeters[domainIndex]);
        shiftUniforms.postShiftRemainderNorthMeters[static_cast<int>(domainIndex)] =
            static_cast<float>(resources.domainShiftRemainderNorthMeters[domainIndex]);
        anyDomainShifted = anyDomainShifted || (shiftEast != 0 || shiftNorth != 0);
    }

    if (!anyDomainShifted) {
        return;
    }

    if (planetSpatialPatch != nullptr && planetSpatialPatch->hasSpatialSamples &&
        planetSpatialPatch->triangleCount > 0U &&
        resources.surfacePlanetPatchBuffer != nullptr && resources.surfacePlanetPatchUploadBuffer != nullptr) {
        const std::uint32_t clampedTriangles =
            std::min(planetSpatialPatch->triangleCount, engine::gpu::kMaxSurfacePlanetPatchTriangles);
        const std::uint32_t patchBytes =
            clampedTriangles * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuSurfacePlanetDelaunayTriangle));
        uploadBufferWithinCommandBuffer(
            resources.gpuDevice,
            commandBuffer,
            resources.surfacePlanetPatchBuffer,
            resources.surfacePlanetPatchUploadBuffer,
            planetSpatialPatch->triangles.data(),
            patchBytes
        );
        shiftUniforms.planetPatchParameters = glm::vec4{
            static_cast<float>(clampedTriangles),
            static_cast<float>(planetSpatialPatch->planetRadiusMeters),
            static_cast<float>(planetSpatialPatch->referenceFluidDepthMeters),
            0.0f,
        };
    }
    if (crustReliefParams != nullptr) {
        for (std::size_t m = 0U; m < engine::gpu::kGpuCrustReliefModeCount; ++m) {
            const auto& kv = crustReliefParams->waveVectorAndPhase[m];
            shiftUniforms.crustReliefWaveVectorAndPhase[m] = glm::vec4{kv[0], kv[1], kv[2], kv[3]};
        }
        shiftUniforms.crustReliefAmplitudes03 = glm::vec4{
            crustReliefParams->amplitudes03[0],
            crustReliefParams->amplitudes03[1],
            crustReliefParams->amplitudes03[2],
            crustReliefParams->amplitudes03[3],
        };
        shiftUniforms.crustReliefAmplitudes47 = glm::vec4{
            crustReliefParams->amplitudes47[0],
            crustReliefParams->amplitudes47[1],
            crustReliefParams->amplitudes47[2],
            crustReliefParams->amplitudes47[3],
        };
    }

    const std::uint32_t fallbackMaterialSlot = static_cast<std::uint32_t>(
        std::clamp(std::lround(static_cast<double>(planetFallbackState.z)), 0L, 127L)
    );
    const auto fallbackMaterial = derivean::simulation::material::decodeGpuMaterialTableIndex(fallbackMaterialSlot);
    // Carry full FP64 fallback specific enthalpy split into 48-bit (hi, lo) so newly exposed Domain 3 cells
    // retain sub-ULP radiative cooling without FP32 rounding collapse (#78, #86).
    const double fallbackSpecificEnthalpy = fallbackSpecificEnthalpyEquivalentKelvin;
    const float fallbackSpecificEnthalpyHigh = static_cast<float>(fallbackSpecificEnthalpy);
    const float fallbackSpecificEnthalpyLow = static_cast<float>(
        fallbackSpecificEnthalpy - static_cast<double>(fallbackSpecificEnthalpyHigh)
    );
    const auto fallbackEquilibrium =
        derivean::simulation::material::equilibratePhaseFromEnthalpy(fallbackSpecificEnthalpy, fallbackMaterial);

    shiftUniforms.planetFallbackState = glm::vec4{
        planetFallbackState.x,
        static_cast<float>(fallbackEquilibrium.temperatureKelvin),
        static_cast<float>(
            derivean::simulation::material::computeGpuMaterialTableIndex(fallbackEquilibrium.effectiveMaterialIdentifier)
        ),
        planetFallbackState.w,
    };
    shiftUniforms.planetFallbackThermodynamics = glm::vec4{
        fallbackSpecificEnthalpyHigh,
        static_cast<float>(fallbackEquilibrium.solidFraction),
        static_cast<float>(fallbackMaterialSlot),
        static_cast<float>(std::max(fallbackThermalColumnDepthMeters, 0.0)),
    };
    shiftUniforms.planetFallbackPrecision = glm::vec4{fallbackSpecificEnthalpyLow, 0.0f, 0.0f, 0.0f};
    const std::uint32_t nextSurfaceIndex = 1U - resources.activeSurfaceBufferIndex;
    SDL_GPUStorageBufferReadWriteBinding outputBindings[2] = {
        SDL_GPUStorageBufferReadWriteBinding{resources.surfaceCellStateBuffers[nextSurfaceIndex], false},
        SDL_GPUStorageBufferReadWriteBinding{resources.groupFluxScratchBuffer, false},
    };
    SDL_GPUComputePass* shiftPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, outputBindings, 2U);
    SDL_BindGPUComputePipeline(shiftPass, resources.surfaceFluidShiftPipeline);
    SDL_GPUBuffer* readOnlyBuffers[3] = {
        resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex],
        resources.materialTableBuffer,
        resources.surfacePlanetPatchBuffer,
    };
    SDL_BindGPUComputeStorageBuffers(shiftPass, 0U, readOnlyBuffers, 3U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &shiftUniforms, sizeof(shiftUniforms));
    SDL_DispatchGPUCompute(shiftPass, 64U, 64U, engine::gpu::gpuSurfaceDomainCount);
    SDL_EndGPUComputePass(shiftPass);
    resources.activeSurfaceBufferIndex = nextSurfaceIndex;

    for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
        dispatchLedgerAccumulation(commandBuffer, resources, domainIndex, domainIndex * kGroupsPerDomain, kGroupsPerDomain);
    }
}

void dispatchSurfaceRadiativeCoolingPass(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    SurfaceAnchorInteriorColumn& anchorInteriorColumn,
    double startElapsedSeconds,
    double jumpDeltaSeconds
) noexcept {
    const auto& planetConfig = worldState.planetConfiguration;
    const bool applyRadiative = planetConfig.enableRadiativeCoolingToSpace;
    const bool applyInterior = planetConfig.interiorConfiguration.enableInteriorGeothermalHeat;
    if (resources.gpuDevice == nullptr || commandBuffer == nullptr || jumpDeltaSeconds <= 0.0 ||
        (!applyRadiative && !applyInterior)) {
        return;
    }

    SDL_GPUStorageBufferReadWriteBinding surfaceBinding{
        resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex],
        false,
    };
    SDL_GPUComputePass* jumpPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &surfaceBinding, 1U);
    SDL_BindGPUComputePipeline(jumpPass, resources.surfaceRadiativeJumpPipeline);
    SDL_GPUBuffer* materialBuffer = resources.materialTableBuffer;
    SDL_BindGPUComputeStorageBuffers(jumpPass, 0U, &materialBuffer, 1U);

    RadiativeJumpUniforms jumpUniforms = buildRadiativeJumpUniforms(
        engine::gpu::gpuSurfaceTotalCellCount, worldState, surfaceAnchor, startElapsedSeconds, jumpDeltaSeconds
    );
    jumpUniforms.surfaceInteriorAnchorState = glm::vec4{
        static_cast<float>(anchorInteriorColumn.mantleTemperatureDeltaKelvin),
        static_cast<float>(anchorInteriorColumn.crustThicknessMeters),
        static_cast<float>(planetConfig.interiorConfiguration.crustSolidusTemperatureKelvin),
        0.0f,
    };
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &jumpUniforms, sizeof(jumpUniforms));
    SDL_DispatchGPUCompute(jumpPass, 64U, 64U, engine::gpu::gpuSurfaceDomainCount);
    SDL_EndGPUComputePass(jumpPass);

    // Advance the 1-cell hosting interior column mirror in lockstep (~15 ns) so subsequent macro-steps and
    // historical replays feed the exact mantle delta-T and crust thickness to SurfaceRadiativeJump (#87, #93).
    if (applyInterior) {
        using namespace derivean::simulation;
        const auto primaryMaterial = planetConfig.primaryFluidMaterial;
        const auto materialProps = material::getMaterialProperties(primaryMaterial);
        const double columnDepth = std::max(
            anchorInteriorColumn.thermalColumnDepthMeters > 0.0
                ? anchorInteriorColumn.thermalColumnDepthMeters
                : planetConfig.referenceFluidDepthMeters,
            1.0e-3
        );
        double specificEnthalpy = anchorInteriorColumn.specificEnthalpyEquivalentKelvin;
        if (applyRadiative && materialProps.thermalEmissivity > 0.0) {
            const auto moltenSample = material::equilibratePhaseFromEnthalpy(
                material::computeSpecificEnthalpyEquivalentKelvin(
                    std::max(materialProps.liquidusTemperatureKelvin, 300.0) + 100.0, primaryMaterial
                ),
                primaryMaterial
            );
            const auto lockedSample = material::equilibratePhaseFromEnthalpy(
                std::max(10.0, materialProps.solidusTemperatureKelvin - 50.0), primaryMaterial
            );
            const double liquidAlbedo =
                material::computeSurfaceSolarAlbedo(material::getMaterialProperties(moltenSample.effectiveMaterialIdentifier));
            const double solidAlbedo =
                material::computeSurfaceSolarAlbedo(material::getMaterialProperties(lockedSample.effectiveMaterialIdentifier));
            const double incidentSolarFlux = planetConfig.astronomyConfiguration.enableSolarInsolation
                ? astronomy::computeIntervalIncidentSolarFluxWattsPerSquareMeter(
                      planetConfig.astronomyConfiguration,
                      surfaceAnchor.anchorDirection,
                      startElapsedSeconds,
                      jumpDeltaSeconds
                  )
                : 0.0;
            const auto balance = material::advanceEnthalpyPhaseCoupledRadiativeBalance(
                specificEnthalpy,
                materialProps,
                columnDepth,
                incidentSolarFlux,
                liquidAlbedo,
                solidAlbedo,
                planetConfig.spaceBackgroundTemperatureKelvin,
                jumpDeltaSeconds
            );
            specificEnthalpy = balance.updatedSpecificEnthalpyEquivalentKelvin;
        }
        const auto preGeoEq = material::equilibratePhaseFromEnthalpy(specificEnthalpy, primaryMaterial);
        const double startAgeSeconds =
            planetConfig.astronomyConfiguration.initialEpochAgeSeconds + startElapsedSeconds;
        const double radDeltaK = interior::computeIntervalRadiogenicMantleDeltaTemperatureKelvin(
            planetConfig.interiorConfiguration, startAgeSeconds, jumpDeltaSeconds
        );
        const double minTheta = std::min(
            planetConfig.spaceBackgroundTemperatureKelvin,
            material::computeSpecificEnthalpyEquivalentKelvin(planetConfig.minimumTemperatureKelvin, primaryMaterial)
        );
        const double maxTheta =
            material::computeSpecificEnthalpyEquivalentKelvin(planetConfig.maximumTemperatureKelvin, primaryMaterial);
        const auto interiorResult = interior::advanceCellInteriorThermalExchange(
            planetConfig.interiorConfiguration,
            materialProps,
            columnDepth,
            specificEnthalpy,
            preGeoEq.temperatureKelvin,
            preGeoEq.solidFraction,
            anchorInteriorColumn.mantleTemperatureDeltaKelvin,
            anchorInteriorColumn.crustThicknessMeters,
            radDeltaK,
            minTheta,
            maxTheta,
            jumpDeltaSeconds
        );
        anchorInteriorColumn.specificEnthalpyEquivalentKelvin = interiorResult.updatedSurfaceSpecificEnthalpyEquivalentKelvin;
        anchorInteriorColumn.mantleTemperatureDeltaKelvin = interiorResult.updatedMantleTemperatureDeltaKelvin;
        anchorInteriorColumn.crustThicknessMeters = interiorResult.updatedCrustThicknessMeters;
    }
}

void dispatchSurfaceRaymarchProbe(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const glm::vec3& cameraRayOriginMeters,
    const glm::vec3& cameraRayDirectionUnit
) noexcept {
    // Lazily upload the 48 closest live spherical Delaunay triangles in the active anchor's ENU basis
    // so SurfaceProbe evaluates the exact same D3 outer-collar morph as SurfaceEmitVisibleQuads (#108).
    const auto& planetGrid = worldState.planetGrid;
    if (planetGrid.totalCellCount > 0U && resources.probeHorizonSeamPatchBuffer != nullptr &&
        resources.probeHorizonSeamPatchUploadBuffer != nullptr) {
        const glm::vec3 anchorUp{
            static_cast<float>(worldState.surfaceAnchor.upAxis.coordinateX),
            static_cast<float>(worldState.surfaceAnchor.upAxis.coordinateY),
            static_cast<float>(worldState.surfaceAnchor.upAxis.coordinateZ),
        };
        const glm::vec3 anchorEast{
            static_cast<float>(worldState.surfaceAnchor.eastAxis.coordinateX),
            static_cast<float>(worldState.surfaceAnchor.eastAxis.coordinateY),
            static_cast<float>(worldState.surfaceAnchor.eastAxis.coordinateZ),
        };
        const bool needsPatchUpload =
            (resources.probeHorizonSeamTriangleCount == 0U) ||
            (resources.cachedProbeSeamPlanetCellCount != planetGrid.totalCellCount) ||
            (glm::length(anchorUp - resources.cachedProbeSeamAnchorUp) > 1.0e-7f) ||
            (glm::length(anchorEast - resources.cachedProbeSeamAnchorEast) > 1.0e-7f);
        if (needsPatchUpload) {
            std::array<engine::gpu::GpuHorizonSeamTriangle, engine::gpu::kMaxHorizonSeamTriangles> seamTriangles{};
            const std::uint32_t seamCount =
                engine::gpu::buildHorizonSeamPatchTriangles(planetGrid, worldState.surfaceAnchor, seamTriangles);
            if (seamCount > 0U) {
                uploadBufferWithinCommandBuffer(
                    resources.gpuDevice,
                    commandBuffer,
                    resources.probeHorizonSeamPatchBuffer,
                    resources.probeHorizonSeamPatchUploadBuffer,
                    seamTriangles.data(),
                    seamCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuHorizonSeamTriangle))
                );
                resources.probeHorizonSeamTriangleCount = seamCount;
                resources.cachedProbeSeamPlanetCellCount = planetGrid.totalCellCount;
                resources.cachedProbeSeamAnchorUp = anchorUp;
                resources.cachedProbeSeamAnchorEast = anchorEast;
            }
        }
    }

    SDL_GPUStorageBufferReadWriteBinding probeBinding{resources.probeOutputBuffer, true};
    SDL_GPUComputePass* probePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &probeBinding, 1U);
    SDL_BindGPUComputePipeline(probePass, resources.surfaceProbePipeline);
    SDL_GPUBuffer* inputBuffers[3] = {
        resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex],
        resources.probeHorizonSeamPatchBuffer,
        resources.planetCellStateBuffers[resources.activePlanetBufferIndex],
    };
    SDL_BindGPUComputeStorageBuffers(probePass, 0U, inputBuffers, 3U);

    float seamCountBits = 0.0f;
    std::memcpy(&seamCountBits, &resources.probeHorizonSeamTriangleCount, sizeof(seamCountBits));

    SurfaceProbeUniforms probeUniforms{};
    probeUniforms.rayOriginMeters = glm::vec4{
        cameraRayOriginMeters,
        static_cast<float>(worldState.planetConfiguration.planetRadiusMeters),
    };
    probeUniforms.rayDirectionUnit = glm::vec4{cameraRayDirectionUnit, 45000.0f};
    probeUniforms.domainSpacingsMeters = glm::vec4{
        engine::gpu::gpuSurfaceDomainSpacingMeters[0],
        engine::gpu::gpuSurfaceDomainSpacingMeters[1],
        engine::gpu::gpuSurfaceDomainSpacingMeters[2],
        engine::gpu::gpuSurfaceDomainSpacingMeters[3],
    };
    probeUniforms.domainReferenceDepthsMeters = glm::vec4{
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0],
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[1],
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[2],
        engine::gpu::gpuSurfaceDomainReferenceDepthMeters[3],
    };
    probeUniforms.playerPositionAndPadding = glm::vec4{
        worldState.cameraState.surfacePositionMeters.x,
        -worldState.cameraState.surfacePositionMeters.z,
        static_cast<float>(worldState.planetConfiguration.referenceFluidDepthMeters),
        seamCountBits,
    };
    probeUniforms.domainRemainderEastMeters = glm::vec4{
        static_cast<float>(resources.domainShiftRemainderEastMeters[0]),
        static_cast<float>(resources.domainShiftRemainderEastMeters[1]),
        static_cast<float>(resources.domainShiftRemainderEastMeters[2]),
        static_cast<float>(resources.domainShiftRemainderEastMeters[3]),
    };
    probeUniforms.domainRemainderNorthMeters = glm::vec4{
        static_cast<float>(resources.domainShiftRemainderNorthMeters[0]),
        static_cast<float>(resources.domainShiftRemainderNorthMeters[1]),
        static_cast<float>(resources.domainShiftRemainderNorthMeters[2]),
        static_cast<float>(resources.domainShiftRemainderNorthMeters[3]),
    };
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &probeUniforms, sizeof(probeUniforms));
    SDL_DispatchGPUCompute(probePass, 1U, 4U, 1U);
    SDL_EndGPUComputePass(probePass);
}

} // namespace derivean::render::simulation
