#include "surface/fn/DispatchSurfaceCoupling.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "pipeline/type/SimulationPassIdentifier.hpp"
#include "surface/fn/PrepareSurfaceBufferWrites.hpp"
#include "surface/coupling/type/SurfaceCouplingRefluxUniforms.hpp"
#include "surface/coupling/type/SurfaceCouplingUniforms.hpp"
#include "surface/ledger/type/SurfaceLedgerAccumulateUniforms.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::render::simulation {

namespace {

constexpr std::uint32_t kSummarizeExteriorMomentum = 2U;

void dispatchCouplingReflux(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    const SurfaceCouplingUniforms& coupling
) noexcept {
    SDL_GPUStorageBufferReadWriteBinding rwBindings[2] = {
        SDL_GPUStorageBufferReadWriteBinding{resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex], false},
        SDL_GPUStorageBufferReadWriteBinding{activeDomainBoundaryLedgerBuffer(resources), false},
    };
    SDL_GPUComputePass* refluxPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, rwBindings, 2U);
    SDL_BindGPUComputePipeline(refluxPass, resources.surfaceCouplingRefluxPipeline);
    SDL_GPUBuffer* readOnlyBuffers[2] = {resources.groupFluxScratchBuffer, resources.materialTableBuffer};
    SDL_BindGPUComputeStorageBuffers(refluxPass, 0U, readOnlyBuffers, 2U);

    const float coarseSpacing = engine::gpu::gpuSurfaceDomainSpacingMeters[coupling.coarseDomainIndex];
    SurfaceCouplingRefluxUniforms refluxUniforms{};
    refluxUniforms.fineDomainIndex = coupling.fineDomainIndex;
    refluxUniforms.coarseDomainIndex = coupling.coarseDomainIndex;
    refluxUniforms.scratchStartOffset = coupling.scratchWriteStartOffset;
    refluxUniforms.scratchEntryCount = coupling.dispatchGroupCountX;
    refluxUniforms.coarseReferenceDepthMeters = coupling.coarseReferenceDepthMeters;
    refluxUniforms.coarseCellAreaSquareMeters = coarseSpacing * coarseSpacing;
    refluxUniforms.ringMinimumEastIndex = coupling.ringMinimumEastIndex;
    refluxUniforms.ringMaximumEastIndex = coupling.ringMaximumEastIndex;
    refluxUniforms.ringMinimumNorthIndex = coupling.ringMinimumNorthIndex;
    refluxUniforms.ringMaximumNorthIndex = coupling.ringMaximumNorthIndex;
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &refluxUniforms, sizeof(refluxUniforms));
    SDL_DispatchGPUCompute(refluxPass, 1U, 1U, 1U);
    SDL_EndGPUComputePass(refluxPass);
}

SurfaceCouplingUniforms buildSurfaceCouplingUniforms(
    const GpuSimulationResources& resources,
    std::uint32_t fineDomainIndex,
    std::uint32_t coarseDomainIndex,
    std::uint32_t couplingDirection,
    std::uint32_t scratchWriteStartOffset
) noexcept {
    const std::uint32_t targetDomainIndex = (couplingDirection == 0U) ? fineDomainIndex : coarseDomainIndex;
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
    const std::uint32_t exteriorRingCellCount = 2U * ((ringMaxEast - ringMinEast) + (ringMaxNorth - ringMinNorth));

    SurfaceCouplingUniforms uniforms{};
    uniforms.fineDomainIndex = fineDomainIndex;
    uniforms.coarseDomainIndex = coarseDomainIndex;
    uniforms.couplingDirection = couplingDirection;
    uniforms.dispatchGroupCountX = couplingDirection == 1U ? 8U : exteriorRingCellCount;
    uniforms.fineReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[fineDomainIndex];
    uniforms.coarseReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[coarseDomainIndex];
    uniforms.boundaryBlendWeight = 0.45f;
    uniforms.restrictionBlendWeight = 0.35f;
    uniforms.targetDomainCellAreaSquareMeters = targetSpacing * targetSpacing;
    uniforms.relativeOffsetEastCoarseCells = static_cast<float>(relativeOffsetEastCoarseCells);
    uniforms.relativeOffsetNorthCoarseCells = static_cast<float>(relativeOffsetNorthCoarseCells);
    uniforms.scratchWriteStartOffset = scratchWriteStartOffset;
    uniforms.ringMinimumEastIndex = ringMinEast;
    uniforms.ringMaximumEastIndex = ringMaxEast;
    uniforms.ringMinimumNorthIndex = ringMinNorth;
    uniforms.ringMaximumNorthIndex = ringMaxNorth;
    return uniforms;
}

SDL_GPUComputePass* beginSurfaceCouplingPass(
    SDL_GPUCommandBuffer* commandBuffer, const GpuSimulationResources& resources
) noexcept {
    SDL_GPUStorageBufferReadWriteBinding bindings[2] = {
        SDL_GPUStorageBufferReadWriteBinding{resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex], false},
        SDL_GPUStorageBufferReadWriteBinding{resources.groupFluxScratchBuffer, false},
    };
    SDL_GPUComputePass* pass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, bindings, 2U);
    if (pass != nullptr) {
        SDL_BindGPUComputePipeline(pass, resources.surfaceFluidCouplePipeline);
        SDL_GPUBuffer* materialBuffer = resources.materialTableBuffer;
        SDL_BindGPUComputeStorageBuffers(pass, 0U, &materialBuffer, 1U);
    }
    return pass;
}

void dispatchSurfaceCouplingPair(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    const SurfaceCouplingUniforms& uniforms
) noexcept {
    SDL_GPUComputePass* pass = beginSurfaceCouplingPass(commandBuffer, resources);
    if (pass == nullptr) {
        return;
    }
    const std::uint32_t dispatchGroupCountY = uniforms.couplingDirection == 0U ? 1U : 8U;
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
    SDL_DispatchGPUCompute(pass, uniforms.dispatchGroupCountX, dispatchGroupCountY, 1U);
    SDL_EndGPUComputePass(pass);

    if (uniforms.couplingDirection == 0U) {
        dispatchCouplingReflux(commandBuffer, resources, uniforms);
    }
}

} // namespace

void dispatchTwoWaySurfaceCoupling(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources
) noexcept {
    const derivean::simulation::pipeline::CompiledSimulationGraph& surfaceStepGraph =
        resources.executionPlan.surfaceStepGraph;
    if (!surfaceStepGraph.isValid ||
        !surfaceStepGraph.isPassIdentifierActiveForDispatch(
            derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceTwoWayCoupling
        ) ||
        !surfaceStepGraph.isPassIdentifierActiveForDispatch(
            derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceCouplingThermodynamicEquilibration
        ) ||
        !surfaceStepGraph.isPassIdentifierActiveForDispatch(
            derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceCouplingReflux
        ) ||
        !surfaceStepGraph.isPassIdentifierActiveForDispatch(
            derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceRefluxThermodynamicEquilibration
        )) {
        return;
    }

    if (!prepareSurfaceBufferWrites(commandBuffer, resources, {.surfaceCells = true, .boundaryLedger = true})) {
        return;
    }
    SDL_GPUComputePass* momentumPass = beginSurfaceCouplingPass(commandBuffer, resources);
    if (momentumPass == nullptr) {
        return;
    }
    // The central coarse reservoirs are disjoint from the outer halos written when those levels
    // are the fine side of the previous pair. Their summaries can share a pass before the V-cycle.
    for (std::uint32_t fineDomain = 0U; fineDomain + 1U < engine::gpu::gpuSurfaceDomainCount; ++fineDomain) {
        const auto uniforms = buildSurfaceCouplingUniforms(
            resources, fineDomain, fineDomain + 1U, kSummarizeExteriorMomentum, 0U
        );
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
        SDL_DispatchGPUCompute(momentumPass, 1U, 1U, 1U);
    }
    SDL_EndGPUComputePass(momentumPass);

    for (std::uint32_t offset = engine::gpu::gpuSurfaceDomainCount - 1U; offset > 0U; --offset) {
        const auto uniforms = buildSurfaceCouplingUniforms(resources, offset - 1U, offset, 0U, 0U);
        dispatchSurfaceCouplingPair(commandBuffer, resources, uniforms);
    }
    // Each restriction pair writes its 64 group totals into a disjoint [fineDomain * 64, (fineDomain + 1) * 64)
    // slice of groupFluxScratchBuffer so all three coarse ledger reductions share one compute pass (#130).
    constexpr std::uint32_t kRestrictionGroupsPerDomain = 64U;
    for (std::uint32_t fineDomain = 0U; fineDomain + 1U < engine::gpu::gpuSurfaceDomainCount; ++fineDomain) {
        const auto uniforms = buildSurfaceCouplingUniforms(
            resources, fineDomain, fineDomain + 1U, 1U, fineDomain * kRestrictionGroupsPerDomain
        );
        dispatchSurfaceCouplingPair(commandBuffer, resources, uniforms);
    }
    SDL_GPUBuffer* activeLedgerBuffer = activeDomainBoundaryLedgerBuffer(resources);
    if (resources.surfaceLedgerAccumulatePipeline != nullptr &&
        activeLedgerBuffer != nullptr &&
        resources.groupFluxScratchBuffer != nullptr) {
        SDL_GPUStorageBufferReadWriteBinding ledgerBinding{activeLedgerBuffer, false};
        SDL_GPUComputePass* accumulatePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &ledgerBinding, 1U);
        if (accumulatePass != nullptr) {
            SDL_BindGPUComputePipeline(accumulatePass, resources.surfaceLedgerAccumulatePipeline);
            SDL_GPUBuffer* scratchInput = resources.groupFluxScratchBuffer;
            SDL_BindGPUComputeStorageBuffers(accumulatePass, 0U, &scratchInput, 1U);
            for (std::uint32_t fineDomain = 0U; fineDomain + 1U < engine::gpu::gpuSurfaceDomainCount; ++fineDomain) {
                SurfaceLedgerAccumulateUniforms accumulateUniforms{};
                accumulateUniforms.targetDomainIndex = fineDomain + 1U;
                accumulateUniforms.scratchStartOffset = fineDomain * kRestrictionGroupsPerDomain;
                accumulateUniforms.scratchEntryCount = kRestrictionGroupsPerDomain;
                SDL_PushGPUComputeUniformData(commandBuffer, 0U, &accumulateUniforms, sizeof(accumulateUniforms));
                SDL_DispatchGPUCompute(accumulatePass, 1U, 1U, 1U);
            }
            SDL_EndGPUComputePass(accumulatePass);
        }
    }
}

} // namespace derivean::render::simulation
