#pragma once

#include "meso-evolution/schema/MesoEvolutionOutputs.hpp"
#include "meso-evolution/schema/MesoEvolutionRecipe.hpp"
#include "resource/schema/EmbeddedComputePipelineSpecification.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string>

namespace derivean::terrain::meso_evolution {

using AcquireComputePipelineCallback =
    SDL_GPUComputePipeline* (*)(void* context, const EmbeddedComputePipelineSpecification& specification) noexcept;

// Shared RAII layered GPU compute service executing the 11 physical meso-scale surface evolution operators on a
// 2048x2048 (with 512x512 multi-scale coarse acceleration) heightfield and producing baked physical masks + exact
// FP32 standing-water display surface for SiteField, Slots, Materials, and PBR consumers.
// Every operator with weight <= 0.0F or iterationCount == 0U is skipped cleanly on the CPU (zero compute passes).
class MesoSurfaceEvolutionPipeline final {
  public:
    MesoSurfaceEvolutionPipeline() = default;
    ~MesoSurfaceEvolutionPipeline();

    MesoSurfaceEvolutionPipeline(const MesoSurfaceEvolutionPipeline&) = delete;
    MesoSurfaceEvolutionPipeline& operator=(const MesoSurfaceEvolutionPipeline&) = delete;

    [[nodiscard]] bool initialize(SDL_GPUDevice* gpuDevice, std::string& errorMessageOut,
                                  bool allocateLegacyMacroMasks = true, bool allocateScratchImmediately = true,
                                  bool allocateInternalSeedMasks = true,
                                  AcquireComputePipelineCallback acquireComputePipeline = nullptr,
                                  void* acquireComputePipelineContext = nullptr);
    void shutdown() noexcept;
    [[nodiscard]] bool ensureScratchTexturesAllocated(std::string* errorMessageOut = nullptr);
    void releaseScratchTextures() noexcept;

    [[nodiscard]] bool uploadOperatorWeightMaps(SDL_GPUCommandBuffer* commandBuffer,
                                                std::span<const std::uint32_t> operatorWeightsARgba8,
                                                std::span<const std::uint32_t> operatorWeightsBRgba8,
                                                std::span<const std::uint32_t> operatorWeightsCRgba8) noexcept;

    [[nodiscard]] bool recordEvolutionBake(SDL_GPUCommandBuffer* commandBuffer, const MesoEvolutionRecipe& recipe,
                                           SDL_GPUTexture* externalSeedElevationTexture,
                                           SDL_GPUTexture* externalSeedMasksTexture);

    [[nodiscard]] MesoEvolutionOutputs outputs() const noexcept;

    [[nodiscard]] bool hasScratchTexturesAllocated() const noexcept {
        return scratchTexturesAllocated_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return allocatedScratchGpuBytes_ + allocatedPersistentGpuBytes_;
    }

  private:
    [[nodiscard]] bool copyTexture2D(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* sourceTexture,
                                     SDL_GPUTexture* destinationTexture, std::uint32_t dimension,
                                     bool cycleDestination) const noexcept;
    [[nodiscard]] bool recordTectonicAndStratigraphyPasses(SDL_GPUCommandBuffer* commandBuffer,
                                                           const MesoEvolutionRecipe& recipe,
                                                           SDL_GPUTexture* externalSeedElevationTexture,
                                                           SDL_GPUTexture* activeSeedMasksTexture,
                                                           bool& activeElevationIsBOut, bool& activeMaterialIsBOut);
    [[nodiscard]] bool recordHydraulicAndAlluvialPasses(SDL_GPUCommandBuffer* commandBuffer,
                                                        const MesoEvolutionRecipe& recipe,
                                                        SDL_GPUTexture* activeSeedMasksTexture,
                                                        bool& activeElevationIsB, bool& activeMaterialIsB,
                                                        bool& activeFlowIsB);
    [[nodiscard]] bool recordCoarseToFineTransportPass(SDL_GPUCommandBuffer* commandBuffer,
                                                       const MesoEvolutionRecipe& recipe, std::uint32_t operatorMode,
                                                       std::uint32_t coarseIterations, std::uint32_t fineIterations,
                                                       float operatorWeight, bool& activeElevationIsB,
                                                       bool& activeMaterialIsB);
    [[nodiscard]] bool recordFineHydraulicOrThermalLoop(
        SDL_GPUCommandBuffer* commandBuffer, const MesoEvolutionRecipe& recipe, std::uint32_t passMode,
        std::uint32_t iterationCount, SDL_GPUTexture* referenceElevationTexture, SDL_GPUTexture* activeSeedMasksTexture,
        bool& activeElevationIsB, bool& activeMaterialIsB, bool& activeFlowIsB);
    [[nodiscard]] bool recordStandaloneThermalPass(SDL_GPUCommandBuffer* commandBuffer,
                                                   const MesoEvolutionRecipe& recipe,
                                                   SDL_GPUTexture* activeSeedMasksTexture, bool& activeElevationIsB,
                                                   bool& activeMaterialIsB, bool& activeFlowIsB);
    [[nodiscard]] bool recordExtendedDownsamplePass(SDL_GPUCommandBuffer* commandBuffer,
                                                    const MesoEvolutionRecipe& recipe, float activeOperatorWeight,
                                                    bool activeElevationIsB, bool activeMaterialIsB,
                                                    bool activeExtendedStateIsB, bool hasExtendedState);
    [[nodiscard]] bool recordExtendedCoarseLoop(SDL_GPUCommandBuffer* commandBuffer, const MesoEvolutionRecipe& recipe,
                                                std::uint32_t passMode, std::uint32_t iterationCount,
                                                float activeOperatorWeight, bool hasExtendedState, bool& coarseIsB,
                                                bool activeMaterialIsB, bool activeExtendedStateIsB);
    [[nodiscard]] bool recordExtendedFineUpsampleAndPolish(
        SDL_GPUCommandBuffer* commandBuffer, const MesoEvolutionRecipe& recipe, std::uint32_t upsampleMode,
        std::uint32_t finePolishMode, std::uint32_t fineIterationCount, float activeOperatorWeight, bool coarseIsB,
        bool& activeElevationIsB, bool& activeMaterialIsB, bool& activeExtendedStateIsB, bool& hasExtendedState);
    [[nodiscard]] bool recordEffusiveAndTephraPass(SDL_GPUCommandBuffer* commandBuffer,
                                                   const MesoEvolutionRecipe& recipe, bool& activeElevationIsB,
                                                   bool& activeMaterialIsB, bool& activeExtendedStateIsB,
                                                   bool& hasExtendedState);
    [[nodiscard]] bool recordKarstDissolutionPass(SDL_GPUCommandBuffer* commandBuffer,
                                                  const MesoEvolutionRecipe& recipe, bool& activeElevationIsB,
                                                  bool& activeMaterialIsB, bool& activeExtendedStateIsB,
                                                  bool& hasExtendedState);
    [[nodiscard]] bool recordMassWastingLandslidePass(SDL_GPUCommandBuffer* commandBuffer,
                                                      const MesoEvolutionRecipe& recipe, bool& activeElevationIsB,
                                                      bool& activeMaterialIsB, bool& activeExtendedStateIsB,
                                                      bool& hasExtendedState);
    [[nodiscard]] bool recordFreezeThawAndExfoliationPass(SDL_GPUCommandBuffer* commandBuffer,
                                                          const MesoEvolutionRecipe& recipe, bool& activeElevationIsB,
                                                          bool& activeMaterialIsB, bool& activeExtendedStateIsB,
                                                          bool& hasExtendedState);
    [[nodiscard]] bool recordMaskFinalizePass(SDL_GPUCommandBuffer* commandBuffer, const MesoEvolutionRecipe& recipe,
                                              bool hasExternalSeed, SDL_GPUTexture* activeSeedMasksTexture,
                                              bool activeElevationIsB, bool activeMaterialIsB, bool activeFlowIsB,
                                              bool activeExtendedStateIsB, bool hasExtendedState);

    SDL_GPUDevice* gpuDevice_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;

    // Tiny persistent 128x128 RGBA8_UNORM continuous operator-space weight maps (0.375 MiB total incl. staging).
    SDL_GPUTexture* operatorWeightsATexture_ = nullptr;
    SDL_GPUTexture* operatorWeightsBTexture_ = nullptr;
    SDL_GPUTexture* operatorWeightsCTexture_ = nullptr;
    SDL_GPUTransferBuffer* operatorWeightsUploadTransferBuffer_ = nullptr;

    SDL_GPUComputePipeline* tectonicStratigraphyPipeline_ = nullptr;
    SDL_GPUComputePipeline* hydraulicThermalPipeline_ = nullptr;
    SDL_GPUComputePipeline* surfaceTransportPipeline_ = nullptr;
    SDL_GPUComputePipeline* extendedOperatorsPipeline_ = nullptr;
    SDL_GPUComputePipeline* maskFinalizePipeline_ = nullptr;

    // Fine 2048x2048 ping-pong state textures (finalize pass aliases water/physical-mask outputs onto the 4 inactive
    // ping-pong slots, saving 112 MiB of peak scratch VRAM with zero precision loss).
    SDL_GPUTexture* elevationFineTextureA_ = nullptr;
    SDL_GPUTexture* elevationFineTextureB_ = nullptr;
    SDL_GPUTexture* seedElevationFineTexture_ = nullptr;
    SDL_GPUTexture* flowFineTextureA_ = nullptr;
    SDL_GPUTexture* flowFineTextureB_ = nullptr;
    SDL_GPUTexture* surfaceMaterialFineTextureA_ = nullptr;
    SDL_GPUTexture* surfaceMaterialFineTextureB_ = nullptr;
    SDL_GPUTexture* extendedStateFineTextureA_ = nullptr;
    SDL_GPUTexture* extendedStateFineTextureB_ = nullptr;
    SDL_GPUTexture* seedMasksFineTexture_ = nullptr;
    SDL_GPUTexture* legacyMacroMasksTexture_ = nullptr;

    // Non-owning pointers to the inactive ping-pong textures written by recordMaskFinalizePass.
    SDL_GPUTexture* finalizedWaterSurfaceTexture_ = nullptr;
    SDL_GPUTexture* finalizedPrimaryMasksTexture_ = nullptr;
    SDL_GPUTexture* finalizedSecondaryMasksTexture_ = nullptr;
    SDL_GPUTexture* finalizedTertiaryMasksTexture_ = nullptr;

    // Coarse 512x512 multi-scale acceleration ping-pong textures.
    SDL_GPUTexture* elevationCoarseTextureA_ = nullptr;
    SDL_GPUTexture* elevationCoarseTextureB_ = nullptr;
    SDL_GPUTexture* baseElevationCoarseTexture_ = nullptr;
    SDL_GPUTexture* flowCoarseTextureA_ = nullptr;
    SDL_GPUTexture* flowCoarseTextureB_ = nullptr;
    SDL_GPUTexture* surfaceMaterialCoarseTextureA_ = nullptr;
    SDL_GPUTexture* surfaceMaterialCoarseTextureB_ = nullptr;
    SDL_GPUTexture* extendedStateCoarseTextureA_ = nullptr;
    SDL_GPUTexture* extendedStateCoarseTextureB_ = nullptr;
    SDL_GPUTexture* transientFlowCoarseTextureA_ = nullptr;
    SDL_GPUTexture* transientFlowCoarseTextureB_ = nullptr;
    SDL_GPUTexture* seedMasksCoarseTexture_ = nullptr;
    SDL_GPUTexture* dummyStorageRgba8Texture_ = nullptr;
    SDL_GPUTexture* dummyStorageRgba16fTexture_ = nullptr;
    SDL_GPUTexture* dummySampledRgba8Texture_ = nullptr;
    SDL_GPUTexture* dummySampledRgba16fTexture_ = nullptr;

    std::size_t allocatedScratchGpuBytes_ = 0U;
    std::size_t allocatedPersistentGpuBytes_ = 0U;
    bool allocateLegacyMacroMasks_ = true;
    bool allocateInternalSeedMasks_ = true;
    bool ownsComputePipelines_ = true;
    bool scratchTexturesAllocated_ = false;
    bool lastOutputElevationInTextureB_ = false;
};

} // namespace derivean::terrain::meso_evolution
