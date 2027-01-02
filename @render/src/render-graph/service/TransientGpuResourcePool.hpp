#pragma once

#include "render-graph/schema/ExternalTransientResourceBindings.hpp"
#include "render-graph/schema/RenderGraphCompilationResult.hpp"
#include "render-graph/schema/RenderGraphDefinition.hpp"
#include "render-graph/schema/TransientPoolTelemetry.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <flat_map>
#include <vector>

namespace derivean::render::renderGraph {

// RAII owner for compiled physical SDL_GPUTexture and SDL_GPUBuffer alias slots backed by 100% public SDL 3.4.22 API.
// Allocates physical slots once per native backing topology (DRS-invariant: zero per-frame allocations at steady
// state). Reference: O'Donnell (GDC 2017, FrameGraph: Extensible Rendering Architecture in Frostbite; docs/credits.md).
class TransientGpuResourcePool final {
  public:
    TransientGpuResourcePool() = default;
    ~TransientGpuResourcePool();

    TransientGpuResourcePool(const TransientGpuResourcePool&) = delete;
    TransientGpuResourcePool& operator=(const TransientGpuResourcePool&) = delete;

    [[nodiscard]] bool initialize(SDL_GPUDevice* device) noexcept;
    void release() noexcept;

    [[nodiscard]] bool matchesCachedTopology(std::uint64_t topologySignatureHash, bool enableAliasing,
                                             bool enableAsyncComputeOverlap = true) const noexcept {
        return hasCompiledPlan_ && cachedTopologySignatureHash_ == topologySignatureHash &&
               cachedAliasingEnabled_ == enableAliasing &&
               cachedAsyncComputeOverlapEnabled_ == enableAsyncComputeOverlap;
    }

    [[nodiscard]] bool rebindCachedTopology(std::uint64_t topologySignatureHash, bool enableAliasing,
                                            const ExternalTransientResourceBindings& externalBindings,
                                            bool enableAsyncComputeOverlap = true) noexcept;

    [[nodiscard]] bool prepareForGraph(const RenderGraphDefinition& definition, std::uint64_t topologySignatureHash,
                                       const ExternalTransientResourceBindings& externalBindings) noexcept;

    [[nodiscard]] SDL_GPUTexture* resolveTexture(std::uint32_t resourceIdentifier) const noexcept;
    [[nodiscard]] SDL_GPUBuffer* resolveBuffer(std::uint32_t resourceIdentifier) const noexcept;

    [[nodiscard]] bool isInitialized() const noexcept {
        return device_ != nullptr;
    }

    [[nodiscard]] bool hasCompiledPlan() const noexcept {
        return hasCompiledPlan_ && compilationResult_.valid;
    }

    // Strictly pool-owned physical GPU bytes (excludes imported external targets owned by GraphicsDevice or
    // FilmicPostProcess so PlanetSurfaceGpuMemoryBreakdown never double-counts VRAM).
    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return hasCompiledPlan_ ? compilationResult_.poolOwnedPhysicalBytes : 0ULL;
    }

    [[nodiscard]] const RenderGraphCompilationResult& compilationResult() const noexcept {
        return compilationResult_;
    }

    [[nodiscard]] TransientPoolTelemetry telemetry() const noexcept {
        return telemetry_;
    }

  private:
    void releaseOwnedPhysicalSlots() noexcept;
    [[nodiscard]] bool bindExternalHandles(const ExternalTransientResourceBindings& externalBindings) noexcept;
    void refreshTelemetry(std::uint32_t frameAllocationCount) noexcept;

    SDL_GPUDevice* device_ = nullptr;
    bool hasCompiledPlan_ = false;
    std::uint64_t cachedTopologySignatureHash_ = 0ULL;
    bool cachedAliasingEnabled_ = true;
    bool cachedAsyncComputeOverlapEnabled_ = true;
    RenderGraphCompilationResult compilationResult_{};

    std::vector<SDL_GPUTexture*> physicalTextureHandles_{};
    std::vector<bool> physicalTextureOwned_{};
    std::vector<SDL_GPUBuffer*> physicalBufferHandles_{};
    std::vector<bool> physicalBufferOwned_{};
    std::flat_map<std::uint32_t, std::uint32_t> textureIdentifierToSlot_{};
    std::flat_map<std::uint32_t, std::uint32_t> bufferIdentifierToSlot_{};

    std::uint32_t poolRecompilationCount_ = 0U;
    std::uint32_t totalGpuAllocationEvents_ = 0U;
    TransientPoolTelemetry telemetry_{};
};

} // namespace derivean::render::renderGraph
