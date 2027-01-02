#pragma once

#include "gpu-surfels/constant/GpuSurfelConstants.hpp"
#include "gpu-surfels/fn/AcquireGpuSurfelPipelines.hpp"
#include "gpu-surfels/fn/GpuSurfelBufferResources.hpp"
#include "gpu-surfels/schema/GpuSurfelBrickMetadata.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "sparse-sdf/schema/SparseSdfBrickBakeJob.hpp"
#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"
#include "visibility-buffer/schema/VisibilityBufferResources.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

namespace derivean::render {
namespace device {
class GraphicsDevice;
} // namespace device

namespace sparseSdf {
class SparseSignedDistanceRenderer;
} // namespace sparseSdf

namespace gpuSurfels {

// RAII GPU service owning the persistent brick-coupled 3D Surfel pool (<= 128 MB VRAM, cycle=false), incremental GPU
// scatter directly onto newly-baked Band A Sparse 3D SDF bricks, frustum + Reversed-Z Hi-Z culling, portable 2-subpass
// deterministic 32-bit compute software rasterizer (<= 4x4 px), 16x16 screen-tile groupshared rasterizer (> 4x4 px),
// and Channel 7 Unified Visibility Buffer resolve with Toksvig specular anti-aliasing.
class GpuSurfelRenderer final {
  public:
    GpuSurfelRenderer() = default;
    ~GpuSurfelRenderer();
    GpuSurfelRenderer(const GpuSurfelRenderer&) = delete;
    GpuSurfelRenderer& operator=(const GpuSurfelRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;

    [[nodiscard]] bool prepareAndScatterFrame(SDL_GPUCommandBuffer* commandBuffer,
                                              const sparseSdf::SparseSignedDistanceRenderer& sparseSdfRenderer);
    void setInactiveForCurrentFrame() noexcept;

    [[nodiscard]] bool recordSurfelVisibilityPasses(
        SDL_GPUCommandBuffer* commandBuffer, const visibilityBuffer::VisibilityBufferResources& visibilityResources,
        const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
        const world::PlanetSurfaceUniforms& surfaceUniforms,
        const sparseSdf::SparseSignedDistanceRenderer& sparseSdfRenderer, SDL_GPUTexture* hiZPyramidTexture,
        std::uint32_t hiZWidthPixels, std::uint32_t hiZHeightPixels, std::uint32_t hiZMipCount, float nearPlaneMeters,
        float farPlaneMeters, const std::optional<SDL_Rect>& viewport) noexcept;

    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] bool isSupported() const noexcept {
        return supported_ && device_ != nullptr;
    }

    [[nodiscard]] bool isActiveForCurrentFrame() const noexcept {
        return activeForCurrentFrame_ && activeBrickCount_ > 0U;
    }

    [[nodiscard]] std::uint32_t activeBrickCount() const noexcept {
        return activeBrickCount_;
    }

    [[nodiscard]] std::uint32_t maximumActiveSurfelCapacity() const noexcept {
        return activeBrickCount_ * gpuSurfelSlotsPerBrick;
    }

    [[nodiscard]] std::uint32_t lastScatteredBrickCount() const noexcept {
        return lastScatteredBrickCount_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return resources_.allocatedGpuBytes();
    }

    [[nodiscard]] double lastScatterEncodeMilliseconds() const noexcept {
        return lastScatterEncodeMilliseconds_;
    }

    [[nodiscard]] double lastRasterEncodeMilliseconds() const noexcept {
        return lastRasterEncodeMilliseconds_;
    }

    [[nodiscard]] SDL_GPUBuffer* indirectAndCountersBuffer() const noexcept {
        return resources_.indirectAndCountersBuffer;
    }

  private:
    [[nodiscard]] bool ensurePipelinesInitialized() noexcept;

    const device::GraphicsDevice* graphicsDevice_ = nullptr;
    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;
    bool supported_ = false;
    bool pipelinesInitialized_ = false;
    bool resourcesAllocated_ = false;
    bool activeForCurrentFrame_ = false;
    bool needsFullActiveRescatter_ = true;
    bool hasPendingGpuSubmission_ = false;

    GpuSurfelPipelineSet pipelines_{};
    GpuSurfelBufferResources resources_{};

    std::uint64_t synchronizedBrickPoolGeneration_ = 0U;
    std::uint32_t activeBrickCount_ = 0U;
    std::uint32_t lastScatteredBrickCount_ = 0U;
    double lastScatterEncodeMilliseconds_ = 0.0;
    double lastRasterEncodeMilliseconds_ = 0.0;

    std::vector<GpuSurfelBrickMetadata> scratchActiveBricks_;
    std::vector<terrain::sparseSdf::SparseSdfBrickBakeJob> scratchFullScatterJobs_;
};

} // namespace gpuSurfels
} // namespace derivean::render
