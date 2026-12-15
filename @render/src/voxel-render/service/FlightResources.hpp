#pragma once
#include "voxel-render/schema/FlightBuffer.hpp"
#include "voxel-render/schema/FlightCoverageAtlas.hpp"
#include "voxel-render/schema/FlightTransfer.hpp"
#include <SDL3/SDL_gpu.h>
#include <memory>
#include <optional>
#include <unordered_map>
#include <vector>

namespace derivean::engine::camera {
struct FlightView;
}

namespace derivean::render {
namespace device {
class GraphicsDevice;
}
class VoxelBuffers;
struct VoxelTerrain;
struct FlightRegion;
struct FlightTriangle;
struct FlightTerrain;

class FlightResources final {
  public:
    FlightResources() = default;
    FlightResources(const FlightResources&) = delete;
    FlightResources& operator=(const FlightResources&) = delete;

    [[nodiscard]] bool update(SDL_GPUDevice* device, const FlightTerrain& terrain,
                              const engine::camera::FlightView& view, unsigned width, unsigned height,
                              SDL_GPUTextureFormat format = SDL_GPU_TEXTUREFORMAT_INVALID,
                              decltype(&SDL_CreateGPUTexture) createTexture = SDL_CreateGPUTexture,
                              device::GraphicsDevice* graphics = nullptr);
    // A prepared render target may still be abandoned on a resize race or failed submission.
    void publishCoverage(bool visible) noexcept;
    [[nodiscard]] bool prepareLocal(SDL_GPUDevice* device, VoxelBuffers& standalone,
                                    const std::shared_ptr<const VoxelTerrain>& terrain);
    void clear() noexcept;

    [[nodiscard]] const FlightCoverageAtlas& coverage() const {
        return atlas.value();
    }

    [[nodiscard]] const FlightTransfer& transfer() const noexcept {
        return lastTransfer;
    }

    [[nodiscard]] SDL_GPUSampler* comparisonSampler() const noexcept {
        return comparison.get();
    }

    [[nodiscard]] SDL_GPUSampler* strictComparisonSampler() const noexcept {
        return strictComparison.get();
    }

    [[nodiscard]] SDL_GPUTextureSamplerBinding firstInterface() const noexcept {
        return {interfaceTexture.get(), nearest.get()};
    }

    [[nodiscard]] SDL_GPUTexture* nextBoundary() const noexcept {
        return boundary.get();
    }

    [[nodiscard]] SDL_GPUTexture* nativeDepth() const noexcept {
        return depth.get();
    }

    [[nodiscard]] const FlightBuffer& buffer(const std::shared_ptr<const FlightRegion>& region) const {
        return buffers.at(region);
    }

    [[nodiscard]] const VoxelBuffers& voxels(const std::shared_ptr<const VoxelTerrain>& terrain) const {
        return *nativeBuffers.at(terrain);
    }

  private:
    using ClippedRegions = std::unordered_map<const FlightRegion*, std::vector<FlightTriangle>>;
    FlightResources& operator=(FlightResources&&) noexcept = default;
    [[nodiscard]] bool select(const FlightResources& previous, const FlightTerrain& terrain,
                              const engine::camera::FlightView& view, unsigned width, unsigned height,
                              SDL_GPUTextureFormat format, ClippedRegions& clipped);
    [[nodiscard]] bool allocate(SDL_GPUDevice* device, const ClippedRegions& clipped, SDL_GPUTextureFormat format,
                                decltype(&SDL_CreateGPUTexture) createTexture);
    [[nodiscard]] bool reservePayload(SDL_GPUDevice* device, FlightTransfer& transfer, bool resize);
    // Keep the charge across clear(), partial uploads and failed allocations.
    std::size_t chargedBytes = 0;
    bool allocationFailed = false;
    using NativeBuffers = std::unordered_map<std::shared_ptr<const VoxelTerrain>, std::shared_ptr<const VoxelBuffers>>;
    NativeBuffers nativeBuffers;
    using Buffers = std::unordered_map<std::shared_ptr<const FlightRegion>, FlightBuffer>;
    Buffers buffers;
    std::shared_ptr<const engine::camera::FlightView> previousView;
    std::shared_ptr<SDL_GPUTexture> depth;
    std::shared_ptr<SDL_GPUTexture> boundary;
    std::shared_ptr<SDL_GPUTexture> interfaceTexture;
    std::shared_ptr<SDL_GPUSampler> nearest;
    std::shared_ptr<SDL_GPUSampler> comparison;
    std::shared_ptr<SDL_GPUSampler> strictComparison;
    unsigned depthWidth = 0;
    unsigned depthHeight = 0;
    FlightTransfer lastTransfer;
    // A plan contains an exact simulation time. Destroy it on clear without constructing a new rational.
    std::optional<FlightCoverageAtlas> atlas;
    std::unique_ptr<FlightCoveragePlan> preparedFootprint;
    std::unique_ptr<FlightCoveragePlan> publishedFootprint;
};
} // namespace derivean::render
