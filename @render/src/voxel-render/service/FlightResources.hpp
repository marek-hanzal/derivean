#pragma once
#include "voxel-render/schema/FlightTransfer.hpp"
#include <SDL3/SDL_gpu.h>
#include <memory>
#include <unordered_map>

namespace derivean::render {
struct FlightRegion;
struct FlightTerrain;

class FlightResources final {
  public:
    FlightResources() = default;
    FlightResources(const FlightResources&) = delete;
    FlightResources& operator=(const FlightResources&) = delete;

    [[nodiscard]] bool update(SDL_GPUDevice* device, const FlightTerrain& terrain, unsigned width, unsigned height);
    void clear() noexcept;

    [[nodiscard]] const FlightTransfer& transfer() const noexcept {
        return lastTransfer;
    }

    [[nodiscard]] SDL_GPUSampler* comparisonSampler() const noexcept {
        return comparison.get();
    }

    [[nodiscard]] SDL_GPUTexture* nativeDepth() const noexcept {
        return depth.get();
    }

    [[nodiscard]] SDL_GPUBuffer* buffer(const std::shared_ptr<const FlightRegion>& region) const {
        return buffers.at(region).get();
    }

  private:
    using Buffers = std::unordered_map<std::shared_ptr<const FlightRegion>, std::shared_ptr<SDL_GPUBuffer>>;
    Buffers buffers;
    std::shared_ptr<SDL_GPUTexture> depth;
    std::shared_ptr<SDL_GPUSampler> comparison;
    unsigned depthWidth = 0;
    unsigned depthHeight = 0;
    FlightTransfer lastTransfer;
};
} // namespace derivean::render
