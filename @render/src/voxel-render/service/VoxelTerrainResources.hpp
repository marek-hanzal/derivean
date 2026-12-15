#pragma once
#include "voxel-render/service/FlightResources.hpp"
#include "voxel-render/service/VoxelBuffers.hpp"

namespace derivean::render {
class VoxelTerrainResources {
  public:
    void clear() noexcept {
        standalone.clear();
        flightResources.clear();
    }

    [[nodiscard]] FlightResources& flight() noexcept {
        return flightResources;
    }

    [[nodiscard]] VoxelBuffers& local() noexcept {
        return standalone;
    }

  private:
    FlightResources flightResources;
    VoxelBuffers standalone;
};
} // namespace derivean::render
