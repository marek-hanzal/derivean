#pragma once
#include <cstddef>
#include <cstdint>
#include <memory>

namespace derivean::render {
class VoxelBuffers;

struct FlightPageBinding {
    std::shared_ptr<const VoxelBuffers> buffers;
    std::uint32_t offsetBytes = 0;
    std::size_t sharedAllocationBytes = 0;
};
} // namespace derivean::render
