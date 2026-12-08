#pragma once

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include <cstddef>
#include <cstdint>

namespace derivean::application::test {

inline std::size_t flatSurfaceIndex(std::uint32_t domainIndex, std::uint32_t eastIndex, std::uint32_t northIndex) noexcept {
    return static_cast<std::size_t>(domainIndex) * engine::gpu::gpuSurfaceCellsPerDomain +
           static_cast<std::size_t>(northIndex) * engine::gpu::gpuSurfaceDomainDimension +
           static_cast<std::size_t>(eastIndex);
}

} // namespace derivean::application::test
