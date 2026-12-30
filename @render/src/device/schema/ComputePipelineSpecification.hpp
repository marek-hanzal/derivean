#pragma once

#include <cstdint>
#include <string_view>

namespace derivean::render::device {

struct ComputePipelineSpecification {
    std::string_view resourcePath;
    std::uint32_t readOnlyStorageBufferCount = 0U;
    std::uint32_t readWriteStorageBufferCount = 0U;
    std::uint32_t readOnlyStorageTextureCount = 0U;
    std::uint32_t readWriteStorageTextureCount = 0U;
    std::uint32_t uniformBufferCount = 0U;
    std::uint32_t threadCountX = 64U;
    std::uint32_t threadCountY = 1U;
    std::uint32_t threadCountZ = 1U;
    std::uint32_t samplerCount = 0U;
};

} // namespace derivean::render::device
