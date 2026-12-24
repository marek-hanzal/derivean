#pragma once

#include <cstdint>

namespace derivean::render::world {

inline constexpr std::uint32_t dynamicBoulderArchetypeCount = 8U;
inline constexpr std::uint32_t dynamicBoulderGridResolution = 10U;

struct DynamicBoulderArchetypeRange {
    std::uint32_t firstIndex = 0U;
    std::uint32_t indexCount = 0U;
};

} // namespace derivean::render::world
