#pragma once

#include "world-balance/schema/MaterialBalance.hpp"
#include "world-volume/schema/VolumeAddress.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::world {

struct MaterialPortion {
    MaterialBalance balance;
    std::size_t composition{};
    std::size_t originEvent{};
    VolumeAddress origin{};
    std::uint32_t donorRadialIndex{};
    std::uint64_t identifier{};
    std::uint8_t entrySide{6};
    std::uint8_t throughSide{6};
    std::uint32_t entryRadialIndex{};
    double transportedVolumeCubicMeters{};
};

} // namespace derivean::world
