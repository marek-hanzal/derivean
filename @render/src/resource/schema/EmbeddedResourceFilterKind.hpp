#pragma once

#include <cstdint>

namespace derivean::render {

enum class EmbeddedResourceFilterKind : std::uint8_t {
    None = 0U,
    SecondOrderSixteenBitDeltaByteSplit = 1U,
};

} // namespace derivean::render
