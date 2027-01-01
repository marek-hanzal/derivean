#pragma once

#include "resource/schema/EmbeddedResourceBundleDescriptor.hpp"

#include <cstdint>
#include <span>

namespace derivean::terrain {

[[nodiscard]] bool decodeSecondOrderSixteenBitDeltaByteSplit(std::span<const std::uint8_t> encodedBytes,
                                                             std::span<std::uint8_t> decodedBytes) noexcept;

[[nodiscard]] bool applyInverseEmbeddedResourceFilters(const EmbeddedResourceBundleDescriptor& descriptor,
                                                       std::uint8_t* alignedBasePointer) noexcept;

} // namespace derivean::terrain
