#pragma once

#include "resource/schema/EmbeddedResourceBundleDescriptor.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>

namespace derivean::terrain {

[[nodiscard]] bool decompressEmbeddedResourceBundle(const EmbeddedResourceBundleDescriptor& descriptor,
                                                    std::unique_ptr<std::uint8_t[]>& alignedStorageOut,
                                                    std::size_t& alignedBaseOffsetOut,
                                                    double& decompressionMillisecondsOut) noexcept;

} // namespace derivean::terrain
