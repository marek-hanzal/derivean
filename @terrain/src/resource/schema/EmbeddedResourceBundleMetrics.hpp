#pragma once

#include <cstddef>
#include <string_view>

namespace derivean::terrain {

struct EmbeddedResourceBundleMetrics {
    std::string_view bundleName{};
    std::size_t entryCount = 0U;
    std::size_t compressedByteCount = 0U;
    std::size_t uncompressedByteCount = 0U;
    double decompressionMilliseconds = 0.0;
    bool decompressionSucceeded = false;
};

} // namespace derivean::terrain
