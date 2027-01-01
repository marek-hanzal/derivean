#pragma once

#include "resource/schema/EmbeddedResourceManifestEntry.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <string_view>

namespace derivean::terrain {

struct EmbeddedResourceBundleDescriptor {
    std::string_view bundleName{};
    std::span<const std::uint8_t> compressedBytes{};
    std::size_t totalUncompressedSizeBytes = 0U;
    std::span<const EmbeddedResourceManifestEntry> manifestEntries{};
};

} // namespace derivean::terrain
