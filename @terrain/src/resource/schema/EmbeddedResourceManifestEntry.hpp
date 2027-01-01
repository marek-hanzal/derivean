#pragma once

#include "resource/schema/EmbeddedResourceFilterKind.hpp"

#include <cstddef>
#include <string_view>

namespace derivean::terrain {

struct EmbeddedResourceManifestEntry {
    std::string_view resourcePath{};
    std::size_t uncompressedOffsetBytes = 0U;
    std::size_t uncompressedSizeBytes = 0U;
    EmbeddedResourceFilterKind filterKind = EmbeddedResourceFilterKind::None;
};

} // namespace derivean::terrain
