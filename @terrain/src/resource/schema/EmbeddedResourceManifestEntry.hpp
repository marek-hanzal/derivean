#pragma once

#include "resource/schema/EmbeddedResourceFilterKind.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"

#include <cstddef>
#include <string_view>

namespace derivean::terrain {

struct EmbeddedResourceManifestEntry {
    std::string_view resourcePath{};
    std::size_t uncompressedOffsetBytes = 0U;
    std::size_t uncompressedSizeBytes = 0U;
    EmbeddedResourceFilterKind filterKind = EmbeddedResourceFilterKind::None;
    engine::stringIdentifier::StringIdentifier resourceIdentifier{};
};

} // namespace derivean::terrain
