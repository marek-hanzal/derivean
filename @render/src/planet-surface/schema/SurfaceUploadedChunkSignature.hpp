#pragma once

#include <cstdint>

namespace derivean::render::world {

struct SurfaceUploadedChunkSignature {
    std::uint64_t geometryRevision = 0U;
    std::uint8_t encodedEdgeFlags = 0U;
    bool opaqueRoofSuppressed = false;

    [[nodiscard]] friend bool operator==(const SurfaceUploadedChunkSignature&,
                                         const SurfaceUploadedChunkSignature&) noexcept = default;
};

} // namespace derivean::render::world
