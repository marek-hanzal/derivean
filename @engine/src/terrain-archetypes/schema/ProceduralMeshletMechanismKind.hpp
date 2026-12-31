#pragma once

#include <cstdint>

namespace derivean::engine::terrainArchetypes {

// General physical-geometric mechanism emitted through the procedural triangular meshlet channel.
enum class ProceduralMeshletMechanismKind : std::uint8_t {
    None = 0U,
    PrismaticCoolingColumns = 1U,
};

} // namespace derivean::engine::terrainArchetypes
