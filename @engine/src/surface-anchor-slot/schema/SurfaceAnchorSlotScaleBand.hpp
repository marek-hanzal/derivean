#pragma once

#include <cstdint>

namespace derivean::engine::surfaceAnchorSlot {

// Universal scale bands spanning micro bedrock fissures (0.1..2 m), medium local 3D features & safe clast zones
// (2..50 m), and macro structural benches & outcrop ledges (50..1,000 m).
enum class SurfaceAnchorSlotScaleBand : std::uint8_t {
    Micro = 0U,
    Medium = 1U,
    Macro = 2U,
};

} // namespace derivean::engine::surfaceAnchorSlot
