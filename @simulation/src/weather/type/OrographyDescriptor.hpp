#pragma once

#include "geometry/type/Vec3.hpp"

#include <array>

namespace derivean::weather {

// Subgrid and local directional orographic barrier descriptor (Leung & Ghan 1998,
// Mon. Wea. Rev. 126(12), 3271-3291) projected from TectonicGrid relief and structural fabric
// onto SynopticGrid (or evaluated over the local 1-ring when both grids coincide).
struct DirectionalOrographyCell {
    geometry::Vec3 ridgeStrike{};          // unit tangent strike vector along local ridge crest on S²
    float ridgeAnisotropy{};               // 0..1 ridge elongation coherence (0 = isotropic, 1 = sharp linear ridge)
    float subgridReliefM{};                // m positive ridge crest relief above cell/local mean elevation
    float passOpenness{1.0f};              // 0..1 cross-ridge saddle openness (0 = unbroken wall, 1 = flat/open pass)
    float windwardDistanceM{};             // m characteristic cross-ridge slope run length
    std::array<float, 4> sectorBarrierM{}; // m directional barrier height along {+East, +North, -East, -North}
};

} // namespace derivean::weather
