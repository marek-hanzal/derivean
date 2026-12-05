#pragma once

#include "geometry/type/Vec3.hpp"
#include "grid/type/GridRemap.hpp"
#include "grid/type/IcoGrid.hpp"
#include "tectonics/type/StructuralFabric.hpp"
#include "weather/type/OrographyDescriptor.hpp"

#include <span>
#include <vector>

namespace derivean::core { class Workers; }

namespace derivean::weather {

// Projects fine TectonicGrid elevation (and optional tectonic StructuralFabric) onto `targetGrid`
// using either exact conservative area overlaps (`tectonicToTarget != nullptr`) or the local 1-ring
// when `tectonicGrid` and `targetGrid` coincide (Leung & Ghan 1998, Mon. Wea. Rev. 126(12)).
std::vector<DirectionalOrographyCell> buildDirectionalOrography(
    const grid::IcoGrid& tectonicGrid,
    std::span<const float> tectonicElevationM,
    const grid::IcoGrid& targetGrid,
    const grid::RemapOverlapCsr* tectonicToTarget = nullptr,
    const tectonics::StructuralFabric* fabric = nullptr,
    double datumM = 0.0,
    core::Workers* workers = nullptr);

// Cross-ridge sine blocking factor in [0..1] for horizontal wind `windDir` meeting `oro.ridgeStrike`.
// Returns 1.0 for perpendicular flow against a sharp ridge and approaches 0.0 for ridge-parallel flow.
double directionalCrossRidgeSin(const DirectionalOrographyCell& oro, geometry::Vec3 windDir);

// Directional blocking multiplier in [0.20..1.0] applied to resolved ridge relief along `windDir`:
// 1.0 for isotropic hills or perpendicular ridges, dropping to ~0.25 for sharp ridges parallel to flow.
double directionalRidgeBlocking(const DirectionalOrographyCell& oro, geometry::Vec3 windDir);

// Effective directional subgrid barrier height (m) presented to moist flow moving in direction `windDir`.
double directionalSubgridBarrierM(const DirectionalOrographyCell& oro, geometry::Vec3 unitPos, geometry::Vec3 windDir);

} // namespace derivean::weather
