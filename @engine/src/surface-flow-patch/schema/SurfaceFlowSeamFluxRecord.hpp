#pragma once

#include <cstdint>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Exact conservative per-substep fluxes across one shared inter-tile seam (signed positive from firstTile to
// secondTile). Applying (+flux) to secondTile and (-flux) to firstTile guarantees bitwise zero net seam residual.
struct SurfaceFlowSeamFluxRecord {
    std::uint64_t canonicalSubstepIndex = 0U;
    std::vector<double> edgeVolumeFluxesCubicMeters;
    std::vector<double> edgeMassFluxesKilograms;
    std::vector<double> edgeBulkEnthalpyFluxesJoules;
    std::vector<double> edgeSkinEnthalpyFluxesJoules;
};

} // namespace derivean::engine::surfaceFlowPatch
