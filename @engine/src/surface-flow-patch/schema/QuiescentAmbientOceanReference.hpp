#pragma once

#include "surface-flow/schema/SurfaceFlowState.hpp"

#include <cstdint>

namespace derivean::engine::surfaceFlowPatch {

// Immutable t = 0 molten ocean reference column plus deterministic 0D radiative-conductive cooling cache.
// Guarantees planet-wide ambient ocean skin cooling depends strictly on session elapsed time with zero
// feedback from local wave tearing or camera proximity.
struct QuiescentAmbientOceanReference {
    bool valid = false;
    simulation::surfaceFlow::SurfaceFlowCellState referenceCell{};
    double referenceBulkTemperatureKelvin = 0.0;
    double referenceInitialSkinTemperatureKelvin = 0.0;
    double referenceDepthMeters = 0.0;
    double spaceTemperatureKelvin = 2.725;
    double greenhouseBlanketingFactor = 1.0;
    std::uint64_t cachedCanonicalSubsteps = 0U;
    double cachedElapsedSeconds = 0.0;
    double cachedBulkTemperatureKelvin = 0.0;
    double cachedSkinTemperatureKelvin = 0.0;
};

} // namespace derivean::engine::surfaceFlowPatch
