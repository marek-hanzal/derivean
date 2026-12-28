#pragma once

#include <cstdint>
#include <vector>

namespace derivean::simulation::columnStratigraphy {

// Compact cache-friendly per-column summary of the exposed top horizon (unit activeUnitCount - 1) for O(1)
// unit-stride surface erodibility, abrasion, and weathering queries.
struct ExposedSurfaceHorizonSummary {
    std::vector<float> exposedThicknessMeters;
    std::vector<float> exposedCrystallineMaficFraction;
    std::vector<float> exposedCrystallineFelsicFraction;
    std::vector<float> exposedCoarseClasticFraction;
    std::vector<float> exposedFineClasticFraction;
    std::vector<float> exposedCarbonateFraction;
    std::vector<float> exposedEvaporiteFraction;
    std::vector<float> exposedPorosityFraction;
    std::vector<float> exposedCementationFraction;
    std::vector<float> exposedBrittleDamageFraction;
};

} // namespace derivean::simulation::columnStratigraphy
