#pragma once

#include <cstdint>

namespace derivean::simulation::columnFlexure {

struct ColumnFlexureStepSummary {
    std::uint32_t solverIterations = 0U;
    double solverRelativeResidual = 0.0;
    double maximumEffectiveElasticThicknessMeters = 0.0;
    double minimumFlexuralDeflectionMeters = 0.0;
    double maximumFlexuralDeflectionMeters = 0.0;
};

} // namespace derivean::simulation::columnFlexure
