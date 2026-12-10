#pragma once

#include "post-impact-covered-melt/schema/PostImpactCoveredMeltLayer.hpp"
#include "post-impact-covered-melt/schema/PostImpactCoveredMeltReading.hpp"

namespace derivean::simulation::postImpact {

struct PostImpactCoveredMeltFlow {
    PostImpactCoveredMeltLayer layer;
    PostImpactCoveredMeltReading initial;
    PostImpactCoveredMeltReading accepted;
    double initialOffsetFromPressureBalanceKilograms;
    std::array<double, 2> pressureSensitivityPascalsPerKilogram;
    double bulkModulusPascals;
    double angularFrequencyRadiansPerSecond;
    double durationSeconds;
    double preparedFirstCellMassFraction;
};

} // namespace derivean::simulation::postImpact
