#pragma once

#include "planet/type/FieldDistributionSummary.hpp"
#include "planet/distribution/type/WeightedScalarSample.hpp"

#include <span>
#include <vector>

namespace derivean::simulation::planet {

FieldDistributionSummary computeFieldSummaryAndCollectSamples(
    std::span<const double> cellValues,
    std::span<const double> cellAreasSquareMeters,
    std::vector<WeightedScalarSample>& samplesBuffer,
    double& totalAreaSquareMetersOutput
) noexcept;

} // namespace derivean::simulation::planet
