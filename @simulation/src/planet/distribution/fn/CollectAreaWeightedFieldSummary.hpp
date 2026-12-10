#pragma once

#include "planet/distribution/type/WeightedScalarSample.hpp"
#include "planet/type/FieldDistributionSummary.hpp"

#include <span>
#include <vector>

namespace derivean::simulation::planet {

FieldDistributionSummary computeFieldSummaryAndCollectSamples(std::span<const double> cellValues,
                                                              std::span<const double> cellAreasSquareMeters,
                                                              std::vector<WeightedScalarSample>& samplesBuffer,
                                                              double& totalAreaSquareMetersOutput);

} // namespace derivean::simulation::planet
