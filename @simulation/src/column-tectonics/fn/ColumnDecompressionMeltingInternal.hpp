#pragma once

#include "planet-columns/fn/ColumnDecompressionEquilibrium.hpp"

namespace derivean::simulation::columnTectonics::detail {

using planetColumns::detail::evaluateDecompressionNodeMeltFraction;
using planetColumns::detail::evaluateLithostaticPressureAndGradient;
using planetColumns::detail::integrateDecompressionColumnPairMeters;
using planetColumns::detail::invertLithostaticPressureToDepthMeters;
using planetColumns::detail::solveLogSpaceSolidusCrossingDepthMeters;

} // namespace derivean::simulation::columnTectonics::detail
