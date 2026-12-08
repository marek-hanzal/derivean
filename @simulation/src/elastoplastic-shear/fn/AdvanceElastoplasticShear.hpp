#pragma once

#include "elastoplastic-shear/schema/ElastoplasticShearSample.hpp"
#include "elastoplastic-shear/schema/ElastoplasticShearState.hpp"

#include <optional>

namespace derivean::simulation::elastoplasticShear {

// Advance along a monotone displacement path with a fixed, symmetric shear yield limit.
[[nodiscard]] std::optional<ElastoplasticShearState> advanceElastoplasticShear(
    ElastoplasticShearSample sample, ElastoplasticShearState state, double targetTotalDisplacementMeters) noexcept;

} // namespace derivean::simulation::elastoplasticShear
