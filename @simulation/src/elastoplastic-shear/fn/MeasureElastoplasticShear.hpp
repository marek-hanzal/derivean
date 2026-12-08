#pragma once

#include "elastoplastic-shear/schema/ElastoplasticShearReadings.hpp"
#include "elastoplastic-shear/schema/ElastoplasticShearSample.hpp"
#include "elastoplastic-shear/schema/ElastoplasticShearState.hpp"

#include <optional>

namespace derivean::simulation::elastoplasticShear {

[[nodiscard]] std::optional<ElastoplasticShearReadings> measureElastoplasticShear(
    ElastoplasticShearSample sample, ElastoplasticShearState state) noexcept;

} // namespace derivean::simulation::elastoplasticShear
