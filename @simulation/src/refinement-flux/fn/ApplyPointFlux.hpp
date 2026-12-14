#pragma once
#include "matter/schema/MaterialFields.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "refinement-flux/schema/PointFluxChange.hpp"
#include <cstdint>
#include <expected>
#include <string>

namespace derivean::simulation::transfer::detail {
[[nodiscard]] std::expected<world::MaterialPointInput, std::string> applyPointFlux(const world::MaterialFields& fields,
                                                                                   std::uint32_t point,
                                                                                   const PointFluxChange& change);
} // namespace derivean::simulation::transfer::detail
