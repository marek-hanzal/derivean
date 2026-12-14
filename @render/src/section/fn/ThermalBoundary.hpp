#pragma once
#include "section/schema/ThermalBoundary.hpp"

namespace derivean::render {
[[nodiscard]] ThermalBoundary thermalBoundary(const std::shared_ptr<const world::MaterialFields>& fields);
} // namespace derivean::render
