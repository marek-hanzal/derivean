#pragma once

#include "thermal-buoyancy-inspector/schema/ThermalBuoyancyReference.hpp"

#include <optional>

namespace derivean::application::ui {

[[nodiscard]] std::optional<ThermalBuoyancyReference> makeThermalBuoyancyReference();

} // namespace derivean::application::ui
