#pragma once

#include "planet/type/Planet.hpp"

namespace derivean::core { class Workers; }

namespace derivean::isostasy {

void updateElevation(planet::Planet& planet, core::Workers* workers = nullptr);

} // namespace derivean::isostasy
