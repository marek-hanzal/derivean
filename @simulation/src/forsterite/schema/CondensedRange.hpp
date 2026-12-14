#pragma once
#include "forsterite/schema/Isobar.hpp"
#include <string_view>

namespace derivean::simulation::forsterite {
struct CondensedRange {
    Isobar liquid;
    double maximumKelvin;
    std::string_view limitation;
};
} // namespace derivean::simulation::forsterite
