#pragma once

#include "shell-support/schema/SupportSample.hpp"

#include <array>

namespace derivean::simulation::planet {

struct SupportSection {
    SupportSample outer{};
    SupportSample inner{};
    std::array<SupportSample, 6> samples{};
    std::array<double, 6> weightsMeters{};
};

} // namespace derivean::simulation::planet
