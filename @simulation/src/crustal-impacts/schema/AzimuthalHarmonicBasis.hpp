#pragma once

#include <array>

namespace derivean::simulation::crustalImpacts {

struct AzimuthalHarmonicBasis {
    std::array<double, 14U> cosines{};
    std::array<double, 14U> sines{};
};

} // namespace derivean::simulation::crustalImpacts
