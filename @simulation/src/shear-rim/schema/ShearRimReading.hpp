#pragma once

#include <cstddef>
#include <optional>

namespace derivean::simulation::shearFracture {

struct ShearRimReading {
    std::size_t contactCount = 0;
    std::size_t throughCutContactCount = 0;
    std::optional<double> throughCutAgeSeconds;
};

} // namespace derivean::simulation::shearFracture
