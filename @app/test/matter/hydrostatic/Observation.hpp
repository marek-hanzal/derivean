#pragma once
#include "section/schema/GravityProbe.hpp"
#include <optional>

namespace derivean::application::test::hydrostatic {
struct Observation {
    struct Iron {
        double densityKilogramsPerCubicMeter;
        double pressurePascals;
        double temperatureKelvin;
        double liquidMassFraction;
    };

    render::GravityProbe gravity;
    std::optional<Iron> iron;
};
} // namespace derivean::application::test::hydrostatic
