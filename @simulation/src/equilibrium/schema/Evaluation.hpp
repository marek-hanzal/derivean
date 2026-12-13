#pragma once

#include "equilibrium/schema/Problem.hpp"

#include <array>

namespace derivean::simulation::equilibrium::detail {

struct Evaluation {
    double pressurePascals{};
    double temperatureKelvin{};
    std::vector<MolarState> states;
    // Retain pure endmembers across Newton iterations at fixed pressure and temperature.
    std::vector<MolarState> partial;
    bool ambiguousSolution{};
    Vector fractions;
    Vector residual;
    std::vector<Vector> derivative;
    // Scaled volume and energy responses to log pressure and log temperature with species amounts fixed.
    std::array<std::array<double, 2>, 2> fixedCompositionResponse{};
    std::array<bool, 2> oneSidedResponse{};
};

} // namespace derivean::simulation::equilibrium::detail
