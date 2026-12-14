#pragma once
#include <array>

namespace derivean::simulation::initialEquilibrium {
// The three entries have one, two and three corners on the outer face, respectively.
// The central tetrahedron occupies the last entry alone. Masses cover all angular columns.
struct Column {
    std::array<double, 3> pressurePascals{};
    std::array<double, 3> densityKilogramsPerCubicMeter{};
    std::array<double, 3> specificEnergyJoulesPerKilogram{};
    std::array<double, 3> massKilograms{};
    double enclosedKilograms{};
};
} // namespace derivean::simulation::initialEquilibrium
