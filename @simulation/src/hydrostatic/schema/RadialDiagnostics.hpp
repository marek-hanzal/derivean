#pragma once
#include <cstddef>

namespace derivean::simulation::hydrostatic {
struct RadialDiagnostics {
    std::size_t iterations{};
    double relativeMassError{};
    double maximumRelativeComponentMassError{};
    double surfacePressurePascals{};
    double maximumRelativePressureError{};
    double maximumRelativeBalanceError{};
};
} // namespace derivean::simulation::hydrostatic
