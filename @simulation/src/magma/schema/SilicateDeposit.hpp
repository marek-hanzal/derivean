#pragma once

namespace derivean::simulation::magma {
// Transient quadrature result for one sector. Transfer to world storage once.
struct SilicateDeposit {
    double massKilograms{};
    double enthalpyJoules{};
};
} // namespace derivean::simulation::magma
