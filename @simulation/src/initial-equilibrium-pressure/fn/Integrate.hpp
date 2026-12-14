#pragma once
#include "hydrostatic/schema/RadialShell.hpp"
#include "initial-equilibrium-column/schema/Column.hpp"
#include "initial-equilibrium-pressure/schema/Load.hpp"

namespace derivean::simulation::initialEquilibrium {
[[nodiscard]] Load integrate(const hydrostatic::RadialShell& shell, const Column& column);
[[nodiscard]] double halfMassPressurePascals(const hydrostatic::RadialShell& shell, const Column& column);
} // namespace derivean::simulation::initialEquilibrium
