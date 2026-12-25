#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnErosion {

// Advances Walderhaug (1996) semigroup exponential burial/thermal diagenesis (sedimentLithificationFraction -> 1) and
// smooth amphibolite/magmatic metamorphic recrystallization (returning sedimentary provenance to crystalline basement
// and clearing evaporites/volcanic edifices/glacial relief). Guarantees exact 1T == NT bitwise parity.
void evolveColumnSedimentDiagenesis(planetColumns::PlanetColumns& columns, double durationSeconds,
                                    bool dissolveSubmergedEvaporites = false, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::columnErosion
