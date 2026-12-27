#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnHydrosphere {
struct HydrosphereErosionClimateContext;
} // namespace derivean::simulation::columnHydrosphere

namespace derivean::simulation::columnErosion {

// Advances Walderhaug (1996) semigroup exponential burial/thermal diagenesis (sedimentLithificationFraction -> 1),
// Karátson et al. (1999) local subaerial liquid-hydrologic topographic decay of dormant volcanic edifice morphology
// (leaving conserved basalt/felsic masses untouched and preserving airless, arid, frozen, and submerged edifices), and
// smooth amphibolite/magmatic metamorphic recrystallization. Guarantees exact 1T == NT bitwise parity.
void evolveColumnSedimentDiagenesis(
    planetColumns::PlanetColumns& columns, double durationSeconds, bool dissolveSubmergedEvaporites = false,
    core::WorkQueue* workQueue = nullptr,
    const columnHydrosphere::HydrosphereErosionClimateContext* climateContext = nullptr);

} // namespace derivean::simulation::columnErosion
