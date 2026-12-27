#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnAtmosphere {

// Synchronizes per-column crustCarbonateCarbonDioxideMassKilograms with
// atmosphere.crustCarbonateCarbonDioxideMassKilograms to exact machine closure: deposits weathered carbonate CO2 onto
// warm shallow marine shelves (Morse & Mackenzie 1990; Ridgwell & Zeebe 2005) and withdraws subducted or thermally
// decarbonated CO2 from subducting or hot columns while guaranteeing exact 1T == NT bitwise parity.
void synchronizeSpatialCrustCarbonatePartition(planetColumns::PlanetColumns& columns,
                                               double weatheredCarbonDioxideMassKilograms,
                                               double subductedCarbonateRecycledMassKilograms,
                                               double thermallyDecarbonatedMassKilograms,
                                               core::WorkQueue* workQueue = nullptr,
                                               double neutralWithdrawnCarbonateMassKilograms = 0.0);

} // namespace derivean::simulation::columnAtmosphere
