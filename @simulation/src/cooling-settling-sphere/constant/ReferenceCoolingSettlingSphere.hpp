#pragma once

#include "settling-interface/constant/ReferenceSettlingInterfaceCooling.hpp"

namespace derivean::simulation::coolingSettlingSphere {

// Use the same materials, initial phase and surface physics as the two-layer control.
inline constexpr auto referenceCoolingSettlingMixture = settlingInterface::referenceInterfaceMixture;
inline constexpr double referenceCoupledConductivityWattsPerMeterKelvin =
    settlingInterface::referenceInterfaceConductivityWattsPerMeterKelvin;
inline constexpr double referenceCoupledEmissivity = settlingInterface::referenceInterfaceEmissivity;

} // namespace derivean::simulation::coolingSettlingSphere
