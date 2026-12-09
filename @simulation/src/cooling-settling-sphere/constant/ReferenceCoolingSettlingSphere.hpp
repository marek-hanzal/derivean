#pragma once

#include "settling-interface/constant/ReferenceSettlingInterfaceCooling.hpp"
#include "thermal-convection/constant/ReferenceSilicateConvection.hpp"

namespace derivean::simulation::coolingSettlingSphere {

// Use the same materials, initial phase and surface physics as the two-layer control.
inline constexpr auto referenceCoolingSettlingMixture = settlingInterface::referenceInterfaceMixture;
inline constexpr double referenceCoupledConductivityWattsPerMeterKelvin =
    settlingInterface::referenceInterfaceConductivityWattsPerMeterKelvin;
inline constexpr double referenceCoupledEmissivity = settlingInterface::referenceInterfaceEmissivity;
inline constexpr auto referenceCoupledConvection = [] {
    auto convection = thermalConvection::referenceSilicateConvection;
    convection.meltDynamicViscosityPascalSeconds =
        referenceCoolingSettlingMixture.sphere.material.carrierDynamicViscosityPascalSeconds;
    return convection;
}();

} // namespace derivean::simulation::coolingSettlingSphere
