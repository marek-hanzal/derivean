#pragma once

#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"
#include "thermoelastic-strip/schema/ThermoelasticStripResponse.hpp"

#include <span>

namespace derivean::simulation::postImpact {

[[nodiscard]] thermoelasticStrip::ThermoelasticStripResponse measurePostImpactLidStress(
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells,
    double surfaceTemperatureKelvin, double solidDepthMeters);

// Signed horizontal stress averaged across a fully solid depth interval.
[[nodiscard]] double measurePostImpactLidLayerStressPascals(
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells,
    double surfaceTemperatureKelvin, double solidDepthMeters,
    double outerDepthMeters, double innerDepthMeters);

} // namespace derivean::simulation::postImpact
