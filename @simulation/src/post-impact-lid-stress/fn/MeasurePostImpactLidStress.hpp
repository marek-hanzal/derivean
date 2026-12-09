#pragma once

#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"
#include "thermoelastic-strip/schema/ThermoelasticStripResponse.hpp"

#include <span>

namespace derivean::simulation::postImpact {

[[nodiscard]] thermoelasticStrip::ThermoelasticStripResponse measurePostImpactLidStress(
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells,
    double surfaceTemperatureKelvin, double solidDepthMeters);

} // namespace derivean::simulation::postImpact
