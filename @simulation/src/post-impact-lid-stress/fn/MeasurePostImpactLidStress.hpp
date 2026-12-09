#pragma once

#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"
#include "thermoelastic-strip/schema/ThermoelasticStripResponse.hpp"

#include <span>

namespace derivean::simulation::postImpact {

[[nodiscard]] thermoelasticStrip::ThermoelasticStripResponse measurePostImpactLidStress(
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells,
    double surfaceTemperatureKelvin, double solidDepthMeters);

// Signed horizontal stress averaged over a fully solid top face.
[[nodiscard]] double measurePostImpactSurfaceLayerStressPascals(
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells,
    double surfaceTemperatureKelvin, double solidDepthMeters, double faceHeightMeters);

} // namespace derivean::simulation::postImpact
