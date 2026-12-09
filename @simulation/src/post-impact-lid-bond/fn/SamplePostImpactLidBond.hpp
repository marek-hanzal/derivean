#pragma once

#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"
#include "post-impact-lid-bond/schema/LidBondGeometry.hpp"
#include "post-impact-lid-bond/schema/LidBondReading.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::postImpact {

[[nodiscard]] std::optional<double> measurePostImpactLidBondTraction(
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells, double surfaceTemperatureKelvin,
    double solidDepthMeters, LidBondGeometry geometry);

[[nodiscard]] LidBondReading samplePostImpactLidBond(LidBondReading bond,
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells, double surfaceTemperatureKelvin,
    double solidDepthMeters, std::optional<LidBondGeometry> geometry);

[[nodiscard]] bool validLidBondGeometry(LidBondGeometry geometry) noexcept;

} // namespace derivean::simulation::postImpact
