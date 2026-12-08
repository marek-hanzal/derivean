#pragma once

#include "cooling-settling-sphere/schema/CoupledSphereFace.hpp"
#include "mixture-cooling/schema/MixtureEnthalpyTable.hpp"
#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"
#include "settling-enthalpy/schema/CoupledSettlingConfiguration.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::coolingSettlingSphere {

[[nodiscard]] double dispersedVolumeFraction(const mixtureRadialCooling::MixtureCoolingShell& shell,
    const dropletSettling::LiquidSettlingProperties& material) noexcept;

// Faces and shells run from the surface to the center. The caller keeps the boundary faces closed.
[[nodiscard]] double prepareSphereSettling(
    const settlingEnthalpy::CoupledSettlingConfiguration& configuration, double surfaceArea,
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells, std::span<CoupledSphereFace> faces
) noexcept;

// Write the trial state using pre-step face fluxes and return thermalized gravitational work per surface area.
[[nodiscard]] std::optional<double> advanceSphereSettling(
    const settlingEnthalpy::CoupledSettlingConfiguration& configuration,
    const mixtureCooling::MixtureEnthalpyTable& enthalpyTable, double surfaceArea, double stepSeconds,
    std::span<mixtureRadialCooling::MixtureCoolingShell> trialShells, std::span<CoupledSphereFace> faces
) noexcept;

} // namespace derivean::simulation::coolingSettlingSphere
