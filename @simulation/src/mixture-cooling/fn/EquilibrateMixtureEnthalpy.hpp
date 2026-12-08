#pragma once

#include "mixture-cooling/schema/MixtureConstituent.hpp"
#include "mixture-cooling/schema/MixtureEquilibrium.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::mixtureCooling {

// The enthalpy reference is a common fully solid temperature and total mass is positive.
[[nodiscard]] std::optional<MixtureEquilibrium> equilibrateMixtureEnthalpy(
    std::span<const MixtureConstituent> constituents,
    double referenceTemperatureKelvin,
    double enthalpyJoules
) noexcept;

} // namespace derivean::simulation::mixtureCooling
