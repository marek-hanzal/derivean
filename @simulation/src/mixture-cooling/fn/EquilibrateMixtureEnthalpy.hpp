#pragma once

#include "mixture-cooling/schema/MixtureConstituent.hpp"
#include "mixture-cooling/schema/MixtureEnthalpyTable.hpp"
#include "mixture-cooling/schema/MixtureEquilibrium.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::mixtureCooling {

// Masses follow the table's material order. The hint is rechecked using the current masses.
[[nodiscard]] std::optional<MixtureEquilibrium> equilibrateMixtureEnthalpy(const MixtureEnthalpyTable& table,
                                                                           std::span<const double> massesKilograms,
                                                                           double enthalpyJoules,
                                                                           std::size_t upperKnotHint = 0) noexcept;

// One-off evaluation with a common fully solid reference and positive total mass.
[[nodiscard]] std::optional<MixtureEquilibrium> equilibrateMixtureEnthalpy(
    std::span<const MixtureConstituent> constituents, double referenceTemperatureKelvin, double enthalpyJoules);

} // namespace derivean::simulation::mixtureCooling
