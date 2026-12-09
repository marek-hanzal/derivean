#pragma once

#include "conductive-layer-column/schema/ConductiveColumnProperties.hpp"
#include "crack-fill-cooling/schema/CrackFillCoolingProfile.hpp"

#include <optional>

namespace derivean::simulation::crackFillCooling {

[[nodiscard]] std::optional<CrackFillCoolingProfile> makeCrackFillCoolingProfile(double apertureMeters,
    double wallTemperatureKelvin, const conductiveLayerColumn::ConductiveColumnProperties& properties) noexcept;

[[nodiscard]] double crackFillSpecificEnthalpy(const CrackFillCoolingProfile& profile, double ageSeconds) noexcept;

[[nodiscard]] double crackFillLiquidFraction(const CrackFillCoolingProfile& profile,
    double specificEnthalpyJoulesPerKilogram) noexcept;

} // namespace derivean::simulation::crackFillCooling
