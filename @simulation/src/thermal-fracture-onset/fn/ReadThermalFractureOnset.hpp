#pragma once

#include "thermal-fracture-onset/schema/ThermalFractureOnset.hpp"
#include "thermoelastic-restraint/schema/ThermoelasticRestraint.hpp"
#include "thermoelastic-restraint/schema/ThermoelasticSection.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::thermalFractureOnset {

// Find every candidate in one intact snapshot. The caller retains the first accepted event.
[[nodiscard]] std::optional<ThermalFractureOnset> readThermalFractureOnset(
    std::span<const thermoelasticRestraint::ThermoelasticSection> sections,
    const thermoelasticRestraint::ThermoelasticRestraint& restraint,
    double widthMeters, double tensileStrengthPascals, double elapsedSeconds);

} // namespace derivean::simulation::thermalFractureOnset
