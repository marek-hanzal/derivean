#pragma once

#include "thermal-fracture-onset/schema/ThermalFractureOnset.hpp"
#include "thermal-fracture-release/schema/ThermalFractureRelease.hpp"
#include "thermoelastic-restraint/schema/ThermoelasticSection.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::thermalFractureRelease {

// Use the same sections and width as at onset. Trial all tied full cuts as one event.
[[nodiscard]] std::optional<ThermalFractureRelease> evaluateThermalFractureRelease(
    std::span<const thermoelasticRestraint::ThermoelasticSection> sections,
    const thermalFractureOnset::ThermalFractureOnset& onset,
    double widthMeters, double singleFaceEnergyJoulesPerSquareMeter) noexcept;

} // namespace derivean::simulation::thermalFractureRelease
