#pragma once

#include "thermoelastic-restraint/schema/ThermoelasticSection.hpp"

#include <cstddef>
#include <optional>
#include <span>

namespace derivean::simulation::thermalFractureRelease {

// Each selected section opens across its width and full solid thickness.
[[nodiscard]] std::optional<double> measureThermalCutSurfaceWork(
    std::span<const thermoelasticRestraint::ThermoelasticSection> sections, std::span<const std::size_t> cutSections,
    double widthMeters, double singleFaceEnergyJoulesPerSquareMeter) noexcept;

} // namespace derivean::simulation::thermalFractureRelease
