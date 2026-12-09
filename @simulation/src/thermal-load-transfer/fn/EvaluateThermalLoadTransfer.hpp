#pragma once

#include "thermal-load-transfer/schema/ThermalLoadTransfer.hpp"
#include "thermoelastic-restraint/schema/ThermoelasticSection.hpp"

#include <cstddef>
#include <optional>
#include <span>

namespace derivean::simulation::thermalLoadTransfer {

// Solve identical half-width strips sharing full-width elastic connectors in series.
// The trial opens selected sections only in the weak strip, at fixed overall length.
[[nodiscard]] std::optional<ThermalLoadTransfer> evaluateThermalLoadTransfer(
    std::span<const thermoelasticRestraint::ThermoelasticSection> connectors,
    std::span<const thermoelasticRestraint::ThermoelasticSection> strip,
    std::span<const std::size_t> cutSections,
    double sectionLengthMeters, double totalWidthMeters, double youngModulusPascals,
    double singleFaceEnergyJoulesPerSquareMeter) noexcept;

} // namespace derivean::simulation::thermalLoadTransfer
