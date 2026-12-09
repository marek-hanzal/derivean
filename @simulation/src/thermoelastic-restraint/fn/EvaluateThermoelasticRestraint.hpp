#pragma once

#include "thermoelastic-restraint/schema/ThermoelasticRestraint.hpp"
#include "thermoelastic-restraint/schema/ThermoelasticSection.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::thermoelasticRestraint {

// Equal-length sections in series, with zero net shortening and freely rotating ends.
[[nodiscard]] std::optional<ThermoelasticRestraint> evaluateThermoelasticRestraint(
    std::span<const ThermoelasticSection> sections, double lengthPerSectionMeters, double youngModulusPascals) noexcept;

[[nodiscard]] inline double heldPeakStressPascals(const ThermoelasticSection& section,
    const ThermoelasticRestraint& restraint) noexcept {
    return section.freePeakTensionPascals + restraint.axialForceNewtonsPerMeter / section.thicknessMeters;
}

} // namespace derivean::simulation::thermoelasticRestraint
