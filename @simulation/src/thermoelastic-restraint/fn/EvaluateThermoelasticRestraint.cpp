#include "thermoelastic-restraint/fn/EvaluateThermoelasticRestraint.hpp"

#include <cmath>

namespace derivean::simulation::thermoelasticRestraint {

std::optional<ThermoelasticRestraint> evaluateThermoelasticRestraint(
    std::span<const ThermoelasticSection> sections, double lengthPerSectionMeters, double youngModulusPascals) noexcept {
    if (sections.empty() || !std::isfinite(lengthPerSectionMeters) || lengthPerSectionMeters <= 0.0 ||
        !std::isfinite(youngModulusPascals) || youngModulusPascals <= 0.0) return std::nullopt;

    double freeExtensionMeters = 0.0;
    double complianceSquareMetersPerNewton = 0.0;
    for (const auto& section : sections) {
        if (!std::isfinite(section.thicknessMeters) || section.thicknessMeters <= 0.0 ||
            !std::isfinite(section.freeMeanStrain) || !std::isfinite(section.freePeakTensionPascals)) return std::nullopt;
        freeExtensionMeters += lengthPerSectionMeters * section.freeMeanStrain;
        complianceSquareMetersPerNewton += (lengthPerSectionMeters / section.thicknessMeters) / youngModulusPascals;
    }

    const double forceNewtonsPerMeter = -freeExtensionMeters / complianceSquareMetersPerNewton;
    const double energyJoulesPerMeter = -0.5 * forceNewtonsPerMeter * freeExtensionMeters;
    if (!std::isfinite(forceNewtonsPerMeter) || !std::isfinite(energyJoulesPerMeter) ||
        !std::isfinite(complianceSquareMetersPerNewton)) return std::nullopt;
    return ThermoelasticRestraint{forceNewtonsPerMeter, energyJoulesPerMeter, freeExtensionMeters,
        complianceSquareMetersPerNewton};
}

} // namespace derivean::simulation::thermoelasticRestraint
