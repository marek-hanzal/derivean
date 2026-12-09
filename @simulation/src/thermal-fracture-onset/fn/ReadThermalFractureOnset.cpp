#include "thermal-fracture-onset/fn/ReadThermalFractureOnset.hpp"

#include "thermoelastic-restraint/fn/EvaluateThermoelasticRestraint.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::thermalFractureOnset {

std::optional<ThermalFractureOnset> readThermalFractureOnset(
    std::span<const thermoelasticRestraint::ThermoelasticSection> sections,
    const thermoelasticRestraint::ThermoelasticRestraint& restraint,
    double widthMeters, double tensileStrengthPascals, double elapsedSeconds) {
    if (!std::isfinite(widthMeters) || widthMeters <= 0.0 || !std::isfinite(tensileStrengthPascals) ||
        tensileStrengthPascals <= 0.0 || !std::isfinite(elapsedSeconds) || elapsedSeconds < 0.0) return std::nullopt;
    ThermalFractureOnset event{
        .elapsedSeconds = elapsedSeconds,
        .axialForceNewtonsPerMeter = restraint.axialForceNewtonsPerMeter,
        .restraintEnergyJoules = restraint.extraElasticEnergyJoulesPerMeter * widthMeters,
    };
    if (!std::isfinite(event.restraintEnergyJoules)) return std::nullopt;
    for (std::size_t section = 0; section < sections.size(); ++section) {
        const double held = heldPeakStressPascals(sections[section], restraint);
        if (!std::isfinite(held)) return std::nullopt;
        event.freePeakStressPascals = std::max(event.freePeakStressPascals, sections[section].freePeakTensionPascals);
        event.heldPeakStressPascals = std::max(event.heldPeakStressPascals, held);
        if (held >= tensileStrengthPascals) event.sectionsAtThreshold.push_back(section);
    }

    if (event.sectionsAtThreshold.empty()) return std::nullopt;
    return event;
}

} // namespace derivean::simulation::thermalFractureOnset
