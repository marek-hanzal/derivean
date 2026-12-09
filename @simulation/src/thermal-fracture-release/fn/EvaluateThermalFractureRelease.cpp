#include "thermal-fracture-release/fn/EvaluateThermalFractureRelease.hpp"

#include <cmath>

namespace derivean::simulation::thermalFractureRelease {

std::optional<ThermalFractureRelease> evaluateThermalFractureRelease(
    std::span<const thermoelasticRestraint::ThermoelasticSection> sections,
    const thermalFractureOnset::ThermalFractureOnset& onset,
    double widthMeters, double singleFaceEnergyJoulesPerSquareMeter) noexcept {
    if (onset.sectionsAtThreshold.empty() || !std::isfinite(widthMeters) || widthMeters <= 0.0 ||
        !std::isfinite(singleFaceEnergyJoulesPerSquareMeter) || singleFaceEnergyJoulesPerSquareMeter <= 0.0 ||
        !std::isfinite(onset.axialForceNewtonsPerMeter) || !std::isfinite(onset.restraintEnergyJoules) ||
        onset.restraintEnergyJoules < 0.0 || !std::isfinite(onset.heldPeakStressPascals) ||
        !std::isfinite(onset.freePeakStressPascals)) return std::nullopt;

    double summedThicknessMeters = 0.0;
    std::size_t nextSection = 0;
    for (const std::size_t section : onset.sectionsAtThreshold) {
        if (section < nextSection || section >= sections.size()) return std::nullopt;
        const double thicknessMeters = sections[section].thicknessMeters;
        if (!std::isfinite(thicknessMeters) || thicknessMeters <= 0.0) return std::nullopt;
        summedThicknessMeters += thicknessMeters;
        nextSection = section + 1;
    }

    const double surfaceWorkJoules = 2.0 * singleFaceEnergyJoulesPerSquareMeter * widthMeters * summedThicknessMeters;
    if (!std::isfinite(surfaceWorkJoules) || surfaceWorkJoules <= 0.0) return std::nullopt;
    if (onset.axialForceNewtonsPerMeter <= 0.0 || onset.restraintEnergyJoules < surfaceWorkJoules) {
        return ThermalFractureRelease{
            .peakTensionAfterPascals = onset.heldPeakStressPascals,
            .axialForceAfterNewtonsPerMeter = onset.axialForceNewtonsPerMeter,
            .restraintEnergyAfterJoules = onset.restraintEnergyJoules,
        };
    }

    // Every remaining segment has a free end. In axial equilibrium no segment can transmit
    // the restraint force. Section-local stress from the thermal gradient remains.
    return ThermalFractureRelease{
        .openedThroughSkin = true,
        .peakTensionAfterPascals = onset.freePeakStressPascals,
        .newSurfaceEnergyJoules = surfaceWorkJoules,
        .unallocatedReleaseJoules = onset.restraintEnergyJoules - surfaceWorkJoules,
    };
}

} // namespace derivean::simulation::thermalFractureRelease
