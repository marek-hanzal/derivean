#include "thermal-fracture-release/fn/EvaluateThermalFractureRelease.hpp"

#include "thermal-fracture-release/fn/MeasureThermalCutSurfaceWork.hpp"

#include <cmath>

namespace derivean::simulation::thermalFractureRelease {

std::optional<ThermalFractureRelease> evaluateThermalFractureRelease(
    std::span<const thermoelasticRestraint::ThermoelasticSection> sections,
    const thermalFractureOnset::ThermalFractureOnset& onset,
    double widthMeters, double singleFaceEnergyJoulesPerSquareMeter) noexcept {
    if (!std::isfinite(onset.axialForceNewtonsPerMeter) || !std::isfinite(onset.restraintEnergyJoules) ||
        onset.restraintEnergyJoules < 0.0 || !std::isfinite(onset.heldPeakStressPascals) ||
        !std::isfinite(onset.freePeakStressPascals)) return std::nullopt;

    const auto surfaceWorkJoules = measureThermalCutSurfaceWork(
        sections, onset.sectionsAtThreshold, widthMeters, singleFaceEnergyJoulesPerSquareMeter);
    if (!surfaceWorkJoules) return std::nullopt;
    if (onset.axialForceNewtonsPerMeter <= 0.0 || onset.restraintEnergyJoules < *surfaceWorkJoules) {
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
        .newSurfaceEnergyJoules = *surfaceWorkJoules,
        .unallocatedReleaseJoules = onset.restraintEnergyJoules - *surfaceWorkJoules,
    };
}

} // namespace derivean::simulation::thermalFractureRelease
