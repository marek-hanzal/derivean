#include "thermal-fracture-release/fn/MeasureThermalCutSurfaceWork.hpp"

#include <cmath>

namespace derivean::simulation::thermalFractureRelease {

std::optional<double> measureThermalCutSurfaceWork(
    std::span<const thermoelasticRestraint::ThermoelasticSection> sections, std::span<const std::size_t> cutSections,
    double widthMeters, double singleFaceEnergyJoulesPerSquareMeter) noexcept {
    if (cutSections.empty() || !std::isfinite(widthMeters) || widthMeters <= 0.0 ||
        !std::isfinite(singleFaceEnergyJoulesPerSquareMeter) || singleFaceEnergyJoulesPerSquareMeter <= 0.0) return std::nullopt;

    double summedThicknessMeters = 0.0;
    std::size_t nextSection = 0;
    for (const std::size_t section : cutSections) {
        if (section < nextSection || section >= sections.size()) return std::nullopt;
        const double thicknessMeters = sections[section].thicknessMeters;
        if (!std::isfinite(thicknessMeters) || thicknessMeters <= 0.0) return std::nullopt;
        summedThicknessMeters += thicknessMeters;
        nextSection = section + 1;
    }

    const double surfaceWorkJoules = 2.0 * singleFaceEnergyJoulesPerSquareMeter * widthMeters * summedThicknessMeters;
    if (!std::isfinite(surfaceWorkJoules) || surfaceWorkJoules <= 0.0) return std::nullopt;
    return surfaceWorkJoules;
}

} // namespace derivean::simulation::thermalFractureRelease
