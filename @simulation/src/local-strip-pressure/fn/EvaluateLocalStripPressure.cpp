#include "local-strip-pressure/fn/EvaluateLocalStripPressure.hpp"

#include "floating-elastic-strip/fn/EvaluateFloatingElasticStrip.hpp"

#include <cmath>
#include <utility>
#include <vector>

namespace derivean::simulation::localStripPressure {

std::optional<LocalStripPressureReading> evaluateLocalStripPressure(
    const floatingElasticStrip::FloatingElasticStripGeometry& geometry, std::span<const double> thicknessesMeters,
    std::size_t loadedCellIndex, std::size_t cutFaceIndex, double appliedPressurePascals) {
    const auto cellCount = thicknessesMeters.size();
    if (loadedCellIndex >= cellCount || cutFaceIndex == 0 || cutFaceIndex >= cellCount ||
        !std::isfinite(appliedPressurePascals)) return std::nullopt;

    // Bending has zero net vertical force. The common reservoir reaction enforces sum(area * displacement) = 0.
    const double reservoirPressurePascals = -appliedPressurePascals / static_cast<double>(cellCount);
    std::vector<double> pressures(cellCount, reservoirPressurePascals);
    pressures[loadedCellIndex] += appliedPressurePascals;
    auto intact = floatingElasticStrip::evaluateFloatingElasticStrip(geometry, thicknessesMeters, pressures);
    auto open = floatingElasticStrip::evaluateFloatingElasticStrip(geometry, thicknessesMeters, pressures, {}, cutFaceIndex);
    if (!intact || !open) return std::nullopt;

    const auto readForceOnRight = [&](const floatingElasticStrip::FloatingElasticStripResponse& response) {
        double pressureBalance = 0.0;
        for (std::size_t cell = cutFaceIndex; cell < cellCount; ++cell) {
            pressureBalance += geometry.hydrostaticStiffnessPascalsPerMeter * response.deflectionsMeters[cell] - pressures[cell];
        }
        // Upward elastic reaction equals the load still needed to balance the cells east of the face.
        return pressureBalance * geometry.cellLengthMeters * geometry.widthMeters;
    };
    const double intactForce = readForceOnRight(*intact);
    const double openForce = readForceOnRight(*open);
    if (!std::isfinite(intactForce) || !std::isfinite(openForce)) return std::nullopt;
    return LocalStripPressureReading{loadedCellIndex, cutFaceIndex, appliedPressurePascals, reservoirPressurePascals,
        intactForce, openForce, std::move(*intact), std::move(*open)};
}

} // namespace derivean::simulation::localStripPressure
