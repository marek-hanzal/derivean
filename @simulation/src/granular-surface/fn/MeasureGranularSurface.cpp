#include "granular-surface/fn/MeasureGranularSurface.hpp"

#include "granular-slope/fn/ComputeGranularMassPerHeight.hpp"

#include <cmath>

namespace derivean::simulation::granularSurface {

std::optional<GranularSurfaceReadings> measureGranularSurface(
    granularSlope::GranularSlopeGeometry geometry, granularMaterial::GranularMaterial material,
    const GranularSurfaceState& state) noexcept {
    const auto massPerHeight = granularSlope::computeGranularMassPerHeight(geometry, material);
    if (!massPerHeight || state.cellMassKilograms.empty() ||
        !std::isfinite(state.dissipatedEnergyJoules) || state.dissipatedEnergyJoules < 0.0) {
        return std::nullopt;
    }

    double totalMass = 0.0;
    double massMoment = 0.0;
    for (const double mass : state.cellMassKilograms) {
        if (!std::isfinite(mass) || mass < 0.0) {
            return std::nullopt;
        }
        totalMass += mass;
        massMoment += mass * ((0.5 * mass) / *massPerHeight);
    }
    const double gravitationalEnergy = geometry.gravityMetersPerSecondSquared * massMoment;
    if (!std::isfinite(totalMass) || !std::isfinite(gravitationalEnergy)) {
        return std::nullopt;
    }
    return GranularSurfaceReadings{totalMass, gravitationalEnergy};
}

} // namespace derivean::simulation::granularSurface
