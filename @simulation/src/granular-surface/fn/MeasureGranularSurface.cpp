#include "granular-surface/fn/MeasureGranularSurface.hpp"

#include "granular-slope/fn/ComputeGranularMassPerHeight.hpp"

#include <cmath>

namespace derivean::simulation::granularSurface {

std::optional<GranularSurfaceReadings> measureGranularSurface(
    granularSlope::GranularSlopeGeometry geometry, granularMaterial::GranularMaterial material,
    const GranularSurfaceState& state, std::span<const double> bedElevationsMeters) noexcept {
    const auto massPerHeight = granularSlope::computeGranularMassPerHeight(geometry, material);
    if (!massPerHeight || state.cellMassKilograms.empty() ||
        (!bedElevationsMeters.empty() && bedElevationsMeters.size() != state.cellMassKilograms.size()) ||
        !std::isfinite(state.dissipatedEnergyJoules) || state.dissipatedEnergyJoules < 0.0) {
        return std::nullopt;
    }

    double totalMass = 0.0;
    double massMoment = 0.0;
    for (std::size_t cellIndex = 0; cellIndex < state.cellMassKilograms.size(); ++cellIndex) {
        const double mass = state.cellMassKilograms[cellIndex];
        const double bedElevation = bedElevationsMeters.empty() ? 0.0 : bedElevationsMeters[cellIndex];
        if (!std::isfinite(mass) || mass < 0.0 || !std::isfinite(bedElevation)) {
            return std::nullopt;
        }
        totalMass += mass;
        massMoment += mass * (bedElevation + (0.5 * mass) / *massPerHeight);
    }
    const double gravitationalEnergy = geometry.gravityMetersPerSecondSquared * massMoment;
    if (!std::isfinite(totalMass) || !std::isfinite(gravitationalEnergy)) {
        return std::nullopt;
    }
    return GranularSurfaceReadings{totalMass, gravitationalEnergy};
}

} // namespace derivean::simulation::granularSurface
