#include "post-impact-lid-bond/fn/SamplePostImpactLidBond.hpp"

#include "post-impact-lid-bond/fn/EvaluatePostImpactLidBond.hpp"
#include "post-impact-lid-stress/fn/MeasurePostImpactLidStress.hpp"

#include <cmath>

namespace derivean::simulation::postImpact {

std::optional<double> measurePostImpactLidBondTraction(
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells, double surfaceTemperatureKelvin,
    double solidDepthMeters, LidBondGeometry geometry) {
    if (solidDepthMeters < geometry.faceHeightMeters) return std::nullopt;
    return measurePostImpactLidLayerStressPascals(shells, surfaceTemperatureKelvin, solidDepthMeters, 0.0, geometry.faceHeightMeters);
}

LidBondReading samplePostImpactLidBond(LidBondReading bond,
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells, double surfaceTemperatureKelvin,
    double solidDepthMeters, std::optional<LidBondGeometry> geometry) {
    if (!geometry || solidDepthMeters < geometry->faceHeightMeters) return bond;
    const bool fractured = bond.fractureAgeSeconds.has_value();
    const double traction = fractured ? measurePostImpactLidBondTraction(shells, surfaceTemperatureKelvin,
        solidDepthMeters, *geometry).value_or(0.0) : 0.0;
    bond.openingMeters = measurePostImpactLidBondOpeningMeters(fractured, *geometry, traction);
    return bond;
}

bool validLidBondGeometry(LidBondGeometry geometry) noexcept {
    return std::isfinite(geometry.centerSpacingMeters) && geometry.centerSpacingMeters > 0.0 &&
        std::isfinite(geometry.faceHeightMeters) && geometry.faceHeightMeters > 0.0;
}

} // namespace derivean::simulation::postImpact
