#include "isostasy/fn/Isostasy.hpp"

#include <cmath>

namespace derivean::simulation::planet {
namespace {

bool validProfile(const IsostaticProfile& profile) {
    const auto positive = [](double value) {
        return value > 0. && std::isfinite(value);
    };
    return profile.basalRadiusMeters > 0. && profile.basalRadiusMeters < profile.surfaceRadiusMeters &&
           std::isfinite(profile.surfaceRadiusMeters) && positive(profile.surfaceDensityKilogramsPerCubicMeter) &&
           positive(profile.basalDensityKilogramsPerCubicMeter) &&
           positive(profile.surfaceGravityMetersPerSecondSquared) &&
           positive(profile.basalGravityMetersPerSecondSquared);
}

// For fixed solid angle, (1 + displacement / radius)^3 = 1 + 3 volume / (area radius).
// Factor the difference of cubes so displacements survive below one radius rounding unit.
std::optional<double> displacementMeters(double radiusMeters, double areaSquareMeters, double volumeChangeCubicMeters) {
    if (!(areaSquareMeters > 0.)) {
        return {};
    }
    const double tripleThicknessMeters = 3. * (volumeChangeCubicMeters / areaSquareMeters);
    const double volumeRatio = 1. + tripleThicknessMeters / radiusMeters;
    if (!(volumeRatio > 0.) || !std::isfinite(volumeRatio)) {
        return {};
    }
    const double radiusRatio = std::cbrt(volumeRatio);
    // Keep the operation order of surfaceHeightMeters for the fixed-base limit.
    return tripleThicknessMeters / (1. + radiusRatio * (1. + radiusRatio));
}

} // namespace

std::optional<double> compensationPressurePascals(const IsostaticProfile& profile, double basalDisplacementMeters,
                                                  double heightMeters) {
    if (!validProfile(profile) || !(basalDisplacementMeters > -profile.basalRadiusMeters) ||
        !(basalDisplacementMeters - heightMeters < profile.surfaceRadiusMeters - profile.basalRadiusMeters)) {
        return {};
    }

    // Hemingway & Matsuyama (2017), section 2.3, equation (3). The unchanged column
    // above the common datum and below both basal positions cancels. Approximate
    // gravity over each small displacement by its value at that interface.
    const double densityContrast =
        profile.basalDensityKilogramsPerCubicMeter - profile.surfaceDensityKilogramsPerCubicMeter;
    const double pressure =
        profile.surfaceDensityKilogramsPerCubicMeter * profile.surfaceGravityMetersPerSecondSquared * heightMeters +
        densityContrast * profile.basalGravityMetersPerSecondSquared * basalDisplacementMeters;
    if (!std::isfinite(pressure)) {
        return {};
    }
    return pressure;
}

std::optional<IsostaticColumn> isostaticColumn(const IsostaticProfile& profile, double cellAreaSquareMeters,
                                               double basalMassChangeKilograms, double surfaceMassChangeKilograms) {
    if (!validProfile(profile) || !std::isfinite(cellAreaSquareMeters) || !std::isfinite(basalMassChangeKilograms) ||
        !std::isfinite(surfaceMassChangeKilograms)) {
        return {};
    }

    // Each interface encloses the volume changes of all layers beneath it exactly once.
    const double radiusRatio = profile.basalRadiusMeters / profile.surfaceRadiusMeters;
    const double basalAreaSquareMeters = cellAreaSquareMeters * radiusRatio * radiusRatio;
    const double basalVolumeCubicMeters = basalMassChangeKilograms / profile.basalDensityKilogramsPerCubicMeter;
    const double surfaceVolumeCubicMeters = surfaceMassChangeKilograms / profile.surfaceDensityKilogramsPerCubicMeter;
    double totalVolumeCubicMeters = basalVolumeCubicMeters + surfaceVolumeCubicMeters;
    if ((basalVolumeCubicMeters < 0. && surfaceVolumeCubicMeters > 0.) ||
        (basalVolumeCubicMeters > 0. && surfaceVolumeCubicMeters < 0.)) {
        // Opposing volumes may cancel to less than the rounding error of either division.
        // Recover each signed remainder in kilograms with one final rounding.
        const double basalRemainder =
            std::fma(-basalVolumeCubicMeters, profile.basalDensityKilogramsPerCubicMeter, basalMassChangeKilograms);
        const double surfaceRemainder = std::fma(
            -surfaceVolumeCubicMeters, profile.surfaceDensityKilogramsPerCubicMeter, surfaceMassChangeKilograms);
        totalVolumeCubicMeters += basalRemainder / profile.basalDensityKilogramsPerCubicMeter +
                                  surfaceRemainder / profile.surfaceDensityKilogramsPerCubicMeter;
    }
    const auto base = displacementMeters(profile.basalRadiusMeters, basalAreaSquareMeters, basalVolumeCubicMeters);
    const auto surface = displacementMeters(profile.surfaceRadiusMeters, cellAreaSquareMeters, totalVolumeCubicMeters);
    const auto uncompensated =
        displacementMeters(profile.surfaceRadiusMeters, cellAreaSquareMeters, surfaceVolumeCubicMeters);
    if (!base || !surface || !uncompensated) {
        return {};
    }
    const auto pressure = compensationPressurePascals(profile, *base, *surface);
    if (!pressure) {
        return {};
    }
    return IsostaticColumn{*base, *surface, *uncompensated, *pressure};
}

} // namespace derivean::simulation::planet
