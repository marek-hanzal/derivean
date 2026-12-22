#include "crustal-impacts/fn/ImpactCraterScaling.hpp"

#include "crustal-impacts/fn/EvaluateImpactCraterProfile.hpp"
#include "crustal-impacts/fn/ImpactCraterQuadratureInternal.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::crustalImpacts {
namespace {

// Integrates signed or positive-only (rim + continuous ejecta) crater volume in exact elliptical coordinates (u, psi)
// where dA = a * b * u * du * dpsi == R_rim^2 * u * du * dpsi (8 azimuthal samples integrate harmonics <= degree 3).
[[nodiscard]] double integrateCraterVolumeCubicMeters(const ImpactCraterRecord& crater, bool positiveOnly,
                                                      double surfaceGravityMetersPerSecondSquared) noexcept {
    const PreparedObliqueCraterGeometry geometry =
        prepareObliqueCraterGeometry(crater, surfaceGravityMetersPerSecondSquared);
    if (!(geometry.rimRadiusMeters > 0.0)) {
        return 0.0;
    }
    const auto transformDelta = [positiveOnly](double elevationDelta) noexcept -> double {
        return positiveOnly ? std::max(0.0, elevationDelta) : elevationDelta;
    };
    const double dimensionlessIntegral =
        detail::integrateRadialProfileSegments(geometry.outerMultiple, [&](double normalizedRadius) noexcept -> double {
            if (!geometry.isOblique) {
                return transformDelta(evaluateObliqueImpactCraterProfileWithGeometry(
                                          crater, geometry, normalizedRadius * geometry.rimRadiusMeters, 0.0,
                                          surfaceGravityMetersPerSecondSquared)
                                          .elevationDeltaMeters);
            }
            constexpr std::uint32_t azimuthSampleCount = 8U;
            double azimuthSum = 0.0;
            for (std::uint32_t sampleIndex = 0U; sampleIndex < azimuthSampleCount; ++sampleIndex) {
                const double angleRadians = (2.0 * std::numbers::pi * static_cast<double>(sampleIndex)) /
                                            static_cast<double>(azimuthSampleCount);
                const double downrangeMeters = normalizedRadius * geometry.semiMajorAxisMeters * std::cos(angleRadians);
                const double crossrangeMeters =
                    normalizedRadius * geometry.semiMinorAxisMeters * std::sin(angleRadians);
                azimuthSum += transformDelta(
                    evaluateObliqueImpactCraterProfileWithGeometry(crater, geometry, downrangeMeters, crossrangeMeters,
                                                                   surfaceGravityMetersPerSecondSquared)
                        .elevationDeltaMeters);
            }
            return azimuthSum / static_cast<double>(azimuthSampleCount);
        });
    return 2.0 * std::numbers::pi * geometry.rimRadiusMeters * geometry.rimRadiusMeters * dimensionlessIntegral;
}

} // namespace

double computeCraterSignedVolumeCubicMeters(const ImpactCraterRecord& crater,
                                            double surfaceGravityMetersPerSecondSquared) noexcept {
    return integrateCraterVolumeCubicMeters(crater, false, surfaceGravityMetersPerSecondSquared);
}

double computeCraterPositiveRimVolumeCubicMeters(const ImpactCraterRecord& crater,
                                                 double surfaceGravityMetersPerSecondSquared) noexcept {
    return integrateCraterVolumeCubicMeters(crater, true, surfaceGravityMetersPerSecondSquared);
}

} // namespace derivean::simulation::crustalImpacts
