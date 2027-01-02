#include "lunar-eclipse/fn/FindNextLunarEclipse.hpp"

#include "astronomy/fn/FindNextSyzygy.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "lunar-eclipse/fn/EvaluateLunarEclipse.hpp"
#include "lunar-observation/fn/ObserveMoon.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::astronomy {
namespace {

[[nodiscard]] double evaluateNegativeUmbralAxisSeparationMeters(const PlanetSkyAstronomyState& sky) noexcept {
    using namespace math;
    const double sunDistanceMeters = computeVectorLength(sky.earthCenteredSunPositionMeters);
    if (!(sunDistanceMeters > 0.0)) {
        return -1.0e30;
    }
    const auto antiSolarDirectionUnit = scaleVector(sky.earthCenteredSunPositionMeters, -1.0 / sunDistanceMeters);
    return -computeVectorLength(computeCrossProduct(sky.moon.earthCenteredPositionMeters, antiSolarDirectionUnit));
}

template <typename EvaluateInside>
void bracketEclipseIntervalSeconds(double maximumOffsetSeconds, double maximumSearchSeconds, double stepSeconds,
                                   int stepCount, const EvaluateInside& evaluateInside, double& startOffsetSeconds,
                                   double& endOffsetSeconds) noexcept {
    startOffsetSeconds = maximumOffsetSeconds;
    for (int stepIndex = 1; stepIndex <= stepCount; ++stepIndex) {
        const double outsideSeconds =
            std::max(0.0, maximumOffsetSeconds - static_cast<double>(stepIndex) * stepSeconds);
        if (!evaluateInside(outsideSeconds)) {
            startOffsetSeconds = bisectEclipseBoundarySeconds(maximumOffsetSeconds, outsideSeconds, 24, evaluateInside);
            break;
        }
        if (outsideSeconds <= 0.0) {
            startOffsetSeconds = 0.0;
            break;
        }
    }
    endOffsetSeconds = maximumOffsetSeconds;
    for (int stepIndex = 1; stepIndex <= stepCount; ++stepIndex) {
        const double outsideSeconds =
            std::min(maximumSearchSeconds, maximumOffsetSeconds + static_cast<double>(stepIndex) * stepSeconds);
        if (!evaluateInside(outsideSeconds)) {
            endOffsetSeconds = bisectEclipseBoundarySeconds(maximumOffsetSeconds, outsideSeconds, 24, evaluateInside);
            break;
        }
        if (outsideSeconds >= maximumSearchSeconds) {
            endOffsetSeconds = maximumSearchSeconds;
            break;
        }
    }
}

} // namespace

LocalLunarEclipseEvent findNextLocalLunarEclipse(const PlanetaryOrbitConfiguration& configuration,
                                                 const time::SimulationClock& startClock,
                                                 const math::Vector3Double& siteDirectionUnit,
                                                 double planetRadiusMeters, double maximumSearchSeconds,
                                                 bool requireTotalEclipse) noexcept {
    using namespace math;
    const double directionLength = computeVectorLength(siteDirectionUnit);
    if (!(directionLength > 1.0e-9) || !(planetRadiusMeters > 0.0) || !(maximumSearchSeconds > 0.0) ||
        !std::isfinite(planetRadiusMeters) || !std::isfinite(maximumSearchSeconds)) {
        return {};
    }
    const Vector3Double normalizedSiteDirection = scaleVector(siteDirectionUnit, 1.0 / directionLength);
    const Vector3Double observerPositionMeters = scaleVector(normalizedSiteDirection, planetRadiusMeters);

    const auto evaluateLunarElevationSineAt = [&](double offsetSeconds) noexcept {
        const auto sky =
            evaluatePlanetSkyAstronomy(configuration, time::advanceSimulationClock(startClock, offsetSeconds));
        const auto moonObservation = observeMoon(sky, observerPositionMeters);
        return std::clamp(computeDotProduct(normalizedSiteDirection, moonObservation.directionUnit), -1.0, 1.0);
    };

    double searchCursorSeconds = 0.0;
    while (searchCursorSeconds < maximumSearchSeconds) {
        const SyzygyCandidate opposition =
            findNextGeocentricSyzygy(configuration, startClock, searchCursorSeconds, maximumSearchSeconds, -1.0);
        if (!opposition.found) {
            break;
        }
        const auto oppositionSky = evaluatePlanetSkyAstronomy(configuration, opposition.clock);
        const double synodicPeriodSeconds = estimateInstantaneousSynodicPeriodSeconds(configuration, oppositionSky);
        // Pre-filter on any eclipse kind (not strictly Total) so grazing total eclipses whose geometric opposition
        // precedes closest umbral-axis approach are never skipped prior to golden-section refinement.
        if (evaluateLunarEclipse(oppositionSky, planetRadiusMeters) != LunarEclipseKind::None) {
            const double halfWindowSeconds = std::min(1'800.0, 0.15 * synodicPeriodSeconds);
            const double maximumOffsetSeconds = maximizeScalarByGoldenSection(
                std::max(0.0, opposition.elapsedFromStartSeconds - halfWindowSeconds),
                std::min(maximumSearchSeconds, opposition.elapsedFromStartSeconds + halfWindowSeconds), 28,
                [&](double offsetSeconds) noexcept {
                    const auto sky = evaluatePlanetSkyAstronomy(
                        configuration, time::advanceSimulationClock(startClock, offsetSeconds));
                    return evaluateNegativeUmbralAxisSeparationMeters(sky);
                });
            const auto maximumClock = time::advanceSimulationClock(startClock, maximumOffsetSeconds);
            const auto maximumSky = evaluatePlanetSkyAstronomy(configuration, maximumClock);
            const LunarEclipseKind maximumKind = evaluateLunarEclipse(maximumSky, planetRadiusMeters);
            const bool satisfiesRequirement = requireTotalEclipse ? (maximumKind == LunarEclipseKind::Total)
                                                                  : (maximumKind != LunarEclipseKind::None);
            if (satisfiesRequirement) {
                const auto isMatchingPhaseAt = [&](double offsetSeconds) noexcept {
                    const auto sky = evaluatePlanetSkyAstronomy(
                        configuration, time::advanceSimulationClock(startClock, offsetSeconds));
                    const LunarEclipseKind kind = evaluateLunarEclipse(sky, planetRadiusMeters);
                    return requireTotalEclipse ? (kind == LunarEclipseKind::Total) : (kind != LunarEclipseKind::None);
                };
                constexpr double boundarySearchStepSeconds = 180.0;
                const double boundarySearchSpanSeconds = std::max(18'000.0, 0.08 * synodicPeriodSeconds);
                const int boundarySearchStepCount =
                    static_cast<int>(std::ceil(boundarySearchSpanSeconds / boundarySearchStepSeconds));

                double activeStartSeconds = maximumOffsetSeconds;
                double activeEndSeconds = maximumOffsetSeconds;
                bracketEclipseIntervalSeconds(maximumOffsetSeconds, maximumSearchSeconds, boundarySearchStepSeconds,
                                              boundarySearchStepCount, isMatchingPhaseAt, activeStartSeconds,
                                              activeEndSeconds);

                // Intersect the active eclipse interval with local horizon visibility so eclipses visible after
                // moonrise or before moonset are never discarded solely because geometric maximum is below the horizon.
                const double maximumElevationSine = evaluateLunarElevationSineAt(maximumOffsetSeconds);
                double peakVisibleElevationSine = maximumElevationSine;
                constexpr int visibilitySampleCount = 16;
                for (int sampleIndex = 0; sampleIndex <= visibilitySampleCount; ++sampleIndex) {
                    const double fraction =
                        static_cast<double>(sampleIndex) / static_cast<double>(visibilitySampleCount);
                    const double sampleOffsetSeconds =
                        activeStartSeconds + fraction * (activeEndSeconds - activeStartSeconds);
                    peakVisibleElevationSine =
                        std::max(peakVisibleElevationSine, evaluateLunarElevationSineAt(sampleOffsetSeconds));
                }

                if (peakVisibleElevationSine > 0.0) {
                    const bool hasUmbralContacts =
                        maximumKind == LunarEclipseKind::Total || maximumKind == LunarEclipseKind::Partial;
                    time::SimulationClock umbralStartClock = maximumClock;
                    time::SimulationClock umbralEndClock = maximumClock;
                    if (hasUmbralContacts) {
                        const LunarEclipseKind umbralBoundaryKind = maximumKind;
                        const auto isInsideUmbralBoundary = [&](double offsetSeconds) noexcept {
                            const auto sky = evaluatePlanetSkyAstronomy(
                                configuration, time::advanceSimulationClock(startClock, offsetSeconds));
                            return static_cast<int>(evaluateLunarEclipse(sky, planetRadiusMeters)) >=
                                   static_cast<int>(umbralBoundaryKind);
                        };
                        double umbralStartSeconds = activeStartSeconds;
                        double umbralEndSeconds = activeEndSeconds;
                        if (!(requireTotalEclipse && umbralBoundaryKind == LunarEclipseKind::Total)) {
                            bracketEclipseIntervalSeconds(maximumOffsetSeconds, maximumSearchSeconds,
                                                          boundarySearchStepSeconds, boundarySearchStepCount,
                                                          isInsideUmbralBoundary, umbralStartSeconds, umbralEndSeconds);
                        }
                        umbralStartClock = time::advanceSimulationClock(startClock, umbralStartSeconds);
                        umbralEndClock = time::advanceSimulationClock(startClock, umbralEndSeconds);
                    }
                    return LocalLunarEclipseEvent{
                        .found = true,
                        .hasUmbralContacts = hasUmbralContacts,
                        .kind = maximumKind,
                        .maximumClock = maximumClock,
                        .umbralStartClock = umbralStartClock,
                        .umbralEndClock = umbralEndClock,
                        .elapsedToMaximumSeconds = maximumOffsetSeconds,
                        .lunarElevationRadiansAtMaximum = std::asin(maximumElevationSine),
                        .maximumVisibleLunarElevationRadians = std::asin(peakVisibleElevationSine),
                    };
                }
            }
        }
        searchCursorSeconds = opposition.elapsedFromStartSeconds + 0.72 * synodicPeriodSeconds;
    }
    return {};
}

} // namespace derivean::simulation::astronomy
