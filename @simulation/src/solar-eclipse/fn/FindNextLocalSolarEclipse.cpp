#include "solar-eclipse/fn/FindNextLocalSolarEclipse.hpp"

#include "astronomy/fn/FindNextSyzygy.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/solar/constant/NominalSolarRadius.hpp"
#include "lunar-orbit/constant/LunarOrbitReference.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "solar-eclipse/fn/ObserveSolarEclipse.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::astronomy {
namespace {

struct TopocentricSolarSample {
    SolarDiscOccultation observation{};
    double peakScore = -2.0;
};

[[nodiscard]] bool doesShadowConeReachPlanet(const PlanetSkyAstronomyState& sky, double planetRadiusMeters) noexcept {
    using namespace math;
    const auto& sunPosition = sky.earthCenteredSunPositionMeters;
    const auto& moonPosition = sky.moon.earthCenteredPositionMeters;
    const double sunDistanceMeters = computeVectorLength(sunPosition);
    const double moonDistanceMeters = computeVectorLength(moonPosition);
    if (!(sunDistanceMeters > nominalSolarRadiusMeters) || !(moonDistanceMeters > lunarMeanRadiusMeters) ||
        !(moonDistanceMeters < sunDistanceMeters) || computeDotProduct(sunPosition, moonPosition) <= 0.0) {
        return false;
    }
    const Vector3Double sunToMoon = subtractVectors(moonPosition, sunPosition);
    const double sunToMoonDistanceMeters = computeVectorLength(sunToMoon);
    if (!(sunToMoonDistanceMeters > nominalSolarRadiusMeters + lunarMeanRadiusMeters)) {
        return false;
    }
    const double perpendicularDistanceMeters =
        computeVectorLength(computeCrossProduct(sunPosition, moonPosition)) / sunToMoonDistanceMeters;
    const double penumbraRadiusAtEarthMeters =
        lunarMeanRadiusMeters +
        moonDistanceMeters * ((nominalSolarRadiusMeters + lunarMeanRadiusMeters) / sunToMoonDistanceMeters);
    return perpendicularDistanceMeters <= (1.35 * planetRadiusMeters + penumbraRadiusAtEarthMeters);
}

[[nodiscard]] bool isCentralSolarEclipseKind(SolarDiscOccultationKind kind) noexcept {
    return kind == SolarDiscOccultationKind::Total || kind == SolarDiscOccultationKind::Annular;
}

} // namespace

LocalSolarEclipseEvent findNextLocalSolarEclipse(const PlanetaryOrbitConfiguration& configuration,
                                                 const time::SimulationClock& startClock,
                                                 const math::Vector3Double& siteDirectionUnit,
                                                 double planetRadiusMeters, double maximumSearchSeconds,
                                                 bool requireCentralEclipse) noexcept {
    using namespace math;
    const double directionLength = computeVectorLength(siteDirectionUnit);
    if (!(directionLength > 1.0e-9) || !(planetRadiusMeters > 0.0) || !(maximumSearchSeconds > 0.0) ||
        !std::isfinite(planetRadiusMeters) || !std::isfinite(maximumSearchSeconds)) {
        return {};
    }
    const Vector3Double normalizedSiteDirection = scaleVector(siteDirectionUnit, 1.0 / directionLength);
    const Vector3Double observerPositionMeters = scaleVector(normalizedSiteDirection, planetRadiusMeters);

    // Strictly unimodal objective maximizing full-precision topocentric Sun-Moon angular alignment (1 - separation)
    // across all visible eclipse kinds (Partial, Annular, Total), avoiding both flat-totality ties and topocentric
    // lunar-distance annular obscuration slopes so maximumClock converges to exact greatest eclipse.
    const auto evaluateSiteSample = [&](double offsetSeconds) noexcept -> TopocentricSolarSample {
        const auto sky =
            evaluatePlanetSkyAstronomy(configuration, time::advanceSimulationClock(startClock, offsetSeconds));
        const auto observation = observeSolarEclipse(sky, observerPositionMeters, planetRadiusMeters);
        if (observation.kind == SolarDiscOccultationKind::None) {
            return {observation, -2.0};
        }
        const Vector3Double moonDirectionUnit =
            normalizeVector(subtractVectors(sky.moon.earthCenteredPositionMeters, observerPositionMeters));
        const double separationRadians =
            std::atan2(computeVectorLength(computeCrossProduct(observation.sunDirectionUnit, moonDirectionUnit)),
                       computeDotProduct(observation.sunDirectionUnit, moonDirectionUnit));
        return {observation, 1.0 - separationRadians};
    };

    double searchCursorSeconds = 0.0;
    while (searchCursorSeconds < maximumSearchSeconds) {
        const SyzygyCandidate syzygy =
            findNextGeocentricSyzygy(configuration, startClock, searchCursorSeconds, maximumSearchSeconds, 1.0);
        if (!syzygy.found) {
            break;
        }
        const auto syzygySky = evaluatePlanetSkyAstronomy(configuration, syzygy.clock);
        const double synodicPeriodSeconds = estimateInstantaneousSynodicPeriodSeconds(configuration, syzygySky);
        if (doesShadowConeReachPlanet(syzygySky, planetRadiusMeters)) {
            const double halfWindowSeconds = std::min(16'200.0, 0.25 * synodicPeriodSeconds);
            const double scanStartSeconds = std::max(0.0, syzygy.elapsedFromStartSeconds - halfWindowSeconds);
            const double scanEndSeconds =
                std::min(maximumSearchSeconds, syzygy.elapsedFromStartSeconds + halfWindowSeconds);
            const double scanStepSeconds = std::min(90.0, std::max(5.0, (scanEndSeconds - scanStartSeconds) / 16.0));
            const int scanSampleCount =
                static_cast<int>(std::floor(std::max(0.0, scanEndSeconds - scanStartSeconds) / scanStepSeconds)) + 1;

            double bestOffsetSeconds = -1.0;
            double bestScore = -1.5;
            for (int sampleIndex = 0; sampleIndex < scanSampleCount; ++sampleIndex) {
                const double sampleSeconds =
                    std::min(scanEndSeconds, scanStartSeconds + static_cast<double>(sampleIndex) * scanStepSeconds);
                const TopocentricSolarSample sample = evaluateSiteSample(sampleSeconds);
                if (sample.observation.kind != SolarDiscOccultationKind::None && sample.peakScore > bestScore) {
                    bestScore = sample.peakScore;
                    bestOffsetSeconds = sampleSeconds;
                }
            }

            if (bestOffsetSeconds >= 0.0) {
                const double maximumOffsetSeconds =
                    maximizeScalarByGoldenSection(std::max(scanStartSeconds, bestOffsetSeconds - scanStepSeconds),
                                                  std::min(scanEndSeconds, bestOffsetSeconds + scanStepSeconds), 30,
                                                  [&](double offsetSeconds) noexcept {
                                                      return evaluateSiteSample(offsetSeconds).peakScore;
                                                  });
                const auto maximumClock = time::advanceSimulationClock(startClock, maximumOffsetSeconds);
                const SolarDiscOccultation maximumObservation = evaluateSiteSample(maximumOffsetSeconds).observation;
                const bool isCentral = isCentralSolarEclipseKind(maximumObservation.kind);
                if (maximumObservation.kind != SolarDiscOccultationKind::None &&
                    (!requireCentralEclipse || isCentral)) {
                    time::SimulationClock secondContactClock = maximumClock;
                    time::SimulationClock thirdContactClock = maximumClock;
                    if (isCentral) {
                        const auto isCentralAt = [&](double offsetSeconds) noexcept {
                            return isCentralSolarEclipseKind(evaluateSiteSample(offsetSeconds).observation.kind);
                        };
                        constexpr double contactSearchStepSeconds = 10.0;
                        const double contactSearchSpanSeconds = std::max(1'800.0, 0.05 * synodicPeriodSeconds);
                        const int contactSearchStepCount =
                            static_cast<int>(std::ceil(contactSearchSpanSeconds / contactSearchStepSeconds));
                        for (int stepIndex = 1; stepIndex <= contactSearchStepCount; ++stepIndex) {
                            const double stepBackSeconds = static_cast<double>(stepIndex) * contactSearchStepSeconds;
                            const double outsideSeconds = std::max(0.0, maximumOffsetSeconds - stepBackSeconds);
                            if (!isCentralAt(outsideSeconds)) {
                                secondContactClock = time::advanceSimulationClock(
                                    startClock, bisectEclipseBoundarySeconds(maximumOffsetSeconds, outsideSeconds, 24,
                                                                             isCentralAt));
                                break;
                            }
                            if (outsideSeconds <= 0.0) {
                                secondContactClock = startClock;
                                break;
                            }
                        }
                        for (int stepIndex = 1; stepIndex <= contactSearchStepCount; ++stepIndex) {
                            const double stepForwardSeconds = static_cast<double>(stepIndex) * contactSearchStepSeconds;
                            const double outsideSeconds =
                                std::min(maximumSearchSeconds, maximumOffsetSeconds + stepForwardSeconds);
                            if (!isCentralAt(outsideSeconds)) {
                                thirdContactClock = time::advanceSimulationClock(
                                    startClock, bisectEclipseBoundarySeconds(maximumOffsetSeconds, outsideSeconds, 24,
                                                                             isCentralAt));
                                break;
                            }
                            if (outsideSeconds >= maximumSearchSeconds) {
                                thirdContactClock = time::advanceSimulationClock(startClock, maximumSearchSeconds);
                                break;
                            }
                        }
                    }
                    const double elevationSine = std::clamp(
                        computeDotProduct(normalizedSiteDirection, maximumObservation.sunDirectionUnit), -1.0, 1.0);
                    return LocalSolarEclipseEvent{
                        .found = true,
                        .kind = maximumObservation.kind,
                        .maximumClock = maximumClock,
                        .secondContactClock = secondContactClock,
                        .thirdContactClock = thirdContactClock,
                        .elapsedToMaximumSeconds = maximumOffsetSeconds,
                        .maximumObscuredSolarDiscFraction = maximumObservation.obscuredSolarDiscFraction,
                        .solarElevationRadiansAtMaximum = std::asin(elevationSine),
                    };
                }
            }
        }
        searchCursorSeconds = syzygy.elapsedFromStartSeconds + 0.72 * synodicPeriodSeconds;
    }
    return {};
}

} // namespace derivean::simulation::astronomy
