// Cohesive top-of-atmosphere surface insolation evaluator (283 lines): handles instantaneous, diurnal,
// 16-point Gauss-Legendre seasonal, and annual-averaged regimes deterministically across surface columns.
#include "thermal-evolution/fn/ComputeSurfaceInsolation.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "insolation/fn/ProjectedSunlitSolidAngle.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "solar-orbit/fn/SolarIrradiance.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::simulation::thermalEvolution {
namespace {

struct QuadraturePair {
    double abscissa;
    double weight;
};

// Positive half of the symmetric 16-point Gauss-Legendre quadrature rule on [-1, 1].
// Exact for polynomials up to degree 31 (Abramowitz & Stegun Table 25.4).
constexpr std::array<QuadraturePair, 8> gaussLegendreHalf16{{
    {0.98940093499164994, 0.027152459411754058},
    {0.9445750230732326, 0.062253523938647776},
    {0.86563120238783176, 0.095158511682492897},
    {0.755404408355003, 0.12462897125553395},
    {0.61787624440264377, 0.14959598881657682},
    {0.45801677765722737, 0.16915651939500256},
    {0.28160355077925892, 0.18260341504492361},
    {0.095012509837637441, 0.18945061045506847},
}};

template <typename Integrand>
[[nodiscard]] double integrateGaussLegendre16(double lowerBound, double upperBound, Integrand&& integrand) noexcept {
    if (!(upperBound > lowerBound)) {
        return 0.0;
    }
    const double midpoint = 0.5 * (lowerBound + upperBound);
    const double halfWidth = 0.5 * (upperBound - lowerBound);
    double sum = 0.0;
    for (const auto& pair : gaussLegendreHalf16) {
        const double offset = halfWidth * pair.abscissa;
        sum += pair.weight * (integrand(midpoint - offset) + integrand(midpoint + offset));
    }
    return halfWidth * sum;
}

} // namespace

double computeDailyMeanZenithCosine(double latitudeRadians, double solarDeclinationRadians) noexcept {
    const double sineLatitude = std::sin(latitudeRadians);
    const double cosineLatitude = std::cos(latitudeRadians);
    const double sineDeclination = std::sin(solarDeclinationRadians);
    const double cosineDeclination = std::cos(solarDeclinationRadians);

    const double denominator = cosineLatitude * cosineDeclination;
    const double numerator = -sineLatitude * sineDeclination;
    if (denominator <= 0.0) {
        return std::max(0.0, sineLatitude * sineDeclination);
    }
    if (numerator <= -denominator) {
        // Polar day: Sun remains above horizon for the full 2*pi rotation.
        return std::max(0.0, sineLatitude * sineDeclination);
    }
    if (numerator >= denominator) {
        // Polar night: Sun remains below horizon all day.
        return 0.0;
    }
    const double cosineSunsetHourAngle = std::clamp(numerator / denominator, -1.0, 1.0);
    const double sunsetHourAngleRadians = std::acos(cosineSunsetHourAngle);
    const double sineSunsetHourAngle = std::sqrt(std::max(0.0, 1.0 - cosineSunsetHourAngle * cosineSunsetHourAngle));
    return (sunsetHourAngleRadians * sineLatitude * sineDeclination +
            cosineLatitude * cosineDeclination * sineSunsetHourAngle) /
           std::numbers::pi;
}

double computeOrbitAveragedInsolationFluxWattsPerSquareMeter(
    double latitudeRadians, double referenceSolarIrradianceWattsPerSquareMeter,
    const astronomy::SolarOrbitElements& orbitElements) noexcept {
    if (!(referenceSolarIrradianceWattsPerSquareMeter > 0.0)) {
        return 0.0;
    }
    const double eccentricity = std::clamp(orbitElements.eccentricity, 0.0, 0.999999);
    const double obliquityRadians = std::abs(orbitElements.axialObliquityRadians);
    const double sineObliquity = std::sin(obliquityRadians);
    const double absoluteLatitude = std::min(std::abs(latitudeRadians), 0.5 * std::numbers::pi);
    const double cosineLatitude = std::cos(absoluteLatitude);
    constexpr double halfPi = 0.5 * std::numbers::pi;

    // By Kepler's second law, dM = ((r / a)^2 / sqrt(1 - e^2)) d(lambda), so the inverse-square
    // factor (a / r)^2 cancels exactly, leaving 1 / sqrt(1 - e^2) times the true-longitude average
    // of daily-mean zenith cosine (Milankovitch 1941; Berger 1978; Hartmann 2016 Eq. 2.18).
    const auto symmetricDeclinationAverage = [&](double solarLongitudeRadians) noexcept {
        const double sineDeclination = std::clamp(sineObliquity * std::sin(solarLongitudeRadians), -1.0, 1.0);
        const double declinationRadians = std::asin(sineDeclination);
        return 0.5 * (computeDailyMeanZenithCosine(absoluteLatitude, declinationRadians) +
                      computeDailyMeanZenithCosine(absoluteLatitude, -declinationRadians));
    };

    double quadrantIntegral = 0.0;
    if (sineObliquity > 0.0 && cosineLatitude < sineObliquity) {
        const double polarTransitionLongitude = std::asin(std::clamp(cosineLatitude / sineObliquity, 0.0, 1.0));
        quadrantIntegral = integrateGaussLegendre16(0.0, polarTransitionLongitude, symmetricDeclinationAverage) +
                           integrateGaussLegendre16(polarTransitionLongitude, halfPi, symmetricDeclinationAverage);
    } else {
        quadrantIntegral = integrateGaussLegendre16(0.0, halfPi, symmetricDeclinationAverage);
    }

    const double meanZenithCosine = quadrantIntegral / halfPi;
    const double eccentricityFactor = 1.0 / std::sqrt(1.0 - eccentricity * eccentricity);
    return referenceSolarIrradianceWattsPerSquareMeter * eccentricityFactor * meanZenithCosine;
}

std::expected<std::vector<double>, std::string> computeSurfaceAbsorbedSolarPowersWatts(
    const world::MaterialFields& fields, std::span<const CellThermalProperties> cellProperties,
    const time::PhysicalInterval& interval, const astronomy::PlanetaryOrbitConfiguration& orbitConfiguration) {
    const std::size_t totalCells = world::cellCount(fields);
    if (!fields.grid || fields.radialLayerCount == 0U ||
        totalCells != world::totalColumnCellCount(fields.grid->totalCellCount, fields.radialLayerCount) ||
        cellProperties.size() != totalCells) {
        return std::unexpected("Surface solar insolation requires consistent Voronoi column material fields");
    }

    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || !(durationSeconds > 0.0)) {
        return std::unexpected("Surface solar insolation requires a positive finite duration");
    }

    std::vector<double> absorbedPowersWatts(totalCells, 0.0);
    if (!orbitConfiguration.enableSolarInsolation) {
        return absorbedPowersWatts;
    }

    const time::ExactSeconds midpointSeconds = interval.beginSeconds + interval.durationSeconds / 2U;
    const astronomy::PlanetaryAstronomyState astronomyState =
        astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, midpointSeconds.toSimulationClock());
    if (!(astronomyState.referenceSolarIrradianceWattsPerSquareMeter > 0.0)) {
        return absorbedPowersWatts;
    }

    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    const double orbitalPeriodSeconds = std::max(orbitConfiguration.orbitalPeriodSeconds, 1.0);
    const bool useOrbitAveragedRegime = durationSeconds >= orbitalPeriodSeconds;
    const bool useSeasonalQuadratureRegime =
        !useOrbitAveragedRegime && (durationSeconds > astronomyState.solarDaySeconds);
    const double instantaneousIrradiance = astronomy::solarIrradianceAtDistance(
        astronomyState.referenceSolarIrradianceWattsPerSquareMeter, astronomyState.sunDistanceMeters);

    struct DeclinationQuadratureSample {
        double weight = 0.0;
        double sineDeclination = 0.0;
        double cosineDeclination = 0.0;
    };

    struct SeasonalQuadratureSample {
        double weight = 0.0;
        double irradianceWattsPerSquareMeter = 0.0;
        double declinationRadians = 0.0;
    };

    const double obliquityRadians = std::abs(astronomyState.solarOrbit.axialObliquityRadians);
    const double sineObliquity = std::sin(obliquityRadians);
    const double eccentricity = std::clamp(astronomyState.solarOrbit.eccentricity, 0.0, 0.999999);
    const double eccentricityFactor = 1.0 / std::sqrt(1.0 - eccentricity * eccentricity);
    std::array<DeclinationQuadratureSample, 16> precomputedDeclinations{};
    std::array<SeasonalQuadratureSample, 16> seasonalSamples{};
    if (useOrbitAveragedRegime) {
        constexpr double quarterPi = 0.25 * std::numbers::pi;
        for (std::size_t index = 0U; index < gaussLegendreHalf16.size(); ++index) {
            const auto& pair = gaussLegendreHalf16[index];
            const double lowLongitude = quarterPi - quarterPi * pair.abscissa;
            const double highLongitude = quarterPi + quarterPi * pair.abscissa;
            const double lowSine = std::clamp(sineObliquity * std::sin(lowLongitude), -1.0, 1.0);
            const double highSine = std::clamp(sineObliquity * std::sin(highLongitude), -1.0, 1.0);
            precomputedDeclinations[2U * index] = {pair.weight, lowSine,
                                                   std::sqrt(std::max(0.0, 1.0 - lowSine * lowSine))};
            precomputedDeclinations[2U * index + 1U] = {pair.weight, highSine,
                                                        std::sqrt(std::max(0.0, 1.0 - highSine * highSine))};
        }
    } else if (useSeasonalQuadratureRegime) {
        const time::SimulationClock beginClock = interval.beginSeconds.toSimulationClock();
        const double halfDurationSeconds = 0.5 * durationSeconds;
        for (std::size_t index = 0U; index < gaussLegendreHalf16.size(); ++index) {
            const auto& pair = gaussLegendreHalf16[index];
            const double lowOffsetSeconds = halfDurationSeconds * (1.0 - pair.abscissa);
            const double highOffsetSeconds = halfDurationSeconds * (1.0 + pair.abscissa);
            const auto lowState = astronomy::evaluatePlanetaryAstronomy(
                orbitConfiguration, {beginClock.epochSeconds, beginClock.localSeconds + lowOffsetSeconds});
            const auto highState = astronomy::evaluatePlanetaryAstronomy(
                orbitConfiguration, {beginClock.epochSeconds, beginClock.localSeconds + highOffsetSeconds});
            seasonalSamples[2U * index] = {
                0.5 * pair.weight,
                astronomy::solarIrradianceAtDistance(lowState.referenceSolarIrradianceWattsPerSquareMeter,
                                                     lowState.sunDistanceMeters),
                lowState.solarDeclinationRadians,
            };
            seasonalSamples[2U * index + 1U] = {
                0.5 * pair.weight,
                astronomy::solarIrradianceAtDistance(highState.referenceSolarIrradianceWattsPerSquareMeter,
                                                     highState.sunDistanceMeters),
                highState.solarDeclinationRadians,
            };
        }
    }

    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const std::uint32_t surfaceCell = world::surfaceCellIndex(columnIndex, radialLayerCount);
        const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
        const double surfaceAreaSquareMeters =
            world::radialFaceAreaSquareMeters(solidAngle, fields.outerRadiusMeters[surfaceCell]);
        double incidentFluxWattsPerSquareMeter = 0.0;
        if (useOrbitAveragedRegime) {
            // Planet spin axis is +Y (see PlanetaryAstronomy.cpp).
            const double absoluteLatitude =
                std::asin(std::min(std::abs(grid.cellDirections[columnIndex].coordinateY), 1.0));
            const double sineLatitude = std::sin(absoluteLatitude);
            const double cosineLatitude = std::cos(absoluteLatitude);
            if (sineObliquity > 0.0 && cosineLatitude < sineObliquity) {
                incidentFluxWattsPerSquareMeter = computeOrbitAveragedInsolationFluxWattsPerSquareMeter(
                    absoluteLatitude, astronomyState.referenceSolarIrradianceWattsPerSquareMeter,
                    astronomyState.solarOrbit);
            } else {
                double weightedSum = 0.0;
                for (const auto& sample : precomputedDeclinations) {
                    const double denominator = cosineLatitude * sample.cosineDeclination;
                    const double ratio =
                        denominator > 0.0
                            ? std::clamp(-(sineLatitude * sample.sineDeclination) / denominator, -1.0, 1.0)
                            : 0.0;
                    const double sunsetPositive = std::acos(ratio);
                    const double sunsetNegative = std::numbers::pi - sunsetPositive;
                    const double sineSunset = std::sqrt(std::max(0.0, 1.0 - ratio * ratio));
                    const double averagePair =
                        ((sunsetPositive - sunsetNegative) * sineLatitude * sample.sineDeclination +
                         2.0 * cosineLatitude * sample.cosineDeclination * sineSunset) /
                        (2.0 * std::numbers::pi);
                    weightedSum += sample.weight * averagePair;
                }
                const double meanZenithCosine = 0.5 * weightedSum;
                incidentFluxWattsPerSquareMeter =
                    astronomyState.referenceSolarIrradianceWattsPerSquareMeter * eccentricityFactor * meanZenithCosine;
            }
        } else if (useSeasonalQuadratureRegime) {
            // Multi-day sub-annual interval: integrate diurnally averaged insolation across the actual season [t0, t1].
            const double signedLatitude =
                std::asin(std::clamp(grid.cellDirections[columnIndex].coordinateY, -1.0, 1.0));
            double seasonalFlux = 0.0;
            for (const auto& sample : seasonalSamples) {
                seasonalFlux += sample.weight * sample.irradianceWattsPerSquareMeter *
                                computeDailyMeanZenithCosine(signedLatitude, sample.declinationRadians);
            }
            incidentFluxWattsPerSquareMeter = seasonalFlux;
        } else {
            const std::uint8_t vertexCount = columnIndex < grid.cellPolygonVertexCounts.size()
                                                 ? grid.cellPolygonVertexCounts[columnIndex]
                                                 : static_cast<std::uint8_t>(0U);
            if (vertexCount >= 3U && solidAngle > 0.0 && columnIndex < grid.cellPolygonCornerDirections.size()) {
                const auto corners = std::span<const core::Vector3Double>(
                    grid.cellPolygonCornerDirections[columnIndex].data(), vertexCount);
                const double projectedSolidAngle =
                    insolation::projectedSunlitSolidAngle(corners, astronomyState.sunDirectionUnit);
                incidentFluxWattsPerSquareMeter = instantaneousIrradiance * (projectedSolidAngle / solidAngle);
            } else {
                const double cosineIncidence = std::max(
                    0.0, core::computeDotProduct(grid.cellDirections[columnIndex], astronomyState.sunDirectionUnit));
                incidentFluxWattsPerSquareMeter = instantaneousIrradiance * cosineIncidence;
            }
        }
        const double absorptivity = std::clamp(1.0 - cellProperties[surfaceCell].surfaceBondAlbedo, 0.0, 1.0);
        absorbedPowersWatts[surfaceCell] = absorptivity * surfaceAreaSquareMeters * incidentFluxWattsPerSquareMeter;
    }

    return absorbedPowersWatts;
}

} // namespace derivean::simulation::thermalEvolution
