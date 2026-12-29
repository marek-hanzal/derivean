#include "sandbox-planet/fn/EvaluateSandboxColumnTemplate.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "sandbox-planet/constant/SandboxPlanetLayout.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace derivean::engine::sandboxPlanet {
namespace {

[[nodiscard]] double evaluateSmoothStep(double edgeStart, double edgeEnd, double value) noexcept {
    const double span = edgeEnd - edgeStart;
    if (!(span > 0.0)) {
        return value >= edgeEnd ? 1.0 : 0.0;
    }
    const double normalized = std::clamp((value - edgeStart) / span, 0.0, 1.0);
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

[[nodiscard]] double wrapSignedAngleRadians(double angleRadians) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    double wrapped = std::fmod(angleRadians + std::numbers::pi, twoPi);
    if (wrapped < 0.0) {
        wrapped += twoPi;
    }
    return wrapped - std::numbers::pi;
}

[[nodiscard]] double evaluateRoundedRectangleSignedDistanceRadians(double eastOffsetRadians, double northOffsetRadians,
                                                                   double halfWidthRadians, double halfHeightRadians,
                                                                   double cornerRoundingRadians) noexcept {
    const double clampedCorner = std::clamp(cornerRoundingRadians, 0.0, std::min(halfWidthRadians, halfHeightRadians));
    const double innerHalfWidth = std::max(0.0, halfWidthRadians - clampedCorner);
    const double innerHalfHeight = std::max(0.0, halfHeightRadians - clampedCorner);
    const double deltaX = std::abs(eastOffsetRadians) - innerHalfWidth;
    const double deltaY = std::abs(northOffsetRadians) - innerHalfHeight;
    const double outsideDistance = std::hypot(std::max(deltaX, 0.0), std::max(deltaY, 0.0));
    const double insideDistance = std::min(std::max(deltaX, deltaY), 0.0);
    return outsideDistance + insideDistance - clampedCorner;
}

[[nodiscard]] SandboxColumnTemplate evaluateTransitionStripTemplate(double eastOffsetRadians, double halfWidthRadians,
                                                                    double interiorDepthFraction) noexcept {
    const double normalizedAcross =
        std::clamp(0.5 + eastOffsetRadians / std::max(2.0 * halfWidthRadians, 1.0e-6), 0.0, 1.0);
    const double scaledCoordinate = normalizedAcross * static_cast<double>(sandboxTransitionZoneCount - 1U);
    const std::size_t lowerIndex =
        std::min(static_cast<std::size_t>(std::floor(scaledCoordinate)), sandboxTransitionZoneCount - 2U);
    const std::size_t upperIndex = lowerIndex + 1U;
    const double rawFraction = std::clamp(scaledCoordinate - static_cast<double>(lowerIndex), 0.0, 1.0);
    // Keep crisp pure archetype plateaus (~50% of each zone width) with smooth C1 blend transitions between zones.
    const double blendWeight = evaluateSmoothStep(0.24, 0.76, rawFraction);
    SandboxColumnTemplate sampled = interpolateSandboxColumnTemplate(
        sandboxTransitionStripTemplates[lowerIndex], sandboxTransitionStripTemplates[upperIndex], blendWeight);
    // Gentle interior dome boost creates realistic outward coastal slopes without shifting any zone across gates.
    sampled.elevationMeters += 55.0 * interiorDepthFraction;
    return sampled;
}

} // namespace

SandboxColumnTemplate interpolateSandboxColumnTemplate(const SandboxColumnTemplate& first,
                                                       const SandboxColumnTemplate& second,
                                                       double blendWeight) noexcept {
    const double weight = std::clamp(blendWeight, 0.0, 1.0);
    const auto blend = [weight](double startValue, double endValue) noexcept {
        return startValue + weight * (endValue - startValue);
    };
    return SandboxColumnTemplate{
        .elevationMeters = blend(first.elevationMeters, second.elevationMeters),
        .waterDepthMeters = blend(first.waterDepthMeters, second.waterDepthMeters),
        .basaltThicknessMeters = blend(first.basaltThicknessMeters, second.basaltThicknessMeters),
        .felsicThicknessMeters = blend(first.felsicThicknessMeters, second.felsicThicknessMeters),
        .cratonicKeelThicknessMeters = blend(first.cratonicKeelThicknessMeters, second.cratonicKeelThicknessMeters),
        .lithosphereThicknessMeters = blend(first.lithosphereThicknessMeters, second.lithosphereThicknessMeters),
        .mantleTemperatureKelvin = blend(first.mantleTemperatureKelvin, second.mantleTemperatureKelvin),
        .crustTemperatureKelvin = blend(first.crustTemperatureKelvin, second.crustTemperatureKelvin),
        .surfaceTemperatureKelvin = blend(first.surfaceTemperatureKelvin, second.surfaceTemperatureKelvin),
        .surfaceHeatFluxWattsPerSquareMeter =
            blend(first.surfaceHeatFluxWattsPerSquareMeter, second.surfaceHeatFluxWattsPerSquareMeter),
        .basalHeatFluxWattsPerSquareMeter =
            blend(first.basalHeatFluxWattsPerSquareMeter, second.basalHeatFluxWattsPerSquareMeter),
        .crustAgeGigayears = blend(first.crustAgeGigayears, second.crustAgeGigayears),
        .coarseSiliciclasticThicknessMeters =
            blend(first.coarseSiliciclasticThicknessMeters, second.coarseSiliciclasticThicknessMeters),
        .fineSiliciclasticThicknessMeters =
            blend(first.fineSiliciclasticThicknessMeters, second.fineSiliciclasticThicknessMeters),
        .carbonateThicknessMeters = blend(first.carbonateThicknessMeters, second.carbonateThicknessMeters),
        .biogenicCarbonateShareFraction =
            blend(first.biogenicCarbonateShareFraction, second.biogenicCarbonateShareFraction),
        .evaporiteThicknessMeters = blend(first.evaporiteThicknessMeters, second.evaporiteThicknessMeters),
        .sedimentLithificationFraction =
            blend(first.sedimentLithificationFraction, second.sedimentLithificationFraction),
        .poreFluidMassPerSquareMeter = blend(first.poreFluidMassPerSquareMeter, second.poreFluidMassPerSquareMeter),
        .brittleDamage = blend(first.brittleDamage, second.brittleDamage),
        .glacialErosionDepthMeters = blend(first.glacialErosionDepthMeters, second.glacialErosionDepthMeters),
        .surfaceIceFraction = blend(first.surfaceIceFraction, second.surfaceIceFraction),
        .surfaceIceMassPerSquareMeter = blend(first.surfaceIceMassPerSquareMeter, second.surfaceIceMassPerSquareMeter),
        .soilThicknessMeters = blend(first.soilThicknessMeters, second.soilThicknessMeters),
        .vegetationCarbonKilogramsPerSquareMeter =
            blend(first.vegetationCarbonKilogramsPerSquareMeter, second.vegetationCarbonKilogramsPerSquareMeter),
        .maficVolcanicEdificeThicknessMeters =
            blend(first.maficVolcanicEdificeThicknessMeters, second.maficVolcanicEdificeThicknessMeters),
        .felsicVolcanicEdificeThicknessMeters =
            blend(first.felsicVolcanicEdificeThicknessMeters, second.felsicVolcanicEdificeThicknessMeters),
        .lithosphereFabric = blend(first.lithosphereFabric, second.lithosphereFabric),
        .strainRatePerSecond = blend(first.strainRatePerSecond, second.strainRatePerSecond),
        .plateVelocityEastMetersPerSecond =
            blend(first.plateVelocityEastMetersPerSecond, second.plateVelocityEastMetersPerSecond),
        .plateVelocityNorthMetersPerSecond =
            blend(first.plateVelocityNorthMetersPerSecond, second.plateVelocityNorthMetersPerSecond),
    };
}

SandboxColumnTemplate evaluateSandboxColumnTemplateAtDirection(const core::Vector3Double& unitDirection) noexcept {
    const auto geographic = simulation::sphere::computeGeographicCoordinatesDegrees(
        {unitDirection.coordinateX, unitDirection.coordinateY, unitDirection.coordinateZ});
    const double latitudeRadians = degreesToRadians(geographic.latitudeDegrees);
    const double longitudeRadians = degreesToRadians(geographic.longitudeDegrees);

    SandboxColumnTemplate result = neutralDeepOceanColumnTemplate;
    double highestShelfInfluence = 0.0;

    for (const SandboxIslandDescriptor& descriptor : sandboxIslandDescriptors) {
        const double deltaLatitudeRadians = latitudeRadians - descriptor.centerLatitudeRadians;
        const double deltaLongitudeRadians =
            wrapSignedAngleRadians(longitudeRadians - descriptor.centerLongitudeRadians);
        const double eastOffsetRadians =
            deltaLongitudeRadians * std::max(0.25, std::cos(descriptor.centerLatitudeRadians));

        const double signedDistanceRadians = evaluateRoundedRectangleSignedDistanceRadians(
            eastOffsetRadians, deltaLatitudeRadians, descriptor.halfWidthRadians, descriptor.halfHeightRadians,
            descriptor.cornerRoundingRadians);

        if (signedDistanceRadians < 0.0) {
            const double interiorDepthFraction =
                evaluateSmoothStep(0.0, std::max(descriptor.interiorRampWidthRadians, 1.0e-5), -signedDistanceRadians);
            if (descriptor.useTransitionStrip) {
                return evaluateTransitionStripTemplate(eastOffsetRadians, descriptor.halfWidthRadians,
                                                       interiorDepthFraction);
            }
            return interpolateSandboxColumnTemplate(descriptor.marginTemplate, descriptor.peakTemplate,
                                                    interiorDepthFraction);
        }

        if (descriptor.coastalShelfWidthRadians > 0.0 && signedDistanceRadians < descriptor.coastalShelfWidthRadians) {
            // Smooth concave continental-shelf drop-off from shallow turquoise coast to abyssal plain.
            const double rawProximity = 1.0 - (signedDistanceRadians / descriptor.coastalShelfWidthRadians);
            const double shelfWeight = evaluateSmoothStep(0.0, 1.0, rawProximity);
            const double shapedShelfWeight = shelfWeight * shelfWeight;
            if (shapedShelfWeight > highestShelfInfluence) {
                highestShelfInfluence = shapedShelfWeight;
                result = interpolateSandboxColumnTemplate(neutralDeepOceanColumnTemplate,
                                                          descriptor.coastalShelfTemplate, shapedShelfWeight);
            }
        }
    }

    // Preserve exact equipotential sea-level surface (elevation + waterDepth == 0) on every submerged column.
    if (result.waterDepthMeters > 0.0) {
        result.waterDepthMeters = std::max(0.0, -result.elevationMeters);
    }
    return result;
}

} // namespace derivean::engine::sandboxPlanet
