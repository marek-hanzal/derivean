#include "surface-flow-patch/fn/EvaluateLocalSurfaceTides.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "radial-mechanics/constant/RadialMechanicsConstants.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>
#include <limits>
#include <numbers>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] double computeInverseCubed(double distanceMeters) noexcept {
    if (!std::isfinite(distanceMeters) || !(distanceMeters > 0.0)) {
        return 0.0;
    }
    const double inverse = 1.0 / distanceMeters;
    return inverse * inverse * inverse;
}

[[nodiscard]] std::array<glm::dvec3, 3> makePlanetWaveAxes() noexcept {
    const glm::dvec3 primary = glm::normalize(glm::dvec3{0.58, 0.47, 0.665});
    const glm::dvec3 secondary = glm::normalize(glm::cross(glm::dvec3{0.25, -0.92, 0.30}, primary));
    const glm::dvec3 tertiary = glm::normalize(glm::cross(primary, secondary));
    return {primary, secondary, tertiary};
}

} // namespace

SurfaceMixtureProperties evaluateSurfaceMixtureAtZeroPressure(
    const simulation::thermodynamics::ThermodynamicState& state) noexcept {
    const auto laws = simulation::thermodynamics::defaultComponentLaws();
    double totalMass = 0.0;
    double totalVolume = 0.0;
    double weightedDensity = 0.0;
    double weightedHeatCapacity = 0.0;
    double weightedLatentHeat = 0.0;
    double minimumSolidus = std::numeric_limits<double>::max();
    double weightedLiquidus = 0.0;
    double weightedConductivity = 0.0;
    double weightedEmissivity = 0.0;
    double weightedAlbedo = 0.0;
    double viscosityVolume = 0.0;
    double weightedLogLiquidViscosity = 0.0;
    double weightedLogSolidViscosity = 0.0;
    double weightedPercolation = 0.0;

    for (const auto& phase : state.components) {
        const auto* equation = simulation::thermodynamics::findMaterialEquationOfState(laws, phase.component);
        if (equation == nullptr) {
            continue;
        }
        const double mass = phase.solidMassKilograms + phase.liquidMassKilograms;
        const double volume = phase.solidVolumeCubicMeters + phase.liquidVolumeCubicMeters;
        totalMass += mass;
        totalVolume += volume;
        weightedDensity += volume * equation->referenceDensityKilogramsPerCubicMeter;
        weightedHeatCapacity += mass * equation->specificHeatCapacityJoulesPerKilogramKelvin;
        weightedLatentHeat += mass * equation->latentHeatOfFusionJoulesPerKilogram;
        if (mass > 0.0) {
            // First-melt onset solidus of a multi-component mechanical mixture is the lowest-melting phase solidus.
            minimumSolidus =
                std::min(minimumSolidus, simulation::thermodynamics::solidusTemperatureKelvin(*equation, 0.0));
        }
        weightedLiquidus += mass * simulation::thermodynamics::liquidusTemperatureKelvin(*equation, 0.0);
        weightedConductivity += volume * equation->thermalConductivityWattsPerMeterKelvin;
        weightedEmissivity += volume * equation->surfaceThermalEmissivity;
        weightedAlbedo += volume * equation->surfaceBondAlbedo;
        if (equation->liquidViscosityPascalSeconds > 0.0 && equation->solidReferenceViscosityPascalSeconds > 0.0 &&
            volume > 0.0) {
            viscosityVolume += volume;
            weightedLogLiquidViscosity += volume * std::log(equation->liquidViscosityPascalSeconds);
            weightedLogSolidViscosity += volume * std::log(equation->solidReferenceViscosityPascalSeconds);
            weightedPercolation += volume * equation->meltPercolationThreshold;
        }
    }

    SurfaceMixtureProperties properties{};
    if (totalMass > 0.0) {
        properties.specificHeatCapacityJoulesPerKilogramKelvin = weightedHeatCapacity / totalMass;
        properties.latentHeatOfFusionJoulesPerKilogram = weightedLatentHeat / totalMass;
        properties.solidusTemperatureKelvin =
            minimumSolidus < std::numeric_limits<double>::max() ? minimumSolidus : 1400.0;
        properties.liquidusTemperatureKelvin =
            std::max(weightedLiquidus / totalMass, properties.solidusTemperatureKelvin + 50.0);
    }
    if (totalVolume > 0.0) {
        properties.densityKilogramsPerCubicMeter = weightedDensity / totalVolume;
        properties.thermalConductivityWattsPerMeterKelvin = weightedConductivity / totalVolume;
        properties.surfaceEmissivity = weightedEmissivity / totalVolume;
        properties.surfaceAlbedo = weightedAlbedo / totalVolume;
    }
    if (viscosityVolume > 0.0) {
        properties.liquidViscosityPascalSeconds = std::exp(weightedLogLiquidViscosity / viscosityVolume);
        properties.solidReferenceViscosityPascalSeconds = std::exp(weightedLogSolidViscosity / viscosityVolume);
        properties.meltPercolationThreshold = weightedPercolation / viscosityVolume;
    }
    return properties;
}

LocalAstronomicalTidalForcing evaluateLocalAstronomicalTidalForcing(
    const LocalSurfaceFlowPatch& patch, const simulation::time::SimulationClock& liveClock) noexcept {
    static const auto orbitConfiguration = simulation::astronomy::makeInitialOrbitConfiguration();
    const auto sky = simulation::astronomy::evaluatePlanetSkyAstronomy(orbitConfiguration, liveClock);

    const auto& moonPosition = sky.moon.earthCenteredPositionMeters;
    const double moonDistance = std::sqrt(moonPosition.coordinateX * moonPosition.coordinateX +
                                          moonPosition.coordinateY * moonPosition.coordinateY +
                                          moonPosition.coordinateZ * moonPosition.coordinateZ);
    const glm::dvec3 moonUnit = moonDistance > 0.0 ? glm::dvec3{moonPosition.coordinateX / moonDistance,
                                                                moonPosition.coordinateY / moonDistance,
                                                                moonPosition.coordinateZ / moonDistance}
                                                   : glm::dvec3{1.0, 0.0, 0.0};
    const glm::dvec3 sunUnit{sky.planet.sunDirectionUnit.coordinateX, sky.planet.sunDirectionUnit.coordinateY,
                             sky.planet.sunDirectionUnit.coordinateZ};

    const double gravitationalConstant =
        simulation::gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    const double lunarParameter = gravitationalConstant * std::max(0.0, orbitConfiguration.moonMassKilograms);
    const double solarParameter = simulation::radialMechanics::solarGravitationalParameterCubicMetersPerSecondSquared;
    const double radiusSquared = patch.planetRadiusMeters * patch.planetRadiusMeters;

    const double lunarPotentialAmplitude = lunarParameter * radiusSquared * computeInverseCubed(moonDistance);
    const double solarPotentialAmplitude =
        solarParameter * radiusSquared * computeInverseCubed(sky.planet.sunDistanceMeters);
    const double safeGravity = std::max(patch.surfaceGravityMetersPerSecondSquared, 1.0);
    const double equilibriumBulgeMeters = (lunarPotentialAmplitude + solarPotentialAmplitude) / safeGravity;

    const double tidalDrive = std::clamp(equilibriumBulgeMeters / 180.0, 0.25, 1.0);
    const double meltDrive = std::clamp(patch.maximumLiquidFractionInPatch * 2.6, 0.35, 1.0);
    const double sunCosine = std::max(0.0, glm::dot(patch.centerDirectionUnit, sunUnit));
    const double distanceRatio = sky.planet.sunDistanceMeters > 0.0
                                     ? (simulation::astronomy::astronomicalUnitMeters / sky.planet.sunDistanceMeters)
                                     : 1.0;
    const double localSolarIrradiance =
        sky.planet.referenceSolarIrradianceWattsPerSquareMeter * (distanceRatio * distanceRatio) * sunCosine;

    return LocalAstronomicalTidalForcing{
        .equilibriumTidalBulgeMeters = equilibriumBulgeMeters,
        .swellAmplitudeMeters = 3.2 * tidalDrive * meltDrive,
        .lunarTidalPotentialScale = lunarPotentialAmplitude,
        .solarTidalPotentialScale = solarPotentialAmplitude,
        .moonDirectionUnit = moonUnit,
        .sunDirectionUnit = sunUnit,
        .solarIrradianceWattsPerSquareMeter = localSolarIrradiance,
    };
}

WorldSpaceSwellSample evaluateWorldSpaceSwellWave(glm::dvec3 unitDirection, double planetRadiusMeters,
                                                  double gravityMetersPerSecondSquared, double equilibriumDepthMeters,
                                                  double swellAmplitudeMeters, double elapsedClockSeconds) noexcept {
    if (!(equilibriumDepthMeters > 0.0) || !(swellAmplitudeMeters > 0.0) || !(planetRadiusMeters > 0.0)) {
        return {};
    }
    static const std::array<glm::dvec3, 3> waveAxes = makePlanetWaveAxes();
    constexpr std::array<double, 3> waveLengthsMeters{68.0, 46.0, 33.0};
    constexpr std::array<double, 3> baseWeights{0.50, 0.32, 0.18};
    constexpr std::array<double, 3> phaseOffsetsRadians{0.0, 1.7, 3.9};

    const double safeGravity = std::max(gravityMetersPerSecondSquared, 1.0);
    const double safeDepth = std::max(equilibriumDepthMeters, 0.5);
    const double depthScale = std::clamp(equilibriumDepthMeters / 10.0, 0.0, 1.0);
    // Depth-limited breaking bound (<= 0.22 * H) keeps rolling crests dramatic while never draining troughs dry.
    const double boundedAmplitude = std::min(swellAmplitudeMeters * depthScale, 0.22 * equilibriumDepthMeters);

    std::array<glm::dvec3, 3> tangents{};
    std::array<double, 3> weights{};
    double weightSum = 0.0;
    for (std::size_t index = 0U; index < 3U; ++index) {
        const double projection = glm::dot(unitDirection, waveAxes[index]);
        tangents[index] = waveAxes[index] - projection * unitDirection;
        const double tangentLengthSquared = std::max(0.0, 1.0 - projection * projection);
        weights[index] = baseWeights[index] * tangentLengthSquared;
        weightSum += weights[index];
    }
    if (!(weightSum > 1.0e-12)) {
        return {};
    }

    double elevationSum = 0.0;
    glm::dvec3 dischargeSum{0.0, 0.0, 0.0};
    for (std::size_t index = 0U; index < 3U; ++index) {
        const double waveNumber = (2.0 * std::numbers::pi) / waveLengthsMeters[index];
        const double angularFrequency = std::sqrt(safeGravity * waveNumber * std::tanh(waveNumber * safeDepth));
        const double phaseSpeed = angularFrequency / waveNumber;
        const double worldCoordinateMeters = planetRadiusMeters * glm::dot(unitDirection, waveAxes[index]);
        const double phase =
            waveNumber * worldCoordinateMeters - angularFrequency * elapsedClockSeconds + phaseOffsetsRadians[index];
        const double componentElevation = 0.88 * boundedAmplitude * (weights[index] / weightSum) * std::sin(phase);
        elevationSum += componentElevation;
        const double tangentLength = glm::length(tangents[index]);
        if (tangentLength > 1.0e-6) {
            dischargeSum += (phaseSpeed * componentElevation) * (tangents[index] / tangentLength);
        }
    }
    const double boreCoordinate = planetRadiusMeters * glm::dot(unitDirection, waveAxes[0]);
    const double tidalBoreMeters =
        0.12 * boundedAmplitude * std::sin(0.015 * boreCoordinate - 0.22 * elapsedClockSeconds);
    return WorldSpaceSwellSample{
        .elevationMeters = elevationSum + tidalBoreMeters,
        .dischargeVectorSquareMetersPerSecond = dischargeSum,
    };
}

} // namespace derivean::engine::surfaceFlowPatch
