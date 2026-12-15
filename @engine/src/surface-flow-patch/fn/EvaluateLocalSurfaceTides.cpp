#include "surface-flow-patch/fn/EvaluateLocalSurfaceTides.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "radial-mechanics/constant/RadialMechanicsConstants.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] double computeInverseCubed(double distanceMeters) noexcept {
    if (!std::isfinite(distanceMeters) || !(distanceMeters > 0.0)) {
        return 0.0;
    }
    const double inverse = 1.0 / distanceMeters;
    return inverse * inverse * inverse;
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
    double weightedSolidus = 0.0;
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
        weightedSolidus += mass * simulation::thermodynamics::solidusTemperatureKelvin(*equation, 0.0);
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
        properties.solidusTemperatureKelvin = weightedSolidus / totalMass;
        properties.liquidusTemperatureKelvin = weightedLiquidus / totalMass;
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

    const double tidalDrive = std::clamp(equilibriumBulgeMeters / 180.0, 0.15, 1.0);
    const double meltDrive = std::clamp(patch.surfaceLiquidFractionAtCenter * 1.8, 0.25, 1.0);
    const double sunCosine = std::max(0.0, glm::dot(patch.centerDirectionUnit, sunUnit));
    const double distanceRatio = sky.planet.sunDistanceMeters > 0.0
                                     ? (simulation::astronomy::astronomicalUnitMeters / sky.planet.sunDistanceMeters)
                                     : 1.0;
    const double localSolarIrradiance =
        sky.planet.referenceSolarIrradianceWattsPerSquareMeter * (distanceRatio * distanceRatio) * sunCosine;

    return LocalAstronomicalTidalForcing{
        .equilibriumTidalBulgeMeters = equilibriumBulgeMeters,
        .swellAmplitudeMeters = 5.8 * tidalDrive * meltDrive,
        .lunarTidalPotentialScale = lunarPotentialAmplitude,
        .solarTidalPotentialScale = solarPotentialAmplitude,
        .moonDirectionUnit = moonUnit,
        .sunDirectionUnit = sunUnit,
        .solarIrradianceWattsPerSquareMeter = localSolarIrradiance,
    };
}

} // namespace derivean::engine::surfaceFlowPatch
