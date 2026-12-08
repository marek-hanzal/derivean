#include "planet/atmosphere/fn/ComputeAtmospherePressureContrastBound.hpp"

#include "planet/atmosphere/fn/AtmosphereDynamicsContract.hpp"
#include "planet/atmosphere/fn/AtmosphereThermodynamics.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace derivean::simulation::planet {

namespace {

double readNonNegativeScalar(const std::vector<double>& values, std::size_t cellIndex) noexcept {
    return (cellIndex < values.size()) ? std::max(values[cellIndex], 0.0) : 0.0;
}

} // namespace

double computeAtmosphereRiemannRarefactionVelocityBound(
    double minimumReferencedPressure,
    double maximumReferencedPressure,
    double acousticSpeedMetersPerSecond,
    double adiabaticIndexGamma
) noexcept {
    if (maximumReferencedPressure <= 0.0 || acousticSpeedMetersPerSecond <= 0.0 || adiabaticIndexGamma <= 1.001) {
        return 0.0;
    }
    const double pressureRatio = std::clamp(minimumReferencedPressure / maximumReferencedPressure, 0.0, 1.0);
    const double rarefactionExponent = (adiabaticIndexGamma - 1.0) / (2.0 * adiabaticIndexGamma);
    const double pressureContrastFactor = std::max(0.0, 1.0 - std::pow(pressureRatio, rarefactionExponent));
    return (2.0 / (adiabaticIndexGamma - 1.0)) * acousticSpeedMetersPerSecond * pressureContrastFactor;
}

double computeAtmospherePerLayerRiemannExpansionBound(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state,
    double lowerScaleTemperatureKelvin,
    double upperScaleTemperatureKelvin,
    double referenceAcousticSpeedMetersPerSecond,
    double lowerPeakAcousticSpeedMetersPerSecond,
    double upperPeakAcousticSpeedMetersPerSecond,
    bool& hasAnyAtmosphericMassOut
) noexcept {
    const auto& atmosphereConfiguration = configuration.atmosphereConfiguration;
    const double minimumTemperature = std::max(atmosphereConfiguration.minimumAtmosphereTemperatureKelvin, 1.0);
    const double maximumTemperature =
        std::max(atmosphereConfiguration.maximumAtmosphereTemperatureKelvin, minimumTemperature);
    const double specificHeatCapacity =
        std::max(atmosphereConfiguration.specificHeatCapacityJoulesPerKilogramKelvin, 0.0);
    const double specificGasConstant =
        computeAtmosphereSpecificGasConstantJoulesPerKilogramKelvin(atmosphereConfiguration);
    const double gamma = computeAtmosphereAdiabaticIndexGamma(atmosphereConfiguration);
    const double gpuGravity =
        static_cast<double>(static_cast<float>(std::max(configuration.surfaceGravityMetersPerSecondSquared, 0.0)));
    const double gpuSpecificGasConstant = static_cast<double>(static_cast<float>(specificGasConstant));
    const double referenceDatumMeters = configuration.referenceFluidDepthMeters;

    double minimumTotalReferencedPressure = std::numeric_limits<double>::max();
    double maximumTotalReferencedPressure = 0.0;
    double minimumLowerReferencedPressure = std::numeric_limits<double>::max();
    double maximumLowerReferencedPressure = 0.0;
    double minimumUpperReferencedPressure = std::numeric_limits<double>::max();
    double maximumUpperReferencedPressure = 0.0;

    const std::size_t cellCount = grid.totalCellCount;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double lowerMass = readNonNegativeScalar(state.atmosphereLowerLayerMassKilogramsPerSquareMeter, cellIndex);
        const double upperMass = readNonNegativeScalar(state.atmosphereUpperLayerMassKilogramsPerSquareMeter, cellIndex);
        const double pendingMass =
            readNonNegativeScalar(state.atmospherePendingOutgassingMassKilogramsPerSquareMeter, cellIndex);
        const double pendingEnthalpy =
            readNonNegativeScalar(state.atmospherePendingOutgassingEnthalpyJoulesPerSquareMeter, cellIndex);
        const double lowerTemperature = readNonNegativeScalar(state.atmosphereLowerLayerTemperatureKelvin, cellIndex);
        const double upperTemperature = readNonNegativeScalar(state.atmosphereUpperLayerTemperatureKelvin, cellIndex);
        const double outgassingTemperature = (pendingMass > 0.0 && specificHeatCapacity > 0.0)
            ? std::clamp(pendingEnthalpy / (pendingMass * specificHeatCapacity), minimumTemperature, maximumTemperature)
            : 0.0;
        const double postLowerMass = lowerMass + pendingMass;
        const double postTotalMass = postLowerMass + upperMass;
        const double postLowerTemperature = (postLowerMass > 0.0)
            ? std::clamp(
                  (lowerMass * lowerTemperature + pendingMass * outgassingTemperature) / postLowerMass,
                  minimumTemperature,
                  maximumTemperature
              )
            : 0.0;
        const double clampedUpperTemperature =
            (upperMass > 0.0) ? std::clamp(upperTemperature, minimumTemperature, maximumTemperature) : 0.0;
        const double bedrockMeters = (cellIndex < state.bedrockElevationMeters.size())
            ? static_cast<double>(static_cast<float>(state.bedrockElevationMeters[cellIndex])) : 0.0;
        const double fluidDepthMeters = (cellIndex < state.fluidDepthMeters.size())
            ? std::max(static_cast<double>(static_cast<float>(state.fluidDepthMeters[cellIndex])), 0.0) : 0.0;
        const double surfaceGeopotentialOffset =
            gpuGravity * ((bedrockMeters + fluidDepthMeters) - referenceDatumMeters);

        double totalReferencedPressure = 0.0;
        double lowerReferencedPressure = 0.0;
        double upperReferencedPressure = 0.0;
        if (postTotalMass > 0.0 && gpuSpecificGasConstant > 0.0) {
            const double columnTemperature =
                (postLowerMass * postLowerTemperature + upperMass * clampedUpperTemperature) / postTotalMass;
            const double columnScaleTemperature =
                (postLowerMass > 0.0) ? lowerScaleTemperatureKelvin : upperScaleTemperatureKelvin;
            const double totalFactor = std::exp(std::clamp(
                surfaceGeopotentialOffset / (gpuSpecificGasConstant * columnScaleTemperature), -60.0, 60.0
            ));
            totalReferencedPressure = postTotalMass * gpuSpecificGasConstant * columnTemperature * totalFactor;
        }
        if (postLowerMass > 0.0 && gpuSpecificGasConstant > 0.0) {
            const double lowerFactor = std::exp(std::clamp(
                surfaceGeopotentialOffset / (gpuSpecificGasConstant * lowerScaleTemperatureKelvin), -60.0, 60.0
            ));
            lowerReferencedPressure = postTotalMass * gpuSpecificGasConstant * postLowerTemperature * lowerFactor;
        }
        if (upperMass > 0.0 && gpuSpecificGasConstant > 0.0) {
            const double interfaceGeopotentialOffset = surfaceGeopotentialOffset +
                ((postLowerMass > 0.0)
                     ? (gpuSpecificGasConstant * postLowerTemperature * std::log(1.0 + postLowerMass / upperMass))
                     : 0.0);
            const double upperFactor = std::exp(std::clamp(
                interfaceGeopotentialOffset / (gpuSpecificGasConstant * upperScaleTemperatureKelvin), -60.0, 60.0
            ));
            upperReferencedPressure =
                upperMass * gpuSpecificGasConstant * clampedUpperTemperature * upperFactor;
        }
        minimumTotalReferencedPressure = std::min(minimumTotalReferencedPressure, totalReferencedPressure);
        maximumTotalReferencedPressure = std::max(maximumTotalReferencedPressure, totalReferencedPressure);
        minimumLowerReferencedPressure = std::min(minimumLowerReferencedPressure, lowerReferencedPressure);
        maximumLowerReferencedPressure = std::max(maximumLowerReferencedPressure, lowerReferencedPressure);
        minimumUpperReferencedPressure = std::min(minimumUpperReferencedPressure, upperReferencedPressure);
        maximumUpperReferencedPressure = std::max(maximumUpperReferencedPressure, upperReferencedPressure);
    }

    hasAnyAtmosphericMassOut = (maximumTotalReferencedPressure > 0.0);
    return std::max({
        computeAtmosphereRiemannRarefactionVelocityBound(
            minimumTotalReferencedPressure,
            maximumTotalReferencedPressure,
            referenceAcousticSpeedMetersPerSecond,
            gamma
        ),
        computeAtmosphereRiemannRarefactionVelocityBound(
            minimumLowerReferencedPressure,
            maximumLowerReferencedPressure,
            lowerPeakAcousticSpeedMetersPerSecond,
            gamma
        ),
        computeAtmosphereRiemannRarefactionVelocityBound(
            minimumUpperReferencedPressure,
            maximumUpperReferencedPressure,
            upperPeakAcousticSpeedMetersPerSecond,
            gamma
        ),
    });
}

} // namespace derivean::simulation::planet
