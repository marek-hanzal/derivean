#include "planet/atmosphere/fn/ComputeAtmosphereDynamicsWaveSpeedBound.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "planet/atmosphere/fn/AtmosphereDynamicsContract.hpp"
#include "planet/atmosphere/fn/ComputeAtmospherePressureContrastBound.hpp"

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

double resolveGeometricScaleTemperature(
    double minimumLayerTemperature,
    double maximumLayerTemperature,
    double fallbackTemperature,
    double minimumTemperature
) noexcept {
    if (maximumLayerTemperature <= 0.0 || minimumLayerTemperature >= std::numeric_limits<double>::max()) {
        return std::max(fallbackTemperature, minimumTemperature);
    }
    if (minimumLayerTemperature == maximumLayerTemperature) {
        return std::max(minimumLayerTemperature, minimumTemperature);
    }
    return std::max(std::sqrt(minimumLayerTemperature * maximumLayerTemperature), minimumTemperature);
}

} // namespace

AtmosphereDynamicsWaveSpeedBound computeAtmosphereDynamicsWaveSpeedBound(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state,
    const PlanetDiagnostics& diagnostics,
    double observedGpuPeakWaveSpeedMetersPerSecond
) noexcept {
    AtmosphereDynamicsWaveSpeedBound bound{};
    const auto& atmosphereConfiguration = configuration.atmosphereConfiguration;
    const double minimumTemperature = std::max(atmosphereConfiguration.minimumAtmosphereTemperatureKelvin, 1.0);
    const double maximumTemperature =
        std::max(atmosphereConfiguration.maximumAtmosphereTemperatureKelvin, minimumTemperature);
    const double specificHeatCapacity =
        std::max(atmosphereConfiguration.specificHeatCapacityJoulesPerKilogramKelvin, 0.0);
    const double gamma = computeAtmosphereAdiabaticIndexGamma(atmosphereConfiguration);
    const double minimumMassDivisor =
        std::max(atmosphereConfiguration.minimumRegularizationColumnMassKilogramsPerSquareMeter, 1.0e-6);
    const double configuredAllowance =
        std::max(atmosphereConfiguration.referenceDynamicsWindSpeedAllowanceMetersPerSecond, 0.0);
    const bool surfaceThermallyCoupled =
        atmosphereConfiguration.sensibleHeatTransferCoefficient > 0.0 ||
        configuration.enableRadiativeCoolingToSpace ||
        configuration.astronomyConfiguration.enableSolarInsolation;

    double peakTemperatureKelvin = std::max({
        atmosphereConfiguration.initialLowerLayerTemperatureKelvin,
        atmosphereConfiguration.initialUpperLayerTemperatureKelvin,
        diagnostics.meanLowerAtmosphereTemperatureKelvin,
        diagnostics.meanUpperAtmosphereTemperatureKelvin,
        minimumTemperature,
    });
    if (surfaceThermallyCoupled) {
        peakTemperatureKelvin = std::max({
            peakTemperatureKelvin, configuration.initialMeanTemperatureKelvin, diagnostics.maximumTemperatureKelvin,
        });
    }
    double subsolarBlackbodyTemperature = 0.0;
    if (configuration.astronomyConfiguration.enableSolarInsolation) {
        const double solarConstant = std::max(
            diagnostics.solarConstantWattsPerSquareMeter,
            configuration.astronomyConfiguration.presentSolarConstantWattsPerSquareMeter
        );
        if (solarConstant > 0.0 && material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth > 0.0) {
            subsolarBlackbodyTemperature = std::pow(
                solarConstant / material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth, 0.25
            );
            peakTemperatureKelvin = std::max(peakTemperatureKelvin, subsolarBlackbodyTemperature);
        }
    }

    double observedMaximumWindSpeed = std::max({
        diagnostics.maximumLowerAtmosphereWindSpeedMetersPerSecond,
        diagnostics.maximumUpperAtmosphereWindSpeedMetersPerSecond,
        0.0,
    });
    double minimumLowerTemperature = std::numeric_limits<double>::max();
    double maximumLowerTemperature = 0.0;
    double minimumUpperTemperature = std::numeric_limits<double>::max();
    double maximumUpperTemperature = 0.0;
    double minimumCoupledTemperature = std::numeric_limits<double>::max();
    double maximumCoupledTemperature = subsolarBlackbodyTemperature;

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
        if (postLowerMass > 0.0) {
            const double postLowerTemperature = std::clamp(
                (lowerMass * lowerTemperature + pendingMass * outgassingTemperature) / postLowerMass,
                minimumTemperature,
                maximumTemperature
            );
            minimumLowerTemperature = std::min(minimumLowerTemperature, postLowerTemperature);
            maximumLowerTemperature = std::max(maximumLowerTemperature, postLowerTemperature);
            minimumCoupledTemperature = std::min(minimumCoupledTemperature, postLowerTemperature);
            maximumCoupledTemperature = std::max(maximumCoupledTemperature, postLowerTemperature);
            peakTemperatureKelvin = std::max(peakTemperatureKelvin, postLowerTemperature);
        }
        if (upperMass > 0.0) {
            const double clampedUpper = std::clamp(upperTemperature, minimumTemperature, maximumTemperature);
            minimumUpperTemperature = std::min(minimumUpperTemperature, clampedUpper);
            maximumUpperTemperature = std::max(maximumUpperTemperature, clampedUpper);
            minimumCoupledTemperature = std::min(minimumCoupledTemperature, clampedUpper);
            maximumCoupledTemperature = std::max(maximumCoupledTemperature, clampedUpper);
            peakTemperatureKelvin = std::max(peakTemperatureKelvin, clampedUpper);
        }
        if (surfaceThermallyCoupled) {
            const double surfaceTemperature = readNonNegativeScalar(state.temperatureKelvin, cellIndex);
            if (surfaceTemperature > 0.0) {
                peakTemperatureKelvin = std::max(peakTemperatureKelvin, surfaceTemperature);
                minimumCoupledTemperature = std::min(minimumCoupledTemperature, surfaceTemperature);
                maximumCoupledTemperature = std::max(maximumCoupledTemperature, surfaceTemperature);
            }
        }
        if (lowerMass > 0.0 && cellIndex < state.atmosphereLowerLayerMomentumComponentZ.size()) {
            const double lowerSpeed = std::hypot(
                state.atmosphereLowerLayerMomentumComponentX[cellIndex],
                state.atmosphereLowerLayerMomentumComponentY[cellIndex],
                state.atmosphereLowerLayerMomentumComponentZ[cellIndex]
            ) / std::max(lowerMass, minimumMassDivisor);
            observedMaximumWindSpeed = std::max(observedMaximumWindSpeed, lowerSpeed);
        }
        if (upperMass > 0.0 && cellIndex < state.atmosphereUpperLayerMomentumComponentZ.size()) {
            const double upperSpeed = std::hypot(
                state.atmosphereUpperLayerMomentumComponentX[cellIndex],
                state.atmosphereUpperLayerMomentumComponentY[cellIndex],
                state.atmosphereUpperLayerMomentumComponentZ[cellIndex]
            ) / std::max(upperMass, minimumMassDivisor);
            observedMaximumWindSpeed = std::max(observedMaximumWindSpeed, upperSpeed);
        }
    }

    const double clampedReferenceTemperature = std::clamp(peakTemperatureKelvin, minimumTemperature, maximumTemperature);
    const double lowerScaleTemperature = resolveGeometricScaleTemperature(
        minimumLowerTemperature, maximumLowerTemperature, clampedReferenceTemperature, minimumTemperature
    );
    const double upperScaleTemperature = resolveGeometricScaleTemperature(
        minimumUpperTemperature, maximumUpperTemperature, lowerScaleTemperature, minimumTemperature
    );
    const double referenceAcousticSpeed =
        computeAtmosphereAcousticWaveSpeedMetersPerSecond(atmosphereConfiguration, clampedReferenceTemperature);
    const double lowerPeakAcousticSpeed = computeAtmosphereAcousticWaveSpeedMetersPerSecond(
        atmosphereConfiguration, std::max(maximumLowerTemperature, minimumTemperature)
    );
    const double upperPeakAcousticSpeed = computeAtmosphereAcousticWaveSpeedMetersPerSecond(
        atmosphereConfiguration, std::max(maximumUpperTemperature, minimumTemperature)
    );

    bool hasAnyAtmosphericMass = false;
    const double perLayerRiemannBound = computeAtmospherePerLayerRiemannExpansionBound(
        grid, configuration, state, lowerScaleTemperature, upperScaleTemperature,
        referenceAcousticSpeed, lowerPeakAcousticSpeed, upperPeakAcousticSpeed, hasAnyAtmosphericMass
    );
    const double thermalForcingRiemannBound =
        (hasAnyAtmosphericMass && maximumCoupledTemperature > minimumCoupledTemperature)
            ? computeAtmosphereRiemannRarefactionVelocityBound(
                  minimumCoupledTemperature, maximumCoupledTemperature, referenceAcousticSpeed, gamma
              )
            : 0.0;
    const double riemannExpansionWindBound = std::max(perLayerRiemannBound, thermalForcingRiemannBound);

    // Exact Crocco/Bernoulli adiabatic stagnation sound-speed headroom (Toro 2009 §1.1; Cantwell 2022 Ch. 6).
    const double combinedCharacteristicWind = observedMaximumWindSpeed + riemannExpansionWindBound;
    const double stagnationAcousticSpeedRise = (combinedCharacteristicWind > 0.0 && gamma > 1.001)
        ? std::max(
              0.0,
              std::sqrt(
                  referenceAcousticSpeed * referenceAcousticSpeed +
                  0.5 * (gamma - 1.0) * combinedCharacteristicWind * combinedCharacteristicWind
              ) - referenceAcousticSpeed
          )
        : 0.0;
    const double observedWindWithHeadroom =
        (observedMaximumWindSpeed > 0.0) ? (1.25 * observedMaximumWindSpeed + configuredAllowance) : configuredAllowance;
    const double externalWindEstimate = std::max(0.0, observedGpuPeakWaveSpeedMetersPerSecond - referenceAcousticSpeed);
    const double externalWindWithHeadroom =
        (externalWindEstimate > 0.0) ? (1.25 * externalWindEstimate + 0.5 * configuredAllowance) : 0.0;

    bound.referenceTemperatureKelvin = clampedReferenceTemperature;
    bound.observedMaximumWindSpeedMetersPerSecond = observedMaximumWindSpeed;
    bound.riemannExpansionWindBoundMetersPerSecond = riemannExpansionWindBound;
    bound.thermalContrastWindBoundMetersPerSecond = std::max(thermalForcingRiemannBound, stagnationAcousticSpeedRise);
    bound.requiredWindSpeedAllowanceMetersPerSecond = std::max({
        configuredAllowance,
        observedWindWithHeadroom,
        externalWindWithHeadroom,
        combinedCharacteristicWind + stagnationAcousticSpeedRise,
    });
    return bound;
}

} // namespace derivean::simulation::planet
