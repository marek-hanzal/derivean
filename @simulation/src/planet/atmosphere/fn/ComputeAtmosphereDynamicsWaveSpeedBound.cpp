#include "planet/atmosphere/fn/ComputeAtmosphereDynamicsWaveSpeedBound.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "planet/atmosphere/fn/AtmosphereDynamicsContract.hpp"
#include "planet/atmosphere/fn/AtmosphereThermodynamics.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

namespace derivean::simulation::planet {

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
    const double specificGasConstant =
        computeAtmosphereSpecificGasConstantJoulesPerKilogramKelvin(atmosphereConfiguration);
    const double gamma = computeAtmosphereAdiabaticIndexGamma(atmosphereConfiguration);
    const double gravity = std::max(configuration.surfaceGravityMetersPerSecondSquared, 0.0);
    const double referenceDatumMeters = configuration.referenceFluidDepthMeters;
    const double minimumMassDivisor = std::max(
        atmosphereConfiguration.minimumRegularizationColumnMassKilogramsPerSquareMeter,
        1.0e-6
    );
    const double configuredAllowance =
        std::max(atmosphereConfiguration.referenceDynamicsWindSpeedAllowanceMetersPerSecond, 0.0);

    double peakTemperatureKelvin = std::max({
        configuration.initialMeanTemperatureKelvin,
        atmosphereConfiguration.initialLowerLayerTemperatureKelvin,
        atmosphereConfiguration.initialUpperLayerTemperatureKelvin,
        diagnostics.meanLowerAtmosphereTemperatureKelvin,
        diagnostics.meanUpperAtmosphereTemperatureKelvin,
        diagnostics.maximumTemperatureKelvin,
        minimumTemperature,
    });
    if (configuration.astronomyConfiguration.enableSolarInsolation) {
        const double solarConstant = std::max(
            diagnostics.solarConstantWattsPerSquareMeter,
            configuration.astronomyConfiguration.presentSolarConstantWattsPerSquareMeter
        );
        if (solarConstant > 0.0 && material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth > 0.0) {
            const double subsolarBlackbodyTemperature = std::pow(
                solarConstant / material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth,
                0.25
            );
            peakTemperatureKelvin = std::max(peakTemperatureKelvin, subsolarBlackbodyTemperature);
        }
    }

    double observedMaximumWindSpeed = std::max({
        diagnostics.maximumLowerAtmosphereWindSpeedMetersPerSecond,
        diagnostics.maximumUpperAtmosphereWindSpeedMetersPerSecond,
        0.0,
    });
    double minimumThermalTemperature = std::numeric_limits<double>::max();
    double maximumThermalTemperature = 0.0;
    double minimumEquivalentColumnMass = std::numeric_limits<double>::max();
    double maximumEquivalentColumnMass = 0.0;

    const std::size_t cellCount = grid.totalCellCount;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double lowerMass = (cellIndex < state.atmosphereLowerLayerMassKilogramsPerSquareMeter.size())
            ? std::max(state.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex], 0.0)
            : 0.0;
        const double upperMass = (cellIndex < state.atmosphereUpperLayerMassKilogramsPerSquareMeter.size())
            ? std::max(state.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex], 0.0)
            : 0.0;
        const double pendingOutgassingMass =
            (cellIndex < state.atmospherePendingOutgassingMassKilogramsPerSquareMeter.size())
                ? std::max(state.atmospherePendingOutgassingMassKilogramsPerSquareMeter[cellIndex], 0.0)
                : 0.0;
        const double pendingOutgassingEnthalpy =
            (cellIndex < state.atmospherePendingOutgassingEnthalpyJoulesPerSquareMeter.size())
                ? std::max(state.atmospherePendingOutgassingEnthalpyJoulesPerSquareMeter[cellIndex], 0.0)
                : 0.0;
        const double surfaceTemperature = (cellIndex < state.temperatureKelvin.size())
            ? std::max(state.temperatureKelvin[cellIndex], 0.0)
            : 0.0;
        const double lowerTemperature = (cellIndex < state.atmosphereLowerLayerTemperatureKelvin.size())
            ? std::max(state.atmosphereLowerLayerTemperatureKelvin[cellIndex], 0.0)
            : 0.0;
        const double upperTemperature = (cellIndex < state.atmosphereUpperLayerTemperatureKelvin.size())
            ? std::max(state.atmosphereUpperLayerTemperatureKelvin[cellIndex], 0.0)
            : 0.0;

        double outgassingTemperature = 0.0;
        if (pendingOutgassingMass > 0.0 && specificHeatCapacity > 0.0) {
            outgassingTemperature = std::clamp(
                pendingOutgassingEnthalpy / (pendingOutgassingMass * specificHeatCapacity),
                minimumTemperature,
                maximumTemperature
            );
        }

        const double cellMaximumTemperature = std::max({
            surfaceTemperature,
            lowerTemperature,
            upperTemperature,
            outgassingTemperature,
        });
        peakTemperatureKelvin = std::max(peakTemperatureKelvin, cellMaximumTemperature);
        if (cellMaximumTemperature > 0.0) {
            minimumThermalTemperature = std::min(minimumThermalTemperature, cellMaximumTemperature);
            maximumThermalTemperature = std::max(maximumThermalTemperature, cellMaximumTemperature);
        }

        if (lowerMass > 0.0 && cellIndex < state.atmosphereLowerLayerMomentumComponentX.size() &&
            cellIndex < state.atmosphereLowerLayerMomentumComponentY.size() &&
            cellIndex < state.atmosphereLowerLayerMomentumComponentZ.size()) {
            const double lowerSpeed = std::hypot(
                state.atmosphereLowerLayerMomentumComponentX[cellIndex],
                state.atmosphereLowerLayerMomentumComponentY[cellIndex],
                state.atmosphereLowerLayerMomentumComponentZ[cellIndex]
            ) / std::max(lowerMass, minimumMassDivisor);
            observedMaximumWindSpeed = std::max(observedMaximumWindSpeed, lowerSpeed);
        }
        if (upperMass > 0.0 && cellIndex < state.atmosphereUpperLayerMomentumComponentX.size() &&
            cellIndex < state.atmosphereUpperLayerMomentumComponentY.size() &&
            cellIndex < state.atmosphereUpperLayerMomentumComponentZ.size()) {
            const double upperSpeed = std::hypot(
                state.atmosphereUpperLayerMomentumComponentX[cellIndex],
                state.atmosphereUpperLayerMomentumComponentY[cellIndex],
                state.atmosphereUpperLayerMomentumComponentZ[cellIndex]
            ) / std::max(upperMass, minimumMassDivisor);
            observedMaximumWindSpeed = std::max(observedMaximumWindSpeed, upperSpeed);
        }

        const double postOutgassingMass = lowerMass + upperMass + pendingOutgassingMass;
        double equivalentColumnMass = postOutgassingMass;
        if (postOutgassingMass > 0.0 && gravity > 0.0 && specificGasConstant > 0.0) {
            const double gpuGravity = static_cast<double>(static_cast<float>(gravity));
            const double gpuSpecificGasConstant = static_cast<double>(static_cast<float>(specificGasConstant));
            const double bedrockMeters = (cellIndex < state.bedrockElevationMeters.size())
                ? static_cast<double>(static_cast<float>(state.bedrockElevationMeters[cellIndex]))
                : 0.0;
            const double fluidDepthMeters = (cellIndex < state.fluidDepthMeters.size())
                ? std::max(static_cast<double>(static_cast<float>(state.fluidDepthMeters[cellIndex])), 0.0)
                : 0.0;
            const double columnTemperature = std::max({
                lowerTemperature,
                outgassingTemperature,
                minimumTemperature,
            });
            const double exponent = std::clamp(
                gpuGravity * ((bedrockMeters + fluidDepthMeters) - referenceDatumMeters) /
                    (gpuSpecificGasConstant * columnTemperature),
                -60.0,
                60.0
            );
            equivalentColumnMass = postOutgassingMass * std::exp(exponent);
        }
        minimumEquivalentColumnMass = std::min(minimumEquivalentColumnMass, equivalentColumnMass);
        maximumEquivalentColumnMass = std::max(maximumEquivalentColumnMass, equivalentColumnMass);
    }

    const double clampedReferenceTemperature =
        std::clamp(peakTemperatureKelvin, minimumTemperature, maximumTemperature);
    const double referenceAcousticSpeed =
        computeAtmosphereAcousticWaveSpeedMetersPerSecond(atmosphereConfiguration, clampedReferenceTemperature);

    // Exact 1D compressible Riemann rarefaction speed bound (LeVeque 2002; Cantwell 2022):
    //   u_max = (2 / (gamma - 1)) * c_0 * (1 - (p_min / p_max)^((gamma - 1) / (2 * gamma))).
    // Vanishes identically for uniform or hydrostatically balanced atmospheres over arbitrary mountains.
    double riemannExpansionWindBound = 0.0;
    if (maximumEquivalentColumnMass > 0.0 && gamma > 1.001) {
        const double pressureRatio = std::clamp(
            minimumEquivalentColumnMass / maximumEquivalentColumnMass,
            0.0,
            1.0
        );
        const double rarefactionExponent = (gamma - 1.0) / (2.0 * gamma);
        const double pressureContrastFactor = std::max(0.0, 1.0 - std::pow(pressureRatio, rarefactionExponent));
        riemannExpansionWindBound =
            (2.0 / (gamma - 1.0)) * referenceAcousticSpeed * pressureContrastFactor;
    }

    double thermalContrastWindBound = 0.0;
    if (specificGasConstant > 0.0 && maximumThermalTemperature > minimumThermalTemperature &&
        minimumThermalTemperature < std::numeric_limits<double>::max()) {
        thermalContrastWindBound =
            0.5 * std::sqrt(specificGasConstant * (maximumThermalTemperature - minimumThermalTemperature));
    }

    const double observedWindWithHeadroom = (observedMaximumWindSpeed > 0.0)
        ? (1.25 * observedMaximumWindSpeed + configuredAllowance)
        : configuredAllowance;
    const double externalWindEstimate =
        std::max(0.0, observedGpuPeakWaveSpeedMetersPerSecond - referenceAcousticSpeed);
    const double externalWindWithHeadroom = (externalWindEstimate > 0.0)
        ? (1.25 * externalWindEstimate + 0.5 * configuredAllowance)
        : 0.0;

    bound.referenceTemperatureKelvin = clampedReferenceTemperature;
    bound.observedMaximumWindSpeedMetersPerSecond = observedMaximumWindSpeed;
    bound.riemannExpansionWindBoundMetersPerSecond = riemannExpansionWindBound;
    bound.thermalContrastWindBoundMetersPerSecond = thermalContrastWindBound;
    bound.requiredWindSpeedAllowanceMetersPerSecond = std::max({
        configuredAllowance,
        observedWindWithHeadroom,
        externalWindWithHeadroom,
        riemannExpansionWindBound,
        thermalContrastWindBound,
    });
    return bound;
}

} // namespace derivean::simulation::planet
