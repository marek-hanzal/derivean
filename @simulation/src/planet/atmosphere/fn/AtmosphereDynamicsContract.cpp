#include "planet/atmosphere/fn/AtmosphereDynamicsContract.hpp"

#include "planet/atmosphere/fn/AtmosphereThermodynamics.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>

namespace derivean::simulation::planet {

double computeAtmosphereAdiabaticIndexGamma(
    const PlanetAtmosphereConfiguration& configuration
) noexcept {
    const double poissonExponent = computeAtmospherePoissonExponent(configuration);
    if (poissonExponent <= 0.0 || poissonExponent >= 0.999) {
        return 1.4;
    }
    return 1.0 / (1.0 - poissonExponent);
}

double computeAtmosphereAcousticWaveSpeedMetersPerSecond(
    const PlanetAtmosphereConfiguration& configuration,
    double temperatureKelvin
) noexcept {
    const double specificGasConstant =
        computeAtmosphereSpecificGasConstantJoulesPerKilogramKelvin(configuration);
    const double gamma = computeAtmosphereAdiabaticIndexGamma(configuration);
    const double clampedTemperature = std::max(temperatureKelvin, 0.0);
    if (specificGasConstant <= 0.0 || clampedTemperature <= 0.0) {
        return 0.0;
    }
    return std::sqrt(gamma * specificGasConstant * clampedTemperature);
}

AtmosphereDynamicsSubstepSchedule computeAtmosphereDynamicsSubstepSchedule(
    const PlanetConfiguration& configuration,
    double minimumCellWidthMeters,
    double requestedStepDeltaSeconds,
    double referenceTemperatureKelvin,
    double requiredWindSpeedAllowanceMetersPerSecond
) noexcept {
    AtmosphereDynamicsSubstepSchedule schedule{};
    if (requestedStepDeltaSeconds <= 0.0 ||
        !configuration.physicsToggles.enablePlanetaryAtmosphere ||
        !configuration.atmosphereConfiguration.enableAtmosphericDynamics) {
        return schedule;
    }

    const PlanetAtmosphereConfiguration& atmosphereConfiguration = configuration.atmosphereConfiguration;
    const double effectiveTemperature = std::max(
        referenceTemperatureKelvin,
        std::max(atmosphereConfiguration.minimumAtmosphereTemperatureKelvin, 1.0)
    );
    const double acousticWaveSpeed =
        computeAtmosphereAcousticWaveSpeedMetersPerSecond(atmosphereConfiguration, effectiveTemperature);
    const double windAllowance = std::max({
        atmosphereConfiguration.referenceDynamicsWindSpeedAllowanceMetersPerSecond,
        requiredWindSpeedAllowanceMetersPerSecond,
        0.0,
    });
    schedule.characteristicWaveSpeedMetersPerSecond = std::max(acousticWaveSpeed + windAllowance, 1.0);

    const double courantNumber = std::clamp(atmosphereConfiguration.maximumAtmosphereCourantNumber, 0.05, 0.49);
    const double effectiveCellWidth = std::max(minimumCellWidthMeters, 1.0);
    schedule.maximumSafeSubstepSeconds =
        courantNumber * effectiveCellWidth / schedule.characteristicWaveSpeedMetersPerSecond;

    const std::uint32_t maximumSubsteps = std::max(atmosphereConfiguration.maximumDynamicsSubstepsPerDispatch, 1U);
    const double rawRequiredSubstepCount = std::ceil(requestedStepDeltaSeconds / schedule.maximumSafeSubstepSeconds);
    const double clampedRequiredSubstepCount = std::clamp(
        rawRequiredSubstepCount,
        1.0,
        static_cast<double>(std::numeric_limits<std::uint32_t>::max())
    );
    schedule.totalRequiredSubstepCount = static_cast<std::uint32_t>(clampedRequiredSubstepCount);

    if (schedule.totalRequiredSubstepCount <= maximumSubsteps) {
        schedule.substepCount = schedule.totalRequiredSubstepCount;
        schedule.substepDeltaSeconds = requestedStepDeltaSeconds / static_cast<double>(schedule.substepCount);
        schedule.scheduledDurationSeconds = requestedStepDeltaSeconds;
        schedule.remainingDurationSeconds = 0.0;
        schedule.exceedsSingleDispatchBudget = false;
    } else {
        schedule.substepCount = maximumSubsteps;
        schedule.substepDeltaSeconds = schedule.maximumSafeSubstepSeconds;
        schedule.scheduledDurationSeconds = std::min(
            requestedStepDeltaSeconds,
            static_cast<double>(schedule.substepCount) * schedule.substepDeltaSeconds
        );
        schedule.remainingDurationSeconds =
            std::max(0.0, requestedStepDeltaSeconds - schedule.scheduledDurationSeconds);
        schedule.exceedsSingleDispatchBudget = true;
    }
    return schedule;
}

double computeAtmosphereLayerKineticEnergyJoulesPerSquareMeter(
    double columnMassKilogramsPerSquareMeter,
    double momentumComponentX,
    double momentumComponentY,
    double momentumComponentZ
) noexcept {
    if (columnMassKilogramsPerSquareMeter <= 0.0) {
        return 0.0;
    }
    const double momentumSquared =
        momentumComponentX * momentumComponentX +
        momentumComponentY * momentumComponentY +
        momentumComponentZ * momentumComponentZ;
    return 0.5 * momentumSquared / columnMassKilogramsPerSquareMeter;
}

} // namespace derivean::simulation::planet
