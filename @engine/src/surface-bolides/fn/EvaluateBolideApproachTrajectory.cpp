#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-bolides/fn/InternalLiveSurfaceBolideHelpers.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "crustal-impacts/fn/EvaluateBolideAtmosphericEntry.hpp"
#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::surfaceBolides {
namespace {

struct AtmosphericBrakingProfile {
    bool active = false;
    double entrySpeedMetersPerSecond = 0.0;
    double terminalSpeedMetersPerSecond = 0.0;
    double brakingTimescaleSeconds = 1.0;
};

[[nodiscard]] AtmosphericBrakingProfile computeAtmosphericBrakingProfile(
    const ActiveIncomingBolide& bolide, double surfaceGravityMetersPerSecondSquared) noexcept {
    const bool deceleratedInAtmosphere =
        bolide.forecast.atmosphericEntryEvaluated &&
        (bolide.forecast.airburstOccurred ||
         bolide.forecast.surfaceImpactSpeedMetersPerSecond < 0.999 * bolide.forecast.impactSpeedMetersPerSecond);
    if (!deceleratedInAtmosphere) {
        return {};
    }
    const double entrySpeedMetersPerSecond = std::max(bolide.forecast.impactSpeedMetersPerSecond, 10.0);
    const double sineAngle = std::clamp(std::sin(bolide.forecast.impactAngleRadians), 0.05, 1.0);
    const double safeScaleHeightMeters =
        detail::resolveSafeAtmosphericScaleHeightMeters(bolide.atmosphericScaleHeightMeters);
    const double safeGravityMetersPerSecondSquared = std::clamp(surfaceGravityMetersPerSecondSquared, 0.1, 100.0);

    double terminalSpeedMetersPerSecond = entrySpeedMetersPerSecond;
    if (bolide.forecast.airburstOccurred) {
        // Delegate aerodynamic drag, breakup, and pancake deceleration to the canonical simulation entry solver
        // evaluated at the shifted hydrostatic base density rho(z_burst) = rho_0 * exp(-z_burst / H).
        const double surfaceAirDensityKilogramsPerCubicMeter =
            (std::max(bolide.atmosphericPressureScale, 0.0) * simulation::columnAtmosphere::standardAtmospherePascals) /
            (safeGravityMetersPerSecondSquared * safeScaleHeightMeters);
        const double airburstAltitudeMeters = std::max(bolide.forecast.airburstAltitudeMeters, 0.0);
        const double airburstAirDensityKilogramsPerCubicMeter =
            surfaceAirDensityKilogramsPerCubicMeter *
            std::exp(-std::min(airburstAltitudeMeters / safeScaleHeightMeters, 80.0));
        const double projectileDensityKilogramsPerCubicMeter =
            std::max(bolide.forecast.projectileDensityKilogramsPerCubicMeter, 500.0);
        const double projectileDiameterMeters =
            std::max(bolide.forecast.projectileDiameterMeters, localBolideMinimumDiameterMeters);
        const double projectileMassKilograms =
            bolide.forecast.projectileMassKilograms > 0.0
                ? bolide.forecast.projectileMassKilograms
                : (projectileDensityKilogramsPerCubicMeter * (std::numbers::pi / 6.0) * projectileDiameterMeters *
                   projectileDiameterMeters * projectileDiameterMeters);
        simulation::crustalImpacts::PhysicalBolideImpactEvent entryProbe{};
        entryProbe.projectileMassKilograms = projectileMassKilograms;
        entryProbe.projectileDensityKilogramsPerCubicMeter = projectileDensityKilogramsPerCubicMeter;
        entryProbe.impactSpeedMetersPerSecond = entrySpeedMetersPerSecond;
        entryProbe.impactAngleRadians = bolide.forecast.impactAngleRadians;
        entryProbe.kineticEnergyJoules =
            0.5 * projectileMassKilograms * entrySpeedMetersPerSecond * entrySpeedMetersPerSecond;
        const simulation::crustalImpacts::BolideAtmosphericEntryResult entryAtAirburst =
            simulation::crustalImpacts::evaluateBolideAtmosphericEntry(
                entryProbe, airburstAirDensityKilogramsPerCubicMeter, safeScaleHeightMeters);
        const double maximumTerminalSpeedMetersPerSecond = 0.85 * entrySpeedMetersPerSecond;
        const double minimumTerminalSpeedMetersPerSecond = std::min(500.0, maximumTerminalSpeedMetersPerSecond);
        const double solvedAirburstSpeedMetersPerSecond = entryAtAirburst.airburstOccurred
                                                              ? minimumTerminalSpeedMetersPerSecond
                                                              : entryAtAirburst.surfaceImpactSpeedMetersPerSecond;
        terminalSpeedMetersPerSecond =
            std::clamp(solvedAirburstSpeedMetersPerSecond, minimumTerminalSpeedMetersPerSecond,
                       maximumTerminalSpeedMetersPerSecond);
    } else {
        terminalSpeedMetersPerSecond = std::clamp(bolide.forecast.surfaceImpactSpeedMetersPerSecond,
                                                  std::min(10.0, entrySpeedMetersPerSecond), entrySpeedMetersPerSecond);
    }
    const double characteristicSpeedMetersPerSecond =
        std::sqrt(entrySpeedMetersPerSecond * std::max(terminalSpeedMetersPerSecond, 100.0));
    const double brakingTimescaleSeconds =
        std::clamp(safeScaleHeightMeters / (characteristicSpeedMetersPerSecond * sineAngle), 0.25, 30.0);
    return AtmosphericBrakingProfile{
        .active = true,
        .entrySpeedMetersPerSecond = entrySpeedMetersPerSecond,
        .terminalSpeedMetersPerSecond = terminalSpeedMetersPerSecond,
        .brakingTimescaleSeconds = brakingTimescaleSeconds,
    };
}

} // namespace

namespace detail {

double evaluateIncomingBolideInstantaneousSpeedMetersPerSecond(const ActiveIncomingBolide& bolide,
                                                               double remainingSeconds,
                                                               double surfaceGravityMetersPerSecondSquared) noexcept {
    const AtmosphericBrakingProfile braking =
        computeAtmosphericBrakingProfile(bolide, surfaceGravityMetersPerSecondSquared);
    if (braking.active) {
        const double clampedRemainingSeconds = std::max(remainingSeconds, 0.0);
        return braking.entrySpeedMetersPerSecond -
               (braking.entrySpeedMetersPerSecond - braking.terminalSpeedMetersPerSecond) *
                   std::exp(-clampedRemainingSeconds / braking.brakingTimescaleSeconds);
    }
    return std::max(bolide.forecast.impactSpeedMetersPerSecond, 0.0);
}

// Physical aerodynamic entry stagnation heating (Bronshten 1983; Chyba, Thomas & Zahnle 1993): couples local
// hydrostatic air density rho(z) = rho_0 * exp(-z / H) and instantaneous speed v(tau)^3 to radiative equilibrium.
double evaluateApproachHeatingTemperatureKelvin(double altitudeAboveGroundMeters,
                                                double instantaneousSpeedMetersPerSecond,
                                                double atmosphericPressureScale, double atmosphericScaleHeightMeters,
                                                double surfaceGravityMetersPerSecondSquared,
                                                double radiativeEmissivity) noexcept {
    if (!(atmosphericPressureScale > 0.0) || !(instantaneousSpeedMetersPerSecond > 1.0)) {
        return bolideSpaceEquilibriumTemperatureKelvin;
    }
    const double safeScaleHeightMeters = resolveSafeAtmosphericScaleHeightMeters(atmosphericScaleHeightMeters);
    const double safeGravityMetersPerSecondSquared = std::clamp(surfaceGravityMetersPerSecondSquared, 0.1, 100.0);
    const double surfaceAirDensityKilogramsPerCubicMeter =
        (atmosphericPressureScale * simulation::columnAtmosphere::standardAtmospherePascals) /
        (safeGravityMetersPerSecondSquared * safeScaleHeightMeters);
    const double clampedAltitudeMeters = std::max(altitudeAboveGroundMeters, 0.0);
    const double scaleHeightExponent = std::min(clampedAltitudeMeters / safeScaleHeightMeters, 80.0);
    const double localAirDensityKilogramsPerCubicMeter =
        surfaceAirDensityKilogramsPerCubicMeter * std::exp(-scaleHeightExponent);
    constexpr double aerodynamicHeatTransferCoefficient = 0.05;
    const double speedCubed =
        instantaneousSpeedMetersPerSecond * instantaneousSpeedMetersPerSecond * instantaneousSpeedMetersPerSecond;
    const double stagnationHeatFluxWattsPerSquareMeter =
        0.5 * aerodynamicHeatTransferCoefficient * localAirDensityKilogramsPerCubicMeter * speedCubed;
    const double safeEmissivity = std::clamp(radiativeEmissivity, 0.2, 1.0);
    const double spaceTemperatureSquared =
        bolideSpaceEquilibriumTemperatureKelvin * bolideSpaceEquilibriumTemperatureKelvin;
    const double equilibriumTemperatureFourth =
        spaceTemperatureSquared * spaceTemperatureSquared +
        stagnationHeatFluxWattsPerSquareMeter /
            (safeEmissivity * stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth);
    const double equilibriumTemperatureKelvin = std::sqrt(std::sqrt(std::max(equilibriumTemperatureFourth, 1.0)));
    return std::clamp(equilibriumTemperatureKelvin, bolideSpaceEquilibriumTemperatureKelvin, 2'600.0);
}

} // namespace detail

// Exact 2-body central-gravity backward fourth-order Runge-Kutta integration from terminal impact over remaining time.
glm::dvec3 evaluateIncomingBolideWorldPositionMeters(const ActiveIncomingBolide& bolide,
                                                     const ExactBolideTimestamp& timestamp,
                                                     double surfaceGravityMetersPerSecondSquared) noexcept {
    const double remainingSeconds =
        std::max(0.0, bolideTimestampDifferenceSeconds(bolide.forecast.impactTimestamp, timestamp));
    if (!(remainingSeconds > 0.0)) {
        return bolide.impactGroundWorldPositionMeters;
    }
    if (const AtmosphericBrakingProfile braking =
            computeAtmosphericBrakingProfile(bolide, surfaceGravityMetersPerSecondSquared);
        braking.active) {
        const double velocityLength = glm::length(bolide.impactVelocityWorldMetersPerSecond);
        const glm::dvec3 velocityDirection = velocityLength > 1.0e-6
                                                 ? (bolide.impactVelocityWorldMetersPerSecond / velocityLength)
                                                 : glm::dvec3{0.0, -1.0, 0.0};
        const double brakingDecayFactor = -std::expm1(-remainingSeconds / braking.brakingTimescaleSeconds);
        const double travelDistanceMeters = braking.entrySpeedMetersPerSecond * remainingSeconds -
                                            (braking.entrySpeedMetersPerSecond - braking.terminalSpeedMetersPerSecond) *
                                                braking.brakingTimescaleSeconds * brakingDecayFactor;
        return bolide.impactGroundWorldPositionMeters - velocityDirection * travelDistanceMeters;
    }
    const double safeGravity = std::max(surfaceGravityMetersPerSecondSquared, 0.0);
    if (!(safeGravity > 0.0)) {
        return bolide.impactGroundWorldPositionMeters - bolide.impactVelocityWorldMetersPerSecond * remainingSeconds;
    }
    const double impactRadiusMeters = glm::length(bolide.impactGroundWorldPositionMeters);
    if (!(impactRadiusMeters > 100.0)) {
        const glm::dvec3 normalUnit{bolide.forecast.impactDirectionUnit.coordinateX,
                                    bolide.forecast.impactDirectionUnit.coordinateY,
                                    bolide.forecast.impactDirectionUnit.coordinateZ};
        const glm::dvec3 downwardGravityVector = -safeGravity * normalUnit;
        return bolide.impactGroundWorldPositionMeters - bolide.impactVelocityWorldMetersPerSecond * remainingSeconds +
               0.5 * downwardGravityVector * (remainingSeconds * remainingSeconds);
    }

    const double gravitationalParameter = safeGravity * impactRadiusMeters * impactRadiusMeters;
    const auto computeBackwardAcceleration = [gravitationalParameter](const glm::dvec3& positionMeters) noexcept {
        const double radiusSquared = std::max(glm::dot(positionMeters, positionMeters), 1.0);
        const double inverseRadiusCubed = 1.0 / (radiusSquared * std::sqrt(radiusSquared));
        return positionMeters * (gravitationalParameter * inverseRadiusCubed);
    };

    const int stepCount = std::clamp(static_cast<int>(std::ceil(remainingSeconds / 5.0)), 1, 64);
    const double substepSeconds = remainingSeconds / static_cast<double>(stepCount);
    glm::dvec3 positionMeters = bolide.impactGroundWorldPositionMeters;
    glm::dvec3 velocityMetersPerSecond = bolide.impactVelocityWorldMetersPerSecond;
    for (int stepIndex = 0; stepIndex < stepCount; ++stepIndex) {
        const glm::dvec3 firstStagePositionDerivative = -velocityMetersPerSecond;
        const glm::dvec3 firstStageVelocityDerivative = computeBackwardAcceleration(positionMeters);

        const glm::dvec3 midpointPositionFirst = positionMeters + 0.5 * substepSeconds * firstStagePositionDerivative;
        const glm::dvec3 midpointVelocityFirst =
            velocityMetersPerSecond + 0.5 * substepSeconds * firstStageVelocityDerivative;
        const glm::dvec3 secondStagePositionDerivative = -midpointVelocityFirst;
        const glm::dvec3 secondStageVelocityDerivative = computeBackwardAcceleration(midpointPositionFirst);

        const glm::dvec3 midpointPositionSecond = positionMeters + 0.5 * substepSeconds * secondStagePositionDerivative;
        const glm::dvec3 midpointVelocitySecond =
            velocityMetersPerSecond + 0.5 * substepSeconds * secondStageVelocityDerivative;
        const glm::dvec3 thirdStagePositionDerivative = -midpointVelocitySecond;
        const glm::dvec3 thirdStageVelocityDerivative = computeBackwardAcceleration(midpointPositionSecond);

        const glm::dvec3 endpointPosition = positionMeters + substepSeconds * thirdStagePositionDerivative;
        const glm::dvec3 endpointVelocity = velocityMetersPerSecond + substepSeconds * thirdStageVelocityDerivative;
        const glm::dvec3 fourthStagePositionDerivative = -endpointVelocity;
        const glm::dvec3 fourthStageVelocityDerivative = computeBackwardAcceleration(endpointPosition);

        positionMeters += (substepSeconds / 6.0) * (firstStagePositionDerivative + 2.0 * secondStagePositionDerivative +
                                                    2.0 * thirdStagePositionDerivative + fourthStagePositionDerivative);
        velocityMetersPerSecond +=
            (substepSeconds / 6.0) * (firstStageVelocityDerivative + 2.0 * secondStageVelocityDerivative +
                                      2.0 * thirdStageVelocityDerivative + fourthStageVelocityDerivative);
    }
    return positionMeters;
}

} // namespace derivean::engine::surfaceBolides
