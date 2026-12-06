// Cohesive material-agnostic conservative SCVT continuum solver with hydrostatic reconstruction (265 lines).
#include "planet/fn/AdvancePlanetContinuum.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/RadiativeTransfer.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {

namespace {

constexpr double kMinimumSafeDepthMeters = 1.0e-3;

double prepareCellDerivedFieldsAndMaximumSpeed(
    const PlanetConfiguration& configuration,
    PlanetState& state
) noexcept {
    const double gravity = configuration.surfaceGravityMetersPerSecondSquared;
    const double halfGravity = 0.5 * gravity;
    const std::size_t cellCount = state.fluidDepthMeters.size();

    double maximumWaveSpeed = 1.0e-3;
    for (std::size_t cellIndex = 0; cellIndex < cellCount; ++cellIndex) {
        const double depth = std::max(state.fluidDepthMeters[cellIndex], kMinimumSafeDepthMeters);
        const double inverseDepth = 1.0 / depth;
        const double velocityX = state.momentumComponentX[cellIndex] * inverseDepth;
        const double velocityY = state.momentumComponentY[cellIndex] * inverseDepth;
        const double velocityZ = state.momentumComponentZ[cellIndex] * inverseDepth;

        state.scratchVelocityX[cellIndex] = velocityX;
        state.scratchVelocityY[cellIndex] = velocityY;
        state.scratchVelocityZ[cellIndex] = velocityZ;
        state.scratchHydrostaticPressure[cellIndex] = halfGravity * depth * depth;

        const double speed = std::sqrt(velocityX * velocityX + velocityY * velocityY + velocityZ * velocityZ);
        const double gravityWaveSpeed = std::sqrt(gravity * depth);
        const double cellWaveSpeed = speed + gravityWaveSpeed;
        state.scratchWaveSpeedMetersPerSecond[cellIndex] = cellWaveSpeed;
        maximumWaveSpeed = std::max(maximumWaveSpeed, cellWaveSpeed);
    }
    return maximumWaveSpeed;
}

void executeSingleContinuumSubstep(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    PlanetState& state,
    double substepDeltaSeconds
) noexcept {
    const std::uint32_t cellCount = grid.totalCellCount;
    const double gravity = configuration.surfaceGravityMetersPerSecondSquared;
    const double halfGravity = 0.5 * gravity;

    std::fill(state.scratchDepthFluxAccumulator.begin(), state.scratchDepthFluxAccumulator.end(), 0.0);
    std::fill(state.scratchEnthalpyFluxAccumulator.begin(), state.scratchEnthalpyFluxAccumulator.end(), 0.0);
    std::fill(state.scratchMomentumFluxX.begin(), state.scratchMomentumFluxX.end(), 0.0);
    std::fill(state.scratchMomentumFluxY.begin(), state.scratchMomentumFluxY.end(), 0.0);
    std::fill(state.scratchMomentumFluxZ.begin(), state.scratchMomentumFluxZ.end(), 0.0);

    const double* depths = state.fluidDepthMeters.data();
    const double* bedrockElevations = state.bedrockElevationMeters.data();
    const double* temperatures = state.temperatureKelvin.data();
    const double* velocitiesX = state.scratchVelocityX.data();
    const double* velocitiesY = state.scratchVelocityY.data();
    const double* velocitiesZ = state.scratchVelocityZ.data();
    const double* pressures = state.scratchHydrostaticPressure.data();

    double* depthFluxAccumulator = state.scratchDepthFluxAccumulator.data();
    double* enthalpyFluxAccumulator = state.scratchEnthalpyFluxAccumulator.data();
    double* momentumFluxX = state.scratchMomentumFluxX.data();
    double* momentumFluxY = state.scratchMomentumFluxY.data();
    double* momentumFluxZ = state.scratchMomentumFluxZ.data();

    for (const sphere::VoronoiSphereEdge& edge : grid.edges) {
        const std::uint32_t firstIndex = edge.firstCellIndex;
        const std::uint32_t secondIndex = edge.secondCellIndex;

        const double firstDepth = std::max(depths[firstIndex], kMinimumSafeDepthMeters);
        const double secondDepth = std::max(depths[secondIndex], kMinimumSafeDepthMeters);
        const double firstBedrock = bedrockElevations[firstIndex];
        const double secondBedrock = bedrockElevations[secondIndex];

        // Well-balanced hydrostatic reconstruction over bedrock topography (Audusse et al. 2004).
        const double interfaceBedrock = std::max(firstBedrock, secondBedrock);
        const double firstReconstructedDepth = std::max(0.0, firstDepth + firstBedrock - interfaceBedrock);
        const double secondReconstructedDepth = std::max(0.0, secondDepth + secondBedrock - interfaceBedrock);

        const double firstVelocityX = velocitiesX[firstIndex];
        const double firstVelocityY = velocitiesY[firstIndex];
        const double firstVelocityZ = velocitiesZ[firstIndex];
        const double secondVelocityX = velocitiesX[secondIndex];
        const double secondVelocityY = velocitiesY[secondIndex];
        const double secondVelocityZ = velocitiesZ[secondIndex];

        const double firstTangentX = edge.outwardTangentFromFirst.coordinateX;
        const double firstTangentY = edge.outwardTangentFromFirst.coordinateY;
        const double firstTangentZ = edge.outwardTangentFromFirst.coordinateZ;

        const double secondTangentX = edge.outwardTangentFromSecond.coordinateX;
        const double secondTangentY = edge.outwardTangentFromSecond.coordinateY;
        const double secondTangentZ = edge.outwardTangentFromSecond.coordinateZ;

        const double firstNormalVelocity =
            firstVelocityX * firstTangentX + firstVelocityY * firstTangentY + firstVelocityZ * firstTangentZ;
        const double secondNormalVelocity =
            -(secondVelocityX * secondTangentX + secondVelocityY * secondTangentY + secondVelocityZ * secondTangentZ);

        const double firstWaveSpeed = std::abs(firstNormalVelocity) + std::sqrt(gravity * firstReconstructedDepth);
        const double secondWaveSpeed = std::abs(secondNormalVelocity) + std::sqrt(gravity * secondReconstructedDepth);
        const double rusanovWaveSpeed = std::max(firstWaveSpeed, secondWaveSpeed);

        const double firstNormalFlux = firstReconstructedDepth * firstNormalVelocity;
        const double secondNormalFlux = secondReconstructedDepth * secondNormalVelocity;
        const double volumeFlux =
            edge.edgeLengthMeters *
            (0.5 * (firstNormalFlux + secondNormalFlux) -
             0.5 * rusanovWaveSpeed * (secondReconstructedDepth - firstReconstructedDepth));

        depthFluxAccumulator[firstIndex] -= volumeFlux;
        depthFluxAccumulator[secondIndex] += volumeFlux;

        const bool flowFirstToSecond = (volumeFlux >= 0.0);
        const double upwindTemperature = flowFirstToSecond ? temperatures[firstIndex] : temperatures[secondIndex];
        const double enthalpyFlux = volumeFlux * upwindTemperature;
        enthalpyFluxAccumulator[firstIndex] -= enthalpyFlux;
        enthalpyFluxAccumulator[secondIndex] += enthalpyFlux;

        const double firstReconstructedPressure = halfGravity * firstReconstructedDepth * firstReconstructedDepth;
        const double secondReconstructedPressure = halfGravity * secondReconstructedDepth * secondReconstructedDepth;
        const double normalMomentumFlux =
            0.5 * (firstNormalFlux * firstNormalVelocity + firstReconstructedPressure +
                   secondNormalFlux * secondNormalVelocity + secondReconstructedPressure) -
            0.5 * rusanovWaveSpeed * (secondNormalFlux - firstNormalFlux);

        // Exact Audusse et al. (2004) well-balanced hydrostatic reconstruction:
        // F_i - p_i + (p_i - p_i*) == normalMomentumFlux - p_i* == 0 identically whenever b + h == const and u == 0!
        const double netNormalFirst = (normalMomentumFlux - firstReconstructedPressure) * edge.edgeLengthMeters;
        const double netNormalSecond = (normalMomentumFlux - secondReconstructedPressure) * edge.edgeLengthMeters;

        const double upwindTangentialX = flowFirstToSecond
            ? (firstVelocityX - firstTangentX * firstNormalVelocity)
            : (secondVelocityX + secondTangentX * secondNormalVelocity);
        const double upwindTangentialY = flowFirstToSecond
            ? (firstVelocityY - firstTangentY * firstNormalVelocity)
            : (secondVelocityY + secondTangentY * secondNormalVelocity);
        const double upwindTangentialZ = flowFirstToSecond
            ? (firstVelocityZ - firstTangentZ * firstNormalVelocity)
            : (secondVelocityZ + secondTangentZ * secondNormalVelocity);

        const double tangentialMomentumFluxX = volumeFlux * upwindTangentialX;
        const double tangentialMomentumFluxY = volumeFlux * upwindTangentialY;
        const double tangentialMomentumFluxZ = volumeFlux * upwindTangentialZ;

        momentumFluxX[firstIndex] -= netNormalFirst * firstTangentX + tangentialMomentumFluxX;
        momentumFluxY[firstIndex] -= netNormalFirst * firstTangentY + tangentialMomentumFluxY;
        momentumFluxZ[firstIndex] -= netNormalFirst * firstTangentZ + tangentialMomentumFluxZ;

        momentumFluxX[secondIndex] -= netNormalSecond * secondTangentX - tangentialMomentumFluxX;
        momentumFluxY[secondIndex] -= netNormalSecond * secondTangentY - tangentialMomentumFluxY;
        momentumFluxZ[secondIndex] -= netNormalSecond * secondTangentZ - tangentialMomentumFluxZ;
    }

    const material::MaterialProperties materialProperties =
        material::getMaterialProperties(state.primaryFluidMaterial);
    const double referenceDensity = materialProperties.referenceDensityKilogramsPerCubicMeter;
    const double specificHeat = materialProperties.specificHeatCapacityJoulesPerKilogramKelvin;
    const double volumetricHeatCapacity = referenceDensity * specificHeat;
    const double inverseReferenceDensity = 1.0 / referenceDensity;
    const double dragCoefficient = std::max(configuration.turbulentBasalDragCoefficient, materialProperties.basalDragCoefficient);
    const double coulombFrictionTangent = material::computeCoulombFrictionTangent(state.primaryFluidMaterial);
    const bool applyRadiativeCooling = configuration.enableRadiativeCoolingToSpace && (materialProperties.thermalEmissivity > 0.0);

    double substepRadiatedEnergyJoules = 0.0;
    double instantaneousPowerWatts = 0.0;

    for (std::uint32_t cellIndex = 0; cellIndex < cellCount; ++cellIndex) {
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        const double inverseArea = grid.cellInverseAreasPerSquareMeter[cellIndex];
        const double depthRate = depthFluxAccumulator[cellIndex] * inverseArea;
        const double enthalpyRate = enthalpyFluxAccumulator[cellIndex] * inverseArea;

        const double updatedDepth = std::max(
            kMinimumSafeDepthMeters,
            state.fluidDepthMeters[cellIndex] + substepDeltaSeconds * depthRate
        );
        const double advectedDepthTemperature =
            state.depthTemperatureProduct[cellIndex] + substepDeltaSeconds * enthalpyRate;
        const double advectedTemperature = advectedDepthTemperature / updatedDepth;

        double updatedTemperature = advectedTemperature;
        double updatedDepthTemperature = advectedDepthTemperature;
        if (applyRadiativeCooling) {
            updatedTemperature = material::advanceTemperatureRadiativeCooling(
                advectedTemperature,
                materialProperties.thermalEmissivity,
                volumetricHeatCapacity,
                updatedDepth,
                configuration.spaceBackgroundTemperatureKelvin,
                substepDeltaSeconds
            );
            updatedDepthTemperature = updatedDepth * updatedTemperature;
            const double radiatedDepthTemperature = advectedDepthTemperature - updatedDepthTemperature;
            state.cumulativeRadiatedDepthTemperature[cellIndex] += radiatedDepthTemperature;
            substepRadiatedEnergyJoules += radiatedDepthTemperature * cellArea * volumetricHeatCapacity;

            const double cellOutgoingFlux = material::computeRadiativeHeatFluxWattsPerSquareMeter(
                materialProperties.thermalEmissivity,
                updatedTemperature,
                configuration.spaceBackgroundTemperatureKelvin
            );
            state.outgoingLongwaveFluxWattsPerSquareMeter[cellIndex] = cellOutgoingFlux;
            instantaneousPowerWatts += cellArea * cellOutgoingFlux;
        } else {
            state.outgoingLongwaveFluxWattsPerSquareMeter[cellIndex] = 0.0;
        }

        state.depthRateMetersPerSecond[cellIndex] = depthRate;
        state.temperatureRateKelvinPerSecond[cellIndex] =
            (updatedTemperature - state.temperatureKelvin[cellIndex]) / substepDeltaSeconds;

        state.fluidDepthMeters[cellIndex] = updatedDepth;
        state.depthTemperatureProduct[cellIndex] = updatedDepthTemperature;
        state.temperatureKelvin[cellIndex] = updatedTemperature;

        double updatedMomentumX = state.momentumComponentX[cellIndex] +
                                  substepDeltaSeconds * momentumFluxX[cellIndex] * inverseArea;
        double updatedMomentumY = state.momentumComponentY[cellIndex] +
                                  substepDeltaSeconds * momentumFluxY[cellIndex] * inverseArea;
        double updatedMomentumZ = state.momentumComponentZ[cellIndex] +
                                  substepDeltaSeconds * momentumFluxZ[cellIndex] * inverseArea;

        const math::Vector3Double& unitNormal = grid.cellDirections[cellIndex];
        const double radialComponent =
            updatedMomentumX * unitNormal.coordinateX +
            updatedMomentumY * unitNormal.coordinateY +
            updatedMomentumZ * unitNormal.coordinateZ;
        updatedMomentumX -= radialComponent * unitNormal.coordinateX;
        updatedMomentumY -= radialComponent * unitNormal.coordinateY;
        updatedMomentumZ -= radialComponent * unitNormal.coordinateZ;

        // Material-driven rheology: Newtonian water, VFT silicate melt, or Coulomb granular friction.
        const double viscosityPascalSeconds =
            material::computeDynamicViscosityPascalSeconds(state.primaryFluidMaterial, updatedTemperature);
        const double kinematicViscosity = viscosityPascalSeconds * inverseReferenceDensity;
        const double inverseUpdatedDepth = 1.0 / updatedDepth;
        const double flowSpeed = std::sqrt(
            updatedMomentumX * updatedMomentumX +
            updatedMomentumY * updatedMomentumY +
            updatedMomentumZ * updatedMomentumZ
        ) * inverseUpdatedDepth;

        const double molecularDragRate = (3.0 * kinematicViscosity) * inverseUpdatedDepth * inverseUpdatedDepth;
        const double turbulentDragRate = (dragCoefficient * flowSpeed) * inverseUpdatedDepth;
        const double dampingScale = 1.0 / (1.0 + substepDeltaSeconds * (molecularDragRate + turbulentDragRate));

        updatedMomentumX *= dampingScale;
        updatedMomentumY *= dampingScale;
        updatedMomentumZ *= dampingScale;

        // Savage & Hutter (1989) Coulomb yield friction for granular flows (sand, snow, avalanches).
        if (coulombFrictionTangent > 0.0 && flowSpeed > 0.0) {
            const double dampedSpeed = flowSpeed * dampingScale;
            const double coulombDeceleration = coulombFrictionTangent * gravity * substepDeltaSeconds;
            if (dampedSpeed <= coulombDeceleration) {
                updatedMomentumX = 0.0;
                updatedMomentumY = 0.0;
                updatedMomentumZ = 0.0;
            } else {
                const double granularScale = (dampedSpeed - coulombDeceleration) / dampedSpeed;
                updatedMomentumX *= granularScale;
                updatedMomentumY *= granularScale;
                updatedMomentumZ *= granularScale;
            }
        }

        state.momentumComponentX[cellIndex] = updatedMomentumX;
        state.momentumComponentY[cellIndex] = updatedMomentumY;
        state.momentumComponentZ[cellIndex] = updatedMomentumZ;
    }

    state.cumulativeRadiatedEnergyJoules += substepRadiatedEnergyJoules;
    state.lastInstantaneousRadiatedPowerWatts = instantaneousPowerWatts;
    state.elapsedTimeSeconds += substepDeltaSeconds;
    state.completedStepCount += 1ULL;
}

} // namespace

PlanetStepMetrics advancePlanetContinuum(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    PlanetState& state,
    double requestedDeltaSeconds,
    std::uint32_t maximumSubstepBudget
) {
    PlanetStepMetrics metrics{};
    if (requestedDeltaSeconds <= 0.0 || grid.totalCellCount == 0U || grid.minimumCellWidthMeters <= 0.0) {
        return metrics;
    }

    constexpr double minimumRemainingEpsilonSeconds = 1.0e-12;
    double remainingSeconds = requestedDeltaSeconds;

    while (remainingSeconds > minimumRemainingEpsilonSeconds &&
           (maximumSubstepBudget == 0U || metrics.executedSubstepCount < maximumSubstepBudget)) {
        const double maximumWaveSpeed = prepareCellDerivedFieldsAndMaximumSpeed(configuration, state);
        const double maximumStableSubstepSeconds =
            (configuration.maximumCourantNumber * grid.minimumCellWidthMeters) / std::max(maximumWaveSpeed, 1.0e-9);
        const double substepDeltaSeconds = std::min(remainingSeconds, maximumStableSubstepSeconds);

        executeSingleContinuumSubstep(grid, configuration, state, substepDeltaSeconds);

        const double realizedCourant =
            (substepDeltaSeconds * maximumWaveSpeed) / grid.minimumCellWidthMeters;
        metrics.executedSubstepCount += 1U;
        metrics.actualSubstepSeconds = substepDeltaSeconds;
        metrics.executedDeltaSeconds += substepDeltaSeconds;
        metrics.maximumCourantNumber = std::max(metrics.maximumCourantNumber, realizedCourant);
        remainingSeconds = std::max(0.0, remainingSeconds - substepDeltaSeconds);
    }

    metrics.remainingDeltaSeconds = (remainingSeconds > minimumRemainingEpsilonSeconds) ? remainingSeconds : 0.0;
    metrics.substepBudgetExhausted = (metrics.remainingDeltaSeconds > 0.0);
    state.lastCourantFriedrichsLewyNumber = metrics.maximumCourantNumber;
    return metrics;
}

void advancePlanetRadiativeJump(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    PlanetState& state,
    double jumpDurationSeconds
) noexcept {
    if (jumpDurationSeconds <= 0.0 || grid.totalCellCount == 0U) {
        return;
    }

    const material::MaterialProperties materialProperties =
        material::getMaterialProperties(state.primaryFluidMaterial);
    const double volumetricHeatCapacity =
        materialProperties.referenceDensityKilogramsPerCubicMeter *
        materialProperties.specificHeatCapacityJoulesPerKilogramKelvin;
    const bool applyRadiativeCooling =
        configuration.enableRadiativeCoolingToSpace && (materialProperties.thermalEmissivity > 0.0);

    double jumpRadiatedEnergyJoules = 0.0;
    double instantaneousPowerWatts = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double depth = std::max(state.fluidDepthMeters[cellIndex], kMinimumSafeDepthMeters);
        const double previousDepthTemperature = state.depthTemperatureProduct[cellIndex];
        const double previousTemperature = previousDepthTemperature / depth;
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];

        if (applyRadiativeCooling) {
            const double updatedTemperature = material::advanceTemperatureRadiativeCooling(
                previousTemperature,
                materialProperties.thermalEmissivity,
                volumetricHeatCapacity,
                depth,
                configuration.spaceBackgroundTemperatureKelvin,
                jumpDurationSeconds
            );
            const double updatedDepthTemperature = depth * updatedTemperature;
            const double radiatedDepthTemperature = previousDepthTemperature - updatedDepthTemperature;

            state.temperatureKelvin[cellIndex] = updatedTemperature;
            state.depthTemperatureProduct[cellIndex] = updatedDepthTemperature;
            state.temperatureRateKelvinPerSecond[cellIndex] = (updatedTemperature - previousTemperature) / jumpDurationSeconds;
            state.cumulativeRadiatedDepthTemperature[cellIndex] += radiatedDepthTemperature;
            jumpRadiatedEnergyJoules += radiatedDepthTemperature * cellArea * volumetricHeatCapacity;

            const double cellOutgoingFlux = material::computeRadiativeHeatFluxWattsPerSquareMeter(
                materialProperties.thermalEmissivity,
                updatedTemperature,
                configuration.spaceBackgroundTemperatureKelvin
            );
            state.outgoingLongwaveFluxWattsPerSquareMeter[cellIndex] = cellOutgoingFlux;
            instantaneousPowerWatts += cellArea * cellOutgoingFlux;
        }
    }

    state.cumulativeRadiatedEnergyJoules += jumpRadiatedEnergyJoules;
    state.lastInstantaneousRadiatedPowerWatts = instantaneousPowerWatts;
    state.elapsedTimeSeconds += jumpDurationSeconds;
    state.completedStepCount += 1ULL;
}

} // namespace derivean::simulation::planet
