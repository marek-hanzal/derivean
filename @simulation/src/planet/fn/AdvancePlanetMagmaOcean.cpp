#include "planet/fn/AdvancePlanetMagmaOcean.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {

namespace {

constexpr double minimumSafeDepthMeters = 1.0;

// Precomputes per-cell velocity, gravity wave speed, and hydrostatic pressure once per substep,
// eliminating 4x redundant divisions and square roots inside the undirected edge loop.
double prepareCellDerivedFieldsAndMaximumSpeed(
    const PlanetConfiguration& configuration,
    PlanetState& state
) noexcept {
    const std::size_t cellCount = state.magmaDepthMeters.size();
    const double gravity = configuration.surfaceGravityMetersPerSecondSquared;
    const double halfGravity = 0.5 * gravity;
    double maximumWaveSpeed = 1.0;

    for (std::size_t cellIndex = 0; cellIndex < cellCount; ++cellIndex) {
        const double depth = std::max(state.magmaDepthMeters[cellIndex], minimumSafeDepthMeters);
        const double inverseDepth = 1.0 / depth;
        const double velocityX = state.momentumComponentX[cellIndex] * inverseDepth;
        const double velocityY = state.momentumComponentY[cellIndex] * inverseDepth;
        const double velocityZ = state.momentumComponentZ[cellIndex] * inverseDepth;
        const double gravityWaveSpeed = std::sqrt(gravity * depth);

        state.scratchVelocityX[cellIndex] = velocityX;
        state.scratchVelocityY[cellIndex] = velocityY;
        state.scratchVelocityZ[cellIndex] = velocityZ;
        state.scratchWaveSpeedMetersPerSecond[cellIndex] = gravityWaveSpeed;
        state.scratchHydrostaticPressure[cellIndex] = halfGravity * depth * depth;

        const double flowSpeed = std::sqrt(velocityX * velocityX + velocityY * velocityY + velocityZ * velocityZ);
        maximumWaveSpeed = std::max(maximumWaveSpeed, flowSpeed + gravityWaveSpeed);
    }
    return maximumWaveSpeed;
}

void executeSingleMagmaSubstep(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    PlanetState& state,
    double substepDeltaSeconds
) noexcept {
    const std::uint32_t totalCellCount = grid.totalCellCount;
    const double inverseSubstepSeconds = 1.0 / substepDeltaSeconds;

    std::fill(state.scratchDepthFluxAccumulator.begin(), state.scratchDepthFluxAccumulator.end(), 0.0);
    std::fill(state.scratchEnthalpyFluxAccumulator.begin(), state.scratchEnthalpyFluxAccumulator.end(), 0.0);
    std::fill(state.scratchMomentumFluxX.begin(), state.scratchMomentumFluxX.end(), 0.0);
    std::fill(state.scratchMomentumFluxY.begin(), state.scratchMomentumFluxY.end(), 0.0);
    std::fill(state.scratchMomentumFluxZ.begin(), state.scratchMomentumFluxZ.end(), 0.0);

    const double* depths = state.magmaDepthMeters.data();
    const double* temperatures = state.temperatureKelvin.data();
    const double* velocityXs = state.scratchVelocityX.data();
    const double* velocityYs = state.scratchVelocityY.data();
    const double* velocityZs = state.scratchVelocityZ.data();
    const double* waveSpeeds = state.scratchWaveSpeedMetersPerSecond.data();
    const double* pressures = state.scratchHydrostaticPressure.data();

    double* depthFluxes = state.scratchDepthFluxAccumulator.data();
    double* enthalpyFluxes = state.scratchEnthalpyFluxAccumulator.data();
    double* momentumFluxXs = state.scratchMomentumFluxX.data();
    double* momentumFluxYs = state.scratchMomentumFluxY.data();
    double* momentumFluxZs = state.scratchMomentumFluxZ.data();

    // Conservative finite-volume flux pass over every orthogonal Voronoi-Delaunay edge (LeVeque 2002; Ringler et al. 2010).
    for (const sphere::VoronoiSphereEdge& edge : grid.edges) {
        const std::uint32_t firstIndex = edge.firstCellIndex;
        const std::uint32_t secondIndex = edge.secondCellIndex;

        const double firstDepth = depths[firstIndex];
        const double secondDepth = depths[secondIndex];

        const double firstVelocityX = velocityXs[firstIndex];
        const double firstVelocityY = velocityYs[firstIndex];
        const double firstVelocityZ = velocityZs[firstIndex];
        const double secondVelocityX = velocityXs[secondIndex];
        const double secondVelocityY = velocityYs[secondIndex];
        const double secondVelocityZ = velocityZs[secondIndex];

        const auto& firstTangent = edge.outwardTangentFromFirst;
        const auto& secondTangent = edge.outwardTangentFromSecond;

        const double firstNormalVelocity =
            firstVelocityX * firstTangent.coordinateX +
            firstVelocityY * firstTangent.coordinateY +
            firstVelocityZ * firstTangent.coordinateZ;
        const double secondNormalVelocity = -(
            secondVelocityX * secondTangent.coordinateX +
            secondVelocityY * secondTangent.coordinateY +
            secondVelocityZ * secondTangent.coordinateZ
        );

        const double rusanovWaveSpeed = std::max(
            std::abs(firstNormalVelocity) + waveSpeeds[firstIndex],
            std::abs(secondNormalVelocity) + waveSpeeds[secondIndex]
        );

        const double firstNormalFlux = firstDepth * firstNormalVelocity;
        const double secondNormalFlux = secondDepth * secondNormalVelocity;

        const double volumeFluxCubicMetersPerSecond =
            edge.edgeLengthMeters * (0.5 * (firstNormalFlux + secondNormalFlux) - 0.5 * rusanovWaveSpeed * (secondDepth - firstDepth));

        depthFluxes[firstIndex] -= volumeFluxCubicMetersPerSecond;
        depthFluxes[secondIndex] += volumeFluxCubicMetersPerSecond;

        const bool flowFromFirstToSecond = (volumeFluxCubicMetersPerSecond >= 0.0);
        const double upwindTemperature = flowFromFirstToSecond ? temperatures[firstIndex] : temperatures[secondIndex];
        const double enthalpyFlux = volumeFluxCubicMetersPerSecond * upwindTemperature;
        enthalpyFluxes[firstIndex] -= enthalpyFlux;
        enthalpyFluxes[secondIndex] += enthalpyFlux;

        const double firstHydrostaticPressure = pressures[firstIndex];
        const double secondHydrostaticPressure = pressures[secondIndex];
        const double normalMomentumFluxPerMeter =
            0.5 * (firstNormalFlux * firstNormalVelocity + firstHydrostaticPressure +
                   secondNormalFlux * secondNormalVelocity + secondHydrostaticPressure) -
            0.5 * rusanovWaveSpeed * (secondNormalFlux - firstNormalFlux);

        const double firstNetNormalFlux = (normalMomentumFluxPerMeter - firstHydrostaticPressure) * edge.edgeLengthMeters;
        const double secondNetNormalFlux = (normalMomentumFluxPerMeter - secondHydrostaticPressure) * edge.edgeLengthMeters;

        const double upwindTangentialX = flowFromFirstToSecond
            ? (firstVelocityX - firstTangent.coordinateX * firstNormalVelocity)
            : (secondVelocityX + secondTangent.coordinateX * secondNormalVelocity);
        const double upwindTangentialY = flowFromFirstToSecond
            ? (firstVelocityY - firstTangent.coordinateY * firstNormalVelocity)
            : (secondVelocityY + secondTangent.coordinateY * secondNormalVelocity);
        const double upwindTangentialZ = flowFromFirstToSecond
            ? (firstVelocityZ - firstTangent.coordinateZ * firstNormalVelocity)
            : (secondVelocityZ + secondTangent.coordinateZ * secondNormalVelocity);

        momentumFluxXs[firstIndex] -=
            firstNetNormalFlux * firstTangent.coordinateX + volumeFluxCubicMetersPerSecond * upwindTangentialX;
        momentumFluxYs[firstIndex] -=
            firstNetNormalFlux * firstTangent.coordinateY + volumeFluxCubicMetersPerSecond * upwindTangentialY;
        momentumFluxZs[firstIndex] -=
            firstNetNormalFlux * firstTangent.coordinateZ + volumeFluxCubicMetersPerSecond * upwindTangentialZ;

        momentumFluxXs[secondIndex] -=
            secondNetNormalFlux * secondTangent.coordinateX - volumeFluxCubicMetersPerSecond * upwindTangentialX;
        momentumFluxYs[secondIndex] -=
            secondNetNormalFlux * secondTangent.coordinateY - volumeFluxCubicMetersPerSecond * upwindTangentialY;
        momentumFluxZs[secondIndex] -=
            secondNetNormalFlux * secondTangent.coordinateZ - volumeFluxCubicMetersPerSecond * upwindTangentialZ;
    }

    const material::MaterialProperties magmaProperties =
        material::getMaterialProperties(material::MaterialIdentifier::SilicateMagma);
    const double inverseReferenceDensity = 1.0 / magmaProperties.referenceDensityKilogramsPerCubicMeter;
    const double dragCoefficient = configuration.turbulentBasalDragCoefficient;
    const double* inverseAreas = grid.cellInverseAreasPerSquareMeter.data();

    for (std::uint32_t cellIndex = 0; cellIndex < totalCellCount; ++cellIndex) {
        const double inverseArea = inverseAreas[cellIndex];
        const double depthRate = depthFluxes[cellIndex] * inverseArea;
        const double enthalpyRate = enthalpyFluxes[cellIndex] * inverseArea;

        const double previousTemperature = state.temperatureKelvin[cellIndex];
        const double updatedDepth = std::max(
            minimumSafeDepthMeters,
            state.magmaDepthMeters[cellIndex] + substepDeltaSeconds * depthRate
        );
        const double updatedDepthTemperature =
            state.depthTemperatureProduct[cellIndex] + substepDeltaSeconds * enthalpyRate;
        const double updatedTemperature = updatedDepthTemperature / updatedDepth;

        state.magmaDepthMeters[cellIndex] = updatedDepth;
        state.depthTemperatureProduct[cellIndex] = updatedDepthTemperature;
        state.temperatureKelvin[cellIndex] = updatedTemperature;
        state.depthRateMetersPerSecond[cellIndex] = depthRate;
        state.temperatureRateKelvinPerSecond[cellIndex] = (updatedTemperature - previousTemperature) * inverseSubstepSeconds;

        double updatedMomentumX =
            state.momentumComponentX[cellIndex] + substepDeltaSeconds * momentumFluxXs[cellIndex] * inverseArea;
        double updatedMomentumY =
            state.momentumComponentY[cellIndex] + substepDeltaSeconds * momentumFluxYs[cellIndex] * inverseArea;
        double updatedMomentumZ =
            state.momentumComponentZ[cellIndex] + substepDeltaSeconds * momentumFluxZs[cellIndex] * inverseArea;

        // Project onto tangent plane of spherical cell center.
        const math::Vector3Double& unitNormal = grid.cellDirections[cellIndex];
        const double normalProjection =
            updatedMomentumX * unitNormal.coordinateX +
            updatedMomentumY * unitNormal.coordinateY +
            updatedMomentumZ * unitNormal.coordinateZ;
        updatedMomentumX -= unitNormal.coordinateX * normalProjection;
        updatedMomentumY -= unitNormal.coordinateY * normalProjection;
        updatedMomentumZ -= unitNormal.coordinateZ * normalProjection;

        // Unconditionally stable implicit drag (Giordano, Russell & Dingwell 2008 + basal turbulent drag).
        const double viscosityPascalSeconds = material::computeSilicateMeltViscosityPascalSeconds(updatedTemperature);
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

        state.momentumComponentX[cellIndex] = updatedMomentumX * dampingScale;
        state.momentumComponentY[cellIndex] = updatedMomentumY * dampingScale;
        state.momentumComponentZ[cellIndex] = updatedMomentumZ * dampingScale;
    }

    state.elapsedTimeSeconds += substepDeltaSeconds;
    state.completedStepCount += 1ULL;
}

} // namespace

PlanetStepMetrics advancePlanetMagmaOcean(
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

        executeSingleMagmaSubstep(grid, configuration, state, substepDeltaSeconds);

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

} // namespace derivean::simulation::planet
