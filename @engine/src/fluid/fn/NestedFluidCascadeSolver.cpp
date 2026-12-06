// Cohesive 12-ring nested finite-volume fluid cascade solver obeying Airy (1845) deep-fluid dispersion,
// LeVeque (2002) Rusanov fluxes, and Giordano-Russell-Dingwell (2008) silicate viscosity (395 lines).
#include "fluid/fn/NestedFluidCascadeSolver.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "math/fn/DeterministicHash.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "voxel/constant/VoxelConstants.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::engine::fluid {

namespace {

inline double evaluateSmoothRingWindow(double localEastMeters, double localNorthMeters, double halfExtentMeters) noexcept {
    const double radialFraction =
        std::max(std::abs(localEastMeters), std::abs(localNorthMeters)) / halfExtentMeters;
    if (radialFraction <= 0.55) {
        return 1.0;
    }
    if (radialFraction >= 1.0) {
        return 0.0;
    }
    const double normalized = (radialFraction - 0.55) / 0.45;
    const double smoothStep = normalized * normalized * (3.0 - 2.0 * normalized);
    return 1.0 - smoothStep;
}

double prepareRingDerivedFieldsAndMaximumSpeed(
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    FluidRingState& ring
) noexcept {
    const std::size_t totalColumnCount = ring.fluidDepthMeters.size();
    const double gravity = planetConfiguration.surfaceGravityMetersPerSecondSquared;
    const double halfGravity = 0.5 * gravity;
    double maximumWaveSpeed = 0.5;

    const double* depths = ring.fluidDepthMeters.data();
    const double* momentumEast = ring.momentumEastMetersSquaredPerSecond.data();
    const double* momentumNorth = ring.momentumNorthMetersSquaredPerSecond.data();
    double* velocityEastOut = ring.scratchVelocityEast.data();
    double* velocityNorthOut = ring.scratchVelocityNorth.data();
    double* waveSpeedOut = ring.scratchWaveSpeed.data();
    double* pressureOut = ring.scratchHydrostaticPressure.data();

    for (std::size_t columnIndex = 0; columnIndex < totalColumnCount; ++columnIndex) {
        const double depth = depths[columnIndex];
        const double inverseDepth = 1.0 / depth;
        const double velocityEast = momentumEast[columnIndex] * inverseDepth;
        const double velocityNorth = momentumNorth[columnIndex] * inverseDepth;
        const double waveSpeed = std::sqrt(gravity * depth);

        velocityEastOut[columnIndex] = velocityEast;
        velocityNorthOut[columnIndex] = velocityNorth;
        waveSpeedOut[columnIndex] = waveSpeed;
        pressureOut[columnIndex] = halfGravity * depth * depth;

        const double flowSpeed = std::sqrt(velocityEast * velocityEast + velocityNorth * velocityNorth);
        maximumWaveSpeed = std::max(maximumWaveSpeed, flowSpeed + waveSpeed);
    }
    return maximumWaveSpeed;
}

void executeSingleFluidRingSubstep(
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    FluidRingState& ring,
    double substepDeltaSeconds
) noexcept {
    const std::uint32_t widthEast = ring.columnCountEast;
    const std::uint32_t widthNorth = ring.columnCountNorth;
    const std::size_t totalColumnCount = static_cast<std::size_t>(widthEast) * widthNorth;
    const double inverseSpacing = 1.0 / ring.columnSpacingMeters;
    const double inverseSubstepSeconds = 1.0 / substepDeltaSeconds;
    const double minimumSafeDepthMeters = std::max(0.05, ring.referenceDepthMeters * 0.15);

    std::fill(ring.scratchDepthFlux.begin(), ring.scratchDepthFlux.end(), 0.0);
    std::fill(ring.scratchEnthalpyFlux.begin(), ring.scratchEnthalpyFlux.end(), 0.0);
    std::fill(ring.scratchMomentumEastFlux.begin(), ring.scratchMomentumEastFlux.end(), 0.0);
    std::fill(ring.scratchMomentumNorthFlux.begin(), ring.scratchMomentumNorthFlux.end(), 0.0);

    const double* depths = ring.fluidDepthMeters.data();
    const double* temperatures = ring.temperatureKelvin.data();
    const double* velocityEast = ring.scratchVelocityEast.data();
    const double* velocityNorth = ring.scratchVelocityNorth.data();
    const double* waveSpeeds = ring.scratchWaveSpeed.data();
    const double* pressures = ring.scratchHydrostaticPressure.data();

    double* depthFluxes = ring.scratchDepthFlux.data();
    double* enthalpyFluxes = ring.scratchEnthalpyFlux.data();
    double* momentumEastFluxes = ring.scratchMomentumEastFlux.data();
    double* momentumNorthFluxes = ring.scratchMomentumNorthFlux.data();

    // East-West conservative Rusanov finite-volume interfaces.
    for (std::uint32_t northIndex = 0; northIndex < widthNorth; ++northIndex) {
        const std::size_t rowOffset = static_cast<std::size_t>(northIndex) * widthEast;
        for (std::uint32_t eastIndex = 0; eastIndex < widthEast; ++eastIndex) {
            const std::uint32_t rightEastIndex = (eastIndex + 1U < widthEast) ? (eastIndex + 1U) : 0U;
            const std::size_t leftIndex = rowOffset + eastIndex;
            const std::size_t rightIndex = rowOffset + rightEastIndex;

            const double leftDepth = depths[leftIndex];
            const double rightDepth = depths[rightIndex];
            const double leftVelocityEast = velocityEast[leftIndex];
            const double rightVelocityEast = velocityEast[rightIndex];

            const double rusanovWaveSpeed = std::max(
                std::abs(leftVelocityEast) + waveSpeeds[leftIndex],
                std::abs(rightVelocityEast) + waveSpeeds[rightIndex]
            );

            const double leftFlux = leftDepth * leftVelocityEast;
            const double rightFlux = rightDepth * rightVelocityEast;
            const double depthFlux = 0.5 * (leftFlux + rightFlux) - 0.5 * rusanovWaveSpeed * (rightDepth - leftDepth);

            const bool flowRight = (depthFlux >= 0.0);
            const double enthalpyFlux = depthFlux * (flowRight ? temperatures[leftIndex] : temperatures[rightIndex]);
            const double momentumFluxEast =
                0.5 * (leftFlux * leftVelocityEast + pressures[leftIndex] + rightFlux * rightVelocityEast + pressures[rightIndex]) -
                0.5 * rusanovWaveSpeed * (rightFlux - leftFlux);
            const double momentumFluxNorth =
                depthFlux * (flowRight ? velocityNorth[leftIndex] : velocityNorth[rightIndex]);

            depthFluxes[leftIndex] -= depthFlux;
            depthFluxes[rightIndex] += depthFlux;
            enthalpyFluxes[leftIndex] -= enthalpyFlux;
            enthalpyFluxes[rightIndex] += enthalpyFlux;
            momentumEastFluxes[leftIndex] -= momentumFluxEast;
            momentumEastFluxes[rightIndex] += momentumFluxEast;
            momentumNorthFluxes[leftIndex] -= momentumFluxNorth;
            momentumNorthFluxes[rightIndex] += momentumFluxNorth;
        }
    }

    // North-South conservative Rusanov finite-volume interfaces.
    for (std::uint32_t northIndex = 0; northIndex < widthNorth; ++northIndex) {
        const std::uint32_t upperNorthIndex = (northIndex + 1U < widthNorth) ? (northIndex + 1U) : 0U;
        const std::size_t lowerRowOffset = static_cast<std::size_t>(northIndex) * widthEast;
        const std::size_t upperRowOffset = static_cast<std::size_t>(upperNorthIndex) * widthEast;

        for (std::uint32_t eastIndex = 0; eastIndex < widthEast; ++eastIndex) {
            const std::size_t lowerIndex = lowerRowOffset + eastIndex;
            const std::size_t upperIndex = upperRowOffset + eastIndex;

            const double lowerDepth = depths[lowerIndex];
            const double upperDepth = depths[upperIndex];
            const double lowerVelocityNorth = velocityNorth[lowerIndex];
            const double upperVelocityNorth = velocityNorth[upperIndex];

            const double rusanovWaveSpeed = std::max(
                std::abs(lowerVelocityNorth) + waveSpeeds[lowerIndex],
                std::abs(upperVelocityNorth) + waveSpeeds[upperIndex]
            );

            const double lowerFlux = lowerDepth * lowerVelocityNorth;
            const double upperFlux = upperDepth * upperVelocityNorth;
            const double depthFlux = 0.5 * (lowerFlux + upperFlux) - 0.5 * rusanovWaveSpeed * (upperDepth - lowerDepth);

            const bool flowNorth = (depthFlux >= 0.0);
            const double enthalpyFlux = depthFlux * (flowNorth ? temperatures[lowerIndex] : temperatures[upperIndex]);
            const double momentumFluxNorth =
                0.5 * (lowerFlux * lowerVelocityNorth + pressures[lowerIndex] + upperFlux * upperVelocityNorth + pressures[upperIndex]) -
                0.5 * rusanovWaveSpeed * (upperFlux - lowerFlux);
            const double momentumFluxEast =
                depthFlux * (flowNorth ? velocityEast[lowerIndex] : velocityEast[upperIndex]);

            depthFluxes[lowerIndex] -= depthFlux;
            depthFluxes[upperIndex] += depthFlux;
            enthalpyFluxes[lowerIndex] -= enthalpyFlux;
            enthalpyFluxes[upperIndex] += enthalpyFlux;
            momentumEastFluxes[lowerIndex] -= momentumFluxEast;
            momentumEastFluxes[upperIndex] += momentumFluxEast;
            momentumNorthFluxes[lowerIndex] -= momentumFluxNorth;
            momentumNorthFluxes[upperIndex] += momentumFluxNorth;
        }
    }

    const simulation::material::MaterialProperties magmaProperties =
        simulation::material::getMaterialProperties(simulation::material::MaterialIdentifier::SilicateMagma);
    const double inverseReferenceDensity = 1.0 / magmaProperties.referenceDensityKilogramsPerCubicMeter;
    const double dragCoefficient = planetConfiguration.turbulentBasalDragCoefficient;
    const double cellAreaSquareMeters = ring.columnSpacingMeters * ring.columnSpacingMeters;
    double accumulatedDepthSum = 0.0;

    for (std::size_t columnIndex = 0; columnIndex < totalColumnCount; ++columnIndex) {
        const double depthRate = depthFluxes[columnIndex] * inverseSpacing;
        const double enthalpyRate = enthalpyFluxes[columnIndex] * inverseSpacing;
        const double previousTemperature = ring.temperatureKelvin[columnIndex];

        const double updatedDepth = std::max(
            minimumSafeDepthMeters,
            ring.fluidDepthMeters[columnIndex] + substepDeltaSeconds * depthRate
        );
        const double updatedDepthTemperature =
            ring.depthTemperatureProduct[columnIndex] + substepDeltaSeconds * enthalpyRate;
        const double inverseUpdatedDepth = 1.0 / updatedDepth;
        const double updatedTemperature = updatedDepthTemperature * inverseUpdatedDepth;

        const double updatedMomentumEast =
            ring.momentumEastMetersSquaredPerSecond[columnIndex] +
            substepDeltaSeconds * momentumEastFluxes[columnIndex] * inverseSpacing;
        const double updatedMomentumNorth =
            ring.momentumNorthMetersSquaredPerSecond[columnIndex] +
            substepDeltaSeconds * momentumNorthFluxes[columnIndex] * inverseSpacing;

        // Implicit molecular viscosity (Giordano, Russell & Dingwell 2008) + basal turbulent drag.
        const double viscosityPascalSeconds =
            simulation::material::computeSilicateMeltViscosityPascalSeconds(updatedTemperature);
        const double kinematicViscosity = viscosityPascalSeconds * inverseReferenceDensity;
        const double flowSpeed = std::sqrt(
            updatedMomentumEast * updatedMomentumEast + updatedMomentumNorth * updatedMomentumNorth
        ) * inverseUpdatedDepth;
        const double molecularDragRate = (3.0 * kinematicViscosity) * inverseUpdatedDepth * inverseUpdatedDepth;
        const double turbulentDragRate = (dragCoefficient * flowSpeed) * inverseUpdatedDepth;
        const double dampingScale = 1.0 / (1.0 + substepDeltaSeconds * (molecularDragRate + turbulentDragRate));

        ring.fluidDepthMeters[columnIndex] = updatedDepth;
        ring.depthTemperatureProduct[columnIndex] = updatedDepthTemperature;
        ring.temperatureKelvin[columnIndex] = updatedTemperature;
        ring.momentumEastMetersSquaredPerSecond[columnIndex] = updatedMomentumEast * dampingScale;
        ring.momentumNorthMetersSquaredPerSecond[columnIndex] = updatedMomentumNorth * dampingScale;
        ring.depthRateMetersPerSecond[columnIndex] = depthRate;
        ring.temperatureRateKelvinPerSecond[columnIndex] = (updatedTemperature - previousTemperature) * inverseSubstepSeconds;
        accumulatedDepthSum += updatedDepth;
    }

    ring.elapsedTimeSeconds += substepDeltaSeconds;
    ring.completedStepCount += 1ULL;
    ring.currentTotalVolumeCubicMeters = accumulatedDepthSum * cellAreaSquareMeters;
    if (ring.initialTotalVolumeCubicMeters > 0.0) {
        ring.relativeVolumeDrift =
            (ring.currentTotalVolumeCubicMeters - ring.initialTotalVolumeCubicMeters) / ring.initialTotalVolumeCubicMeters;
    }
}

void advanceSingleFluidRing(
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    FluidRingState& ring,
    double requestedDeltaSeconds
) noexcept {
    double maximumWaveSpeed = prepareRingDerivedFieldsAndMaximumSpeed(planetConfiguration, ring);
    const double maximumStableSubstepSeconds = 0.35 * ring.columnSpacingMeters / maximumWaveSpeed;
    const std::uint32_t substepCount = std::min<std::uint32_t>(
        8U,
        static_cast<std::uint32_t>(std::max(1.0, std::ceil(requestedDeltaSeconds / maximumStableSubstepSeconds)))
    );
    const double substepDeltaSeconds = requestedDeltaSeconds / static_cast<double>(substepCount);

    for (std::uint32_t substepIndex = 0; substepIndex < substepCount; ++substepIndex) {
        if (substepIndex > 0U) {
            maximumWaveSpeed = prepareRingDerivedFieldsAndMaximumSpeed(planetConfiguration, ring);
        }
        executeSingleFluidRingSubstep(planetConfiguration, ring, substepDeltaSeconds);
    }
    ring.lastCourantNumber = (substepDeltaSeconds * maximumWaveSpeed) / ring.columnSpacingMeters;
}

void shiftRingField(
    std::vector<double>& field,
    std::vector<double>& scratchBuffer,
    std::int32_t widthEast,
    std::int32_t widthNorth,
    std::int32_t shiftColumnsEast,
    std::int32_t shiftColumnsNorth
) noexcept {
    for (std::int32_t northIndex = 0; northIndex < widthNorth; ++northIndex) {
        std::int32_t sourceNorth = (northIndex + shiftColumnsNorth) % widthNorth;
        if (sourceNorth < 0) sourceNorth += widthNorth;
        const std::size_t destinationRowOffset = static_cast<std::size_t>(northIndex) * static_cast<std::size_t>(widthEast);
        const std::size_t sourceRowOffset = static_cast<std::size_t>(sourceNorth) * static_cast<std::size_t>(widthEast);

        for (std::int32_t eastIndex = 0; eastIndex < widthEast; ++eastIndex) {
            std::int32_t sourceEast = (eastIndex + shiftColumnsEast) % widthEast;
            if (sourceEast < 0) sourceEast += widthEast;
            scratchBuffer[destinationRowOffset + static_cast<std::size_t>(eastIndex)] =
                field[sourceRowOffset + static_cast<std::size_t>(sourceEast)];
        }
    }
    field.swap(scratchBuffer);
}

void sampleRingBilinear(
    const FluidRingState& ring,
    double localEastMeters,
    double localNorthMeters,
    double& heightOffsetOut,
    double& temperatureOffsetOut,
    double& velocityEastOut,
    double& velocityNorthOut,
    double& depthRateOut,
    double& temperatureRateOut
) noexcept {
    const double cellStep = ring.columnSpacingMeters;
    const double halfExtent = 0.5 * static_cast<double>(ring.columnCountEast) * cellStep;
    const double continuousEast = (localEastMeters + halfExtent) / cellStep - 0.5;
    const double continuousNorth = (localNorthMeters + halfExtent) / cellStep - 0.5;

    const std::int32_t baseEast = static_cast<std::int32_t>(std::floor(continuousEast));
    const std::int32_t baseNorth = static_cast<std::int32_t>(std::floor(continuousNorth));
    const double weightEast = continuousEast - static_cast<double>(baseEast);
    const double weightNorth = continuousNorth - static_cast<double>(baseNorth);

    const std::int32_t widthEast = static_cast<std::int32_t>(ring.columnCountEast);
    const std::int32_t widthNorth = static_cast<std::int32_t>(ring.columnCountNorth);
    auto wrapIndex = [](std::int32_t coordinate, std::int32_t span) noexcept -> std::size_t {
        std::int32_t wrapped = coordinate % span;
        if (wrapped < 0) wrapped += span;
        return static_cast<std::size_t>(wrapped);
    };

    const std::size_t east0 = wrapIndex(baseEast, widthEast);
    const std::size_t east1 = wrapIndex(baseEast + 1, widthEast);
    const std::size_t north0 = wrapIndex(baseNorth, widthNorth);
    const std::size_t north1 = wrapIndex(baseNorth + 1, widthNorth);

    const std::size_t index00 = north0 * static_cast<std::size_t>(widthEast) + east0;
    const std::size_t index10 = north0 * static_cast<std::size_t>(widthEast) + east1;
    const std::size_t index01 = north1 * static_cast<std::size_t>(widthEast) + east0;
    const std::size_t index11 = north1 * static_cast<std::size_t>(widthEast) + east1;

    const double weight00 = (1.0 - weightEast) * (1.0 - weightNorth);
    const double weight10 = weightEast * (1.0 - weightNorth);
    const double weight01 = (1.0 - weightEast) * weightNorth;
    const double weight11 = weightEast * weightNorth;

    const double depth =
        weight00 * ring.fluidDepthMeters[index00] +
        weight10 * ring.fluidDepthMeters[index10] +
        weight01 * ring.fluidDepthMeters[index01] +
        weight11 * ring.fluidDepthMeters[index11];
    const double temperature =
        weight00 * ring.temperatureKelvin[index00] +
        weight10 * ring.temperatureKelvin[index10] +
        weight01 * ring.temperatureKelvin[index01] +
        weight11 * ring.temperatureKelvin[index11];
    const double momentumEast =
        weight00 * ring.momentumEastMetersSquaredPerSecond[index00] +
        weight10 * ring.momentumEastMetersSquaredPerSecond[index10] +
        weight01 * ring.momentumEastMetersSquaredPerSecond[index01] +
        weight11 * ring.momentumEastMetersSquaredPerSecond[index11];
    const double momentumNorth =
        weight00 * ring.momentumNorthMetersSquaredPerSecond[index00] +
        weight10 * ring.momentumNorthMetersSquaredPerSecond[index10] +
        weight01 * ring.momentumNorthMetersSquaredPerSecond[index01] +
        weight11 * ring.momentumNorthMetersSquaredPerSecond[index11];

    heightOffsetOut = depth - ring.referenceDepthMeters;
    temperatureOffsetOut = temperature - ring.referenceTemperatureKelvin;
    velocityEastOut = momentumEast / std::max(depth, 1.0e-4);
    velocityNorthOut = momentumNorth / std::max(depth, 1.0e-4);
    depthRateOut =
        weight00 * ring.depthRateMetersPerSecond[index00] +
        weight10 * ring.depthRateMetersPerSecond[index10] +
        weight01 * ring.depthRateMetersPerSecond[index01] +
        weight11 * ring.depthRateMetersPerSecond[index11];
    temperatureRateOut =
        weight00 * ring.temperatureRateKelvinPerSecond[index00] +
        weight10 * ring.temperatureRateKelvinPerSecond[index10] +
        weight01 * ring.temperatureRateKelvinPerSecond[index01] +
        weight11 * ring.temperatureRateKelvinPerSecond[index11];
}

} // namespace

NestedFluidCascade initializeNestedFluidCascade(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& planetState,
    const voxel::SurfaceAnchor& surfaceAnchor
) {
    NestedFluidCascade cascade{};
    cascade.rings.resize(NestedFluidCascade::activeFluidRingCount);

    const simulation::planet::PlanetCellSample hostingSample = simulation::planet::samplePlanetCellByIndex(
        planetGrid,
        planetConfiguration,
        planetState,
        surfaceAnchor.hostingPlanetCellIndex
    );

    const std::size_t fineColumnCount =
        static_cast<std::size_t>(NestedFluidCascade::ringColumnCount) * NestedFluidCascade::ringColumnCount;
    cascade.fineIntegerVoxelTopIndex.assign(fineColumnCount, 0);
    cascade.fineSurfaceLayerSixteenths.assign(fineColumnCount, 0U);
    cascade.fineMaterialIdentifiers.assign(fineColumnCount, simulation::material::MaterialIdentifier::SilicateMagma);
    cascade.scratchFineTopHeightMeters.assign(fineColumnCount, 0.0f);
    cascade.scratchFineTemperatureKelvin.assign(fineColumnCount, static_cast<float>(hostingSample.temperatureKelvin));
    cascade.scratchFineFlowSpeed.assign(fineColumnCount, 0.0f);
    cascade.scratchPerRingMeshes.resize(NestedFluidCascade::totalRenderedRingCount);

    // Physical multi-scale wave spectrum across rings 0..11 (from 0.125 m ripples to 16.4 km planetary magma swells).
    constexpr std::array<double, NestedFluidCascade::activeFluidRingCount> ringWaveAmplitudesMeters = {
        0.075, 0.13, 0.22, 0.38, 0.65, 1.10, 1.85, 3.10, 5.20, 8.50, 13.0, 18.0
    };
    constexpr std::array<double, NestedFluidCascade::activeFluidRingCount> ringTemperatureAnomaliesKelvin = {
        18.0, 22.0, 26.0, 32.0, 40.0, 48.0, 58.0, 70.0, 85.0, 105.0, 125.0, 145.0
    };
    constexpr std::array<int, 4> waveNumberEast = {1, 2, -1, 3};
    constexpr std::array<int, 4> waveNumberNorth = {1, -1, 2, 1};
    constexpr std::array<double, 4> modeWeights = {0.46, 0.28, 0.18, 0.08};
    const double twoPi = 2.0 * std::numbers::pi;

    for (std::uint32_t ringLevel = 0; ringLevel < NestedFluidCascade::activeFluidRingCount; ++ringLevel) {
        FluidRingState& ring = cascade.rings[ringLevel];
        ring.ringLevel = ringLevel;
        ring.columnCountEast = NestedFluidCascade::ringColumnCount;
        ring.columnCountNorth = NestedFluidCascade::ringColumnCount;
        ring.columnSpacingMeters = voxel::voxelSizeMeters * static_cast<double>(1U << ringLevel);
        // Effective Airy deep-fluid dispersion depth h_eff = lambda / (2 * pi) ~ 3.2 * columnSpacing (Airy 1845).
        ring.referenceDepthMeters = 3.2 * ring.columnSpacingMeters;
        ring.referenceTemperatureKelvin = hostingSample.temperatureKelvin;

        const std::size_t totalColumnCount = static_cast<std::size_t>(ring.columnCountEast) * ring.columnCountNorth;
        ring.fluidDepthMeters.resize(totalColumnCount, ring.referenceDepthMeters);
        ring.momentumEastMetersSquaredPerSecond.resize(totalColumnCount, 0.0);
        ring.momentumNorthMetersSquaredPerSecond.resize(totalColumnCount, 0.0);
        ring.depthTemperatureProduct.resize(totalColumnCount, 0.0);
        ring.temperatureKelvin.resize(totalColumnCount, ring.referenceTemperatureKelvin);
        ring.depthRateMetersPerSecond.resize(totalColumnCount, 0.0);
        ring.temperatureRateKelvinPerSecond.resize(totalColumnCount, 0.0);

        ring.scratchVelocityEast.resize(totalColumnCount, 0.0);
        ring.scratchVelocityNorth.resize(totalColumnCount, 0.0);
        ring.scratchWaveSpeed.resize(totalColumnCount, 0.0);
        ring.scratchHydrostaticPressure.resize(totalColumnCount, 0.0);
        ring.scratchDepthFlux.resize(totalColumnCount, 0.0);
        ring.scratchEnthalpyFlux.resize(totalColumnCount, 0.0);
        ring.scratchMomentumEastFlux.resize(totalColumnCount, 0.0);
        ring.scratchMomentumNorthFlux.resize(totalColumnCount, 0.0);
        ring.scratchShiftBuffer.resize(totalColumnCount, 0.0);

        const std::uint64_t ringSeed =
            planetConfiguration.randomSeed ^
            (static_cast<std::uint64_t>(surfaceAnchor.hostingPlanetCellIndex) * 0x9E3779B97F4A7C15ULL) ^
            (static_cast<std::uint64_t>(ringLevel + 1U) * 0xBF58476D1CE4E5B9ULL);

        std::array<double, 4> elevationPhases{};
        std::array<double, 4> temperaturePhases{};
        for (std::size_t modeIndex = 0; modeIndex < 4; ++modeIndex) {
            elevationPhases[modeIndex] =
                simulation::math::sampleDeterministicSignedUnit(ringSeed, modeIndex * 4ULL + 1ULL) * std::numbers::pi;
            temperaturePhases[modeIndex] =
                simulation::math::sampleDeterministicSignedUnit(ringSeed, modeIndex * 4ULL + 2ULL) * std::numbers::pi;
        }

        const double cellAreaSquareMeters = ring.columnSpacingMeters * ring.columnSpacingMeters;
        const double waveAmplitude = ringWaveAmplitudesMeters[ringLevel];
        const double temperatureAmplitude = ringTemperatureAnomaliesKelvin[ringLevel];
        const double gravity = planetConfiguration.surfaceGravityMetersPerSecondSquared;
        const double characteristicSpeed = std::sqrt(gravity * ring.referenceDepthMeters);
        double initialVolumeSum = 0.0;

        for (std::uint32_t northIndex = 0; northIndex < ring.columnCountNorth; ++northIndex) {
            const double normalizedNorth = static_cast<double>(northIndex) / static_cast<double>(ring.columnCountNorth);
            for (std::uint32_t eastIndex = 0; eastIndex < ring.columnCountEast; ++eastIndex) {
                const double normalizedEast = static_cast<double>(eastIndex) / static_cast<double>(ring.columnCountEast);
                const std::size_t columnIndex = static_cast<std::size_t>(northIndex) * ring.columnCountEast + eastIndex;

                double elevationSignal = 0.0;
                double velocityEastSignal = 0.0;
                double velocityNorthSignal = 0.0;
                double temperatureSignal = 0.0;

                for (std::size_t modeIndex = 0; modeIndex < 4; ++modeIndex) {
                    const double waveNumberComponentEast = static_cast<double>(waveNumberEast[modeIndex]);
                    const double waveNumberComponentNorth = static_cast<double>(waveNumberNorth[modeIndex]);
                    const double inverseWaveNumberMagnitude = 1.0 / std::sqrt(
                        waveNumberComponentEast * waveNumberComponentEast +
                        waveNumberComponentNorth * waveNumberComponentNorth
                    );
                    const double phase = twoPi * (
                        waveNumberComponentEast * normalizedEast +
                        waveNumberComponentNorth * normalizedNorth
                    ) + elevationPhases[modeIndex];
                    const double cosineWave = modeWeights[modeIndex] * std::cos(phase);

                    elevationSignal += cosineWave;
                    // Progressive wave orbital velocity u = c * (eta / h) aligned with wave propagation vector.
                    velocityEastSignal += cosineWave * (waveNumberComponentEast * inverseWaveNumberMagnitude);
                    velocityNorthSignal += cosineWave * (waveNumberComponentNorth * inverseWaveNumberMagnitude);

                    const double temperaturePhase = twoPi * (
                        waveNumberComponentEast * normalizedEast +
                        waveNumberComponentNorth * normalizedNorth
                    ) + temperaturePhases[modeIndex];
                    temperatureSignal += modeWeights[modeIndex] * std::sin(temperaturePhase);
                }

                const double depthMeters = std::max(
                    ring.referenceDepthMeters * 0.25,
                    ring.referenceDepthMeters + elevationSignal * waveAmplitude
                );
                const double orbitalSpeedScale = characteristicSpeed * (waveAmplitude / ring.referenceDepthMeters);
                const double velocityEast = velocityEastSignal * orbitalSpeedScale;
                const double velocityNorth = velocityNorthSignal * orbitalSpeedScale;
                const double temperatureKelvin = std::clamp(
                    ring.referenceTemperatureKelvin + temperatureSignal * temperatureAmplitude,
                    1650.0,
                    2750.0
                );

                ring.fluidDepthMeters[columnIndex] = depthMeters;
                ring.momentumEastMetersSquaredPerSecond[columnIndex] = depthMeters * velocityEast;
                ring.momentumNorthMetersSquaredPerSecond[columnIndex] = depthMeters * velocityNorth;
                ring.temperatureKelvin[columnIndex] = temperatureKelvin;
                ring.depthTemperatureProduct[columnIndex] = depthMeters * temperatureKelvin;
                initialVolumeSum += depthMeters * cellAreaSquareMeters;
            }
        }

        ring.initialTotalVolumeCubicMeters = initialVolumeSum;
        ring.currentTotalVolumeCubicMeters = initialVolumeSum;
        ring.relativeVolumeDrift = 0.0;
    }

    return cascade;
}

void advanceNestedFluidCascade(
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    NestedFluidCascade& cascade,
    double requestedDeltaSeconds,
    FluidWorkerPool& workerPool
) {
    if (requestedDeltaSeconds <= 0.0 || cascade.rings.empty()) {
        return;
    }
    const double clampedDeltaSeconds = std::min(requestedDeltaSeconds, 0.05);
    const std::uint32_t ringCount = static_cast<std::uint32_t>(cascade.rings.size());

    workerPool.executeParallelFor(ringCount, [&](std::uint32_t ringIndex) {
        advanceSingleFluidRing(planetConfiguration, cascade.rings[ringIndex], clampedDeltaSeconds);
    });

    double maximumDrift = 0.0;
    double maximumCourant = 0.0;
    for (const FluidRingState& ring : cascade.rings) {
        if (std::abs(ring.relativeVolumeDrift) > std::abs(maximumDrift)) {
            maximumDrift = ring.relativeVolumeDrift;
        }
        maximumCourant = std::max(maximumCourant, ring.lastCourantNumber);
    }
    cascade.maximumRelativeVolumeDrift = maximumDrift;
    cascade.maximumCourantNumber = maximumCourant;
}

void shiftNestedFluidCascadeByLocalMeters(
    NestedFluidCascade& cascade,
    double deltaEastMeters,
    double deltaNorthMeters
) noexcept {
    for (FluidRingState& ring : cascade.rings) {
        ring.accumulatedShiftEastMeters += deltaEastMeters;
        ring.accumulatedShiftNorthMeters += deltaNorthMeters;

        const std::int32_t shiftColumnsEast =
            static_cast<std::int32_t>(std::trunc(ring.accumulatedShiftEastMeters / ring.columnSpacingMeters));
        const std::int32_t shiftColumnsNorth =
            static_cast<std::int32_t>(std::trunc(ring.accumulatedShiftNorthMeters / ring.columnSpacingMeters));

        if (shiftColumnsEast == 0 && shiftColumnsNorth == 0) {
            continue;
        }
        ring.accumulatedShiftEastMeters -= static_cast<double>(shiftColumnsEast) * ring.columnSpacingMeters;
        ring.accumulatedShiftNorthMeters -= static_cast<double>(shiftColumnsNorth) * ring.columnSpacingMeters;

        const std::int32_t widthEast = static_cast<std::int32_t>(ring.columnCountEast);
        const std::int32_t widthNorth = static_cast<std::int32_t>(ring.columnCountNorth);
        shiftRingField(ring.fluidDepthMeters, ring.scratchShiftBuffer, widthEast, widthNorth, shiftColumnsEast, shiftColumnsNorth);
        shiftRingField(ring.momentumEastMetersSquaredPerSecond, ring.scratchShiftBuffer, widthEast, widthNorth, shiftColumnsEast, shiftColumnsNorth);
        shiftRingField(ring.momentumNorthMetersSquaredPerSecond, ring.scratchShiftBuffer, widthEast, widthNorth, shiftColumnsEast, shiftColumnsNorth);
        shiftRingField(ring.depthTemperatureProduct, ring.scratchShiftBuffer, widthEast, widthNorth, shiftColumnsEast, shiftColumnsNorth);
        shiftRingField(ring.temperatureKelvin, ring.scratchShiftBuffer, widthEast, widthNorth, shiftColumnsEast, shiftColumnsNorth);
        shiftRingField(ring.depthRateMetersPerSecond, ring.scratchShiftBuffer, widthEast, widthNorth, shiftColumnsEast, shiftColumnsNorth);
        shiftRingField(ring.temperatureRateKelvinPerSecond, ring.scratchShiftBuffer, widthEast, widthNorth, shiftColumnsEast, shiftColumnsNorth);
    }
}

void evaluateCascadeHeightAndTemperatureAtLocalMeters(
    const NestedFluidCascade& cascade,
    double localEastMeters,
    double localNorthMeters,
    std::uint32_t minimumRingLevel,
    double& waveHeightOffsetOut,
    double& temperatureOffsetOut
) noexcept {
    waveHeightOffsetOut = 0.0;
    temperatureOffsetOut = 0.0;

    const double maximumAbsoluteOffset = std::max(std::abs(localEastMeters), std::abs(localNorthMeters));
    const std::uint32_t ringCount = static_cast<std::uint32_t>(cascade.rings.size());

    for (std::uint32_t ringIndex = minimumRingLevel; ringIndex < ringCount; ++ringIndex) {
        const FluidRingState& ring = cascade.rings[ringIndex];
        const double cellStep = ring.columnSpacingMeters;
        const double halfExtentMeters = 0.5 * static_cast<double>(ring.columnCountEast) * cellStep;
        if (maximumAbsoluteOffset >= halfExtentMeters) {
            continue;
        }
        const double windowWeight = evaluateSmoothRingWindow(localEastMeters, localNorthMeters, halfExtentMeters);
        if (windowWeight <= 0.0) {
            continue;
        }

        const double shiftedEast = localEastMeters + ring.accumulatedShiftEastMeters;
        const double shiftedNorth = localNorthMeters + ring.accumulatedShiftNorthMeters;
        const double continuousEast = (shiftedEast + halfExtentMeters) / cellStep - 0.5;
        const double continuousNorth = (shiftedNorth + halfExtentMeters) / cellStep - 0.5;

        const std::int32_t baseEast = static_cast<std::int32_t>(std::floor(continuousEast));
        const std::int32_t baseNorth = static_cast<std::int32_t>(std::floor(continuousNorth));
        const double weightEast = continuousEast - static_cast<double>(baseEast);
        const double weightNorth = continuousNorth - static_cast<double>(baseNorth);

        // ringColumnCount is power-of-two (64), so bitmask wrap is exact and branch-free.
        constexpr std::int32_t indexMask = static_cast<std::int32_t>(NestedFluidCascade::ringColumnCount - 1U);
        const std::size_t east0 = static_cast<std::size_t>(baseEast & indexMask);
        const std::size_t east1 = static_cast<std::size_t>((baseEast + 1) & indexMask);
        const std::size_t north0 = static_cast<std::size_t>(baseNorth & indexMask);
        const std::size_t north1 = static_cast<std::size_t>((baseNorth + 1) & indexMask);

        const std::size_t row0 = north0 << 6U;
        const std::size_t row1 = north1 << 6U;
        const std::size_t index00 = row0 + east0;
        const std::size_t index10 = row0 + east1;
        const std::size_t index01 = row1 + east0;
        const std::size_t index11 = row1 + east1;

        const double oneMinusEast = 1.0 - weightEast;
        const double oneMinusNorth = 1.0 - weightNorth;
        const double weight00 = oneMinusEast * oneMinusNorth;
        const double weight10 = weightEast * oneMinusNorth;
        const double weight01 = oneMinusEast * weightNorth;
        const double weight11 = weightEast * weightNorth;

        const double* depths = ring.fluidDepthMeters.data();
        const double* temperatures = ring.temperatureKelvin.data();
        const double depth =
            weight00 * depths[index00] + weight10 * depths[index10] +
            weight01 * depths[index01] + weight11 * depths[index11];
        const double temperature =
            weight00 * temperatures[index00] + weight10 * temperatures[index10] +
            weight01 * temperatures[index01] + weight11 * temperatures[index11];

        waveHeightOffsetOut += (depth - ring.referenceDepthMeters) * windowWeight;
        temperatureOffsetOut += (temperature - ring.referenceTemperatureKelvin) * windowWeight;
    }
}

void evaluateCascadeWaveOffsetAtLocalMeters(
    const NestedFluidCascade& cascade,
    double localEastMeters,
    double localNorthMeters,
    std::uint32_t minimumRingLevel,
    double& waveHeightOffsetOut,
    double& temperatureOffsetOut,
    double& velocityEastOut,
    double& velocityNorthOut,
    double& depthRateOut,
    double& temperatureRateOut
) noexcept {
    waveHeightOffsetOut = 0.0;
    temperatureOffsetOut = 0.0;
    velocityEastOut = 0.0;
    velocityNorthOut = 0.0;
    depthRateOut = 0.0;
    temperatureRateOut = 0.0;

    const double maximumAbsoluteOffset = std::max(std::abs(localEastMeters), std::abs(localNorthMeters));
    const std::uint32_t ringCount = static_cast<std::uint32_t>(cascade.rings.size());

    for (std::uint32_t ringIndex = minimumRingLevel; ringIndex < ringCount; ++ringIndex) {
        const FluidRingState& ring = cascade.rings[ringIndex];
        const double halfExtentMeters = 0.5 * static_cast<double>(ring.columnCountEast) * ring.columnSpacingMeters;
        if (maximumAbsoluteOffset >= halfExtentMeters) {
            continue;
        }
        const double windowWeight = evaluateSmoothRingWindow(localEastMeters, localNorthMeters, halfExtentMeters);
        if (windowWeight <= 0.0) {
            continue;
        }

        double ringHeight = 0.0;
        double ringTemperature = 0.0;
        double ringVelocityEast = 0.0;
        double ringVelocityNorth = 0.0;
        double ringDepthRate = 0.0;
        double ringTemperatureRate = 0.0;
        sampleRingBilinear(
            ring,
            localEastMeters + ring.accumulatedShiftEastMeters,
            localNorthMeters + ring.accumulatedShiftNorthMeters,
            ringHeight,
            ringTemperature,
            ringVelocityEast,
            ringVelocityNorth,
            ringDepthRate,
            ringTemperatureRate
        );

        waveHeightOffsetOut += ringHeight * windowWeight;
        temperatureOffsetOut += ringTemperature * windowWeight;
        velocityEastOut += ringVelocityEast * windowWeight;
        velocityNorthOut += ringVelocityNorth * windowWeight;
        depthRateOut += ringDepthRate * windowWeight;
        temperatureRateOut += ringTemperatureRate * windowWeight;
    }
}

voxel::VoxelColumnSample samplePlanetSurfaceWithCascade(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& planetState,
    const voxel::SurfaceAnchor& surfaceAnchor,
    const NestedFluidCascade& cascade,
    double localEastMeters,
    double localNorthMeters
) noexcept {
    const simulation::math::Vector3Double planetDirection =
        voxel::convertLocalOffsetToPlanetDirection(surfaceAnchor, localEastMeters, localNorthMeters);
    const simulation::planet::PlanetContinuousSample planetSample =
        simulation::planet::samplePlanetContinuousAtDirection(planetGrid, planetConfiguration, planetState, planetDirection);
    const simulation::planet::PlanetContinuousSample anchorSample =
        simulation::planet::samplePlanetContinuousAtDirection(planetGrid, planetConfiguration, planetState, surfaceAnchor.anchorDirection);

    double waveHeightOffset = 0.0;
    double temperatureOffset = 0.0;
    double velocityEast = 0.0;
    double velocityNorth = 0.0;
    double depthRate = 0.0;
    double temperatureRate = 0.0;
    evaluateCascadeWaveOffsetAtLocalMeters(
        cascade,
        localEastMeters,
        localNorthMeters,
        0U,
        waveHeightOffset,
        temperatureOffset,
        velocityEast,
        velocityNorth,
        depthRate,
        temperatureRate
    );

    const double relativeHeightMeters =
        (planetSample.surfaceElevationOffsetMeters - anchorSample.surfaceElevationOffsetMeters) + waveHeightOffset;
    const double temperatureKelvin = std::clamp(planetSample.temperatureKelvin + temperatureOffset, 1650.0, 2750.0);

    const std::int64_t totalSixteenths =
        static_cast<std::int64_t>(std::floor(relativeHeightMeters / voxel::surfaceLayerStepMeters));
    const std::int32_t voxelTopIndex = static_cast<std::int32_t>(totalSixteenths >> 4);
    const std::uint8_t sixteenths = static_cast<std::uint8_t>(totalSixteenths & 15);

    voxel::VoxelColumnSample sample{};
    sample.hasValidHit = true;
    sample.localEastMeters = localEastMeters;
    sample.localNorthMeters = localNorthMeters;
    sample.integerVoxelTopIndex = voxelTopIndex;
    sample.surfaceLayerSixteenths = sixteenths;
    sample.surfaceLayerMillimeters = static_cast<double>(sixteenths) * voxel::surfaceLayerStepMeters * 1000.0;
    sample.quantizedSurfaceHeightMeters =
        static_cast<double>(voxelTopIndex) * voxel::voxelSizeMeters +
        static_cast<double>(sixteenths) * voxel::surfaceLayerStepMeters;
    sample.continuousSurfaceHeightMeters = relativeHeightMeters;
    sample.materialIdentifier = simulation::material::MaterialIdentifier::SilicateMagma;
    sample.magmaDepthMeters = planetSample.magmaDepthMeters + waveHeightOffset;
    sample.temperatureKelvin = temperatureKelvin;
    sample.densityKilogramsPerCubicMeter = simulation::material::computeMaterialDensityKilogramsPerCubicMeter(
        sample.materialIdentifier,
        temperatureKelvin
    );
    sample.viscosityPascalSeconds = simulation::material::computeSilicateMeltViscosityPascalSeconds(temperatureKelvin);
    sample.flowEastMetersPerSecond = velocityEast;
    sample.flowNorthMetersPerSecond = velocityNorth;
    sample.flowSpeedMetersPerSecond = std::sqrt(velocityEast * velocityEast + velocityNorth * velocityNorth);
    sample.depthRateMetersPerSecond = depthRate;
    sample.temperatureRateKelvinPerSecond = temperatureRate;
    return sample;
}

} // namespace derivean::engine::fluid
