// Cohesive local 0.125 m finite-volume magma solver with 1/16 vertical surface quantization (355 lines).
#include "voxel/fn/LocalVoxelMagmaSolver.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "math/fn/DeterministicHash.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "voxel/constant/VoxelConstants.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::engine::voxel {

namespace {

constexpr double minimumLocalDepthMeters = 0.25;

void quantizeColumnHeightsToVoxelsAndSixteenths(LocalVoxelPatch& patch) noexcept {
    const std::size_t totalColumnCount = patch.magmaDepthMeters.size();
    const double inverseSixteenthStep = 1.0 / surfaceLayerStepMeters;
    const double referenceDepth = patch.referenceLocalDepthMeters;
    const double* depths = patch.magmaDepthMeters.data();
    std::int32_t* topIndices = patch.integerVoxelTopIndex.data();
    std::uint8_t* sixteenths = patch.surfaceLayerSixteenths.data();

    for (std::size_t columnIndex = 0; columnIndex < totalColumnCount; ++columnIndex) {
        const double relativeHeightMeters = depths[columnIndex] - referenceDepth;
        const std::int64_t totalSixteenths = static_cast<std::int64_t>(std::floor(relativeHeightMeters * inverseSixteenthStep));
        const std::int64_t voxelIndex = totalSixteenths >> 4; // Arithmetic floor division by 16
        const std::int64_t layerSixteenth = totalSixteenths & 15;
        topIndices[columnIndex] = static_cast<std::int32_t>(voxelIndex);
        sixteenths[columnIndex] = static_cast<std::uint8_t>(layerSixteenth);
    }
}

double prepareLocalDerivedFieldsAndMaximumSpeed(
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    LocalVoxelPatch& patch
) noexcept {
    const std::size_t totalColumnCount = patch.magmaDepthMeters.size();
    const double gravity = planetConfiguration.surfaceGravityMetersPerSecondSquared;
    const double halfGravity = 0.5 * gravity;
    double maximumWaveSpeed = 1.0;

    const double* depths = patch.magmaDepthMeters.data();
    const double* momentumEast = patch.momentumEastMetersSquaredPerSecond.data();
    const double* momentumNorth = patch.momentumNorthMetersSquaredPerSecond.data();
    double* velocityEastOut = patch.scratchVelocityEast.data();
    double* velocityNorthOut = patch.scratchVelocityNorth.data();
    double* waveSpeedOut = patch.scratchWaveSpeed.data();
    double* pressureOut = patch.scratchHydrostaticPressure.data();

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

void executeSingleLocalSubstep(
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    LocalVoxelPatch& patch,
    double substepDeltaSeconds
) noexcept {
    const std::uint32_t widthEast = patch.columnCountEast;
    const std::uint32_t widthNorth = patch.columnCountNorth;
    const std::size_t totalColumnCount = static_cast<std::size_t>(widthEast) * widthNorth;
    const double inverseSpacing = 1.0 / patch.columnSpacingMeters;
    const double inverseSubstepSeconds = 1.0 / substepDeltaSeconds;

    std::fill(patch.scratchDepthFlux.begin(), patch.scratchDepthFlux.end(), 0.0);
    std::fill(patch.scratchEnthalpyFlux.begin(), patch.scratchEnthalpyFlux.end(), 0.0);
    std::fill(patch.scratchMomentumEastFlux.begin(), patch.scratchMomentumEastFlux.end(), 0.0);
    std::fill(patch.scratchMomentumNorthFlux.begin(), patch.scratchMomentumNorthFlux.end(), 0.0);

    const double* depths = patch.magmaDepthMeters.data();
    const double* temperatures = patch.temperatureKelvin.data();
    const double* velocityEast = patch.scratchVelocityEast.data();
    const double* velocityNorth = patch.scratchVelocityNorth.data();
    const double* waveSpeeds = patch.scratchWaveSpeed.data();
    const double* pressures = patch.scratchHydrostaticPressure.data();

    double* depthFluxes = patch.scratchDepthFlux.data();
    double* enthalpyFluxes = patch.scratchEnthalpyFlux.data();
    double* momentumEastFluxes = patch.scratchMomentumEastFlux.data();
    double* momentumNorthFluxes = patch.scratchMomentumNorthFlux.data();

    // East-West conservative Rusanov finite-volume interfaces (periodic across patch bounds).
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

            const double waveSpeed = std::max(
                std::abs(leftVelocityEast) + waveSpeeds[leftIndex],
                std::abs(rightVelocityEast) + waveSpeeds[rightIndex]
            );

            const double leftFlux = leftDepth * leftVelocityEast;
            const double rightFlux = rightDepth * rightVelocityEast;
            const double depthFlux = 0.5 * (leftFlux + rightFlux) - 0.5 * waveSpeed * (rightDepth - leftDepth);

            const bool flowRight = (depthFlux >= 0.0);
            const double enthalpyFlux = depthFlux * (flowRight ? temperatures[leftIndex] : temperatures[rightIndex]);
            const double momentumFluxEast =
                0.5 * (leftFlux * leftVelocityEast + pressures[leftIndex] + rightFlux * rightVelocityEast + pressures[rightIndex]) -
                0.5 * waveSpeed * (rightFlux - leftFlux);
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

    // North-South conservative Rusanov finite-volume interfaces (periodic across patch bounds).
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

            const double waveSpeed = std::max(
                std::abs(lowerVelocityNorth) + waveSpeeds[lowerIndex],
                std::abs(upperVelocityNorth) + waveSpeeds[upperIndex]
            );

            const double lowerFlux = lowerDepth * lowerVelocityNorth;
            const double upperFlux = upperDepth * upperVelocityNorth;
            const double depthFlux = 0.5 * (lowerFlux + upperFlux) - 0.5 * waveSpeed * (upperDepth - lowerDepth);

            const bool flowNorth = (depthFlux >= 0.0);
            const double enthalpyFlux = depthFlux * (flowNorth ? temperatures[lowerIndex] : temperatures[upperIndex]);
            const double momentumFluxNorth =
                0.5 * (lowerFlux * lowerVelocityNorth + pressures[lowerIndex] + upperFlux * upperVelocityNorth + pressures[upperIndex]) -
                0.5 * waveSpeed * (upperFlux - lowerFlux);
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
    const double cellAreaSquareMeters = patch.columnSpacingMeters * patch.columnSpacingMeters;
    double accumulatedDepthSum = 0.0;

    for (std::size_t columnIndex = 0; columnIndex < totalColumnCount; ++columnIndex) {
        const double depthRate = depthFluxes[columnIndex] * inverseSpacing;
        const double enthalpyRate = enthalpyFluxes[columnIndex] * inverseSpacing;
        const double previousTemperature = patch.temperatureKelvin[columnIndex];

        const double updatedDepth = std::max(
            minimumLocalDepthMeters,
            patch.magmaDepthMeters[columnIndex] + substepDeltaSeconds * depthRate
        );
        const double updatedDepthTemperature =
            patch.depthTemperatureProduct[columnIndex] + substepDeltaSeconds * enthalpyRate;
        const double inverseUpdatedDepth = 1.0 / updatedDepth;
        const double updatedTemperature = updatedDepthTemperature * inverseUpdatedDepth;

        double updatedMomentumEast =
            patch.momentumEastMetersSquaredPerSecond[columnIndex] +
            substepDeltaSeconds * momentumEastFluxes[columnIndex] * inverseSpacing;
        double updatedMomentumNorth =
            patch.momentumNorthMetersSquaredPerSecond[columnIndex] +
            substepDeltaSeconds * momentumNorthFluxes[columnIndex] * inverseSpacing;

        const double viscosityPascalSeconds =
            simulation::material::computeSilicateMeltViscosityPascalSeconds(updatedTemperature);
        const double kinematicViscosity = viscosityPascalSeconds * inverseReferenceDensity;
        const double flowSpeed = std::sqrt(
            updatedMomentumEast * updatedMomentumEast + updatedMomentumNorth * updatedMomentumNorth
        ) * inverseUpdatedDepth;

        const double molecularDragRate = (3.0 * kinematicViscosity) * inverseUpdatedDepth * inverseUpdatedDepth;
        const double turbulentDragRate = (dragCoefficient * flowSpeed) * inverseUpdatedDepth;
        const double dampingScale = 1.0 / (1.0 + substepDeltaSeconds * (molecularDragRate + turbulentDragRate));

        patch.magmaDepthMeters[columnIndex] = updatedDepth;
        patch.depthTemperatureProduct[columnIndex] = updatedDepthTemperature;
        patch.temperatureKelvin[columnIndex] = updatedTemperature;
        patch.momentumEastMetersSquaredPerSecond[columnIndex] = updatedMomentumEast * dampingScale;
        patch.momentumNorthMetersSquaredPerSecond[columnIndex] = updatedMomentumNorth * dampingScale;
        patch.depthRateMetersPerSecond[columnIndex] = depthRate;
        patch.temperatureRateKelvinPerSecond[columnIndex] = (updatedTemperature - previousTemperature) * inverseSubstepSeconds;
        accumulatedDepthSum += updatedDepth;
    }

    patch.elapsedLocalTimeSeconds += substepDeltaSeconds;
    patch.completedLocalStepCount += 1ULL;
    patch.currentTotalVolumeCubicMeters = accumulatedDepthSum * cellAreaSquareMeters;
    if (patch.initialTotalVolumeCubicMeters > 0.0) {
        patch.relativeVolumeDrift =
            (patch.currentTotalVolumeCubicMeters - patch.initialTotalVolumeCubicMeters) / patch.initialTotalVolumeCubicMeters;
    }
}

} // namespace

LocalVoxelPatch initializeLocalVoxelPatch(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& planetState,
    const SurfaceAnchor& surfaceAnchor,
    std::uint32_t columnCountEast,
    std::uint32_t columnCountNorth
) {
    LocalVoxelPatch patch{};
    patch.columnCountEast = columnCountEast;
    patch.columnCountNorth = columnCountNorth;
    patch.columnSpacingMeters = voxelSizeMeters;
    patch.referenceLocalDepthMeters = 2.0;

    const simulation::planet::PlanetCellSample hostingSample = simulation::planet::samplePlanetCellByIndex(
        planetGrid,
        planetConfiguration,
        planetState,
        surfaceAnchor.hostingPlanetCellIndex
    );
    patch.planetaryDatumOffsetMeters = hostingSample.surfaceElevationOffsetMeters;
    patch.planetaryReferenceTemperatureKelvin = hostingSample.temperatureKelvin;

    const std::size_t totalColumnCount = static_cast<std::size_t>(columnCountEast) * columnCountNorth;
    patch.magmaDepthMeters.resize(totalColumnCount, patch.referenceLocalDepthMeters);
    patch.momentumEastMetersSquaredPerSecond.resize(totalColumnCount, 0.0);
    patch.momentumNorthMetersSquaredPerSecond.resize(totalColumnCount, 0.0);
    patch.depthTemperatureProduct.resize(totalColumnCount, 0.0);
    patch.temperatureKelvin.resize(totalColumnCount, hostingSample.temperatureKelvin);
    patch.depthRateMetersPerSecond.resize(totalColumnCount, 0.0);
    patch.temperatureRateKelvinPerSecond.resize(totalColumnCount, 0.0);
    patch.integerVoxelTopIndex.resize(totalColumnCount, 0);
    patch.surfaceLayerSixteenths.resize(totalColumnCount, 0);
    patch.materialIdentifiers.resize(totalColumnCount, simulation::material::MaterialIdentifier::SilicateMagma);

    patch.scratchVelocityEast.resize(totalColumnCount, 0.0);
    patch.scratchVelocityNorth.resize(totalColumnCount, 0.0);
    patch.scratchWaveSpeed.resize(totalColumnCount, 0.0);
    patch.scratchHydrostaticPressure.resize(totalColumnCount, 0.0);
    patch.scratchDepthFlux.resize(totalColumnCount, 0.0);
    patch.scratchEnthalpyFlux.resize(totalColumnCount, 0.0);
    patch.scratchMomentumEastFlux.resize(totalColumnCount, 0.0);
    patch.scratchMomentumNorthFlux.resize(totalColumnCount, 0.0);
    patch.scratchMeshedTopHeightMeters.resize(totalColumnCount, 0.0f);
    patch.scratchMeshedFlowSpeed.resize(totalColumnCount, 0.0f);

    const std::uint64_t localSeed =
        planetConfiguration.randomSeed ^ (static_cast<std::uint64_t>(surfaceAnchor.hostingPlanetCellIndex) * 0x9E3779B97F4A7C15ULL);

    constexpr std::array<int, 5> waveNumberEast = {1, 2, -1, 3, 2};
    constexpr std::array<int, 5> waveNumberNorth = {1, -1, 2, 1, 3};
    constexpr std::array<double, 5> waveAmplitudesMeters = {0.22, 0.14, 0.11, 0.06, 0.04};
    std::array<double, 5> elevationPhases{};
    std::array<double, 5> temperaturePhases{};
    for (std::size_t modeIndex = 0; modeIndex < 5; ++modeIndex) {
        elevationPhases[modeIndex] =
            simulation::math::sampleDeterministicSignedUnit(localSeed, modeIndex * 4ULL + 1ULL) * std::numbers::pi;
        temperaturePhases[modeIndex] =
            simulation::math::sampleDeterministicSignedUnit(localSeed, modeIndex * 4ULL + 2ULL) * std::numbers::pi;
    }

    const double twoPi = 2.0 * std::numbers::pi;
    const double cellAreaSquareMeters = patch.columnSpacingMeters * patch.columnSpacingMeters;
    double initialVolumeSum = 0.0;

    for (std::uint32_t northIndex = 0; northIndex < columnCountNorth; ++northIndex) {
        const double normalizedNorth = static_cast<double>(northIndex) / static_cast<double>(columnCountNorth);
        for (std::uint32_t eastIndex = 0; eastIndex < columnCountEast; ++eastIndex) {
            const double normalizedEast = static_cast<double>(eastIndex) / static_cast<double>(columnCountEast);
            const std::size_t columnIndex = static_cast<std::size_t>(northIndex) * columnCountEast + eastIndex;

            double elevationPerturbationMeters = 0.0;
            double temperaturePerturbationKelvin = 0.0;
            for (std::size_t modeIndex = 0; modeIndex < 5; ++modeIndex) {
                const double argument =
                    twoPi * (static_cast<double>(waveNumberEast[modeIndex]) * normalizedEast +
                             static_cast<double>(waveNumberNorth[modeIndex]) * normalizedNorth);
                elevationPerturbationMeters +=
                    waveAmplitudesMeters[modeIndex] * std::cos(argument + elevationPhases[modeIndex]);
                temperaturePerturbationKelvin +=
                    (waveAmplitudesMeters[modeIndex] / 0.22) * 85.0 * std::sin(argument + temperaturePhases[modeIndex]);
            }

            const double depthMeters = std::max(minimumLocalDepthMeters, patch.referenceLocalDepthMeters + elevationPerturbationMeters);
            const double temperatureKelvin = std::clamp(hostingSample.temperatureKelvin + temperaturePerturbationKelvin, 1650.0, 2750.0);

            patch.magmaDepthMeters[columnIndex] = depthMeters;
            patch.temperatureKelvin[columnIndex] = temperatureKelvin;
            patch.depthTemperatureProduct[columnIndex] = depthMeters * temperatureKelvin;
            patch.momentumEastMetersSquaredPerSecond[columnIndex] = depthMeters * hostingSample.flowEastMetersPerSecond;
            patch.momentumNorthMetersSquaredPerSecond[columnIndex] = depthMeters * hostingSample.flowNorthMetersPerSecond;
            initialVolumeSum += depthMeters * cellAreaSquareMeters;
        }
    }

    patch.initialTotalVolumeCubicMeters = initialVolumeSum;
    patch.currentTotalVolumeCubicMeters = initialVolumeSum;
    patch.relativeVolumeDrift = 0.0;
    quantizeColumnHeightsToVoxelsAndSixteenths(patch);
    return patch;
}

void advanceLocalVoxelPatch(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& planetState,
    const SurfaceAnchor& surfaceAnchor,
    LocalVoxelPatch& patch,
    double requestedDeltaSeconds
) {
    const simulation::planet::PlanetCellSample hostingSample = simulation::planet::samplePlanetCellByIndex(
        planetGrid,
        planetConfiguration,
        planetState,
        surfaceAnchor.hostingPlanetCellIndex
    );
    patch.planetaryDatumOffsetMeters = hostingSample.surfaceElevationOffsetMeters;
    patch.planetaryReferenceTemperatureKelvin = hostingSample.temperatureKelvin;

    if (requestedDeltaSeconds <= 0.0) {
        return;
    }

    const double clampedDeltaSeconds = std::min(requestedDeltaSeconds, 0.25);
    double maximumWaveSpeed = prepareLocalDerivedFieldsAndMaximumSpeed(planetConfiguration, patch);

    const double maximumStableSubstepSeconds = 0.35 * patch.columnSpacingMeters / maximumWaveSpeed;
    const std::uint32_t substepCount = std::min<std::uint32_t>(
        24U,
        static_cast<std::uint32_t>(std::max(1.0, std::ceil(clampedDeltaSeconds / maximumStableSubstepSeconds)))
    );
    const double substepDeltaSeconds = clampedDeltaSeconds / static_cast<double>(substepCount);

    for (std::uint32_t substepIndex = 0; substepIndex < substepCount; ++substepIndex) {
        if (substepIndex > 0U) {
            maximumWaveSpeed = prepareLocalDerivedFieldsAndMaximumSpeed(planetConfiguration, patch);
        }
        executeSingleLocalSubstep(planetConfiguration, patch, substepDeltaSeconds);
    }

    patch.lastLocalCourantNumber = (substepDeltaSeconds * maximumWaveSpeed) / patch.columnSpacingMeters;
    quantizeColumnHeightsToVoxelsAndSixteenths(patch);
}

void shiftLocalVoxelPatchColumns(
    LocalVoxelPatch& patch,
    std::int32_t shiftColumnsEast,
    std::int32_t shiftColumnsNorth
) {
    if (shiftColumnsEast == 0 && shiftColumnsNorth == 0) {
        return;
    }
    const std::int32_t widthEast = static_cast<std::int32_t>(patch.columnCountEast);
    const std::int32_t widthNorth = static_cast<std::int32_t>(patch.columnCountNorth);
    const std::size_t totalColumnCount = static_cast<std::size_t>(widthEast) * static_cast<std::size_t>(widthNorth);

    auto shiftDoubleField = [&](std::vector<double>& field) {
        std::vector<double> shifted(totalColumnCount, 0.0);
        for (std::int32_t northIndex = 0; northIndex < widthNorth; ++northIndex) {
            std::int32_t sourceNorth = (northIndex + shiftColumnsNorth) % widthNorth;
            if (sourceNorth < 0) sourceNorth += widthNorth;
            for (std::int32_t eastIndex = 0; eastIndex < widthEast; ++eastIndex) {
                std::int32_t sourceEast = (eastIndex + shiftColumnsEast) % widthEast;
                if (sourceEast < 0) sourceEast += widthEast;
                const std::size_t destinationIndex =
                    static_cast<std::size_t>(northIndex) * static_cast<std::size_t>(widthEast) + static_cast<std::size_t>(eastIndex);
                const std::size_t sourceIndex =
                    static_cast<std::size_t>(sourceNorth) * static_cast<std::size_t>(widthEast) + static_cast<std::size_t>(sourceEast);
                shifted[destinationIndex] = field[sourceIndex];
            }
        }
        field.swap(shifted);
    };

    shiftDoubleField(patch.magmaDepthMeters);
    shiftDoubleField(patch.momentumEastMetersSquaredPerSecond);
    shiftDoubleField(patch.momentumNorthMetersSquaredPerSecond);
    shiftDoubleField(patch.depthTemperatureProduct);
    shiftDoubleField(patch.temperatureKelvin);
    shiftDoubleField(patch.depthRateMetersPerSecond);
    shiftDoubleField(patch.temperatureRateKelvinPerSecond);
    quantizeColumnHeightsToVoxelsAndSixteenths(patch);
}

VoxelColumnSample sampleLocalVoxelColumn(
    const LocalVoxelPatch& patch,
    std::uint32_t columnEastIndex,
    std::uint32_t columnNorthIndex
) noexcept {
    VoxelColumnSample sample{};
    if (columnEastIndex >= patch.columnCountEast || columnNorthIndex >= patch.columnCountNorth) {
        return sample;
    }

    const std::size_t columnIndex = static_cast<std::size_t>(columnNorthIndex) * patch.columnCountEast + columnEastIndex;
    const double halfWidthEast = 0.5 * static_cast<double>(patch.columnCountEast) * patch.columnSpacingMeters;
    const double halfWidthNorth = 0.5 * static_cast<double>(patch.columnCountNorth) * patch.columnSpacingMeters;

    const double depth = patch.magmaDepthMeters[columnIndex];
    const double temperature = patch.temperatureKelvin[columnIndex];
    const double velocityEast = patch.momentumEastMetersSquaredPerSecond[columnIndex] / depth;
    const double velocityNorth = patch.momentumNorthMetersSquaredPerSecond[columnIndex] / depth;

    const std::int32_t voxelTopIndex = patch.integerVoxelTopIndex[columnIndex];
    const std::uint8_t sixteenths = patch.surfaceLayerSixteenths[columnIndex];

    sample.hasValidHit = true;
    sample.columnEastIndex = columnEastIndex;
    sample.columnNorthIndex = columnNorthIndex;
    sample.localEastMeters = (static_cast<double>(columnEastIndex) + 0.5) * patch.columnSpacingMeters - halfWidthEast;
    sample.localNorthMeters = (static_cast<double>(columnNorthIndex) + 0.5) * patch.columnSpacingMeters - halfWidthNorth;
    sample.integerVoxelTopIndex = voxelTopIndex;
    sample.surfaceLayerSixteenths = sixteenths;
    sample.surfaceLayerMillimeters = static_cast<double>(sixteenths) * surfaceLayerStepMeters * 1000.0;
    sample.quantizedSurfaceHeightMeters =
        static_cast<double>(voxelTopIndex) * voxelSizeMeters + static_cast<double>(sixteenths) * surfaceLayerStepMeters;
    sample.continuousSurfaceHeightMeters = depth - patch.referenceLocalDepthMeters;
    sample.materialIdentifier = patch.materialIdentifiers[columnIndex];
    sample.magmaDepthMeters = depth;
    sample.temperatureKelvin = temperature;
    sample.densityKilogramsPerCubicMeter = simulation::material::computeMaterialDensityKilogramsPerCubicMeter(
        sample.materialIdentifier,
        temperature
    );
    sample.viscosityPascalSeconds = simulation::material::computeSilicateMeltViscosityPascalSeconds(temperature);
    sample.flowEastMetersPerSecond = velocityEast;
    sample.flowNorthMetersPerSecond = velocityNorth;
    sample.flowSpeedMetersPerSecond = std::sqrt(velocityEast * velocityEast + velocityNorth * velocityNorth);
    sample.depthRateMetersPerSecond = patch.depthRateMetersPerSecond[columnIndex];
    sample.temperatureRateKelvinPerSecond = patch.temperatureRateKelvinPerSecond[columnIndex];
    return sample;
}

} // namespace derivean::engine::voxel
