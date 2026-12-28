#include "column-tectonics/fn/PlateVelocitySolverStages.hpp"

#include "column-fracture/fn/ByerleeLithosphereStrength.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/PlateRheologyMathBatch.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/ColumnHydration.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "rheology/fn/MeltMobility.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

PlateRheologyEnvironment computePlateRheologyEnvironment(const planetColumns::PlanetColumns& columns,
                                                         std::size_t adaptiveCellChunkSize, std::size_t cellChunkCount,
                                                         core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const bool enableAtmosphere = columns.parameters.enableAtmosphere;
    planetColumns::DeterministicChunkBuffer<double> chunkSolidAngleBuffer(cellChunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkMantleWeightedBuffer(cellChunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkSurfaceWeightedBuffer(cellChunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkWaterMassBuffer(cellChunkCount, 0.0);
    double* chunkSolidAngle = chunkSolidAngleBuffer.data();
    double* chunkMantleWeighted = chunkMantleWeightedBuffer.data();
    double* chunkSurfaceWeighted = chunkSurfaceWeightedBuffer.data();
    double* chunkWaterMass = chunkWaterMassBuffer.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, adaptiveCellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localSolidAngle{};
            world::CompensatedSum localMantleWeighted{};
            world::CompensatedSum localSurfaceWeighted{};
            world::CompensatedSum localWaterMass{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double solidAngle = grid.cellSolidAnglesSteradians[cellIndex];
                world::accumulate(localSolidAngle, solidAngle);
                world::accumulate(localMantleWeighted, solidAngle * columns.mantleTemperatureKelvin[cellIndex]);
                if (enableAtmosphere) {
                    world::accumulate(localSurfaceWeighted, solidAngle * columns.surfaceTemperatureKelvin[cellIndex]);
                    world::accumulate(localWaterMass, std::max(0.0, columns.waterMassKilograms[cellIndex]));
                }
            }
            chunkSolidAngle[chunkIndex] = world::combined(localSolidAngle);
            chunkMantleWeighted[chunkIndex] = world::combined(localMantleWeighted);
            chunkSurfaceWeighted[chunkIndex] = world::combined(localSurfaceWeighted);
            chunkWaterMass[chunkIndex] = world::combined(localWaterMass);
        });
    const double totalSolidAngle =
        planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkSolidAngle, cellChunkCount));
    const double referenceMantleTemperature = totalSolidAngle > 0.0
                                                  ? (planetColumns::sumDeterministicChunkTotals(
                                                         std::span<const double>(chunkMantleWeighted, cellChunkCount)) /
                                                     totalSolidAngle)
                                                  : 1600.0;
    const double planetaryMeanSurfaceTemperatureKelvin =
        enableAtmosphere ? (totalSolidAngle > 0.0 ? (planetColumns::sumDeterministicChunkTotals(std::span<const double>(
                                                         chunkSurfaceWeighted, cellChunkCount)) /
                                                     totalSolidAngle)
                                                  : (cellCount > 0U ? columns.surfaceTemperatureKelvin[0U] : 288.0))
                         : 288.0;
    const double totalSpatialSurfaceWaterMassKilograms =
        enableAtmosphere
            ? planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkWaterMass, cellChunkCount))
            : 0.0;
    const double planetaryHydrationFraction = planetColumns::computePlanetarySurfaceHydrationFraction(
        columns, planetaryMeanSurfaceTemperatureKelvin, totalSpatialSurfaceWaterMassKilograms);
    return PlateRheologyEnvironment{
        .dryYieldStiffeningMultiplier = 1.0 + dryLithosphereYieldStiffeningFactor * (1.0 - planetaryHydrationFraction),
        .meanMantleTemperatureKelvin = referenceMantleTemperature,
        .planetaryHydrationFraction = planetaryHydrationFraction,
    };
}

PlateDrivingForcePreparation preparePlateDrivingForcesAndWarmStart(const planetColumns::PlanetColumns& columns,
                                                                   std::size_t adaptiveCellChunkSize,
                                                                   std::size_t cellChunkCount,
                                                                   PlateVelocityWorkspace& workspace,
                                                                   core::WorkQueue* workQueue, double elapsedSeconds) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const PlateRheologyEnvironment environment =
        computePlateRheologyEnvironment(columns, adaptiveCellChunkSize, cellChunkCount, workQueue);
    const double referenceMantleTemperature = environment.meanMantleTemperatureKelvin;
    const double dryYieldStiffeningMultiplier = environment.dryYieldStiffeningMultiplier;
    const double planetaryHydrationFraction = environment.planetaryHydrationFraction;

    workspace.columnPlumeThermalPressureSensitivity.resize(cellCount);
    workspace.columnCrustAndLidGravitationalPotentialEnergy.resize(cellCount);
    workspace.columnContinentalSupport.resize(cellCount);
    workspace.columnGravitationalPotentialEnergyStiffness.resize(cellCount);
    workspace.cellDragStiffness.resize(cellCount);
    workspace.cellTotalDragStiffness.resize(cellCount);
    workspace.cellSolidFraction.resize(cellCount);
    workspace.cellBrittleThickness.resize(cellCount);
    workspace.baseRightHandSideNoSlab.resize(cellCount);
    workspace.chunkDragChangedCellCount.resize(cellChunkCount);
    workspace.membraneWorkspace.ensureGeometry(grid);

    planetColumns::DeterministicChunkBuffer<std::uint8_t> chunkHasCommittedMotionBuffer(cellChunkCount, 0U);
    std::uint8_t* chunkHasCommittedMotion = chunkHasCommittedMotionBuffer.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, adaptiveCellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            constexpr std::size_t tileCapacity = 64U;
            std::array<double, tileCapacity> exponentScratch{};
            std::array<double, tileCapacity> dragRateBatch{};
            std::uint8_t localHasMotion = 0U;

            for (std::size_t tileBegin = beginIndex; tileBegin < endIndex; tileBegin += tileCapacity) {
                const std::size_t tileEnd = std::min(tileBegin + tileCapacity, endIndex);
                const std::size_t tileCount = tileEnd - tileBegin;
                evaluateAsthenosphereDragRateBatchHighway(columns.mantleTemperatureKelvin.data() + tileBegin,
                                                          dragRateBatch.data(), exponentScratch.data(), tileCount);
                for (std::size_t localIndex = 0U; localIndex < tileCount; ++localIndex) {
                    const std::uint32_t columnIndex = static_cast<std::uint32_t>(tileBegin + localIndex);
                    const double solidFraction =
                        1.0 - rheology::smoothMeltMobilityFactor(columns.surfaceLiquidFraction[columnIndex]);
                    workspace.cellSolidFraction[columnIndex] = solidFraction;
                    workspace.cellBrittleThickness[columnIndex] =
                        columnFracture::computeBrittleLithosphereThicknessMeters(
                            columns.lithosphereThicknessMeters[columnIndex],
                            columns.surfaceTemperatureKelvin[columnIndex], columns.mantleTemperatureKelvin[columnIndex],
                            columns.surfaceLiquidFraction[columnIndex]);
                    const auto potentialComponents = planetColumns::computeColumnLithosphericGpeComponents(
                        columns, columnIndex, referenceMantleTemperature, elapsedSeconds, planetaryHydrationFraction);
                    workspace.columnPlumeThermalPressureSensitivity[columnIndex] =
                        potentialComponents.plumeThermalPressureSensitivityNewtonsPerMeterKelvin;
                    workspace.columnCrustAndLidGravitationalPotentialEnergy[columnIndex] =
                        potentialComponents.crustAndLidGpeNewtonsPerMeter;
                    workspace.columnContinentalSupport[columnIndex] =
                        potentialComponents.continentalSupportForceNewtonsPerMeter;
                    workspace.columnGravitationalPotentialEnergyStiffness[columnIndex] =
                        planetColumns::computeColumnCrustalGpeStiffnessNewtonsPerMeter(columns, columnIndex);

                    workspace.cellDragStiffness[columnIndex] =
                        dragRateBatch[localIndex] * grid.cellAreasSquareMeters[columnIndex];

                    const double velocityEast = columns.plateVelocityEastMetersPerSecond[columnIndex];
                    const double velocityNorth = columns.plateVelocityNorthMetersPerSecond[columnIndex];
                    if (velocityEast != 0.0 || velocityNorth != 0.0) {
                        localHasMotion = 1U;
                    }
                    const auto& east = grid.cellEastTangents[columnIndex];
                    const auto& north = grid.cellNorthTangents[columnIndex];
                    workspace.membraneWorkspace.displacementMeters[columnIndex] = core::addVectors(
                        core::scaleVector(east, velocityEast), core::scaleVector(north, velocityNorth));
                }
            }
            chunkHasCommittedMotion[chunkIndex] = localHasMotion;
        });

    bool hasCommittedPlateVelocity = false;
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        if (chunkHasCommittedMotion[chunkIndex] != 0U) {
            hasCommittedPlateVelocity = true;
            break;
        }
    }

    // Assemble basal mantle drag + solid-weighted gravitational potential energy gradient once using
    // CompactColumnGridGeometry (eliminating scattered 160 B VoronoiSphereEdge lookups across all 6 incident slots).
    const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);
    const std::uint32_t* incidentNeighbors = compactGeometry->cellIncidentNeighbors.data();
    const core::Vector3Double* halfLengthTangents = compactGeometry->cellGradientHalfLengthTangents.data();
    const double* solidFractionPointer = workspace.cellSolidFraction.data();
    const double* plumeSensitivityPointer = workspace.columnPlumeThermalPressureSensitivity.data();
    const double* mantleTemperaturePointer = columns.mantleTemperatureKelvin.data();
    const double* crustAndLidPotentialPointer = workspace.columnCrustAndLidGravitationalPotentialEnergy.data();
    const double* continentalSupportPointer = workspace.columnContinentalSupport.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, adaptiveCellChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const auto& east = grid.cellEastTangents[cellIndex];
                const auto& north = grid.cellNorthTangents[cellIndex];
                const core::Vector3Double mantleVelocity =
                    core::addVectors(core::scaleVector(east, columns.mantleVelocityEastMetersPerSecond[cellIndex]),
                                     core::scaleVector(north, columns.mantleVelocityNorthMetersPerSecond[cellIndex]));
                core::Vector3Double force = core::scaleVector(mantleVelocity, workspace.cellDragStiffness[cellIndex]);

                // Symmetric edge-mean solid fraction, Leibniz-exact depth-integrated horizontal plume pressure-gradient
                // force (-C_plume(H_L) * grad_s(T_m), including basal-slope hydrostatic traction +Delta P(H_L) grad H_L
                // so spatially uniform T_m produces exact 0.0 N/m by Pascal's law), and exact pairwise antisymmetric
                // Molnar & Lyon-Caen (1988) continental margin resistance guarantee exact local action-reaction across
                // every edge, zero phantom backward ridge/plume compression, and 100% un-damped oceanic ridge push.
                const double selfSolid = solidFractionPointer[cellIndex];
                const double selfPlumeSensitivity = plumeSensitivityPointer[cellIndex];
                const double selfMantleTemperature = mantleTemperaturePointer[cellIndex];
                const double selfCrustAndLidPotential = crustAndLidPotentialPointer[cellIndex];
                const double selfContinentalSupport = continentalSupportPointer[cellIndex];
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                const std::size_t baseSlot = cellIndex * 6U;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t neighborIndex = incidentNeighbors[baseSlot + slot];
                    const double edgeSolidWeight = 0.5 * (selfSolid + solidFractionPointer[neighborIndex]);
                    if (!(edgeSolidWeight > 1.0e-4)) {
                        continue;
                    }
                    const double edgePlumeSensitivity =
                        0.5 * (selfPlumeSensitivity + plumeSensitivityPointer[neighborIndex]);
                    const double plumeDelta =
                        edgePlumeSensitivity * (selfMantleTemperature - mantleTemperaturePointer[neighborIndex]);
                    const double crustAndLidDelta =
                        selfCrustAndLidPotential - crustAndLidPotentialPointer[neighborIndex];
                    double effectiveCrustAndLidDelta = crustAndLidDelta;
                    if (crustAndLidDelta != 0.0) {
                        const double higherContinentalSupport =
                            crustAndLidDelta > 0.0 ? selfContinentalSupport : continentalSupportPointer[neighborIndex];
                        if (higherContinentalSupport > 0.0) {
                            const double absoluteDelta = std::abs(crustAndLidDelta);
                            const double excessMagnitude = planetColumns::smoothExcessAboveThreshold(
                                absoluteDelta, higherContinentalSupport, 0.10 * higherContinentalSupport);
                            const double boundedExcess = std::min(excessMagnitude, absoluteDelta);
                            effectiveCrustAndLidDelta = crustAndLidDelta > 0.0 ? boundedExcess : -boundedExcess;
                        }
                    }
                    const double potentialPushFactor = edgeSolidWeight * (plumeDelta + effectiveCrustAndLidDelta);
                    force = core::addVectors(
                        force, core::scaleVector(halfLengthTangents[baseSlot + slot], potentialPushFactor));
                }
                workspace.baseRightHandSideNoSlab[cellIndex] = force;
            }
        });

    return PlateDrivingForcePreparation{
        .dryYieldStiffeningMultiplier = dryYieldStiffeningMultiplier,
        .meanMantleTemperatureKelvin = referenceMantleTemperature,
        .hasCommittedPlateVelocity = hasCommittedPlateVelocity,
    };
}

} // namespace derivean::simulation::columnTectonics::detail
