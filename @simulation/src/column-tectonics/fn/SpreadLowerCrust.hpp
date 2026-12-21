// Cohesive parallel Bird (1991) lower-crustal Poiseuille gravitational spreading & Culling (1960) / Flemings & Jordan
// (1989) base-level continental denudation owner (342 lines): evaluates per-cell Arrhenian Moho diffusivity, Molnar &
// Lyon-Caen brittle support, and trapped intra-continental foreland-pocket enclosure once per column, emitting strictly
// mass-conserving, bitwise-deterministic signed edge felsic transfers via compact geometry and zero-scatter gather.
#pragma once

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/CompactTectonicsGeometry.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnTectonics {

struct LowerCrustalSpreadingWorkspace {
    std::vector<double> cellExcessOrogenThicknessMeters;
    std::vector<double> cellBaseDiffusivitySquareMetersPerSecond;
    std::vector<std::uint8_t> cellIsTrappedBasinPocket;
    std::vector<double> cellDonorLimiter;
    std::vector<double> cellReceiverLimiter;
    std::vector<double> edgeSignedRawSpreadMassKilograms;
    std::vector<double> edgeSignedSpreadMassKilograms;
    std::vector<std::uint8_t> chunkHasActiveOrogen;

    void resize(std::uint32_t cellCount, std::size_t edgeCount, std::size_t cellChunkCount) {
        if (cellExcessOrogenThicknessMeters.size() != cellCount) {
            cellExcessOrogenThicknessMeters.resize(cellCount);
            cellBaseDiffusivitySquareMetersPerSecond.resize(cellCount);
            cellIsTrappedBasinPocket.resize(cellCount);
            cellDonorLimiter.resize(cellCount);
            cellReceiverLimiter.resize(cellCount);
        }
        if (edgeSignedRawSpreadMassKilograms.size() != edgeCount) {
            edgeSignedRawSpreadMassKilograms.resize(edgeCount);
            edgeSignedSpreadMassKilograms.resize(edgeCount);
        }
        if (chunkHasActiveOrogen.size() != cellChunkCount) {
            chunkHasActiveOrogen.resize(cellChunkCount);
        }
    }
};

// Evaluates Moho temperature, brittle support, and Arrhenian Poiseuille diffusivity for one continental column.
// Returns true iff the column exceeds brittle support and can drive lower-crustal spreading.
[[nodiscard]] inline bool evaluateColumnLowerCrustSpreadingMetrics(
    const planetColumns::PlanetColumns& columns, std::uint32_t columnIndex, double gravity,
    double felsicBuoyancyDensity, double felsicFactor, double& outExcessOrogenMeters,
    double& outBaseDiffusivitySquareMetersPerSecond) noexcept {
    const double felsicThickness = columns.felsicThicknessMeters[columnIndex];
    if (!(felsicThickness > 1000.0)) {
        outExcessOrogenMeters = 0.0;
        outBaseDiffusivitySquareMetersPerSecond = 0.0;
        return false;
    }

    // 1. Subaerial base-level diffusive denudation above the ~34 km cratonic platform freeboard (Culling 1960;
    //    Ahnert 1970; Flemings & Jordan 1989; Montgomery & Brandon 2002): inactive mountain belts erode into adjacent
    //    continental basins and shelves over ~140 Myr to form flat bimodal shields while leaving 30-34 km cratons
    //    intact.
    const double denudationExcess = std::max(0.0, felsicThickness - continentalPlatformBaseThicknessMeters);
    double totalExcessOrogen = denudationExcess;
    double totalDiffusivity = denudationExcess > 100.0 ? continentalDenudationDiffusivitySquareMetersPerSecond : 0.0;

    // 2. Bird (1991) ductile lower-crustal Poiseuille gravitational collapse when crustal potential exceeds Molnar &
    //    Lyon-Caen brittle support (rapidly caps hot overthickened 50+ km Himalayan plateaus).
    const auto support = planetColumns::computeContinentalBrittleSupport(columns, columnIndex);
    const double felsicPotential = felsicFactor * felsicThickness * felsicThickness;
    if (felsicPotential > support.integratedSupportForceNewtonsPerMeter) {
        const double supportedThickness =
            felsicFactor > 0.0 ? std::sqrt(support.integratedSupportForceNewtonsPerMeter / felsicFactor) : 0.0;
        const double lowerCrustExcess = std::max(0.0, felsicThickness - supportedThickness);
        const double ductileChannel = std::max(0.0, felsicThickness - support.brittleCrustThicknessMeters);
        if (lowerCrustExcess > 100.0 && ductileChannel > 100.0) {
            const double thermalLid = std::max(columns.lithosphereThicknessMeters[columnIndex] +
                                                   columns.cratonicKeelThicknessMeters[columnIndex],
                                               1000.0);
            const double mohoFraction = std::clamp(felsicThickness / thermalLid, 0.0, 1.0);
            const double surfaceTemperature = columns.surfaceTemperatureKelvin[columnIndex];
            const double conductiveMoho =
                surfaceTemperature +
                mohoFraction * std::max(0.0, columns.mantleTemperatureKelvin[columnIndex] - surfaceTemperature);
            const double radiogenicSelfHeating =
                (bulkContinentalRadiogenicHeatProductionWattsPerCubicMeter * felsicThickness * felsicThickness) /
                (2.0 * continentalCrustThermalConductivityWattsPerMeterKelvin);
            const double mohoTemperature =
                std::min(columns.mantleTemperatureKelvin[columnIndex], conductiveMoho + radiogenicSelfHeating);
            const double lowerCrustViscosity = computeLowerCrustFelsicViscosityPascalSeconds(mohoTemperature);

            const double thermalGradient =
                std::max((mohoTemperature - surfaceTemperature) / std::max(felsicThickness, 1000.0), 1.0e-3);
            const double rawEFolding =
                (material::universalGasConstantJoulesPerMoleKelvin * mohoTemperature * mohoTemperature) /
                (lowerCrustActivationEnergyJoulesPerMole * thermalGradient);
            const double eFoldingThickness = std::clamp(rawEFolding, 500.0, 0.5 * ductileChannel);
            const double exponentialChannelCubed = 2.0 * eFoldingThickness * eFoldingThickness * eFoldingThickness;
            const double uniformChannelCubed = (ductileChannel * ductileChannel * ductileChannel) / 12.0;

            totalExcessOrogen = std::max(totalExcessOrogen, lowerCrustExcess);
            totalDiffusivity +=
                (felsicBuoyancyDensity * gravity * std::min(exponentialChannelCubed, uniformChannelCubed)) /
                lowerCrustViscosity;
        }
    }

    if (!(totalExcessOrogen > 100.0) || !(totalDiffusivity > 0.0)) {
        outExcessOrogenMeters = 0.0;
        outBaseDiffusivitySquareMetersPerSecond = 0.0;
        return false;
    }
    outExcessOrogenMeters = totalExcessOrogen;
    outBaseDiffusivitySquareMetersPerSecond = totalDiffusivity;
    return true;
}

// Classifies whether a column is a geometrically enclosed intermontane/foreland pocket with at most one non-continental
// neighbor (continentalNeighbors + 1 >= neighborCount, i.e., >= 5/6 on hexagons, >= 4/5 on pentagons; >= 12 km felsic),
// distinguishing trapped interior suture pockets from open passive margins and 2-open-side coastal fjords.
// Early-outs strictly above the exact C^0 crossover where quadratic confinement already exceeds
// trappedBasinConfinementFloor (~3.69 km felsic) so basin-fill diffusivity stays C^0-continuous and monotonic
// everywhere.
[[nodiscard]] inline std::uint8_t isColumnTrappedContinentalPocket(const planetColumns::PlanetColumns& columns,
                                                                   const CompactTectonicsGeometry& compactGeometry,
                                                                   std::uint32_t columnIndex) noexcept {
    const double felsicThickness = columns.felsicThicknessMeters[columnIndex];
    const double confinementRatio = felsicThickness / (felsicThickness + lowerCrustContinentalConfinementScaleMeters);
    if (confinementRatio * confinementRatio >= trappedBasinConfinementFloor) {
        return 0U;
    }
    const std::uint8_t neighborCount = columns.grid->cellPolygonVertexCounts[columnIndex];
    if (neighborCount <= trappedBasinMaximumOpenNeighbors) {
        return 0U;
    }
    const std::size_t baseSlot = static_cast<std::size_t>(columnIndex) * 6U;
    std::uint8_t openNeighbors = 0U;
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighborIndex = compactGeometry.cellIncidentNeighbors[baseSlot + slot];
        if (columns.felsicThicknessMeters[neighborIndex] < trappedBasinNeighborFelsicThresholdMeters) {
            ++openNeighbors;
            if (openNeighbors > trappedBasinMaximumOpenNeighbors) {
                return 0U;
            }
        }
    }
    return 1U;
}

// Evaluates raw signed spreading mass transfer (+ = first -> second) across one edge using compact 32 B metrics.
[[nodiscard]] inline double evaluateEdgeRawLowerCrustSpreadingMassKilograms(
    const planetColumns::PlanetColumns& columns, const CompactEdgeMetrics& edgeMetrics,
    std::span<const double> cellExcessOrogenThicknessMeters,
    std::span<const double> cellBaseDiffusivitySquareMetersPerSecond, double substepDuration,
    std::span<const std::uint8_t> cellIsTrappedBasinPocket = {}) noexcept {
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    const std::uint32_t first = edgeMetrics.firstCellIndex;
    const std::uint32_t second = edgeMetrics.secondCellIndex;
    const double felsicDifference = columns.felsicThicknessMeters[first] - columns.felsicThicknessMeters[second];
    if (!(std::abs(felsicDifference) > 1.0)) {
        return 0.0;
    }
    const bool firstIsDonor = felsicDifference > 0.0;
    const std::uint32_t donor = firstIsDonor ? first : second;
    const std::uint32_t receiver = firstIsDonor ? second : first;
    const double receiverFelsic = columns.felsicThicknessMeters[receiver];
    const double donorExcess = cellExcessOrogenThicknessMeters[donor];
    const bool receiverIsTrappedPocket =
        receiver < cellIsTrappedBasinPocket.size() && cellIsTrappedBasinPocket[receiver] != 0U;
    if ((!(receiverFelsic > 500.0) && !receiverIsTrappedPocket) || !(donorExcess > 0.0)) {
        return 0.0;
    }
    const double confinementRatio = receiverFelsic / (receiverFelsic + lowerCrustContinentalConfinementScaleMeters);
    double continentalConfinement = confinementRatio * confinementRatio;
    if (receiverIsTrappedPocket) {
        continentalConfinement = std::max(continentalConfinement, trappedBasinConfinementFloor);
    }
    const double diffusivity = continentalConfinement * cellBaseDiffusivitySquareMetersPerSecond[donor];
    const double drivingDrop = std::min(std::abs(felsicDifference), donorExcess);
    const double rawMass =
        diffusivity * drivingDrop * edgeMetrics.edgeLengthOverCenterDistance * substepDuration * felsicDensity;
    return firstIsDonor ? rawMass : -rawMass;
}

// Standalone parallel bitwise-deterministic (1T == NT) Bird (1991) lower-crustal Poiseuille spreading solver.
inline void computeLowerCrustalSpreadingEdgeTransfers(const planetColumns::PlanetColumns& columns,
                                                      double substepDuration, LowerCrustalSpreadingWorkspace& workspace,
                                                      core::WorkQueue* workQueue = nullptr) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    const std::size_t cellChunkCount =
        planetColumns::computeDeterministicChunkCount(cellCount, planetColumns::deterministicColumnChunkSize);
    workspace.resize(cellCount, edgeCount, cellChunkCount);
    const auto compactGeometry = acquireCompactTectonicsGeometry(grid);

    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    const double felsicBuoyancyDensity = (mantleDensity - felsicDensity) * (felsicDensity / mantleDensity);
    const double felsicFactor = 0.5 * gravity * felsicBuoyancyDensity;

    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::uint8_t localActiveOrogen = 0U;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const std::uint32_t columnIndex = static_cast<std::uint32_t>(cellIndex);
                workspace.cellIsTrappedBasinPocket[columnIndex] =
                    isColumnTrappedContinentalPocket(columns, *compactGeometry, columnIndex);
                if (evaluateColumnLowerCrustSpreadingMetrics(
                        columns, columnIndex, gravity, felsicBuoyancyDensity, felsicFactor,
                        workspace.cellExcessOrogenThicknessMeters[columnIndex],
                        workspace.cellBaseDiffusivitySquareMetersPerSecond[columnIndex])) {
                    localActiveOrogen = 1U;
                }
            }
            workspace.chunkHasActiveOrogen[chunkIndex] = localActiveOrogen;
        });

    bool hasAnyActiveOrogen = false;
    for (const std::uint8_t flag : workspace.chunkHasActiveOrogen) {
        if (flag != 0U) {
            hasAnyActiveOrogen = true;
            break;
        }
    }
    if (!hasAnyActiveOrogen) {
        std::fill(workspace.edgeSignedSpreadMassKilograms.begin(), workspace.edgeSignedSpreadMassKilograms.end(), 0.0);
        return;
    }

    const auto* edgeMetricsPointer = compactGeometry->edgeMetrics.data();
    planetColumns::dispatchDeterministicChunks(
        edgeCount, planetColumns::deterministicEdgeChunkSize, workQueue,
        [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                workspace.edgeSignedRawSpreadMassKilograms[edgeIndex] = evaluateEdgeRawLowerCrustSpreadingMassKilograms(
                    columns, edgeMetricsPointer[edgeIndex], workspace.cellExcessOrogenThicknessMeters,
                    workspace.cellBaseDiffusivitySquareMetersPerSecond, substepDuration,
                    workspace.cellIsTrappedBasinPocket);
            }
        });

    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                double outgoingMass = 0.0;
                double incomingMass = 0.0;
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                    const double signedMass = static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slot]) *
                                              workspace.edgeSignedRawSpreadMassKilograms[edgeIndex];
                    if (signedMass > 0.0) {
                        outgoingMass += signedMass;
                    } else if (signedMass < 0.0) {
                        incomingMass += -signedMass;
                    }
                }
                const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                const double excessDonorMass =
                    workspace.cellExcessOrogenThicknessMeters[cellIndex] * felsicDensity * cellArea;
                const double maximumDonorFelsic =
                    std::min(0.25 * columns.felsicMassKilograms[cellIndex], 0.50 * excessDonorMass);
                workspace.cellDonorLimiter[cellIndex] =
                    outgoingMass > maximumDonorFelsic ? (maximumDonorFelsic / outgoingMass) : 1.0;
                const double maximumReceiverMantle = 0.15 * columns.mantleMassKilograms[cellIndex];
                workspace.cellReceiverLimiter[cellIndex] =
                    incomingMass > maximumReceiverMantle ? (maximumReceiverMantle / incomingMass) : 1.0;
            }
        });

    const auto* endpointsPointer = compactGeometry->edgeEndpoints.data();
    planetColumns::dispatchDeterministicChunks(
        edgeCount, planetColumns::deterministicEdgeChunkSize, workQueue,
        [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const double rawSignedMass = workspace.edgeSignedRawSpreadMassKilograms[edgeIndex];
                if (rawSignedMass == 0.0) {
                    workspace.edgeSignedSpreadMassKilograms[edgeIndex] = 0.0;
                    continue;
                }
                const auto endpoints = endpointsPointer[edgeIndex];
                const std::uint32_t donor = rawSignedMass > 0.0 ? endpoints.firstCellIndex : endpoints.secondCellIndex;
                const std::uint32_t receiver =
                    rawSignedMass > 0.0 ? endpoints.secondCellIndex : endpoints.firstCellIndex;
                const double limiter =
                    std::min(workspace.cellDonorLimiter[donor], workspace.cellReceiverLimiter[receiver]);
                workspace.edgeSignedSpreadMassKilograms[edgeIndex] = rawSignedMass * limiter;
            }
        });
}

// Compatibility helper for unit tests verifying isolated lower-crustal spreading fluxes and conservation.
inline void accumulateLowerCrustalSpreadingFluxes(const planetColumns::PlanetColumns& columns, double substepDuration,
                                                  std::vector<double>& edgeRawSpreadMass,
                                                  std::vector<double>& cellOutgoingSpreadMass,
                                                  std::vector<double>& cellIncomingSpreadMass,
                                                  std::span<double> felsicDelta, std::span<double> mantleDelta,
                                                  std::span<double> crustEnergyDelta,
                                                  std::span<double> mantleEnergyDelta) {
    LowerCrustalSpreadingWorkspace workspace{};
    computeLowerCrustalSpreadingEdgeTransfers(columns, substepDuration, workspace, nullptr);
    edgeRawSpreadMass = workspace.edgeSignedRawSpreadMassKilograms;
    cellOutgoingSpreadMass.assign(columns.columnCount(), 0.0);
    cellIncomingSpreadMass.assign(columns.columnCount(), 0.0);

    const auto& grid = *columns.grid;
    for (std::size_t edgeIndex = 0U; edgeIndex < columns.edgeCount(); ++edgeIndex) {
        const double signedMass = workspace.edgeSignedSpreadMassKilograms[edgeIndex];
        if (signedMass == 0.0) {
            continue;
        }
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t donor = signedMass > 0.0 ? edge.firstCellIndex : edge.secondCellIndex;
        const std::uint32_t receiver = signedMass > 0.0 ? edge.secondCellIndex : edge.firstCellIndex;
        const double spreadMass = std::abs(signedMass);
        const double donorCrustMass = std::max(columns.basaltMassKilograms[donor] + columns.felsicMassKilograms[donor] +
                                                   columns.surfaceIronMassKilograms[donor],
                                               1.0);
        const double spreadCrustEnergy = spreadMass * (columns.crustInternalEnergyJoules[donor] / donorCrustMass);
        const double receiverMantleMass = std::max(columns.mantleMassKilograms[receiver], 1.0);
        const double spreadMantleEnergy =
            spreadMass * (columns.mantleInternalEnergyJoules[receiver] / receiverMantleMass);

        felsicDelta[donor] -= spreadMass;
        felsicDelta[receiver] += spreadMass;
        mantleDelta[receiver] -= spreadMass;
        mantleDelta[donor] += spreadMass;
        crustEnergyDelta[donor] -= spreadCrustEnergy;
        crustEnergyDelta[receiver] += spreadCrustEnergy;
        mantleEnergyDelta[receiver] -= spreadMantleEnergy;
        mantleEnergyDelta[donor] += spreadMantleEnergy;
    }
}

} // namespace derivean::simulation::columnTectonics
