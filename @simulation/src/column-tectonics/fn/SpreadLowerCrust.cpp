#include "column-tectonics/fn/SpreadLowerCrust.hpp"

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::columnTectonics {

void computeLowerCrustalSpreadingEdgeTransfers(const planetColumns::PlanetColumns& columns, double substepDuration,
                                               LowerCrustalSpreadingWorkspace& workspace, core::WorkQueue* workQueue,
                                               double elapsedSeconds) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    const std::size_t cellChunkCount =
        planetColumns::computeDeterministicChunkCount(cellCount, planetColumns::deterministicColumnChunkSize);
    workspace.resize(cellCount, edgeCount, cellChunkCount);
    const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);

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
                workspace.cellTrappedBasinEnclosureWeight[columnIndex] =
                    computeColumnContinentalEnclosureWeight(columns, *compactGeometry, columnIndex);
                const auto properties = computeColumnLowerCrustSpreadingProperties(
                    columns, columnIndex, gravity, felsicBuoyancyDensity, felsicFactor, elapsedSeconds);
                workspace.cellDenudationExcessMeters[columnIndex] = properties.denudationExcessMeters;
                workspace.cellDenudationDiffusivitySquareMetersPerSecond[columnIndex] =
                    properties.denudationDiffusivitySquareMetersPerSecond;
                workspace.cellLowerCrustExcessMeters[columnIndex] = properties.lowerCrustExcessMeters;
                workspace.cellLowerCrustDiffusivitySquareMetersPerSecond[columnIndex] =
                    properties.lowerCrustDiffusivitySquareMetersPerSecond;
                workspace.cellEffectiveExcessOrogenMeters[columnIndex] = properties.effectiveExcessOrogenMeters;
                if (properties.totalDiffusivitySquareMetersPerSecond > 0.0) {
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
                    columns, edgeMetricsPointer[edgeIndex], workspace.cellDenudationExcessMeters,
                    workspace.cellDenudationDiffusivitySquareMetersPerSecond, workspace.cellLowerCrustExcessMeters,
                    workspace.cellLowerCrustDiffusivitySquareMetersPerSecond, substepDuration,
                    workspace.cellTrappedBasinEnclosureWeight);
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
                const double effectiveExcessDonorMass =
                    workspace.cellEffectiveExcessOrogenMeters[cellIndex] * felsicDensity * cellArea;
                const double maximumDonorFelsic =
                    std::min(0.25 * columns.felsicMassKilograms[cellIndex], 0.50 * effectiveExcessDonorMass);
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

void accumulateLowerCrustalSpreadingFluxes(
    const planetColumns::PlanetColumns& columns, double substepDuration, std::vector<double>& edgeRawSpreadMass,
    std::vector<double>& cellOutgoingSpreadMass, std::vector<double>& cellIncomingSpreadMass,
    std::span<double> felsicDelta, std::span<double> mantleDelta, std::span<double> crustEnergyDelta,
    std::span<double> mantleEnergyDelta, std::span<double> cratonicKeelVolumeDelta,
    std::span<double> coarseSiliciclasticDelta, std::span<double> fineSiliciclasticDelta,
    std::span<double> crustCarbonateDelta, double elapsedSeconds) {
    LowerCrustalSpreadingWorkspace workspace{};
    computeLowerCrustalSpreadingEdgeTransfers(columns, substepDuration, workspace, nullptr, elapsedSeconds);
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
        if (donor < cratonicKeelVolumeDelta.size() && receiver < cratonicKeelVolumeDelta.size() &&
            columns.felsicMassKilograms[donor] > 0.0) {
            const double donorArea = std::max(grid.cellAreasSquareMeters[donor], 1.0);
            const double spreadKeelVolume = spreadMass * ((columns.cratonicKeelThicknessMeters[donor] * donorArea) /
                                                          columns.felsicMassKilograms[donor]);
            cratonicKeelVolumeDelta[donor] -= spreadKeelVolume;
            cratonicKeelVolumeDelta[receiver] += spreadKeelVolume;
        }
        const double donorSilicateMass = columns.basaltMassKilograms[donor] + columns.felsicMassKilograms[donor];
        if (donorSilicateMass > 0.0) {
            const double spreadSilicateFraction = std::clamp(spreadMass / donorSilicateMass, 0.0, 1.0);
            if (donor < coarseSiliciclasticDelta.size() && receiver < coarseSiliciclasticDelta.size()) {
                const double spreadCoarse = columns.coarseSiliciclasticMassKilograms[donor] * spreadSilicateFraction;
                coarseSiliciclasticDelta[donor] -= spreadCoarse;
                coarseSiliciclasticDelta[receiver] += spreadCoarse;
            }
            if (donor < fineSiliciclasticDelta.size() && receiver < fineSiliciclasticDelta.size()) {
                const double spreadFine = columns.fineSiliciclasticMassKilograms[donor] * spreadSilicateFraction;
                fineSiliciclasticDelta[donor] -= spreadFine;
                fineSiliciclasticDelta[receiver] += spreadFine;
            }
            if (donor < crustCarbonateDelta.size() && receiver < crustCarbonateDelta.size()) {
                const double spreadCarbonate =
                    columns.crustCarbonateCarbonDioxideMassKilograms[donor] * spreadSilicateFraction;
                crustCarbonateDelta[donor] -= spreadCarbonate;
                crustCarbonateDelta[receiver] += spreadCarbonate;
            }
        }
    }
}

} // namespace derivean::simulation::columnTectonics
