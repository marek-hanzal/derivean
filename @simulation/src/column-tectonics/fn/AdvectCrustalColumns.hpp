// Cohesive parallel 4-pass fused CFL-substepped crustal transport owner (695 lines): precomputes constant-velocity
// compact edge transport tables once per step, fuses MUSCL TVD gradients + lower-crustal spreading + advection raw
// edge transfers, evaluates canonical antisymmetric edge transfers, 2nd-order TVD advected brittle damage & fractal
// lithosphere fabric with local discrete maximum principle, McKenzie (1978) divergent lithospheric thinning, and live
// substep slab-buoyancy refresh in Cell Pass 4, and runs sparse crustal differentiation with exact conservation and
// bitwise 1T == NT parity.
#pragma once

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/fn/DifferentiateCrustalColumns.hpp"
#include "column-tectonics/fn/MusclCrustalReconstruction.hpp"
#include "column-tectonics/fn/SpreadLowerCrust.hpp"
#include "column-tectonics/schema/ColumnSurfaceResurfacingOutput.hpp"
#include "column-tectonics/schema/ColumnTectonicsResult.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnTectonics {

// Per-edge advection geometry precomputed ONCE per tectonic step (velocity is constant across all CFL substeps).
struct PreparedAdvectionEdge {
    std::uint32_t upwindCellIndex = 0U;
    std::uint32_t downwindCellIndex = 0U;
    double sweptAreaSquareMeters = 0.0;
    core::Vector3Double scaledUpwindTangent; // centerDistanceMeters * outwardTangentFromUpwind
};

// Compact 24-byte per-edge commit descriptors consumed by Fused Cell Pass 4.
struct PreparedCommitEdge {
    std::uint32_t firstCellIndex = 0U;
    std::uint32_t secondCellIndex = 0U;
    double directionSign = 0.0;                 // +1 = first->second, -1 = second->first, 0 = stationary
    double downwindLithosphereAreaFactor = 0.0; // min(0.45, sweptArea / upwindArea) * upwindArea
};

// Interleaved raw transfer packet written by Fused Edge Pass 2 and read in Fused Cell Pass 3 & Pass 4.
struct alignas(32) EdgeRawTransferPacket {
    double rawBasaltMassKilograms = 0.0;
    double rawFelsicMassKilograms = 0.0;
    double rawSurfaceIronMassKilograms = 0.0;
    double rawKeelVolumeCubicMeters = 0.0;
    double rawSignedSpreadMassKilograms = 0.0;
};

// Immutable pre-commit column limiters and specific energies built in Fused Cell Pass 3 for zero-division Pass 4.
struct CellTransferSnapshot {
    double basaltOutLimiter = 1.0;
    double felsicOutLimiter = 1.0;
    double surfaceIronOutLimiter = 1.0;
    double keelOutLimiter = 1.0;
    double inLimiter = 1.0;
    double spreadDonorLimiter = 1.0;
    double spreadReceiverLimiter = 1.0;
    double keelVolumePerFelsicMassCubicMetersPerKilogram = 0.0;
    double crustSpecificEnergyJoulesPerKilogram = 0.0;
    double mantleSpecificEnergyJoulesPerKilogram = 0.0;
    double crustAgeSeconds = 0.0;
    double relaxedMassPerCrustMass = 1.0;
    double lithosphereThicknessMeters = 0.0;
    double brittleDamage = 0.0;
    double lithosphereFabric = 0.0;
    double inverseAreaPerSquareMeter = 1.0;
};

// Reusable workspace hoisted across steps/substeps to eliminate repeated 24 MB allocation and page-fault churn.
struct CrustalAdvectionWorkspace {
    CrustalScalarGradients scalarGradients;
    CrustalDifferentiationWorkspace differentiationWorkspace;
    std::vector<PreparedAdvectionEdge> preparedAdvectionEdges;
    std::vector<PreparedCommitEdge> preparedCommitEdges;
    std::vector<EdgeRawTransferPacket> edgeRawTransfers;
    std::vector<double> edgeFaceFabric;
    std::vector<double> edgeFaceDamage;
    std::vector<CellTransferSnapshot> cellSnapshots;
    std::vector<double> cellDenudationExcessMeters;
    std::vector<double> cellDenudationDiffusivitySquareMetersPerSecond;
    std::vector<double> cellLowerCrustExcessMeters;
    std::vector<double> cellLowerCrustDiffusivitySquareMetersPerSecond;
    std::vector<double> cellEffectiveExcessOrogenMeters;
    std::vector<double> cellTrappedBasinEnclosureWeight;
    std::vector<std::uint8_t> chunkHasActiveOrogen;
    std::vector<std::uint8_t> chunkHasSurfaceIron;

    void resize(std::uint32_t cellCount, std::size_t edgeCount, std::size_t cellChunkCount) {
        scalarGradients.resize(cellCount);
        differentiationWorkspace.resize(cellCount, cellChunkCount);
        if (preparedAdvectionEdges.size() != edgeCount) {
            preparedAdvectionEdges.resize(edgeCount);
            preparedCommitEdges.resize(edgeCount);
            edgeRawTransfers.resize(edgeCount);
            edgeFaceFabric.resize(edgeCount);
            edgeFaceDamage.resize(edgeCount);
        }
        if (cellSnapshots.size() != cellCount) {
            cellSnapshots.resize(cellCount);
            cellDenudationExcessMeters.resize(cellCount);
            cellDenudationDiffusivitySquareMetersPerSecond.resize(cellCount);
            cellLowerCrustExcessMeters.resize(cellCount);
            cellLowerCrustDiffusivitySquareMetersPerSecond.resize(cellCount);
            cellEffectiveExcessOrogenMeters.resize(cellCount);
            cellTrappedBasinEnclosureWeight.resize(cellCount);
        }
        if (chunkHasActiveOrogen.size() != cellChunkCount) {
            chunkHasActiveOrogen.resize(cellChunkCount);
            chunkHasSurfaceIron.resize(cellChunkCount);
        }
    }
};

// Parallel strictly conservative CFL-substepped second-order unstructured TVD MUSCL (Darwish & Moukalled 2003; van Leer
// 1977 MC / Roe 1986 Superbee) finite-volume crustal transport, Bird (1991) lower-crustal felsic spreading, and sparse
// per-substep ridge/subduction differentiation. Bitwise 1T == NT identical with exact mass/energy conservation.
inline void advectAndDifferentiateCrustalColumnsWithWorkspace(
    planetColumns::PlanetColumns& columns, std::span<const double> edgeNormalVelocityMetersPerSecond,
    double durationSeconds, std::uint32_t substepCount, ColumnTectonicsStepSummary& summary,
    CrustalAdvectionWorkspace& workspace, core::WorkQueue* workQueue = nullptr,
    std::span<const double> edgeRiftOpeningFactor = {},
    ColumnSurfaceResurfacingOutput* surfaceResurfacingOut = nullptr) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    if (cellCount == 0U || substepCount == 0U) {
        return;
    }

    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t edgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(edgeCount);
    const std::size_t cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);
    workspace.resize(cellCount, edgeCount, cellChunkCount);
    const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);

    const double substepDuration = durationSeconds / static_cast<double>(substepCount);
    const double ridgeRateFactor = 1.0 - std::exp(-substepDuration / ridgeDecompressionEmplacementTimescaleSeconds);
    const double subductionRateFactor = 1.0 - std::exp(-substepDuration / subductionRecyclingTimescaleSeconds);
    const double archeanTtgRateFactor = 1.0 - std::exp(-substepDuration / archeanTtgDifferentiationTimescaleSeconds);
    const double decompressionMeltRateFactor =
        1.0 - std::exp(-substepDuration / decompressionMeltEmplacementTimescaleSeconds);

    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    const double felsicBuoyancyDensity = (mantleDensity - felsicDensity) * (felsicDensity / mantleDensity);
    const double felsicPotentialFactor = 0.5 * gravity * felsicBuoyancyDensity;

    // Precompute constant-velocity compact edge advection tables ONCE per step (eliminates 19.7 MB grid.edges scans
    // across all CFL substeps).
    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue, [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& edge = grid.edges[edgeIndex];
                const double normalVelocity = edgeNormalVelocityMetersPerSecond[edgeIndex];
                if (!(std::abs(normalVelocity) > 0.0)) {
                    workspace.preparedAdvectionEdges[edgeIndex] = PreparedAdvectionEdge{
                        .upwindCellIndex = edge.firstCellIndex,
                        .downwindCellIndex = edge.secondCellIndex,
                        .sweptAreaSquareMeters = 0.0,
                        .scaledUpwindTangent = core::Vector3Double{},
                    };
                    workspace.preparedCommitEdges[edgeIndex] = PreparedCommitEdge{
                        .firstCellIndex = edge.firstCellIndex,
                        .secondCellIndex = edge.secondCellIndex,
                        .directionSign = 0.0,
                        .downwindLithosphereAreaFactor = 0.0,
                    };
                    continue;
                }
                const bool forward = normalVelocity >= 0.0;
                const std::uint32_t upwind = forward ? edge.firstCellIndex : edge.secondCellIndex;
                const std::uint32_t downwind = forward ? edge.secondCellIndex : edge.firstCellIndex;
                const double sweptArea = std::abs(normalVelocity) * edge.edgeLengthMeters * substepDuration;
                const double upwindArea = std::max(grid.cellAreasSquareMeters[upwind], 1.0);
                const double lithosphereAdvectionFraction = std::min(0.45, sweptArea / upwindArea);
                const auto& outwardTangent = forward ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;

                workspace.preparedAdvectionEdges[edgeIndex] = PreparedAdvectionEdge{
                    .upwindCellIndex = upwind,
                    .downwindCellIndex = downwind,
                    .sweptAreaSquareMeters = sweptArea,
                    .scaledUpwindTangent = core::scaleVector(outwardTangent, edge.centerDistanceMeters),
                };
                workspace.preparedCommitEdges[edgeIndex] = PreparedCommitEdge{
                    .firstCellIndex = edge.firstCellIndex,
                    .secondCellIndex = edge.secondCellIndex,
                    .directionSign = forward ? 1.0 : -1.0,
                    .downwindLithosphereAreaFactor = lithosphereAdvectionFraction * upwindArea,
                };
            }
        });

    const auto* preparedAdvectionPointer = workspace.preparedAdvectionEdges.data();
    const auto* preparedCommitPointer = workspace.preparedCommitEdges.data();
    const auto* edgeMetricsPointer = compactGeometry->edgeMetrics.data();
    auto* rawTransfersPointer = workspace.edgeRawTransfers.data();
    auto* edgeFaceFabricPointer = workspace.edgeFaceFabric.data();
    auto* edgeFaceDamagePointer = workspace.edgeFaceDamage.data();
    auto* snapshotsPointer = workspace.cellSnapshots.data();

    for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
        // Fused Cell Pass 1: Green-Gauss MUSCL gradients (via CompactColumnGridGeometry) + Bird lower-crustal spreading
        // column metrics (zero mutual dependency).
        planetColumns::dispatchDeterministicChunks(
            cellCount, cellChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                std::uint8_t localActiveOrogen = 0U;
                std::uint8_t localHasSurfaceIron = 0U;
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    workspace.scalarGradients.computeSingleCellFused(
                        cellIndex, grid, *compactGeometry, columns.basaltThicknessMeters, columns.felsicThicknessMeters,
                        columns.cratonicKeelThicknessMeters, edgeRiftOpeningFactor, columns.lithosphereFabric,
                        columns.brittleDamage);
                    const std::uint32_t columnIndex = static_cast<std::uint32_t>(cellIndex);
                    if (columns.surfaceIronMassKilograms[columnIndex] > 0.0) {
                        localHasSurfaceIron = 1U;
                    }
                    workspace.cellTrappedBasinEnclosureWeight[columnIndex] =
                        computeColumnContinentalEnclosureWeight(columns, *compactGeometry, columnIndex);
                    const auto spreadingProperties = computeColumnLowerCrustSpreadingProperties(
                        columns, columnIndex, gravity, felsicBuoyancyDensity, felsicPotentialFactor);
                    workspace.cellDenudationExcessMeters[columnIndex] = spreadingProperties.denudationExcessMeters;
                    workspace.cellDenudationDiffusivitySquareMetersPerSecond[columnIndex] =
                        spreadingProperties.denudationDiffusivitySquareMetersPerSecond;
                    workspace.cellLowerCrustExcessMeters[columnIndex] = spreadingProperties.lowerCrustExcessMeters;
                    workspace.cellLowerCrustDiffusivitySquareMetersPerSecond[columnIndex] =
                        spreadingProperties.lowerCrustDiffusivitySquareMetersPerSecond;
                    workspace.cellEffectiveExcessOrogenMeters[columnIndex] =
                        spreadingProperties.effectiveExcessOrogenMeters;
                    if (spreadingProperties.totalDiffusivitySquareMetersPerSecond > 0.0) {
                        localActiveOrogen = 1U;
                    }
                }
                workspace.chunkHasActiveOrogen[chunkIndex] = localActiveOrogen;
                workspace.chunkHasSurfaceIron[chunkIndex] = localHasSurfaceIron;
            });

        bool hasAnyActiveOrogen = false;
        for (const std::uint8_t flag : workspace.chunkHasActiveOrogen) {
            if (flag != 0U) {
                hasAnyActiveOrogen = true;
                break;
            }
        }
        bool hasAnySurfaceIron = false;
        for (const std::uint8_t flag : workspace.chunkHasSurfaceIron) {
            if (flag != 0U) {
                hasAnySurfaceIron = true;
                break;
            }
        }

        // Fused Edge Pass 2: Division-free TVD face reconstruction + optional lower-crustal raw spreading.
        const double* basaltThicknessPointer = columns.basaltThicknessMeters.data();
        const double* felsicThicknessPointer = columns.felsicThicknessMeters.data();
        const double* keelThicknessPointer = columns.cratonicKeelThicknessMeters.data();
        const double* fabricPointer = columns.lithosphereFabric.data();
        const double* damagePointer = columns.brittleDamage.data();
        const auto* basaltGradientPointer = workspace.scalarGradients.basaltGradientPerMeter.data();
        const auto* felsicGradientPointer = workspace.scalarGradients.felsicGradientPerMeter.data();
        const auto* keelGradientPointer = workspace.scalarGradients.keelGradientPerMeter.data();
        const auto* fabricGradientPointer = workspace.scalarGradients.fabricGradientPerMeter.data();
        const auto* damageGradientPointer = workspace.scalarGradients.damageGradientPerMeter.data();

        planetColumns::dispatchDeterministicChunks(
            edgeCount, edgeChunkSize, workQueue, [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
                for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                    const auto& prepared = preparedAdvectionPointer[edgeIndex];
                    double rawBasalt = 0.0;
                    double rawFelsic = 0.0;
                    double rawSurfaceIron = 0.0;
                    double rawKeel = 0.0;
                    double faceFabric = 0.0;
                    double faceDamage = 0.0;
                    if (prepared.sweptAreaSquareMeters > 0.0) {
                        const std::uint32_t upwind = prepared.upwindCellIndex;
                        const std::uint32_t downwind = prepared.downwindCellIndex;
                        const double faceBasalt = CrustalScalarGradients::evaluatePrecomputedTvdFaceValue(
                            basaltThicknessPointer[upwind], basaltThicknessPointer[downwind],
                            basaltGradientPointer[upwind], prepared.scaledUpwindTangent, false);
                        const double faceFelsic = CrustalScalarGradients::evaluatePrecomputedTvdFaceValue(
                            felsicThicknessPointer[upwind], felsicThicknessPointer[downwind],
                            felsicGradientPointer[upwind], prepared.scaledUpwindTangent, true);
                        const double faceKeel = CrustalScalarGradients::evaluatePrecomputedTvdFaceValue(
                            keelThicknessPointer[upwind], keelThicknessPointer[downwind], keelGradientPointer[upwind],
                            prepared.scaledUpwindTangent, true);
                        faceFabric = CrustalScalarGradients::evaluatePrecomputedSignedTvdFaceValue(
                            fabricPointer[upwind], fabricPointer[downwind], fabricGradientPointer[upwind],
                            prepared.scaledUpwindTangent, false);
                        // Fresh asthenosphere upwelling across actively opening rifts/mid-ocean ridges accretes intact
                        // (D = 0) seafloor onto separating flanks instead of spraying ridge-axis damage across oceans.
                        const double riftRetention = edgeIndex < edgeRiftOpeningFactor.size()
                                                         ? std::clamp(1.0 - edgeRiftOpeningFactor[edgeIndex], 0.0, 1.0)
                                                         : 1.0;
                        faceDamage =
                            riftRetention * CrustalScalarGradients::evaluatePrecomputedTvdFaceValue(
                                                damagePointer[upwind], damagePointer[downwind],
                                                damageGradientPointer[upwind], prepared.scaledUpwindTangent, false);
                        rawBasalt = prepared.sweptAreaSquareMeters * faceBasalt * basaltDensity;
                        rawFelsic = prepared.sweptAreaSquareMeters * faceFelsic * felsicDensity;
                        if (hasAnySurfaceIron && columns.surfaceIronMassKilograms[upwind] > 0.0) {
                            const double upwindArea = std::max(grid.cellAreasSquareMeters[upwind], 1.0);
                            rawSurfaceIron = (prepared.sweptAreaSquareMeters / upwindArea) *
                                             columns.surfaceIronMassKilograms[upwind];
                        }
                        rawKeel = prepared.sweptAreaSquareMeters * faceKeel;
                    }
                    edgeFaceFabricPointer[edgeIndex] = faceFabric;
                    edgeFaceDamagePointer[edgeIndex] = faceDamage;

                    const double rawSignedSpread =
                        hasAnyActiveOrogen
                            ? evaluateEdgeRawLowerCrustSpreadingMassKilograms(
                                  columns, edgeMetricsPointer[edgeIndex], workspace.cellDenudationExcessMeters,
                                  workspace.cellDenudationDiffusivitySquareMetersPerSecond,
                                  workspace.cellLowerCrustExcessMeters,
                                  workspace.cellLowerCrustDiffusivitySquareMetersPerSecond, substepDuration,
                                  workspace.cellTrappedBasinEnclosureWeight)
                            : 0.0;

                    rawTransfersPointer[edgeIndex] = EdgeRawTransferPacket{
                        .rawBasaltMassKilograms = rawBasalt,
                        .rawFelsicMassKilograms = rawFelsic,
                        .rawSurfaceIronMassKilograms = rawSurfaceIron,
                        .rawKeelVolumeCubicMeters = rawKeel,
                        .rawSignedSpreadMassKilograms = rawSignedSpread,
                    };
                }
            });

        // Fused Cell Pass 3: Gather incident raw advection & spreading fluxes to compute positivity limiters and
        // immutable pre-commit column snapshots (eliminating all per-edge specific-energy divisions in Pass 4).
        planetColumns::dispatchDeterministicChunks(
            cellCount, cellChunkSize, workQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    double outgoingBasalt = 0.0;
                    double outgoingFelsic = 0.0;
                    double outgoingSurfaceIron = 0.0;
                    double outgoingKeel = 0.0;
                    double incomingCrust = 0.0;
                    double outgoingSpread = 0.0;
                    double incomingSpread = 0.0;

                    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                    const auto& incidentEdges = grid.cellIncidentEdgeIndices[cellIndex];
                    const auto& incidentSigns = grid.cellIncidentEdgeSigns[cellIndex];
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t edgeIndex = incidentEdges[slot];
                        const double sign = static_cast<double>(incidentSigns[slot]);
                        const auto& raw = rawTransfersPointer[edgeIndex];
                        const double signedDirection = sign * preparedCommitPointer[edgeIndex].directionSign;
                        if (signedDirection > 0.0) {
                            outgoingBasalt += raw.rawBasaltMassKilograms;
                            outgoingFelsic += raw.rawFelsicMassKilograms;
                            outgoingSurfaceIron += raw.rawSurfaceIronMassKilograms;
                            outgoingKeel += raw.rawKeelVolumeCubicMeters;
                        } else if (signedDirection < 0.0) {
                            incomingCrust += raw.rawBasaltMassKilograms + raw.rawFelsicMassKilograms +
                                             raw.rawSurfaceIronMassKilograms;
                        }
                        if (hasAnyActiveOrogen) {
                            const double signedSpread = sign * raw.rawSignedSpreadMassKilograms;
                            if (signedSpread > 0.0) {
                                outgoingSpread += signedSpread;
                            } else if (signedSpread < 0.0) {
                                incomingSpread += -signedSpread;
                            }
                        }
                    }

                    const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                    const double basaltMass = columns.basaltMassKilograms[cellIndex];
                    const double felsicMass = columns.felsicMassKilograms[cellIndex];
                    const double surfaceIronMass = columns.surfaceIronMassKilograms[cellIndex];
                    const double crustMass = basaltMass + felsicMass + surfaceIronMass;
                    const double mantleMass = columns.mantleMassKilograms[cellIndex];

                    const double maximumOutBasalt = 0.45 * basaltMass;
                    const double maximumOutFelsic = 0.45 * felsicMass;
                    const double maximumOutSurfaceIron = 0.45 * surfaceIronMass;
                    const double maximumOutKeel = 0.45 * columns.cratonicKeelThicknessMeters[cellIndex] * cellArea;
                    const double maximumReturnMantle = 0.20 * mantleMass;

                    double spreadDonorLimiter = 1.0;
                    double spreadReceiverLimiter = 1.0;
                    if (hasAnyActiveOrogen) {
                        const double excessDonorMass =
                            workspace.cellEffectiveExcessOrogenMeters[cellIndex] * felsicDensity * cellArea;
                        const double maximumDonorFelsic = std::min(0.25 * felsicMass, 0.50 * excessDonorMass);
                        spreadDonorLimiter =
                            outgoingSpread > maximumDonorFelsic ? (maximumDonorFelsic / outgoingSpread) : 1.0;
                        const double maximumReceiverMantle = 0.15 * mantleMass;
                        spreadReceiverLimiter =
                            incomingSpread > maximumReceiverMantle ? (maximumReceiverMantle / incomingSpread) : 1.0;
                    }

                    snapshotsPointer[cellIndex] = CellTransferSnapshot{
                        .basaltOutLimiter =
                            outgoingBasalt > maximumOutBasalt ? (maximumOutBasalt / outgoingBasalt) : 1.0,
                        .felsicOutLimiter =
                            outgoingFelsic > maximumOutFelsic ? (maximumOutFelsic / outgoingFelsic) : 1.0,
                        .surfaceIronOutLimiter = outgoingSurfaceIron > maximumOutSurfaceIron
                                                     ? (maximumOutSurfaceIron / outgoingSurfaceIron)
                                                     : 1.0,
                        .keelOutLimiter = outgoingKeel > maximumOutKeel ? (maximumOutKeel / outgoingKeel) : 1.0,
                        .inLimiter = incomingCrust > maximumReturnMantle ? (maximumReturnMantle / incomingCrust) : 1.0,
                        .spreadDonorLimiter = spreadDonorLimiter,
                        .spreadReceiverLimiter = spreadReceiverLimiter,
                        .keelVolumePerFelsicMassCubicMetersPerKilogram =
                            felsicMass > 0.0
                                ? ((columns.cratonicKeelThicknessMeters[cellIndex] * cellArea) / felsicMass)
                                : 0.0,
                        .crustSpecificEnergyJoulesPerKilogram =
                            crustMass > 0.0 ? (columns.crustInternalEnergyJoules[cellIndex] / crustMass) : 0.0,
                        .mantleSpecificEnergyJoulesPerKilogram =
                            columns.mantleInternalEnergyJoules[cellIndex] / std::max(mantleMass, 1.0),
                        .crustAgeSeconds = columns.crustAgeSeconds[cellIndex],
                        .relaxedMassPerCrustMass =
                            crustMass > 0.0
                                ? std::max(0.0, (columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[cellIndex] *
                                                 cellArea) /
                                                    crustMass)
                                : 1.0,
                        .lithosphereThicknessMeters = columns.lithosphereThicknessMeters[cellIndex],
                        .brittleDamage = columns.brittleDamage[cellIndex],
                        .lithosphereFabric = columns.lithosphereFabric[cellIndex],
                        .inverseAreaPerSquareMeter = 1.0 / cellArea,
                    };
                }
            });

        // Fused Cell Pass 4: Evaluate exact canonical first->second advection & spreading transfers on the fly from
        // immutable Pass-2/3 state (strict bit-for-bit antisymmetry & machine-precision conservation) and commit.
        planetColumns::dispatchDeterministicChunks(
            cellCount, cellChunkSize, workQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const std::uint32_t columnIndex = static_cast<std::uint32_t>(cellIndex);
                    const auto& selfSnapshot = snapshotsPointer[columnIndex];
                    const double oldCrustMass = columns.basaltMassKilograms[columnIndex] +
                                                columns.felsicMassKilograms[columnIndex] +
                                                columns.surfaceIronMassKilograms[columnIndex];
                    const double oldAgeMass = oldCrustMass * selfSnapshot.crustAgeSeconds;
                    const double oldRelaxedMass =
                        columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex] /
                        selfSnapshot.inverseAreaPerSquareMeter;

                    double basaltDelta = 0.0;
                    double felsicDelta = 0.0;
                    double surfaceIronDelta = 0.0;
                    double mantleDelta = 0.0;
                    double crustEnergyDelta = 0.0;
                    double mantleEnergyDelta = 0.0;
                    double keelVolumeDelta = 0.0;
                    double ageMassDelta = 0.0;
                    double relaxedMassDelta = 0.0;
                    double lithosphereSquaredAreaDelta = 0.0;
                    double totalLithosphereInflowAreaSquareMeters = 0.0;
                    double netOutflowAreaSquareMeters = 0.0;
                    double damageAdvectionAreaSum = 0.0;
                    double minimumNeighborDamage = selfSnapshot.brittleDamage;
                    double maximumNeighborDamage = selfSnapshot.brittleDamage;
                    double fabricAdvectionAreaSum = 0.0;
                    double minimumNeighborFabric = selfSnapshot.lithosphereFabric;
                    double maximumNeighborFabric = selfSnapshot.lithosphereFabric;

                    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[columnIndex];
                    const auto& incidentEdges = grid.cellIncidentEdgeIndices[columnIndex];
                    const auto& incidentSigns = grid.cellIncidentEdgeSigns[columnIndex];

                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t edgeIndex = incidentEdges[slot];
                        const double sign = static_cast<double>(incidentSigns[slot]);
                        const auto& raw = rawTransfersPointer[edgeIndex];
                        const auto& commitEdge = preparedCommitPointer[edgeIndex];
                        const std::uint32_t neighborIndex = (commitEdge.firstCellIndex == columnIndex)
                                                                ? commitEdge.secondCellIndex
                                                                : commitEdge.firstCellIndex;
                        const double riftRetention = edgeIndex < edgeRiftOpeningFactor.size()
                                                         ? std::clamp(1.0 - edgeRiftOpeningFactor[edgeIndex], 0.0, 1.0)
                                                         : 1.0;
                        const double neighborDamage = riftRetention * snapshotsPointer[neighborIndex].brittleDamage;
                        minimumNeighborDamage = std::min(minimumNeighborDamage, neighborDamage);
                        maximumNeighborDamage = std::max(maximumNeighborDamage, neighborDamage);
                        const double neighborFabric = snapshotsPointer[neighborIndex].lithosphereFabric;
                        minimumNeighborFabric = std::min(minimumNeighborFabric, neighborFabric);
                        maximumNeighborFabric = std::max(maximumNeighborFabric, neighborFabric);

                        double signedBasalt = 0.0;
                        double signedFelsic = 0.0;
                        double signedSurfaceIron = 0.0;
                        double signedCrustEnergy = 0.0;
                        double signedReturnMantleEnergy = 0.0;
                        double signedKeel = 0.0;
                        double signedAge = 0.0;
                        double signedRelaxedMass = 0.0;

                        if (commitEdge.directionSign != 0.0) {
                            const bool forward = commitEdge.directionSign > 0.0;
                            const std::uint32_t upwind =
                                forward ? commitEdge.firstCellIndex : commitEdge.secondCellIndex;
                            const std::uint32_t downwind =
                                forward ? commitEdge.secondCellIndex : commitEdge.firstCellIndex;
                            const auto& upwindSnapshot = snapshotsPointer[upwind];
                            const auto& downwindSnapshot = snapshotsPointer[downwind];
                            const double inLimiter = downwindSnapshot.inLimiter;

                            const double movedBasalt =
                                raw.rawBasaltMassKilograms * std::min(upwindSnapshot.basaltOutLimiter, inLimiter);
                            const double movedFelsic =
                                raw.rawFelsicMassKilograms * std::min(upwindSnapshot.felsicOutLimiter, inLimiter);
                            const double movedSurfaceIron = raw.rawSurfaceIronMassKilograms *
                                                            std::min(upwindSnapshot.surfaceIronOutLimiter, inLimiter);
                            const double movedCrustMass = movedBasalt + movedFelsic + movedSurfaceIron;
                            const double movedCrustEnergy =
                                movedCrustMass * upwindSnapshot.crustSpecificEnergyJoulesPerKilogram;
                            const double returnMantleEnergy =
                                movedCrustMass * downwindSnapshot.mantleSpecificEnergyJoulesPerKilogram;
                            const double movedKeelVolume =
                                raw.rawKeelVolumeCubicMeters * std::min(upwindSnapshot.keelOutLimiter, inLimiter);

                            signedBasalt = commitEdge.directionSign * movedBasalt;
                            signedFelsic = commitEdge.directionSign * movedFelsic;
                            signedSurfaceIron = commitEdge.directionSign * movedSurfaceIron;
                            signedCrustEnergy = commitEdge.directionSign * movedCrustEnergy;
                            signedReturnMantleEnergy = commitEdge.directionSign * returnMantleEnergy;
                            signedKeel = commitEdge.directionSign * movedKeelVolume;
                            signedAge = commitEdge.directionSign * (movedCrustMass * upwindSnapshot.crustAgeSeconds);
                            signedRelaxedMass =
                                commitEdge.directionSign * (movedCrustMass * upwindSnapshot.relaxedMassPerCrustMass);

                            const double signedFlow = sign * commitEdge.directionSign;
                            const double signedSweptArea =
                                signedFlow * preparedAdvectionPointer[edgeIndex].sweptAreaSquareMeters;
                            netOutflowAreaSquareMeters += signedSweptArea;
                            damageAdvectionAreaSum -=
                                signedSweptArea * (edgeFaceDamagePointer[edgeIndex] - selfSnapshot.brittleDamage);
                            fabricAdvectionAreaSum -=
                                signedSweptArea * (edgeFaceFabricPointer[edgeIndex] - selfSnapshot.lithosphereFabric);
                            if (signedFlow < 0.0) {
                                const double upwindLithosphere = upwindSnapshot.lithosphereThicknessMeters;
                                const double downwindLithosphere = downwindSnapshot.lithosphereThicknessMeters;
                                const double inflowArea = commitEdge.downwindLithosphereAreaFactor;
                                totalLithosphereInflowAreaSquareMeters += inflowArea;
                                lithosphereSquaredAreaDelta += inflowArea * (upwindLithosphere * upwindLithosphere -
                                                                             downwindLithosphere * downwindLithosphere);
                            }
                        }

                        if (raw.rawSignedSpreadMassKilograms != 0.0) {
                            const bool firstIsDonor = raw.rawSignedSpreadMassKilograms > 0.0;
                            const double spreadDirection = firstIsDonor ? 1.0 : -1.0;
                            const std::uint32_t donor =
                                firstIsDonor ? commitEdge.firstCellIndex : commitEdge.secondCellIndex;
                            const std::uint32_t receiver =
                                firstIsDonor ? commitEdge.secondCellIndex : commitEdge.firstCellIndex;
                            const auto& donorSnapshot = snapshotsPointer[donor];
                            const auto& receiverSnapshot = snapshotsPointer[receiver];
                            const double spreadLimiter =
                                std::min(donorSnapshot.spreadDonorLimiter, receiverSnapshot.spreadReceiverLimiter);
                            const double spreadMass = std::abs(raw.rawSignedSpreadMassKilograms * spreadLimiter);

                            signedFelsic += spreadDirection * spreadMass;
                            signedKeel += spreadDirection *
                                          (spreadMass * donorSnapshot.keelVolumePerFelsicMassCubicMetersPerKilogram);
                            signedCrustEnergy +=
                                spreadDirection * (spreadMass * donorSnapshot.crustSpecificEnergyJoulesPerKilogram);
                            signedReturnMantleEnergy +=
                                spreadDirection * (spreadMass * receiverSnapshot.mantleSpecificEnergyJoulesPerKilogram);
                            signedAge += spreadDirection * (spreadMass * donorSnapshot.crustAgeSeconds);
                            signedRelaxedMass += spreadDirection * (spreadMass * donorSnapshot.relaxedMassPerCrustMass);
                        }

                        basaltDelta -= sign * signedBasalt;
                        felsicDelta -= sign * signedFelsic;
                        surfaceIronDelta -= sign * signedSurfaceIron;
                        mantleDelta += sign * (signedBasalt + signedFelsic + signedSurfaceIron);
                        crustEnergyDelta -= sign * signedCrustEnergy;
                        mantleEnergyDelta += sign * signedReturnMantleEnergy;
                        keelVolumeDelta -= sign * signedKeel;
                        ageMassDelta -= sign * signedAge;
                        relaxedMassDelta -= sign * signedRelaxedMass;
                    }

                    columns.basaltMassKilograms[columnIndex] =
                        std::max(0.0, columns.basaltMassKilograms[columnIndex] + basaltDelta);
                    columns.felsicMassKilograms[columnIndex] =
                        std::max(0.0, columns.felsicMassKilograms[columnIndex] + felsicDelta);
                    columns.surfaceIronMassKilograms[columnIndex] =
                        std::max(0.0, columns.surfaceIronMassKilograms[columnIndex] + surfaceIronDelta);
                    columns.mantleMassKilograms[columnIndex] =
                        std::max(1.0, columns.mantleMassKilograms[columnIndex] + mantleDelta);
                    columns.crustInternalEnergyJoules[columnIndex] =
                        std::max(0.0, columns.crustInternalEnergyJoules[columnIndex] + crustEnergyDelta);
                    columns.mantleInternalEnergyJoules[columnIndex] =
                        std::max(1.0, columns.mantleInternalEnergyJoules[columnIndex] + mantleEnergyDelta);

                    const double inverseArea = selfSnapshot.inverseAreaPerSquareMeter;
                    columns.cratonicKeelThicknessMeters[columnIndex] =
                        std::clamp(columns.cratonicKeelThicknessMeters[columnIndex] + keelVolumeDelta * inverseArea,
                                   0.0, maximumCratonicKeelThicknessMeters);

                    const double currentLithosphere = selfSnapshot.lithosphereThicknessMeters;
                    const double minimumLithosphere = planetColumns::minimumLithosphereThicknessMeters;
                    // Cell-level inflow-sum cap guarantees the H_L^2 advective update stays a strict convex
                    // combination within [min(H_L^2), max(H_L^2)] even when multiple edges converge into one column.
                    const double lithosphereInflowFraction = totalLithosphereInflowAreaSquareMeters * inverseArea;
                    const double lithosphereInflowLimiter =
                        lithosphereInflowFraction > 0.90 ? (0.90 / lithosphereInflowFraction) : 1.0;
                    double updatedLithosphere =
                        std::sqrt(std::max(currentLithosphere * currentLithosphere +
                                               lithosphereInflowLimiter * lithosphereSquaredAreaDelta * inverseArea,
                                           minimumLithosphere * minimumLithosphere));
                    // Pure-shear McKenzie (1978) divergent lithospheric thinning along actively rifting zones and
                    // gentle convergent lithospheric thickening under horizontal shortening (div < 0), exact 1.0 under
                    // rigid-body rotation on S^2 and capped cleanly at isostaticCompensationDepthMeters.
                    const double netAreaDivergence = netOutflowAreaSquareMeters * inverseArea;
                    const double divergenceThinning = netAreaDivergence > 0.0 ? std::exp(-netAreaDivergence) : 1.0;
                    if (netAreaDivergence > 0.0) {
                        updatedLithosphere *= divergenceThinning;
                    } else if (netAreaDivergence < 0.0) {
                        const double convergentThickeningFactor = std::exp(std::min(-0.5 * netAreaDivergence, 0.25));
                        updatedLithosphere *= convergentThickeningFactor;
                    }
                    columns.lithosphereThicknessMeters[columnIndex] = std::clamp(
                        updatedLithosphere, minimumLithosphere, planetColumns::isostaticCompensationDepthMeters);

                    // 2nd-order Darwish-Moukalled MC TVD advective transport of both brittleDamage and
                    // lithosphereFabric clamped strictly to the local 1-ring discrete maximum principle (prevents
                    // 1st-order sideways fault smearing and preserves razor-sharp fractal coastlines over 4.56 Gyr).
                    // Pure-shear divergent asthenosphere upwelling (netAreaDivergence > 0; McKenzie 1978) dilutes
                    // ridge-axis damage by the fraction of fresh intact lithosphere accreted in the substep.
                    double updatedDamage =
                        std::clamp(selfSnapshot.brittleDamage + damageAdvectionAreaSum * inverseArea,
                                   std::max(0.0, minimumNeighborDamage),
                                   std::min(columnFracture::maximumDamageValue, maximumNeighborDamage));
                    if (netAreaDivergence > 0.0) {
                        updatedDamage *= divergenceThinning;
                    }
                    columns.brittleDamage[columnIndex] = updatedDamage;
                    columns.lithosphereFabric[columnIndex] =
                        std::clamp(selfSnapshot.lithosphereFabric + fabricAdvectionAreaSum * inverseArea,
                                   std::max(-1.0, minimumNeighborFabric), std::min(1.0, maximumNeighborFabric));

                    const double newCrustMass = columns.basaltMassKilograms[columnIndex] +
                                                columns.felsicMassKilograms[columnIndex] +
                                                columns.surfaceIronMassKilograms[columnIndex];
                    if (newCrustMass > 0.0) {
                        columns.crustAgeSeconds[columnIndex] =
                            std::max(0.0, (oldAgeMass + ageMassDelta) / newCrustMass);
                        columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex] =
                            std::max(0.0, (oldRelaxedMass + relaxedMassDelta) * inverseArea);
                    }
                    recomputeColumnCrustAndMantleTemperaturesWithInverseArea(columns, columnIndex, inverseArea);
                    // Keep negative slab buoyancy live inside every CFL substep before arc differentiation reads it.
                    columns.slabPullLoadKilogramsPerSquareMeter[columnIndex] =
                        computeColumnNegativeBuoyancyKilogramsPerSquareMeter(columns, columnIndex);
                }
            });

        // Sparse differentiation pass (ridge basalt, adiabatic decompression melt, subduction recycling, RT
        // delamination, TTG).
        differentiateCrustalColumnsSubstep(
            columns, ridgeRateFactor, subductionRateFactor, workspace.differentiationWorkspace, summary, workQueue,
            compactGeometry.get(), archeanTtgRateFactor, decompressionMeltRateFactor, surfaceResurfacingOut);
    }
}

inline void advectAndDifferentiateCrustalColumns(planetColumns::PlanetColumns& columns,
                                                 std::span<const double> edgeNormalVelocityMetersPerSecond,
                                                 double durationSeconds, std::uint32_t substepCount,
                                                 ColumnTectonicsStepSummary& summary,
                                                 core::WorkQueue* workQueue = nullptr,
                                                 std::span<const double> edgeRiftOpeningFactor = {},
                                                 ColumnSurfaceResurfacingOutput* surfaceResurfacingOut = nullptr) {
    // Thread-local persistent workspace eliminates ~24 MB heap alloc + page-fault churn on every tectonic step.
    thread_local CrustalAdvectionWorkspace reusableWorkspace{};
    advectAndDifferentiateCrustalColumnsWithWorkspace(columns, edgeNormalVelocityMetersPerSecond, durationSeconds,
                                                      substepCount, summary, reusableWorkspace, workQueue,
                                                      edgeRiftOpeningFactor, surfaceResurfacingOut);
}

} // namespace derivean::simulation::columnTectonics
