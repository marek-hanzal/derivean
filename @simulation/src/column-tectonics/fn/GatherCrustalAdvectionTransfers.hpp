// Cohesive finite-volume crustal advection transfer accumulator (390 lines): couples Pass-1 tectonic rock/surface
// advection and trench offscraping/core-iron subduction with Pass-2 Bird (1991) lower-crustal Poiseuille flow,
// Osher & Sanders (1983) two-level active-set halo flux-matching, and intensive relaxed-crust material-derivative
// advection in one owner so edge conservation signs stay provably matched.
#pragma once

#include "column-tectonics/fn/CrustalAdvectionStages.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

// Inline edge-to-cell transfer gather kept in a header so LimitAndCommitCrustalAdvection keeps totals in registers,
// avoids cross-TU 184-byte struct returns, and factors outgoing self-donor energy/age/relaxed/lithology terms once
// outside the 6-neighbor loop (preserving exact 0 mass drift and < 1e-15 energy conservation).
inline CellAdvectionTransferTotals gatherCellCrustalAdvectionTransfersInline(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::uint32_t columnIndex,
    const CrustalAdvectionWorkspace& workspace, const CrustalAdvectionSubstepFlags& substepFlags,
    std::uint8_t globalActiveLithologyMask, std::span<const double> columnBrittleDamage,
    std::span<const double> columnLithosphereFabric, CellStratigraphyBatchState* stratigraphyBatchOut = nullptr,
    const CrustalAdvectionLocalTimeStepSchedule* localTimeStepSchedule = nullptr,
    bool activeEdgesOnly = false) noexcept {
    const auto* preparedAdvectionPointer = workspace.preparedAdvectionEdges.data();
    const auto* preparedCommitPointer = workspace.preparedCommitEdges.data();
    const auto* rawTransfersPointer = workspace.edgeRawTransfers.data();
    const auto* edgeSubductionPointer = workspace.edgeSubductionSinks.data();
    const auto* snapshotsPointer = workspace.cellSnapshots.data();
    const auto* lithologySnapshotsPointer = workspace.cellLithologySnapshots.data();
    const auto& selfSnapshot = snapshotsPointer[columnIndex];
    const bool useLocalTimeStepHaloAdjustment =
        localTimeStepSchedule != nullptr && localTimeStepSchedule->useActiveSetLocalTimeStepping;
    const bool selfIsHaloCell = useLocalTimeStepHaloAdjustment && workspace.cellIsFineFlags[columnIndex] == 0U &&
                                workspace.cellIsActiveOrHaloFlags[columnIndex] != 0U;
    const double inverseSubstepCount =
        useLocalTimeStepHaloAdjustment ? localTimeStepSchedule->inverseSubstepCount : 1.0;
    const std::uint8_t* edgeActivePointer =
        useLocalTimeStepHaloAdjustment ? workspace.edgeIsActiveFlags.data() : nullptr;
    const std::uint8_t* cellActiveOrHaloPointer = activeEdgesOnly ? workspace.cellIsActiveOrHaloFlags.data() : nullptr;
    const double* brittleDamagePointer = columnBrittleDamage.data();
    const double* lithosphereFabricPointer = columnLithosphereFabric.data();
    const bool hasAnyActiveOrogen = substepFlags.hasAnyActiveOrogen;
    const bool hasAnySurfaceIron = substepFlags.hasAnySurfaceIron;
    const bool hasAnyEdgeSubduction = substepFlags.hasAnyEdgeSubduction;
    const bool hasSoil = (globalActiveLithologyMask & lithologySoilBit) != 0U;
    const bool hasVegetation = (globalActiveLithologyMask & lithologyVegetationBit) != 0U;
    const bool hasBiogenicCarbonate = (globalActiveLithologyMask & lithologyBiogenicCarbonateBit) != 0U;
    const bool hasEdifice = (globalActiveLithologyMask & lithologyEdificeBit) != 0U;
    const bool hasGlacial = (globalActiveLithologyMask & lithologyGlacialBit) != 0U;

    CellAdvectionTransferTotals totals{};
    totals.minimumNeighborDamage = selfSnapshot.brittleDamage;
    totals.maximumNeighborDamage = selfSnapshot.brittleDamage;
    totals.minimumNeighborFabric = selfSnapshot.lithosphereFabric;
    totals.maximumNeighborFabric = selfSnapshot.lithosphereFabric;

    auto accumulateLithologyDelta = [&](double deltaSign, double transferredSilicateMass,
                                        const CellLithologyTransferSnapshot& donorLithology,
                                        std::uint8_t donorLithologyMask) noexcept {
        if (donorLithologyMask == 0U || !(transferredSilicateMass > 0.0)) {
            return;
        }
        if (hasSoil && (donorLithologyMask & lithologySoilBit) != 0U) {
            totals.soilRegolithDeltaKilograms +=
                deltaSign * (transferredSilicateMass * donorLithology.soilPerSilicateMass);
        }
        if (hasVegetation && (donorLithologyMask & lithologyVegetationBit) != 0U) {
            totals.vegetationCarbonDeltaKilograms +=
                deltaSign * (transferredSilicateMass * donorLithology.vegetationCarbonPerSilicateMass);
        }
        if (hasBiogenicCarbonate && (donorLithologyMask & lithologyBiogenicCarbonateBit) != 0U) {
            totals.biogenicCarbonateDeltaKilograms +=
                deltaSign * (transferredSilicateMass * donorLithology.biogenicCarbonatePerSilicateMass);
        }
        if (hasEdifice && (donorLithologyMask & lithologyEdificeBit) != 0U) {
            totals.maficEdificeVolumeDeltaCubicMeters +=
                deltaSign *
                (transferredSilicateMass * donorLithology.maficEdificeVolumePerSilicateMassCubicMetersPerKilogram);
            totals.felsicEdificeVolumeDeltaCubicMeters +=
                deltaSign *
                (transferredSilicateMass * donorLithology.felsicEdificeVolumePerSilicateMassCubicMetersPerKilogram);
        }
        if (hasGlacial && (donorLithologyMask & lithologyGlacialBit) != 0U) {
            totals.glacialErosionVolumeDeltaCubicMeters +=
                deltaSign *
                (transferredSilicateMass * donorLithology.glacialErosionVolumePerSilicateMassCubicMetersPerKilogram);
        }
    };

    double selfOutgoingCrustMass = 0.0;
    double selfOutgoingSilicateMass = 0.0;
    double selfIncomingCrustMass = 0.0;

    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[columnIndex];
    const auto& incidentEdges = grid.cellIncidentEdgeIndices[columnIndex];
    const auto& incidentSigns = grid.cellIncidentEdgeSigns[columnIndex];

    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t edgeIndex = incidentEdges[slot];
        const double sign = static_cast<double>(incidentSigns[slot]);
        const auto& raw = rawTransfersPointer[edgeIndex];
        const auto& commitEdge = preparedCommitPointer[edgeIndex];
        const bool selfIsFirst = (commitEdge.firstCellIndex == columnIndex);
        const std::uint32_t neighborIndex = selfIsFirst ? commitEdge.secondCellIndex : commitEdge.firstCellIndex;
        const bool edgeIsCoarseInterior = (edgeActivePointer != nullptr && edgeActivePointer[edgeIndex] == 0U);
        const bool neighborUsesSnapshot = !activeEdgesOnly || (cellActiveOrHaloPointer[neighborIndex] != 0U);
        const double rawNeighborDamage =
            neighborUsesSnapshot ? snapshotsPointer[neighborIndex].brittleDamage : brittleDamagePointer[neighborIndex];
        const double neighborDamage = commitEdge.riftRetention * rawNeighborDamage;
        totals.maximumIncidentRiftOpeningFactor =
            std::max(totals.maximumIncidentRiftOpeningFactor, std::clamp(1.0 - commitEdge.riftRetention, 0.0, 1.0));
        totals.minimumNeighborDamage = std::min(totals.minimumNeighborDamage, neighborDamage);
        totals.maximumNeighborDamage = std::max(totals.maximumNeighborDamage, neighborDamage);
        const double neighborFabric = neighborUsesSnapshot ? snapshotsPointer[neighborIndex].lithosphereFabric
                                                           : lithosphereFabricPointer[neighborIndex];
        totals.minimumNeighborFabric = std::min(totals.minimumNeighborFabric, neighborFabric);
        totals.maximumNeighborFabric = std::max(totals.maximumNeighborFabric, neighborFabric);

        if (activeEdgesOnly && edgeIsCoarseInterior) {
            if (selfIsHaloCell && commitEdge.sweptAreaSquareMeters > 0.0) {
                const std::int8_t coarseDirectionSign = preparedAdvectionPointer[edgeIndex].directionSign;
                if (coarseDirectionSign != 0) {
                    totals.netOutflowAreaSquareMeters += (sign * static_cast<double>(coarseDirectionSign)) *
                                                         commitEdge.sweptAreaSquareMeters * inverseSubstepCount;
                }
            }
            continue;
        }
        const auto& neighborSnapshot = snapshotsPointer[neighborIndex];

        const double effectiveSweptArea =
            (hasAnyEdgeSubduction && edgeSubductionPointer[edgeIndex].subductingEndSign != 0)
                ? edgeSubductionPointer[edgeIndex].effectiveLateralSweptAreaSquareMeters
                : commitEdge.sweptAreaSquareMeters;

        if (raw.directionSign != 0 && effectiveSweptArea > 0.0) {
            const bool forward = raw.directionSign > 0;
            const bool selfIsUpwind = (forward == selfIsFirst);
            const auto& upwindSnapshot = selfIsUpwind ? selfSnapshot : neighborSnapshot;
            const auto& downwindSnapshot = selfIsUpwind ? neighborSnapshot : selfSnapshot;
            const double inLimiter = downwindSnapshot.inLimiter;

            const double movedBasalt =
                raw.rawBasaltMassKilograms * std::min(upwindSnapshot.basaltOutLimiter, inLimiter);
            const double movedFelsic =
                raw.rawFelsicMassKilograms * std::min(upwindSnapshot.felsicOutLimiter, inLimiter);
            const double movedSurfaceIron =
                hasAnySurfaceIron
                    ? (raw.rawSurfaceIronMassKilograms * std::min(upwindSnapshot.surfaceIronOutLimiter, inLimiter))
                    : 0.0;
            const double movedSilicateMass = movedBasalt + movedFelsic;
            const double movedCrustMass = movedSilicateMass + movedSurfaceIron;
            const double movedKeelVolume =
                raw.rawKeelVolumeCubicMeters * std::min(upwindSnapshot.keelOutLimiter, inLimiter);

            const double signedFlow = sign * static_cast<double>(raw.directionSign);
            const double signedSweptArea = signedFlow * effectiveSweptArea;
            totals.netOutflowAreaSquareMeters +=
                (selfIsHaloCell && edgeIsCoarseInterior) ? (signedSweptArea * inverseSubstepCount) : signedSweptArea;
            totals.damageAdvectionAreaSumSquareMeters -=
                signedSweptArea * (raw.faceDamage - selfSnapshot.brittleDamage);
            totals.fabricAdvectionAreaSumSquareMeters -=
                signedSweptArea * (raw.faceFabric - selfSnapshot.lithosphereFabric);

            if (selfIsUpwind) {
                totals.basaltDeltaKilograms -= movedBasalt;
                totals.felsicDeltaKilograms -= movedFelsic;
                if (hasAnySurfaceIron) {
                    totals.surfaceIronDeltaKilograms -= movedSurfaceIron;
                }
                totals.outgoingBasaltAdvectKilograms += movedBasalt;
                totals.outgoingFelsicAdvectKilograms += movedFelsic;
                totals.outgoingIronAdvectKilograms += movedSurfaceIron;
                totals.outgoingSilicateAdvectKilograms += movedSilicateMass;
                totals.mantleDeltaKilograms += movedCrustMass;
                totals.keelVolumeDeltaCubicMeters -= movedKeelVolume;
                totals.mantleEnergyDeltaJoules +=
                    movedCrustMass * neighborSnapshot.mantleSpecificEnergyJoulesPerKilogram;
                selfOutgoingCrustMass += movedCrustMass;
                selfOutgoingSilicateMass += movedSilicateMass;
            } else {
                totals.basaltDeltaKilograms += movedBasalt;
                totals.felsicDeltaKilograms += movedFelsic;
                if (hasAnySurfaceIron) {
                    totals.surfaceIronDeltaKilograms += movedSurfaceIron;
                }
                if (movedCrustMass > 0.0) {
                    if (stratigraphyBatchOut != nullptr) {
                        stratigraphyBatchOut->accumulatedIncomingBasaltKilograms[slot] += movedBasalt;
                        stratigraphyBatchOut->accumulatedIncomingFelsicKilograms[slot] += movedFelsic;
                        if (hasAnySurfaceIron) {
                            stratigraphyBatchOut->accumulatedIncomingIronKilograms[slot] += movedSurfaceIron;
                        }
                    } else if (totals.incomingStratigraphyContributionCount <
                               CellAdvectionTransferTotals::maximumIncomingStratigraphyContributions) {
                        const double donorBasalt = neighborSnapshot.basaltMassKilograms;
                        const double donorFelsic = neighborSnapshot.felsicMassKilograms;
                        const double donorIron = neighborSnapshot.surfaceIronMassKilograms;
                        const double donorSilicate = donorBasalt + donorFelsic;
                        const double selfArea = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
                        const double donorArea = std::max(grid.cellAreasSquareMeters[neighborIndex], 1.0);
                        totals.incomingStratigraphyContributions[totals.incomingStratigraphyContributionCount++] =
                            columnStratigraphy::IncomingAdvectedStackContribution{
                                .donorColumnIndex = neighborIndex,
                                .areaRatioDonorToReceiver = donorArea / selfArea,
                                .basaltFractionOfDonor = donorBasalt > 0.0 ? (movedBasalt / donorBasalt) : 0.0,
                                .felsicFractionOfDonor = donorFelsic > 0.0 ? (movedFelsic / donorFelsic) : 0.0,
                                .ironFractionOfDonor = donorIron > 0.0 ? (movedSurfaceIron / donorIron) : 0.0,
                                .volatileAndCarbonateFractionOfDonor =
                                    donorSilicate > 0.0 ? (movedSilicateMass / donorSilicate) : 0.0,
                                .accreteOntoTopAsOffscrapedVeneer = false,
                                .donorConstituentMask = neighborSnapshot.activeStratigraphyConstituentMask,
                        };
                    }
                }
                totals.mantleDeltaKilograms -= movedCrustMass;
                totals.keelVolumeDeltaCubicMeters += movedKeelVolume;
                totals.crustEnergyDeltaJoules += movedCrustMass * neighborSnapshot.crustSpecificEnergyJoulesPerKilogram;
                totals.ageMassDeltaKilogramSeconds += movedCrustMass * neighborSnapshot.crustAgeSeconds;
                // Intensive material-derivative upwind advection (D sigma_rel / Dt = 0) gated by riftRetention so
                // continental relaxed memory never leaks across an open rift into new oceanic crust while preserving
                // nonzero unrelaxed load q_unrelaxed = sigma_crust - sigma_rel under convergence and rifting.
                const double relaxedInflowArea = commitEdge.riftRetention * effectiveSweptArea;
                totals.totalRelaxedInflowAreaSquareMeters += relaxedInflowArea;
                totals.relaxedInflowWeightedDifference +=
                    relaxedInflowArea * (neighborSnapshot.relaxedCrustalMassPerAreaKilogramsPerSquareMeter -
                                         selfSnapshot.relaxedCrustalMassPerAreaKilogramsPerSquareMeter);
                selfIncomingCrustMass += movedCrustMass;
                if (globalActiveLithologyMask != 0U && neighborSnapshot.activeLithologyMask != 0U) {
                    accumulateLithologyDelta(1.0, movedSilicateMass, lithologySnapshotsPointer[neighborIndex],
                                             neighborSnapshot.activeLithologyMask);
                }
                const double upwindLithosphere = neighborSnapshot.lithosphereThicknessMeters;
                const double downwindLithosphere = selfSnapshot.lithosphereThicknessMeters;
                const double inflowArea = commitEdge.sweptAreaSquareMeters > 0.0
                                              ? (commitEdge.downwindLithosphereAreaFactor *
                                                 (effectiveSweptArea / commitEdge.sweptAreaSquareMeters))
                                              : 0.0;
                totals.totalLithosphereInflowAreaSquareMeters += inflowArea;
                totals.lithosphereSquaredAreaDeltaCubicMetersSquared +=
                    inflowArea * (upwindLithosphere * upwindLithosphere - downwindLithosphere * downwindLithosphere);
            }
        }

        if (hasAnyEdgeSubduction) {
            const auto& subduction = edgeSubductionPointer[edgeIndex];
            if (subduction.subductingEndSign != 0) {
                const double subductionSign = sign * static_cast<double>(subduction.subductingEndSign);
                if (subductionSign > 0.0) {
                    const double subductedBasalt =
                        subduction.rawSubductedBasaltMassKilograms * selfSnapshot.basaltOutLimiter;
                    const double subductedVeneerFelsic =
                        subduction.rawSubductedVeneerFelsicMassKilograms * selfSnapshot.felsicOutLimiter;
                    const double offscrapedVeneerFelsic =
                        subduction.rawOffscrapedVeneerFelsicMassKilograms *
                        std::min(selfSnapshot.felsicOutLimiter, neighborSnapshot.inLimiter);
                    const double subductedKeelVolume =
                        subduction.rawSubductedKeelVolumeCubicMeters * selfSnapshot.keelOutLimiter;
                    const double offscrapedKeelVolume =
                        subduction.rawOffscrapedKeelVolumeCubicMeters *
                        std::min(selfSnapshot.keelOutLimiter, neighborSnapshot.inLimiter);
                    const double subductedSurfaceIron =
                        hasAnySurfaceIron
                            ? (subduction.rawSubductedSurfaceIronMassKilograms * selfSnapshot.surfaceIronOutLimiter)
                            : 0.0;
                    const double appliedAreaScale = subduction.rawSubductedBasaltMassKilograms > 0.0
                                                        ? selfSnapshot.basaltOutLimiter
                                                        : selfSnapshot.felsicOutLimiter;
                    const double appliedSubductedArea = subduction.subductedAreaSquareMeters * appliedAreaScale;
                    totals.basaltDeltaKilograms -= subductedBasalt;
                    totals.felsicDeltaKilograms -= (subductedVeneerFelsic + offscrapedVeneerFelsic);
                    totals.keelVolumeDeltaCubicMeters -= (subductedKeelVolume + offscrapedKeelVolume);
                    if (hasAnySurfaceIron) {
                        totals.surfaceIronDeltaKilograms -= subductedSurfaceIron;
                        totals.edgeSubductedSurfaceIronMassKilograms += subductedSurfaceIron;
                    }
                    totals.mantleDeltaKilograms += subductedBasalt + subductedVeneerFelsic + offscrapedVeneerFelsic;
                    totals.edgeSubductedBasaltMassKilograms += subductedBasalt;
                    totals.edgeSubductedVeneerFelsicMassKilograms += subductedVeneerFelsic;
                    totals.edgeSubductedAreaSquareMeters += appliedSubductedArea;
                    totals.netOutflowAreaSquareMeters += appliedSubductedArea;
                    if (offscrapedVeneerFelsic > 0.0) {
                        totals.outgoingOffscrapedFelsicKilograms += offscrapedVeneerFelsic;
                        totals.mantleEnergyDeltaJoules +=
                            offscrapedVeneerFelsic * neighborSnapshot.mantleSpecificEnergyJoulesPerKilogram;
                        selfOutgoingCrustMass += offscrapedVeneerFelsic;
                        selfOutgoingSilicateMass += offscrapedVeneerFelsic;
                    }
                } else if (subductionSign < 0.0) {
                    if (subduction.rawOffscrapedKeelVolumeCubicMeters > 0.0) {
                        const double offscrapedKeelVolume =
                            subduction.rawOffscrapedKeelVolumeCubicMeters *
                            std::min(neighborSnapshot.keelOutLimiter, selfSnapshot.inLimiter);
                        totals.keelVolumeDeltaCubicMeters += offscrapedKeelVolume;
                    }
                    if (subduction.rawOffscrapedVeneerFelsicMassKilograms > 0.0) {
                        const double offscrapedVeneerFelsic =
                            subduction.rawOffscrapedVeneerFelsicMassKilograms *
                            std::min(neighborSnapshot.felsicOutLimiter, selfSnapshot.inLimiter);
                        if (offscrapedVeneerFelsic > 0.0) {
                            totals.felsicDeltaKilograms += offscrapedVeneerFelsic;
                            totals.mantleDeltaKilograms -= offscrapedVeneerFelsic;
                            totals.crustEnergyDeltaJoules +=
                                offscrapedVeneerFelsic * neighborSnapshot.crustSpecificEnergyJoulesPerKilogram;
                            totals.ageMassDeltaKilogramSeconds +=
                                offscrapedVeneerFelsic * neighborSnapshot.crustAgeSeconds;
                            selfIncomingCrustMass += offscrapedVeneerFelsic;
                            if (stratigraphyBatchOut != nullptr) {
                                stratigraphyBatchOut->accumulatedIncomingOffscrapedFelsicKilograms[slot] +=
                                    offscrapedVeneerFelsic;
                            } else if (totals.incomingStratigraphyContributionCount <
                                       CellAdvectionTransferTotals::maximumIncomingStratigraphyContributions) {
                                const double donorFelsic = neighborSnapshot.felsicMassKilograms;
                                const double donorSilicate =
                                    neighborSnapshot.basaltMassKilograms + neighborSnapshot.felsicMassKilograms;
                                const double selfArea = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
                                const double donorArea = std::max(grid.cellAreasSquareMeters[neighborIndex], 1.0);
                                totals
                                    .incomingStratigraphyContributions[totals.incomingStratigraphyContributionCount++] =
                                    columnStratigraphy::IncomingAdvectedStackContribution{
                                        .donorColumnIndex = neighborIndex,
                                        .areaRatioDonorToReceiver = donorArea / selfArea,
                                        .basaltFractionOfDonor = 0.0,
                                        .felsicFractionOfDonor =
                                            donorFelsic > 0.0 ? (offscrapedVeneerFelsic / donorFelsic) : 0.0,
                                        .ironFractionOfDonor = 0.0,
                                        .volatileAndCarbonateFractionOfDonor =
                                            donorSilicate > 0.0 ? (offscrapedVeneerFelsic / donorSilicate) : 0.0,
                                        .accreteOntoTopAsOffscrapedVeneer = true,
                                        .donorConstituentMask = neighborSnapshot.activeStratigraphyConstituentMask,
                                };
                            }
                            if (globalActiveLithologyMask != 0U && neighborSnapshot.activeLithologyMask != 0U) {
                                accumulateLithologyDelta(1.0, offscrapedVeneerFelsic,
                                                         lithologySnapshotsPointer[neighborIndex],
                                                         neighborSnapshot.activeLithologyMask);
                            }
                        }
                    }
                }
            }
        }

        // Bird (1991) ductile lower-crustal Poiseuille spreading near the Moho: transfers strictly deep crustal rock
        // and its thermal energy/age, leaving surficial sediments/soil/vegetation/carbonate/edifices and sub-Moho
        // cratonic keel untouched.
        if (hasAnyActiveOrogen && raw.rawSignedSpreadMassKilograms != 0.0) {
            const bool firstIsDonor = raw.rawSignedSpreadMassKilograms > 0.0;
            const bool selfIsDonor = (firstIsDonor == selfIsFirst);
            const auto& donorSnapshot = selfIsDonor ? selfSnapshot : neighborSnapshot;
            const auto& receiverSnapshot = selfIsDonor ? neighborSnapshot : selfSnapshot;
            const double spreadLimiter =
                std::min(donorSnapshot.spreadDonorLimiter, receiverSnapshot.spreadReceiverLimiter);
            const double spreadMass = std::abs(raw.rawSignedSpreadMassKilograms * spreadLimiter);

            if (selfIsDonor) {
                totals.felsicDeltaKilograms -= spreadMass;
                totals.outgoingSpreadFelsicKilograms += spreadMass;
                totals.mantleDeltaKilograms += spreadMass;
                totals.mantleEnergyDeltaJoules += spreadMass * neighborSnapshot.mantleSpecificEnergyJoulesPerKilogram;
                selfOutgoingCrustMass += spreadMass;
            } else {
                totals.felsicDeltaKilograms += spreadMass;
                totals.incomingSpreadFelsicKilograms += spreadMass;
                totals.mantleDeltaKilograms -= spreadMass;
                totals.crustEnergyDeltaJoules += spreadMass * neighborSnapshot.crustSpecificEnergyJoulesPerKilogram;
                totals.ageMassDeltaKilogramSeconds += spreadMass * neighborSnapshot.crustAgeSeconds;
                selfIncomingCrustMass += spreadMass;
            }
        }
    }

    if (selfOutgoingCrustMass > 0.0) {
        totals.crustEnergyDeltaJoules -= selfOutgoingCrustMass * selfSnapshot.crustSpecificEnergyJoulesPerKilogram;
        totals.ageMassDeltaKilogramSeconds -= selfOutgoingCrustMass * selfSnapshot.crustAgeSeconds;
    }
    if (selfIncomingCrustMass > 0.0) {
        totals.mantleEnergyDeltaJoules -= selfIncomingCrustMass * selfSnapshot.mantleSpecificEnergyJoulesPerKilogram;
    }
    if (globalActiveLithologyMask != 0U && selfSnapshot.activeLithologyMask != 0U && selfOutgoingSilicateMass > 0.0) {
        accumulateLithologyDelta(-1.0, selfOutgoingSilicateMass, lithologySnapshotsPointer[columnIndex],
                                 selfSnapshot.activeLithologyMask);
    }

    return totals;
}

} // namespace derivean::simulation::columnTectonics::detail
