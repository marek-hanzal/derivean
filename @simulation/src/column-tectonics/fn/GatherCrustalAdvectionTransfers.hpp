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
    std::uint8_t globalActiveLithologyMask) noexcept {
    const auto* preparedCommitPointer = workspace.preparedCommitEdges.data();
    const auto* rawTransfersPointer = workspace.edgeRawTransfers.data();
    const auto* snapshotsPointer = workspace.cellSnapshots.data();
    const auto* lithologySnapshotsPointer = workspace.cellLithologySnapshots.data();
    const auto& selfSnapshot = snapshotsPointer[columnIndex];
    const bool hasAnyActiveOrogen = substepFlags.hasAnyActiveOrogen;
    const bool hasAnySurfaceIron = substepFlags.hasAnySurfaceIron;
    const bool hasCoarseFine = (globalActiveLithologyMask & lithologyCoarseFineBit) != 0U;
    const bool hasSoil = (globalActiveLithologyMask & lithologySoilBit) != 0U;
    const bool hasVegetation = (globalActiveLithologyMask & lithologyVegetationBit) != 0U;
    const bool hasCarbonate = (globalActiveLithologyMask & lithologyCarbonateBit) != 0U;
    const bool hasBiogenicCarbonate = (globalActiveLithologyMask & lithologyBiogenicCarbonateBit) != 0U;
    const bool hasSedimentOrCarbonate = hasCoarseFine || hasCarbonate;
    const bool hasEvaporite = (globalActiveLithologyMask & lithologyEvaporiteBit) != 0U;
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
        double movedCoarse = 0.0;
        double movedFine = 0.0;
        double movedCarbonate = 0.0;
        if (hasCoarseFine && (donorLithologyMask & lithologyCoarseFineBit) != 0U) {
            movedCoarse = transferredSilicateMass * donorLithology.coarsePerSilicateMass;
            movedFine = transferredSilicateMass * donorLithology.finePerSilicateMass;
            totals.coarseSiliciclasticDeltaKilograms += deltaSign * movedCoarse;
            totals.fineSiliciclasticDeltaKilograms += deltaSign * movedFine;
        }
        if (hasSoil && (donorLithologyMask & lithologySoilBit) != 0U) {
            totals.soilRegolithDeltaKilograms +=
                deltaSign * (transferredSilicateMass * donorLithology.soilPerSilicateMass);
        }
        if (hasVegetation && (donorLithologyMask & lithologyVegetationBit) != 0U) {
            totals.vegetationCarbonDeltaKilograms +=
                deltaSign * (transferredSilicateMass * donorLithology.vegetationCarbonPerSilicateMass);
        }
        if (hasCarbonate && (donorLithologyMask & lithologyCarbonateBit) != 0U) {
            movedCarbonate = transferredSilicateMass * donorLithology.carbonatePerSilicateMass;
            totals.crustCarbonateDeltaKilograms += deltaSign * movedCarbonate;
            if (hasBiogenicCarbonate && (donorLithologyMask & lithologyBiogenicCarbonateBit) != 0U) {
                const double movedBiogenicCarbonate =
                    std::min(movedCarbonate, transferredSilicateMass * donorLithology.biogenicCarbonatePerSilicateMass);
                totals.biogenicCarbonateDeltaKilograms += deltaSign * movedBiogenicCarbonate;
            }
        }
        if (hasSedimentOrCarbonate && (donorLithologyMask & (lithologyCoarseFineBit | lithologyCarbonateBit)) != 0U) {
            const double movedSediment =
                movedCoarse + movedFine + planetColumns::computeStoichiometricCarbonateMassKilograms(movedCarbonate);
            totals.lithificationSedimentDeltaKilograms +=
                deltaSign * (movedSediment * donorLithology.sedimentLithificationFraction);
        }
        if (hasEvaporite && (donorLithologyMask & lithologyEvaporiteBit) != 0U) {
            totals.evaporiteVolumeDeltaCubicMeters +=
                deltaSign *
                (transferredSilicateMass * donorLithology.evaporiteVolumePerSilicateMassCubicMetersPerKilogram);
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
    double selfOutgoingSpreadMass = 0.0;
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
        const auto& neighborSnapshot = snapshotsPointer[neighborIndex];
        const double neighborDamage = commitEdge.riftRetention * neighborSnapshot.brittleDamage;
        totals.minimumNeighborDamage = std::min(totals.minimumNeighborDamage, neighborDamage);
        totals.maximumNeighborDamage = std::max(totals.maximumNeighborDamage, neighborDamage);
        const double neighborFabric = neighborSnapshot.lithosphereFabric;
        totals.minimumNeighborFabric = std::min(totals.minimumNeighborFabric, neighborFabric);
        totals.maximumNeighborFabric = std::max(totals.maximumNeighborFabric, neighborFabric);

        if (raw.directionSign != 0) {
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
            const double signedSweptArea = signedFlow * commitEdge.sweptAreaSquareMeters;
            totals.netOutflowAreaSquareMeters += signedSweptArea;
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
                totals.mantleDeltaKilograms -= movedCrustMass;
                totals.keelVolumeDeltaCubicMeters += movedKeelVolume;
                totals.crustEnergyDeltaJoules += movedCrustMass * neighborSnapshot.crustSpecificEnergyJoulesPerKilogram;
                totals.ageMassDeltaKilogramSeconds += movedCrustMass * neighborSnapshot.crustAgeSeconds;
                totals.relaxedMassDeltaKilograms += movedCrustMass * neighborSnapshot.relaxedMassPerCrustMass;
                selfIncomingCrustMass += movedCrustMass;
                if (globalActiveLithologyMask != 0U && neighborSnapshot.activeLithologyMask != 0U) {
                    accumulateLithologyDelta(1.0, movedSilicateMass, lithologySnapshotsPointer[neighborIndex],
                                             neighborSnapshot.activeLithologyMask);
                }
                const double upwindLithosphere = neighborSnapshot.lithosphereThicknessMeters;
                const double downwindLithosphere = selfSnapshot.lithosphereThicknessMeters;
                const double inflowArea = commitEdge.downwindLithosphereAreaFactor;
                totals.totalLithosphereInflowAreaSquareMeters += inflowArea;
                totals.lithosphereSquaredAreaDeltaCubicMetersSquared +=
                    inflowArea * (upwindLithosphere * upwindLithosphere - downwindLithosphere * downwindLithosphere);
            }
        }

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
                totals.mantleDeltaKilograms += spreadMass;
                totals.mantleEnergyDeltaJoules += spreadMass * neighborSnapshot.mantleSpecificEnergyJoulesPerKilogram;
                selfOutgoingSpreadMass += spreadMass;
                selfOutgoingCrustMass += spreadMass;
                selfOutgoingSilicateMass += spreadMass;
            } else {
                totals.felsicDeltaKilograms += spreadMass;
                totals.mantleDeltaKilograms -= spreadMass;
                totals.keelVolumeDeltaCubicMeters +=
                    spreadMass * neighborSnapshot.keelVolumePerFelsicMassCubicMetersPerKilogram;
                totals.crustEnergyDeltaJoules += spreadMass * neighborSnapshot.crustSpecificEnergyJoulesPerKilogram;
                totals.ageMassDeltaKilogramSeconds += spreadMass * neighborSnapshot.crustAgeSeconds;
                totals.relaxedMassDeltaKilograms += spreadMass * neighborSnapshot.relaxedMassPerCrustMass;
                selfIncomingCrustMass += spreadMass;
                if (globalActiveLithologyMask != 0U && neighborSnapshot.activeLithologyMask != 0U) {
                    accumulateLithologyDelta(1.0, spreadMass, lithologySnapshotsPointer[neighborIndex],
                                             neighborSnapshot.activeLithologyMask);
                }
            }
        }
    }

    if (selfOutgoingSpreadMass > 0.0) {
        totals.keelVolumeDeltaCubicMeters -=
            selfOutgoingSpreadMass * selfSnapshot.keelVolumePerFelsicMassCubicMetersPerKilogram;
    }
    if (selfOutgoingCrustMass > 0.0) {
        totals.crustEnergyDeltaJoules -= selfOutgoingCrustMass * selfSnapshot.crustSpecificEnergyJoulesPerKilogram;
        totals.ageMassDeltaKilogramSeconds -= selfOutgoingCrustMass * selfSnapshot.crustAgeSeconds;
        totals.relaxedMassDeltaKilograms -= selfOutgoingCrustMass * selfSnapshot.relaxedMassPerCrustMass;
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
