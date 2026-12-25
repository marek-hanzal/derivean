#include "column-tectonics/fn/CrustalAdvectionStages.hpp"

#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

CellAdvectionTransferTotals gatherCellCrustalAdvectionTransfers(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                                std::uint32_t columnIndex,
                                                                const CrustalAdvectionWorkspace& workspace,
                                                                const CrustalAdvectionSubstepFlags& substepFlags,
                                                                std::uint8_t globalActiveLithologyMask) noexcept {
    const auto* preparedCommitPointer = workspace.preparedCommitEdges.data();
    const auto* rawTransfersPointer = workspace.edgeRawTransfers.data();
    const auto* snapshotsPointer = workspace.cellSnapshots.data();
    const auto* lithologySnapshotsPointer = workspace.cellLithologySnapshots.data();
    const auto& selfSnapshot = snapshotsPointer[columnIndex];
    const bool hasAnyActiveOrogen = substepFlags.hasAnyActiveOrogen;
    const bool hasAnySurfaceIron = substepFlags.hasAnySurfaceIron;

    CellAdvectionTransferTotals totals{};
    totals.minimumNeighborDamage = selfSnapshot.brittleDamage;
    totals.maximumNeighborDamage = selfSnapshot.brittleDamage;
    totals.minimumNeighborFabric = selfSnapshot.lithosphereFabric;
    totals.maximumNeighborFabric = selfSnapshot.lithosphereFabric;

    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[columnIndex];
    const auto& incidentEdges = grid.cellIncidentEdgeIndices[columnIndex];
    const auto& incidentSigns = grid.cellIncidentEdgeSigns[columnIndex];

    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t edgeIndex = incidentEdges[slot];
        const double sign = static_cast<double>(incidentSigns[slot]);
        const auto& raw = rawTransfersPointer[edgeIndex];
        const auto& commitEdge = preparedCommitPointer[edgeIndex];
        const std::uint32_t neighborIndex =
            (commitEdge.firstCellIndex == columnIndex) ? commitEdge.secondCellIndex : commitEdge.firstCellIndex;
        const double neighborDamage = commitEdge.riftRetention * snapshotsPointer[neighborIndex].brittleDamage;
        totals.minimumNeighborDamage = std::min(totals.minimumNeighborDamage, neighborDamage);
        totals.maximumNeighborDamage = std::max(totals.maximumNeighborDamage, neighborDamage);
        const double neighborFabric = snapshotsPointer[neighborIndex].lithosphereFabric;
        totals.minimumNeighborFabric = std::min(totals.minimumNeighborFabric, neighborFabric);
        totals.maximumNeighborFabric = std::max(totals.maximumNeighborFabric, neighborFabric);

        double signedBasalt = 0.0;
        double signedFelsic = 0.0;
        double signedSurfaceIron = 0.0;
        double signedCrustEnergy = 0.0;
        double signedReturnMantleEnergy = 0.0;
        double signedKeel = 0.0;
        double signedAge = 0.0;
        double signedRelaxedMass = 0.0;
        double signedCoarse = 0.0;
        double signedFine = 0.0;
        double signedSoil = 0.0;
        double signedVegetationCarbon = 0.0;
        double signedCarbonate = 0.0;
        double signedBiogenicCarbonate = 0.0;
        double signedLithificationSediment = 0.0;
        double signedEvaporiteVolume = 0.0;
        double signedMaficEdificeVolume = 0.0;
        double signedFelsicEdificeVolume = 0.0;
        double signedGlacialErosionVolume = 0.0;

        auto accumulateSignedLithology = [&](double direction, double transferredSilicateMass,
                                             std::uint32_t donorCellIndex, std::uint8_t donorLithologyMask) noexcept {
            if (donorLithologyMask == 0U) {
                return;
            }
            const auto& donorLithology = lithologySnapshotsPointer[donorCellIndex];
            double movedCoarse = 0.0;
            double movedFine = 0.0;
            double movedCarbonate = 0.0;
            if ((donorLithologyMask & lithologyCoarseFineBit) != 0U) {
                movedCoarse = transferredSilicateMass * donorLithology.coarsePerSilicateMass;
                movedFine = transferredSilicateMass * donorLithology.finePerSilicateMass;
                signedCoarse += direction * movedCoarse;
                signedFine += direction * movedFine;
            }
            if ((donorLithologyMask & lithologySoilBit) != 0U) {
                signedSoil += direction * (transferredSilicateMass * donorLithology.soilPerSilicateMass);
            }
            if ((donorLithologyMask & lithologyVegetationBit) != 0U) {
                signedVegetationCarbon +=
                    direction * (transferredSilicateMass * donorLithology.vegetationCarbonPerSilicateMass);
            }
            if ((donorLithologyMask & lithologyCarbonateBit) != 0U) {
                movedCarbonate = transferredSilicateMass * donorLithology.carbonatePerSilicateMass;
                signedCarbonate += direction * movedCarbonate;
                if ((donorLithologyMask & lithologyBiogenicCarbonateBit) != 0U) {
                    const double movedBiogenicCarbonate = std::min(
                        movedCarbonate, transferredSilicateMass * donorLithology.biogenicCarbonatePerSilicateMass);
                    signedBiogenicCarbonate += direction * movedBiogenicCarbonate;
                }
            }
            if ((donorLithologyMask & (lithologyCoarseFineBit | lithologyCarbonateBit)) != 0U) {
                const double movedSediment = movedCoarse + movedFine +
                                             planetColumns::computeStoichiometricCarbonateMassKilograms(movedCarbonate);
                signedLithificationSediment +=
                    direction * (movedSediment * donorLithology.sedimentLithificationFraction);
            }
            if ((donorLithologyMask & lithologyEvaporiteBit) != 0U) {
                signedEvaporiteVolume +=
                    direction *
                    (transferredSilicateMass * donorLithology.evaporiteVolumePerSilicateMassCubicMetersPerKilogram);
            }
            if ((donorLithologyMask & lithologyEdificeBit) != 0U) {
                signedMaficEdificeVolume +=
                    direction *
                    (transferredSilicateMass * donorLithology.maficEdificeVolumePerSilicateMassCubicMetersPerKilogram);
                signedFelsicEdificeVolume +=
                    direction *
                    (transferredSilicateMass * donorLithology.felsicEdificeVolumePerSilicateMassCubicMetersPerKilogram);
            }
            if ((donorLithologyMask & lithologyGlacialBit) != 0U) {
                signedGlacialErosionVolume +=
                    direction * (transferredSilicateMass *
                                 donorLithology.glacialErosionVolumePerSilicateMassCubicMetersPerKilogram);
            }
        };

        if (commitEdge.directionSign != 0.0) {
            const bool forward = commitEdge.directionSign > 0.0;
            const std::uint32_t upwind = forward ? commitEdge.firstCellIndex : commitEdge.secondCellIndex;
            const std::uint32_t downwind = forward ? commitEdge.secondCellIndex : commitEdge.firstCellIndex;
            const auto& upwindSnapshot = snapshotsPointer[upwind];
            const auto& downwindSnapshot = snapshotsPointer[downwind];
            const double inLimiter = downwindSnapshot.inLimiter;

            const double movedBasalt =
                raw.rawBasaltMassKilograms * std::min(upwindSnapshot.basaltOutLimiter, inLimiter);
            const double movedFelsic =
                raw.rawFelsicMassKilograms * std::min(upwindSnapshot.felsicOutLimiter, inLimiter);
            const double movedSurfaceIron =
                hasAnySurfaceIron
                    ? (raw.rawSurfaceIronMassKilograms * std::min(upwindSnapshot.surfaceIronOutLimiter, inLimiter))
                    : 0.0;
            const double movedCrustMass = movedBasalt + movedFelsic + movedSurfaceIron;
            const double movedCrustEnergy = movedCrustMass * upwindSnapshot.crustSpecificEnergyJoulesPerKilogram;
            const double returnMantleEnergy = movedCrustMass * downwindSnapshot.mantleSpecificEnergyJoulesPerKilogram;
            const double movedKeelVolume =
                raw.rawKeelVolumeCubicMeters * std::min(upwindSnapshot.keelOutLimiter, inLimiter);

            signedBasalt = commitEdge.directionSign * movedBasalt;
            signedFelsic = commitEdge.directionSign * movedFelsic;
            signedSurfaceIron = commitEdge.directionSign * movedSurfaceIron;
            signedCrustEnergy = commitEdge.directionSign * movedCrustEnergy;
            signedReturnMantleEnergy = commitEdge.directionSign * returnMantleEnergy;
            signedKeel = commitEdge.directionSign * movedKeelVolume;
            signedAge = commitEdge.directionSign * (movedCrustMass * upwindSnapshot.crustAgeSeconds);
            signedRelaxedMass = commitEdge.directionSign * (movedCrustMass * upwindSnapshot.relaxedMassPerCrustMass);
            if (globalActiveLithologyMask != 0U) {
                accumulateSignedLithology(commitEdge.directionSign, movedBasalt + movedFelsic, upwind,
                                          upwindSnapshot.activeLithologyMask);
            }

            const double signedFlow = sign * commitEdge.directionSign;
            const double signedSweptArea = signedFlow * commitEdge.sweptAreaSquareMeters;
            totals.netOutflowAreaSquareMeters += signedSweptArea;
            totals.damageAdvectionAreaSumSquareMeters -=
                signedSweptArea * (raw.faceDamage - selfSnapshot.brittleDamage);
            totals.fabricAdvectionAreaSumSquareMeters -=
                signedSweptArea * (raw.faceFabric - selfSnapshot.lithosphereFabric);
            if (signedFlow < 0.0) {
                const double upwindLithosphere = upwindSnapshot.lithosphereThicknessMeters;
                const double downwindLithosphere = downwindSnapshot.lithosphereThicknessMeters;
                const double inflowArea = commitEdge.downwindLithosphereAreaFactor;
                totals.totalLithosphereInflowAreaSquareMeters += inflowArea;
                totals.lithosphereSquaredAreaDeltaCubicMetersSquared +=
                    inflowArea * (upwindLithosphere * upwindLithosphere - downwindLithosphere * downwindLithosphere);
            }
        }

        if (hasAnyActiveOrogen && raw.rawSignedSpreadMassKilograms != 0.0) {
            const bool firstIsDonor = raw.rawSignedSpreadMassKilograms > 0.0;
            const double spreadDirection = firstIsDonor ? 1.0 : -1.0;
            const std::uint32_t donor = firstIsDonor ? commitEdge.firstCellIndex : commitEdge.secondCellIndex;
            const std::uint32_t receiver = firstIsDonor ? commitEdge.secondCellIndex : commitEdge.firstCellIndex;
            const auto& donorSnapshot = snapshotsPointer[donor];
            const auto& receiverSnapshot = snapshotsPointer[receiver];
            const double spreadLimiter =
                std::min(donorSnapshot.spreadDonorLimiter, receiverSnapshot.spreadReceiverLimiter);
            const double spreadMass = std::abs(raw.rawSignedSpreadMassKilograms * spreadLimiter);

            signedFelsic += spreadDirection * spreadMass;
            signedKeel += spreadDirection * (spreadMass * donorSnapshot.keelVolumePerFelsicMassCubicMetersPerKilogram);
            signedCrustEnergy += spreadDirection * (spreadMass * donorSnapshot.crustSpecificEnergyJoulesPerKilogram);
            signedReturnMantleEnergy +=
                spreadDirection * (spreadMass * receiverSnapshot.mantleSpecificEnergyJoulesPerKilogram);
            signedAge += spreadDirection * (spreadMass * donorSnapshot.crustAgeSeconds);
            signedRelaxedMass += spreadDirection * (spreadMass * donorSnapshot.relaxedMassPerCrustMass);
            if (globalActiveLithologyMask != 0U) {
                accumulateSignedLithology(spreadDirection, spreadMass, donor, donorSnapshot.activeLithologyMask);
            }
        }

        totals.basaltDeltaKilograms -= sign * signedBasalt;
        totals.felsicDeltaKilograms -= sign * signedFelsic;
        totals.surfaceIronDeltaKilograms -= sign * signedSurfaceIron;
        totals.mantleDeltaKilograms += sign * (signedBasalt + signedFelsic + signedSurfaceIron);
        totals.crustEnergyDeltaJoules -= sign * signedCrustEnergy;
        totals.mantleEnergyDeltaJoules += sign * signedReturnMantleEnergy;
        totals.keelVolumeDeltaCubicMeters -= sign * signedKeel;
        totals.ageMassDeltaKilogramSeconds -= sign * signedAge;
        totals.relaxedMassDeltaKilograms -= sign * signedRelaxedMass;
        if (globalActiveLithologyMask != 0U) {
            totals.coarseSiliciclasticDeltaKilograms -= sign * signedCoarse;
            totals.fineSiliciclasticDeltaKilograms -= sign * signedFine;
            totals.soilRegolithDeltaKilograms -= sign * signedSoil;
            totals.vegetationCarbonDeltaKilograms -= sign * signedVegetationCarbon;
            totals.crustCarbonateDeltaKilograms -= sign * signedCarbonate;
            totals.biogenicCarbonateDeltaKilograms -= sign * signedBiogenicCarbonate;
            totals.lithificationSedimentDeltaKilograms -= sign * signedLithificationSediment;
            totals.evaporiteVolumeDeltaCubicMeters -= sign * signedEvaporiteVolume;
            totals.maficEdificeVolumeDeltaCubicMeters -= sign * signedMaficEdificeVolume;
            totals.felsicEdificeVolumeDeltaCubicMeters -= sign * signedFelsicEdificeVolume;
            totals.glacialErosionVolumeDeltaCubicMeters -= sign * signedGlacialErosionVolume;
        }
    }

    return totals;
}

} // namespace derivean::simulation::columnTectonics::detail
