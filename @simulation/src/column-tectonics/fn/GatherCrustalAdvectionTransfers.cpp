#include "column-tectonics/fn/CrustalAdvectionStages.hpp"

#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

CellAdvectionTransferTotals gatherCellCrustalAdvectionTransfers(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::uint32_t columnIndex,
    const CrustalAdvectionWorkspace& workspace, std::span<const double> edgeRiftOpeningFactor) noexcept {
    const auto* preparedAdvectionPointer = workspace.preparedAdvectionEdges.data();
    const auto* preparedCommitPointer = workspace.preparedCommitEdges.data();
    const auto* rawTransfersPointer = workspace.edgeRawTransfers.data();
    const auto* edgeFaceFabricPointer = workspace.edgeFaceFabric.data();
    const auto* edgeFaceDamagePointer = workspace.edgeFaceDamage.data();
    const auto* snapshotsPointer = workspace.cellSnapshots.data();
    const auto& selfSnapshot = snapshotsPointer[columnIndex];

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
        const double riftRetention = edgeIndex < edgeRiftOpeningFactor.size()
                                         ? std::clamp(1.0 - edgeRiftOpeningFactor[edgeIndex], 0.0, 1.0)
                                         : 1.0;
        const double neighborDamage = riftRetention * snapshotsPointer[neighborIndex].brittleDamage;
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
                                             const CellTransferSnapshot& donorSnapshot) noexcept {
            const double movedCoarse = transferredSilicateMass * donorSnapshot.coarsePerSilicateMass;
            const double movedFine = transferredSilicateMass * donorSnapshot.finePerSilicateMass;
            const double movedSoil = transferredSilicateMass * donorSnapshot.soilPerSilicateMass;
            const double movedVegetationCarbon =
                transferredSilicateMass * donorSnapshot.vegetationCarbonPerSilicateMass;
            const double movedCarbonate = transferredSilicateMass * donorSnapshot.carbonatePerSilicateMass;
            const double movedBiogenicCarbonate =
                std::min(movedCarbonate, transferredSilicateMass * donorSnapshot.biogenicCarbonatePerSilicateMass);
            const double movedSediment =
                movedCoarse + movedFine + planetColumns::computeStoichiometricCarbonateMassKilograms(movedCarbonate);
            signedCoarse += direction * movedCoarse;
            signedFine += direction * movedFine;
            signedSoil += direction * movedSoil;
            signedVegetationCarbon += direction * movedVegetationCarbon;
            signedCarbonate += direction * movedCarbonate;
            signedBiogenicCarbonate += direction * movedBiogenicCarbonate;
            signedLithificationSediment += direction * (movedSediment * donorSnapshot.sedimentLithificationFraction);
            signedEvaporiteVolume += direction * (transferredSilicateMass *
                                                  donorSnapshot.evaporiteVolumePerSilicateMassCubicMetersPerKilogram);
            signedMaficEdificeVolume +=
                direction *
                (transferredSilicateMass * donorSnapshot.maficEdificeVolumePerSilicateMassCubicMetersPerKilogram);
            signedFelsicEdificeVolume +=
                direction *
                (transferredSilicateMass * donorSnapshot.felsicEdificeVolumePerSilicateMassCubicMetersPerKilogram);
            signedGlacialErosionVolume +=
                direction *
                (transferredSilicateMass * donorSnapshot.glacialErosionVolumePerSilicateMassCubicMetersPerKilogram);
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
                raw.rawSurfaceIronMassKilograms * std::min(upwindSnapshot.surfaceIronOutLimiter, inLimiter);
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
            accumulateSignedLithology(commitEdge.directionSign, movedBasalt + movedFelsic, upwindSnapshot);

            const double signedFlow = sign * commitEdge.directionSign;
            const double signedSweptArea = signedFlow * preparedAdvectionPointer[edgeIndex].sweptAreaSquareMeters;
            totals.netOutflowAreaSquareMeters += signedSweptArea;
            totals.damageAdvectionAreaSumSquareMeters -=
                signedSweptArea * (edgeFaceDamagePointer[edgeIndex] - selfSnapshot.brittleDamage);
            totals.fabricAdvectionAreaSumSquareMeters -=
                signedSweptArea * (edgeFaceFabricPointer[edgeIndex] - selfSnapshot.lithosphereFabric);
            if (signedFlow < 0.0) {
                const double upwindLithosphere = upwindSnapshot.lithosphereThicknessMeters;
                const double downwindLithosphere = downwindSnapshot.lithosphereThicknessMeters;
                const double inflowArea = commitEdge.downwindLithosphereAreaFactor;
                totals.totalLithosphereInflowAreaSquareMeters += inflowArea;
                totals.lithosphereSquaredAreaDeltaCubicMetersSquared +=
                    inflowArea * (upwindLithosphere * upwindLithosphere - downwindLithosphere * downwindLithosphere);
            }
        }

        if (raw.rawSignedSpreadMassKilograms != 0.0) {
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
            accumulateSignedLithology(spreadDirection, spreadMass, donorSnapshot);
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

    return totals;
}

} // namespace derivean::simulation::columnTectonics::detail
