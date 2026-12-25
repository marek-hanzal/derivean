#include "column-tectonics/fn/CrustalAdvectionStages.hpp"

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

void computeCrustalAdvectionLimitersSubstep(const planetColumns::PlanetColumns& columns, bool hasAnyActiveOrogen,
                                            std::size_t cellChunkSize, CrustalAdvectionWorkspace& workspace,
                                            core::WorkQueue* workQueue) {
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const auto* preparedCommitPointer = workspace.preparedCommitEdges.data();
    const auto* rawTransfersPointer = workspace.edgeRawTransfers.data();
    auto* snapshotsPointer = workspace.cellSnapshots.data();

    // Fused Cell Pass 3: Gather incident raw advection & spreading fluxes to compute positivity limiters and
    // immutable pre-commit column snapshots (eliminating all per-edge specific-energy divisions in Pass 4).
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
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
                        incomingCrust +=
                            raw.rawBasaltMassKilograms + raw.rawFelsicMassKilograms + raw.rawSurfaceIronMassKilograms;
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
                const double silicateMass = basaltMass + felsicMass;
                const double crustMass = silicateMass + surfaceIronMass;
                const double mantleMass = columns.mantleMassKilograms[cellIndex];
                const double inverseSilicateMass = silicateMass > 0.0 ? (1.0 / silicateMass) : 0.0;
                const double coarsePerSilicate =
                    std::clamp(columns.coarseSiliciclasticMassKilograms[cellIndex] * inverseSilicateMass, 0.0, 1.0);
                const double finePerSilicate =
                    std::clamp(columns.fineSiliciclasticMassKilograms[cellIndex] * inverseSilicateMass, 0.0,
                               std::max(0.0, 1.0 - coarsePerSilicate));
                const double soilPerSilicate =
                    std::clamp(columns.soilRegolithMassKilograms[cellIndex] * inverseSilicateMass, 0.0,
                               std::max(0.0, 1.0 - coarsePerSilicate - finePerSilicate));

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
                    .basaltOutLimiter = outgoingBasalt > maximumOutBasalt ? (maximumOutBasalt / outgoingBasalt) : 1.0,
                    .felsicOutLimiter = outgoingFelsic > maximumOutFelsic ? (maximumOutFelsic / outgoingFelsic) : 1.0,
                    .surfaceIronOutLimiter = outgoingSurfaceIron > maximumOutSurfaceIron
                                                 ? (maximumOutSurfaceIron / outgoingSurfaceIron)
                                                 : 1.0,
                    .keelOutLimiter = outgoingKeel > maximumOutKeel ? (maximumOutKeel / outgoingKeel) : 1.0,
                    .inLimiter = incomingCrust > maximumReturnMantle ? (maximumReturnMantle / incomingCrust) : 1.0,
                    .spreadDonorLimiter = spreadDonorLimiter,
                    .spreadReceiverLimiter = spreadReceiverLimiter,
                    .keelVolumePerFelsicMassCubicMetersPerKilogram =
                        felsicMass > 0.0 ? ((columns.cratonicKeelThicknessMeters[cellIndex] * cellArea) / felsicMass)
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
                    .coarsePerSilicateMass = coarsePerSilicate,
                    .finePerSilicateMass = finePerSilicate,
                    .soilPerSilicateMass = soilPerSilicate,
                    .vegetationCarbonPerSilicateMass =
                        columns.vegetationCarbonMassKilograms[cellIndex] * inverseSilicateMass,
                    .carbonatePerSilicateMass =
                        columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex] * inverseSilicateMass,
                    .biogenicCarbonatePerSilicateMass =
                        std::clamp(columns.biogenicCarbonateCarbonDioxideMassKilograms[cellIndex], 0.0,
                                   std::max(0.0, columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex])) *
                        inverseSilicateMass,
                    .sedimentLithificationFraction =
                        std::clamp(columns.sedimentLithificationFraction[cellIndex], 0.0, 1.0),
                    .evaporiteVolumePerSilicateMassCubicMetersPerKilogram =
                        (columns.evaporiteThicknessMeters[cellIndex] * cellArea) * inverseSilicateMass,
                    .maficEdificeVolumePerSilicateMassCubicMetersPerKilogram =
                        (columns.maficVolcanicEdificeThicknessMeters[cellIndex] * cellArea) * inverseSilicateMass,
                    .felsicEdificeVolumePerSilicateMassCubicMetersPerKilogram =
                        (columns.felsicVolcanicEdificeThicknessMeters[cellIndex] * cellArea) * inverseSilicateMass,
                    .glacialErosionVolumePerSilicateMassCubicMetersPerKilogram =
                        (columns.glacialErosionDepthMeters[cellIndex] * cellArea) * inverseSilicateMass,
                };
            }
        });
}

} // namespace derivean::simulation::columnTectonics::detail
