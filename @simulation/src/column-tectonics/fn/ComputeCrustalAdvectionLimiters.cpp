// Cohesive Pass-3 crustal advection positivity limiters, pre-commit column snapshots, and active trace/stratigraphy
// constituent bitmasks (333 lines).
#include "column-tectonics/fn/CrustalAdvectionStages.hpp"

#include "column-stratigraphy/fn/ColumnStratigraphyAdvection.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

std::uint8_t computeCrustalAdvectionLimitersSubstep(const planetColumns::PlanetColumns& columns,
                                                    const CrustalAdvectionSubstepFlags& substepFlags,
                                                    std::size_t cellChunkSize, CrustalAdvectionWorkspace& workspace,
                                                    core::WorkQueue* workQueue, std::uint8_t candidateLithologyMask,
                                                    StratigraphyBatchControl batchControl) {
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const auto* rawTransfersPointer = workspace.edgeRawTransfers.data();
    const auto* edgeSubductionPointer = workspace.edgeSubductionSinks.data();
    auto* snapshotsPointer = workspace.cellSnapshots.data();
    auto* lithologySnapshotsPointer = workspace.cellLithologySnapshots.data();
    const bool hasAnyActiveOrogen = substepFlags.hasAnyActiveOrogen;
    const bool hasAnySurfaceIron = substepFlags.hasAnySurfaceIron;
    const bool hasAnyEdgeSubduction = substepFlags.hasAnyEdgeSubduction;
    const bool scanSoil = (candidateLithologyMask & lithologySoilBit) != 0U;
    const bool scanVegetation = (candidateLithologyMask & lithologyVegetationBit) != 0U;
    const bool scanBiogenic = (candidateLithologyMask & lithologyBiogenicCarbonateBit) != 0U;
    const bool scanEdifice = (candidateLithologyMask & lithologyEdificeBit) != 0U;
    const bool scanGlacial = (candidateLithologyMask & lithologyGlacialBit) != 0U;
    const auto& evaporiteAndSoluteTotals = columns.stratigraphy.evaporiteAndSoluteTotals;
    const bool hasCachedEvaporiteAndSoluteTotals =
        evaporiteAndSoluteTotals.evaporiteMassPerAreaKilogramsPerSquareMeter.size() == cellCount &&
        evaporiteAndSoluteTotals.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter.size() == cellCount &&
        evaporiteAndSoluteTotals.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter.size() == cellCount &&
        evaporiteAndSoluteTotals.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter.size() == cellCount;
    const double* evaporiteTotalsPointer =
        hasCachedEvaporiteAndSoluteTotals ? evaporiteAndSoluteTotals.evaporiteMassPerAreaKilogramsPerSquareMeter.data()
                                          : nullptr;
    const double* dissolvedCarbonateTotalsPointer =
        hasCachedEvaporiteAndSoluteTotals
            ? evaporiteAndSoluteTotals.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter.data()
            : nullptr;
    const double* dissolvedSilicaTotalsPointer =
        hasCachedEvaporiteAndSoluteTotals
            ? evaporiteAndSoluteTotals.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter.data()
            : nullptr;
    const double* dissolvedHaliteTotalsPointer =
        hasCachedEvaporiteAndSoluteTotals
            ? evaporiteAndSoluteTotals.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter.data()
            : nullptr;

    // Fused Cell Pass 3: Gather incident raw advection & spreading fluxes to compute positivity limiters, immutable
    // pre-commit column snapshots, and active trace-lithology bitmasks (skipping zero-field trace work in Pass 4).
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::uint8_t localActiveLithologyMask = 0U;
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
                    const double signedDirection = sign * static_cast<double>(raw.directionSign);
                    if (signedDirection > 0.0) {
                        outgoingBasalt += raw.rawBasaltMassKilograms;
                        outgoingFelsic += raw.rawFelsicMassKilograms;
                        if (hasAnySurfaceIron) {
                            outgoingSurfaceIron += raw.rawSurfaceIronMassKilograms;
                        }
                        outgoingKeel += raw.rawKeelVolumeCubicMeters;
                    } else if (signedDirection < 0.0) {
                        incomingCrust +=
                            raw.rawBasaltMassKilograms + raw.rawFelsicMassKilograms + raw.rawSurfaceIronMassKilograms;
                    }
                    if (hasAnyEdgeSubduction) {
                        const auto& subduction = edgeSubductionPointer[edgeIndex];
                        if (subduction.subductingEndSign != 0) {
                            const double subductionSign = sign * static_cast<double>(subduction.subductingEndSign);
                            if (subductionSign > 0.0) {
                                outgoingBasalt += subduction.rawSubductedBasaltMassKilograms;
                                outgoingFelsic += subduction.rawSubductedVeneerFelsicMassKilograms +
                                                  subduction.rawOffscrapedVeneerFelsicMassKilograms;
                                outgoingKeel += subduction.rawSubductedKeelVolumeCubicMeters +
                                                subduction.rawOffscrapedKeelVolumeCubicMeters;
                                if (hasAnySurfaceIron) {
                                    outgoingSurfaceIron += subduction.rawSubductedSurfaceIronMassKilograms;
                                }
                            } else if (subductionSign < 0.0) {
                                incomingCrust += subduction.rawOffscrapedVeneerFelsicMassKilograms;
                            }
                        }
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
                const double surfaceIronMass = hasAnySurfaceIron ? columns.surfaceIronMassKilograms[cellIndex] : 0.0;
                const double silicateMass = basaltMass + felsicMass;
                const double crustMass = silicateMass + surfaceIronMass;
                const double mantleMass = columns.mantleMassKilograms[cellIndex];
                const double inverseSilicateMass = silicateMass > 0.0 ? (1.0 / silicateMass) : 0.0;

                const double soilMass = scanSoil ? columns.soilRegolithMassKilograms[cellIndex] : 0.0;
                const double vegetationMass = scanVegetation ? columns.vegetationCarbonMassKilograms[cellIndex] : 0.0;
                const double rawBiogenicCarbonateMass =
                    scanBiogenic ? columns.biogenicCarbonateCarbonDioxideMassKilograms[cellIndex] : 0.0;
                const double carbonateMass = (rawBiogenicCarbonateMass > 0.0)
                                                 ? columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex]
                                                 : 0.0;
                const double biogenicCarbonateMass = carbonateMass > 0.0 ? rawBiogenicCarbonateMass : 0.0;
                const double maficEdificeMeters =
                    scanEdifice ? columns.maficVolcanicEdificeThicknessMeters[cellIndex] : 0.0;
                const double felsicEdificeMeters =
                    scanEdifice ? columns.felsicVolcanicEdificeThicknessMeters[cellIndex] : 0.0;
                const double glacialErosionMeters = scanGlacial ? columns.glacialErosionDepthMeters[cellIndex] : 0.0;

                std::uint8_t cellLithologyMask = 0U;
                if (soilMass > 0.0) {
                    cellLithologyMask |= lithologySoilBit;
                }
                if (vegetationMass > 0.0) {
                    cellLithologyMask |= lithologyVegetationBit;
                }
                if (biogenicCarbonateMass > 0.0) {
                    cellLithologyMask |= lithologyBiogenicCarbonateBit;
                }
                if (maficEdificeMeters > 0.0 || felsicEdificeMeters > 0.0) {
                    cellLithologyMask |= lithologyEdificeBit;
                }
                if (glacialErosionMeters > 0.0) {
                    cellLithologyMask |= lithologyGlacialBit;
                }
                localActiveLithologyMask |= cellLithologyMask;

                if (cellLithologyMask != 0U) {
                    double soilPerSilicate = 0.0;
                    if (soilMass > 0.0) {
                        const double coarsePerSilicate = std::clamp(
                            columns.coarseSiliciclasticMassKilograms[cellIndex] * inverseSilicateMass, 0.0, 1.0);
                        const double finePerSilicate =
                            std::clamp(columns.fineSiliciclasticMassKilograms[cellIndex] * inverseSilicateMass, 0.0,
                                       std::max(0.0, 1.0 - coarsePerSilicate));
                        soilPerSilicate = std::clamp(soilMass * inverseSilicateMass, 0.0,
                                                     std::max(0.0, 1.0 - coarsePerSilicate - finePerSilicate));
                    }
                    lithologySnapshotsPointer[cellIndex] = CellLithologyTransferSnapshot{
                        .soilPerSilicateMass = soilPerSilicate,
                        .vegetationCarbonPerSilicateMass = vegetationMass * inverseSilicateMass,
                        .biogenicCarbonatePerSilicateMass =
                            std::clamp(biogenicCarbonateMass, 0.0, std::max(0.0, carbonateMass)) * inverseSilicateMass,
                        .maficEdificeVolumePerSilicateMassCubicMetersPerKilogram =
                            (maficEdificeMeters * cellArea) * inverseSilicateMass,
                        .felsicEdificeVolumePerSilicateMassCubicMetersPerKilogram =
                            (felsicEdificeMeters * cellArea) * inverseSilicateMass,
                        .glacialErosionVolumePerSilicateMassCubicMetersPerKilogram =
                            (glacialErosionMeters * cellArea) * inverseSilicateMass,
                    };
                }

                double maximumOutBasalt = 0.45 * basaltMass;
                double maximumOutFelsic = 0.45 * felsicMass;
                double maximumOutSurfaceIron = 0.45 * surfaceIronMass;
                const double maximumOutKeel = 0.45 * columns.cratonicKeelThicknessMeters[cellIndex] * cellArea;
                const double maximumReturnMantle = 0.20 * mantleMass;

                std::uint8_t stratigraphyConstituentMask = 0U;
                if (!batchControl.useBatchedStratigraphy || batchControl.isBatchStartSubstep) {
                    if (columns.coarseSiliciclasticMassKilograms[cellIndex] > 0.0 ||
                        columns.fineSiliciclasticMassKilograms[cellIndex] > 0.0) {
                        stratigraphyConstituentMask |= columnStratigraphy::stratigraphyConstituentClasticBit;
                    }
                    if (columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex] > 0.0) {
                        stratigraphyConstituentMask |= columnStratigraphy::stratigraphyConstituentCarbonateBit;
                    }
                    if (!hasCachedEvaporiteAndSoluteTotals || columns.evaporiteThicknessMeters[cellIndex] > 0.0 ||
                        evaporiteTotalsPointer[cellIndex] > 0.0) {
                        stratigraphyConstituentMask |= columnStratigraphy::stratigraphyConstituentEvaporiteBit;
                    }
                    if (surfaceIronMass > 0.0) {
                        stratigraphyConstituentMask |= columnStratigraphy::stratigraphyConstituentSurfaceIronBit;
                    }
                    if (columns.crustalPoreFluidMassKilograms[cellIndex] > 0.0) {
                        stratigraphyConstituentMask |= columnStratigraphy::stratigraphyConstituentPoreFluidBit;
                    }
                    if (!hasCachedEvaporiteAndSoluteTotals || dissolvedCarbonateTotalsPointer[cellIndex] > 0.0 ||
                        dissolvedSilicaTotalsPointer[cellIndex] > 0.0 ||
                        dissolvedHaliteTotalsPointer[cellIndex] > 0.0) {
                        stratigraphyConstituentMask |= columnStratigraphy::stratigraphyConstituentDissolvedSoluteBit;
                    }
                } else {
                    stratigraphyConstituentMask =
                        workspace.cellStratigraphyBatchState[cellIndex].batchStartStratigraphyConstituentMask;
                }

                if (batchControl.useBatchedStratigraphy) {
                    auto& batch = workspace.cellStratigraphyBatchState[cellIndex];
                    if (batchControl.isBatchStartSubstep) {
                        batch = CellStratigraphyBatchState{
                            .batchStartBasaltMassKilograms = basaltMass,
                            .batchStartFelsicMassKilograms = felsicMass,
                            .batchStartSurfaceIronMassKilograms = surfaceIronMass,
                            .batchStartAvailableBasalFelsicMassKilograms = -1.0,
                            .batchStartStratigraphyConstituentMask = stratigraphyConstituentMask,
                        };
                    }
                    constexpr double maximumBatchOutflowFraction = 0.92;
                    const double remainingBatchBasalt =
                        std::max(0.0, maximumBatchOutflowFraction * batch.batchStartBasaltMassKilograms -
                                          (batch.accumulatedOutgoingBasaltAdvectKilograms +
                                           batch.accumulatedSubductedBasaltKilograms));
                    const double remainingBatchFelsic =
                        std::max(0.0, maximumBatchOutflowFraction * batch.batchStartFelsicMassKilograms -
                                          (batch.accumulatedOutgoingFelsicAdvectKilograms +
                                           batch.accumulatedOutgoingOffscrapedFelsicKilograms +
                                           batch.accumulatedSubductedVeneerFelsicKilograms));
                    const double remainingBatchIron =
                        std::max(0.0, maximumBatchOutflowFraction * batch.batchStartSurfaceIronMassKilograms -
                                          (batch.accumulatedOutgoingIronAdvectKilograms +
                                           batch.accumulatedSubductedSurfaceIronKilograms));
                    maximumOutBasalt = std::min(maximumOutBasalt, remainingBatchBasalt);
                    maximumOutFelsic = std::min(maximumOutFelsic, remainingBatchFelsic);
                    maximumOutSurfaceIron = std::min(maximumOutSurfaceIron, remainingBatchIron);
                }

                double spreadDonorLimiter = 1.0;
                double spreadReceiverLimiter = 1.0;
                if (hasAnyActiveOrogen) {
                    const double excessDonorMass =
                        workspace.cellEffectiveExcessOrogenMeters[cellIndex] * felsicDensity * cellArea;
                    double availableBasalFelsicMass = 0.0;
                    if (batchControl.useBatchedStratigraphy) {
                        auto& batch = workspace.cellStratigraphyBatchState[cellIndex];
                        if (batch.batchStartAvailableBasalFelsicMassKilograms < 0.0) {
                            batch.batchStartAvailableBasalFelsicMassKilograms =
                                columnStratigraphy::computeAvailableCrystallineFelsicMassPerAreaKilogramsPerSquareMeter(
                                    columns.stratigraphy, cellIndex) *
                                cellArea;
                        }
                        const double plannedSubstepOutFelsic = std::min(outgoingFelsic, maximumOutFelsic);
                        const double worstTotalOutFelsic = batch.accumulatedOutgoingFelsicAdvectKilograms +
                                                           batch.accumulatedOutgoingOffscrapedFelsicKilograms +
                                                           batch.accumulatedSubductedVeneerFelsicKilograms +
                                                           plannedSubstepOutFelsic;
                        const double minimumRetainedFelsicFraction =
                            batch.batchStartFelsicMassKilograms > 0.0
                                ? std::clamp((batch.batchStartFelsicMassKilograms - worstTotalOutFelsic) /
                                                 batch.batchStartFelsicMassKilograms,
                                             0.0, 1.0)
                                : 0.0;
                        availableBasalFelsicMass = std::max(
                            0.0, minimumRetainedFelsicFraction * batch.batchStartAvailableBasalFelsicMassKilograms -
                                     batch.accumulatedOutgoingSpreadFelsicKilograms);
                    } else {
                        availableBasalFelsicMass =
                            columnStratigraphy::computeAvailableCrystallineFelsicMassPerAreaKilogramsPerSquareMeter(
                                columns.stratigraphy, cellIndex) *
                            cellArea;
                    }
                    const double maximumDonorFelsic =
                        std::min({0.25 * felsicMass, 0.50 * excessDonorMass, availableBasalFelsicMass});
                    spreadDonorLimiter =
                        outgoingSpread > maximumDonorFelsic ? (maximumDonorFelsic / outgoingSpread) : 1.0;
                    const double maximumReceiverMantle = 0.15 * mantleMass;
                    spreadReceiverLimiter =
                        incomingSpread > maximumReceiverMantle ? (maximumReceiverMantle / incomingSpread) : 1.0;
                }

                snapshotsPointer[cellIndex] = CellTransferSnapshot{
                    .basaltOutLimiter = outgoingBasalt > maximumOutBasalt ? (maximumOutBasalt / outgoingBasalt) : 1.0,
                    .felsicOutLimiter = outgoingFelsic > maximumOutFelsic ? (maximumOutFelsic / outgoingFelsic) : 1.0,
                    .surfaceIronOutLimiter = (hasAnySurfaceIron && outgoingSurfaceIron > maximumOutSurfaceIron)
                                                 ? (maximumOutSurfaceIron / outgoingSurfaceIron)
                                                 : 1.0,
                    .keelOutLimiter = outgoingKeel > maximumOutKeel ? (maximumOutKeel / outgoingKeel) : 1.0,
                    .inLimiter = incomingCrust > maximumReturnMantle ? (maximumReturnMantle / incomingCrust) : 1.0,
                    .spreadDonorLimiter = spreadDonorLimiter,
                    .spreadReceiverLimiter = spreadReceiverLimiter,
                    .crustSpecificEnergyJoulesPerKilogram =
                        crustMass > 0.0 ? (columns.crustInternalEnergyJoules[cellIndex] / crustMass) : 0.0,
                    .mantleSpecificEnergyJoulesPerKilogram =
                        columns.mantleInternalEnergyJoules[cellIndex] / std::max(mantleMass, 1.0),
                    .crustTemperatureKelvin = columns.crustTemperatureKelvin[cellIndex],
                    .crustAgeSeconds = columns.crustAgeSeconds[cellIndex],
                    .relaxedCrustalMassPerAreaKilogramsPerSquareMeter =
                        std::max(0.0, columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[cellIndex]),
                    .lithosphereThicknessMeters = columns.lithosphereThicknessMeters[cellIndex],
                    .brittleDamage = columns.brittleDamage[cellIndex],
                    .lithosphereFabric = columns.lithosphereFabric[cellIndex],
                    .basaltMassKilograms = basaltMass,
                    .felsicMassKilograms = felsicMass,
                    .surfaceIronMassKilograms = surfaceIronMass,
                    .activeLithologyMask = cellLithologyMask,
                    .activeStratigraphyConstituentMask = stratigraphyConstituentMask,
                };
            }
            workspace.chunkActiveLithologyMask[chunkIndex] = localActiveLithologyMask;
        });

    std::uint8_t globalActiveLithologyMask = 0U;
    for (const std::uint8_t chunkMask : workspace.chunkActiveLithologyMask) {
        globalActiveLithologyMask |= chunkMask;
    }
    return globalActiveLithologyMask;
}

} // namespace derivean::simulation::columnTectonics::detail
