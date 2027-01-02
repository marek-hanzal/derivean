#include "column-aeolian/fn/ColumnAeolianTransportSteps.hpp"

#include "column-aeolian/constant/ColumnAeolianConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnAeolian::detail {

void computeAeolianTopographicFluxesAndLimiters(const planetColumns::PlanetColumns& columns,
                                                const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                                double localSubaerialMacroDiffusivitySquareMetersPerSecond,
                                                double substepDurationSeconds, std::size_t cellChunkSize,
                                                std::size_t edgeChunkSize, ColumnAeolianWorkspace& workspace,
                                                core::WorkQueue* workQueue, bool activeSubsetOnly) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    const std::size_t itemCellCount =
        activeSubsetOnly ? workspace.activeSubaerialCellIndices.size() : static_cast<std::size_t>(cellCount);
    const std::size_t itemEdgeCount = activeSubsetOnly ? workspace.activeSubaerialEdgeIndices.size() : edgeCount;
    if (itemCellCount == 0U || itemEdgeCount == 0U) {
        return;
    }
    const std::size_t dispatchCellChunkSize =
        activeSubsetOnly ? planetColumns::chooseDeterministicColumnChunkSize(itemCellCount) : cellChunkSize;
    const std::size_t dispatchEdgeChunkSize =
        activeSubsetOnly ? planetColumns::chooseDeterministicEdgeChunkSize(itemEdgeCount) : edgeChunkSize;
    const std::uint32_t* activeCellsPointer = activeSubsetOnly ? workspace.activeSubaerialCellIndices.data() : nullptr;
    const std::uint32_t* activeEdgesPointer = activeSubsetOnly ? workspace.activeSubaerialEdgeIndices.data() : nullptr;
    const std::uint8_t* activeEdgeFlagsPointer =
        activeSubsetOnly ? workspace.edgeIsActiveSubaerialFlags.data() : nullptr;
    const auto* edgeMetricsPointer = compactGeometry.edgeMetrics.data();
    const bool hasInverseAreas = grid.cellInverseAreasPerSquareMeter.size() == cellCount;
    const double* inverseAreasPointer = grid.cellInverseAreasPerSquareMeter.data();

    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double inverseBasaltDensity = 1.0 / basaltDensity;
    constexpr double inverseFelsicDensity = 1.0 / felsicDensity;
    constexpr double basaltBuoyancyFactor = (mantleDensity - basaltDensity) / mantleDensity;
    constexpr double felsicBuoyancyFactor = (mantleDensity - felsicDensity) / mantleDensity;

    // 1. Raw downslope aeolian silicate mass flux across each subaerial Voronoi edge (+ = first -> second).
    //    Driving potential uses crustal Airy relief bounded by actual surface elevation drop so sand never flows
    //    uphill against gravity and deep-mantle Pratt thermal swells cannot strip uniform basalt crust.
    planetColumns::dispatchDeterministicChunks(
        itemEdgeCount, dispatchEdgeChunkSize, workQueue,
        [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t itemPosition = beginEdge; itemPosition < endEdge; ++itemPosition) {
                const std::size_t edgeIndex =
                    activeSubsetOnly ? static_cast<std::size_t>(activeEdgesPointer[itemPosition]) : itemPosition;
                const auto& metrics = edgeMetricsPointer[edgeIndex];
                const std::uint32_t first = metrics.firstCellIndex;
                const std::uint32_t second = metrics.secondCellIndex;
                const double surfaceElevationDifference =
                    columns.elevationMeters[first] - columns.elevationMeters[second];
                if (!(std::abs(surfaceElevationDifference) > 1.0e-3)) {
                    workspace.edgeRawSignedMassKilograms[edgeIndex] = 0.0;
                    continue;
                }
                const bool firstIsDonor = surfaceElevationDifference > 0.0;
                const std::uint32_t donor = firstIsDonor ? first : second;
                const std::uint32_t receiver = firstIsDonor ? second : first;
                const double receiverSubaerial = workspace.cellSubaerialExposure[receiver];
                if (!(workspace.cellSolidCompetence[donor] > 0.0) || !(workspace.cellSolidCompetence[receiver] > 0.0) ||
                    !(workspace.cellSubaerialExposure[donor] > 0.0) || !(receiverSubaerial > 0.0) ||
                    !(workspace.cellErodibilityFactor[donor] > 0.0)) {
                    workspace.edgeRawSignedMassKilograms[edgeIndex] = 0.0;
                    continue;
                }
                const double donorBasaltMass = columns.basaltMassKilograms[donor];
                const double donorFelsicMass = columns.felsicMassKilograms[donor];
                const double donorSilicateMass = donorBasaltMass + donorFelsicMass;
                if (!(donorSilicateMass > 0.0)) {
                    workspace.edgeRawSignedMassKilograms[edgeIndex] = 0.0;
                    continue;
                }
                const double donorSilicateVolume =
                    donorBasaltMass * inverseBasaltDensity + donorFelsicMass * inverseFelsicDensity;
                if (!(donorSilicateVolume > 0.0)) {
                    workspace.edgeRawSignedMassKilograms[edgeIndex] = 0.0;
                    continue;
                }
                const double donorInverseArea = hasInverseAreas
                                                    ? inverseAreasPointer[donor]
                                                    : (1.0 / std::max(grid.cellAreasSquareMeters[donor], 1.0));
                const double receiverInverseArea = hasInverseAreas
                                                       ? inverseAreasPointer[receiver]
                                                       : (1.0 / std::max(grid.cellAreasSquareMeters[receiver], 1.0));
                const double donorCrustalElevationMeters =
                    (basaltBuoyancyFactor * donorBasaltMass * inverseBasaltDensity +
                     felsicBuoyancyFactor * donorFelsicMass * inverseFelsicDensity) *
                    donorInverseArea;
                const double receiverCrustalElevationMeters =
                    (basaltBuoyancyFactor * columns.basaltMassKilograms[receiver] * inverseBasaltDensity +
                     felsicBuoyancyFactor * columns.felsicMassKilograms[receiver] * inverseFelsicDensity) *
                    receiverInverseArea;
                const double crustalElevationDropMeters = donorCrustalElevationMeters - receiverCrustalElevationMeters;
                const double drivingElevationDropMeters =
                    std::min(std::abs(surfaceElevationDifference), std::max(0.0, crustalElevationDropMeters));
                if (!(drivingElevationDropMeters > 1.0e-3)) {
                    workspace.edgeRawSignedMassKilograms[edgeIndex] = 0.0;
                    continue;
                }
                const double donorSilicateDensity = donorSilicateMass / donorSilicateVolume;
                const double effectiveDiffusivity = localSubaerialMacroDiffusivitySquareMetersPerSecond *
                                                    workspace.cellErodibilityFactor[donor] * receiverSubaerial;
                const double rawMass = effectiveDiffusivity * drivingElevationDropMeters *
                                       metrics.edgeLengthOverCenterDistance * substepDurationSeconds *
                                       donorSilicateDensity;
                workspace.edgeRawSignedMassKilograms[edgeIndex] = firstIsDonor ? rawMass : -rawMass;
            }
        });

    // 2. Per-cell donor silicate positivity limiter (respecting consolidated bedrock floor) and surface-skin
    //    specific enthalpy clamped safely above donor CMB internal energy floor.
    planetColumns::dispatchDeterministicChunks(
        itemCellCount, dispatchCellChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t itemPosition = beginIndex; itemPosition < endIndex; ++itemPosition) {
                const std::size_t cellIndex =
                    activeSubsetOnly ? static_cast<std::size_t>(activeCellsPointer[itemPosition]) : itemPosition;
                double outgoingSilicateMass = 0.0;
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                    if (activeSubsetOnly && activeEdgeFlagsPointer[edgeIndex] == 0U) {
                        continue;
                    }
                    const double signedMass = static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slot]) *
                                              workspace.edgeRawSignedMassKilograms[edgeIndex];
                    if (signedMass > 0.0) {
                        outgoingSilicateMass += signedMass;
                    }
                }
                const double basaltMass = columns.basaltMassKilograms[cellIndex];
                const double felsicMass = columns.felsicMassKilograms[cellIndex];
                const double surfaceIronMass = columns.surfaceIronMassKilograms[cellIndex];
                const double silicateMass = basaltMass + felsicMass;
                const double silicateVolume = basaltMass * inverseBasaltDensity + felsicMass * inverseFelsicDensity;
                const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                const double silicateThicknessMeters = silicateVolume / cellArea;
                const double erodibleThicknessFraction =
                    silicateThicknessMeters > minimumErodibleSilicateCrustThicknessMeters
                        ? std::clamp((silicateThicknessMeters - minimumErodibleSilicateCrustThicknessMeters) /
                                         silicateThicknessMeters,
                                     0.0, 1.0)
                        : 0.0;
                const double erodibleSilicateMass = silicateMass * erodibleThicknessFraction;
                const double maximumDonorMass =
                    std::min(maximumAeolianDonorCrustFractionPerSubstep * silicateMass, 0.5 * erodibleSilicateMass);
                const double massLimiter = outgoingSilicateMass > maximumDonorMass && outgoingSilicateMass > 0.0
                                               ? (maximumDonorMass / outgoingSilicateMass)
                                               : (maximumDonorMass > 0.0 ? 1.0 : 0.0);
                workspace.cellDonorLimiter[cellIndex] = massLimiter;
                const double totalLimitedOutgoing = outgoingSilicateMass * massLimiter;
                const double donorSoilMass = (cellIndex < columns.soilRegolithMassKilograms.size() &&
                                              columns.soilRegolithMassKilograms[cellIndex] > 0.0)
                                                 ? std::min(columns.soilRegolithMassKilograms[cellIndex], silicateMass)
                                                 : 0.0;
                const double soilRemovedTotal = std::min(totalLimitedOutgoing, donorSoilMass);
                workspace.cellDonorSoilStripRatio[cellIndex] =
                    (totalLimitedOutgoing > 0.0 && soilRemovedTotal > 0.0)
                        ? std::clamp(soilRemovedTotal / totalLimitedOutgoing, 0.0, 1.0)
                        : 0.0;
                const double postSoilOutgoing = std::max(0.0, totalLimitedOutgoing - soilRemovedTotal);
                const double donorCoverMass = std::min(columns.coarseSiliciclasticMassKilograms[cellIndex] +
                                                           columns.fineSiliciclasticMassKilograms[cellIndex],
                                                       std::max(0.0, silicateMass - donorSoilMass));
                workspace.cellDonorCoverStripRatio[cellIndex] =
                    postSoilOutgoing > 0.0 ? std::clamp(donorCoverMass / postSoilOutgoing, 0.0, 1.0) : 0.0;
                const auto donorTopSplit = columnStratigraphy::previewTopDownSilicateCompositionSplit(
                    columns.stratigraphy, cellIndex, totalLimitedOutgoing / cellArea);
                const double splitBasaltKilograms =
                    donorTopSplit.maficSilicateMassPerAreaKilogramsPerSquareMeter * cellArea;
                const double splitFelsicKilograms =
                    donorTopSplit.felsicSilicateMassPerAreaKilogramsPerSquareMeter * cellArea;
                const double totalSplitSilicateMass = splitBasaltKilograms + splitFelsicKilograms;
                const double donorTransferredFelsicFraction =
                    totalSplitSilicateMass > 0.0 ? std::clamp(splitFelsicKilograms / totalSplitSilicateMass, 0.0, 1.0)
                                                 : 0.0;
                workspace.cellDonorFelsicFraction[cellIndex] = donorTransferredFelsicFraction;

                double donorSurfaceSpecificEnthalpy = 0.0;
                if (totalLimitedOutgoing > 0.0 && silicateMass > 0.0) {
                    const double rawSurfaceSpecificEnthalpy = planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
                        columns.surfaceTemperatureKelvin[cellIndex], donorTransferredFelsicFraction, 0.0);
                    const double remainingBasaltMass = std::max(0.0, basaltMass - splitBasaltKilograms);
                    const double remainingFelsicMass = std::max(0.0, felsicMass - splitFelsicKilograms);
                    const double remainingCrustMass = remainingBasaltMass + remainingFelsicMass + surfaceIronMass;
                    const double remainingFelsicFraction =
                        remainingCrustMass > 0.0 ? std::clamp(remainingFelsicMass / remainingCrustMass, 0.0, 1.0) : 0.0;
                    const double remainingIronFraction =
                        remainingCrustMass > 0.0 ? std::clamp(surfaceIronMass / remainingCrustMass, 0.0, 1.0) : 0.0;
                    const auto remainingPhase =
                        planetColumns::computeCrustPhaseProperties(remainingFelsicFraction, remainingIronFraction);
                    const double minimumRetainedEnergyJoules = remainingCrustMass *
                                                               remainingPhase.specificHeatJoulesPerKilogramKelvin *
                                                               material::cosmicMicrowaveBackgroundTemperatureKelvin;
                    const double availableWithdrawalEnergyJoules =
                        std::max(0.0, columns.crustInternalEnergyJoules[cellIndex] - minimumRetainedEnergyJoules);
                    const double maximumSpecificEnthalpy =
                        (0.95 * availableWithdrawalEnergyJoules) / totalLimitedOutgoing;
                    donorSurfaceSpecificEnthalpy = std::clamp(rawSurfaceSpecificEnthalpy, 0.0, maximumSpecificEnthalpy);
                }
                workspace.cellDonorSurfaceSpecificEnthalpyJoulesPerKilogram[cellIndex] = donorSurfaceSpecificEnthalpy;
            }
        });
}

} // namespace derivean::simulation::columnAeolian::detail
