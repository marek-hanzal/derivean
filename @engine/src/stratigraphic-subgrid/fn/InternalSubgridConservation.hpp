#pragma once

#include "brittle-discontinuity/fn/ShellLatticePrimitives.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/HorizonConstituentBreakdown.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "stratigraphic-subgrid/constant/StratigraphicSubgridConstants.hpp"
#include "stratigraphic-subgrid/fn/DisaggregateColumnStratigraphyWeights.hpp"
#include "stratigraphic-subgrid/fn/InternalSubgridConservationAudit.hpp"
#include "stratigraphic-subgrid/schema/StratigraphicInventorySubgrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <vector>

namespace derivean::engine::stratigraphicSubgrid::detail {

struct ParentColumnCellGroup {
    std::uint32_t parentColumnIndex = 0U;
    std::vector<std::uint32_t> subcellIndices;
};

inline void disaggregateParentColumnGroup(const simulation::planetColumns::PlanetColumns& columns,
                                          const ParentColumnCellGroup& group, double planetRadiusMeters,
                                          std::uint64_t worldSeed, bool enforceExactParentColumnArea,
                                          std::vector<StratigraphicSubgridCell>& cells,
                                          StratigraphicSubgridConservationReport& outColumnReport) {
    const std::uint32_t columnIndex = group.parentColumnIndex;
    const std::size_t memberCount = group.subcellIndices.size();
    if (memberCount == 0U || columnIndex >= columns.stratigraphy.activeUnitCount.size()) {
        return;
    }
    const std::uint32_t activeUnits =
        std::min<std::uint32_t>(columns.stratigraphy.activeUnitCount[columnIndex],
                                std::min<std::uint32_t>(static_cast<std::uint32_t>(columns.stratigraphy.layers.size()),
                                                        maximumSubgridHorizonsPerCell));
    const double parentColumnAreaSquareMeters =
        (columns.grid && columnIndex < columns.grid->cellAreasSquareMeters.size() &&
         columns.grid->cellAreasSquareMeters[columnIndex] > 0.0)
            ? columns.grid->cellAreasSquareMeters[columnIndex]
            : 1.0;
    const double parentCharacteristicRadiusMeters = std::sqrt(parentColumnAreaSquareMeters / std::numbers::pi);
    const double parentElevationMeters =
        columnIndex < columns.elevationMeters.size() ? columns.elevationMeters[columnIndex] : 0.0;
    const double surfaceTemperatureKelvin =
        columnIndex < columns.surfaceTemperatureKelvin.size() ? columns.surfaceTemperatureKelvin[columnIndex] : 288.0;
    const double crustTemperatureKelvin =
        columnIndex < columns.crustTemperatureKelvin.size() ? columns.crustTemperatureKelvin[columnIndex] : 400.0;

    std::vector<double> memberAreas(memberCount, 0.0);
    for (std::size_t slot = 0U; slot < memberCount; ++slot) {
        memberAreas[slot] = std::max(0.0, cells[group.subcellIndices[slot]].subcellAreaSquareMeters);
    }
    double coveredAreaSquareMeters = computeSubgridExactSum(memberAreas);
    if (enforceExactParentColumnArea && coveredAreaSquareMeters > 0.0) {
        const double areaScale = parentColumnAreaSquareMeters / coveredAreaSquareMeters;
        for (std::size_t slot = 0U; slot < memberCount; ++slot) {
            memberAreas[slot] *= areaScale;
            cells[group.subcellIndices[slot]].subcellAreaSquareMeters = memberAreas[slot];
        }
        coveredAreaSquareMeters = computeSubgridExactSum(memberAreas);
    }
    if (!(coveredAreaSquareMeters > 0.0)) {
        return;
    }

    const auto& rawCenter = columns.grid->cellDirections[columnIndex];
    const glm::dvec3 columnCenterDirection = brittleDiscontinuity::normalizeDirectionOrFallback(
        glm::dvec3{rawCenter.coordinateX, rawCenter.coordinateY, rawCenter.coordinateZ}, glm::dvec3{0.0, 1.0, 0.0});
    const glm::dvec3 lagrangianColumnOrigin =
        computeLagrangianSubcellDirection(columns, columnIndex, columnCenterDirection);

    for (std::size_t slot = 0U; slot < memberCount; ++slot) {
        cells[group.subcellIndices[slot]].activeHorizonCount = activeUnits;
    }

    std::vector<DisaggregationSpatialWeights> memberWeights(memberCount);
    std::vector<double> scratchTerms(memberCount, 0.0);
    outColumnReport.verifiedColumnCount = 1U;
    outColumnReport.verifiedHorizonCount = activeUnits;

    for (std::uint32_t unitIndex = 0U; unitIndex < activeUnits; ++unitIndex) {
        auto parentUnit =
            simulation::columnStratigraphy::readStratigraphicHorizonUnit(columns.stratigraphy, columnIndex, unitIndex);
        simulation::columnStratigraphy::clampStratigraphicHorizonUnitInPlace(parentUnit);

        const double parentMafic = parentUnit.maficSilicateMassPerAreaKilogramsPerSquareMeter;
        const double parentFelsic = parentUnit.felsicSilicateMassPerAreaKilogramsPerSquareMeter;
        const double parentSilicate = parentMafic + parentFelsic;
        const double parentCoarse = parentUnit.coarseClasticMassPerAreaKilogramsPerSquareMeter;
        const double parentFine = parentUnit.fineClasticMassPerAreaKilogramsPerSquareMeter;
        const double parentCrystalline = std::max(0.0, parentSilicate - (parentCoarse + parentFine));
        const double maficShare = parentSilicate > 0.0 ? std::clamp(parentMafic / parentSilicate, 0.0, 1.0) : 0.0;
        const std::array<double, disaggregationChannelCount> parentChannels{
            parentCrystalline,
            parentCoarse,
            parentFine,
            parentUnit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter,
            parentUnit.evaporiteMassPerAreaKilogramsPerSquareMeter,
            parentUnit.surfaceIronMassPerAreaKilogramsPerSquareMeter,
            parentUnit.poreFluidMassPerAreaKilogramsPerSquareMeter,
        };

        for (std::size_t slot = 0U; slot < memberCount; ++slot) {
            const StratigraphicSubgridCell& cell = cells[group.subcellIndices[slot]];
            memberWeights[slot] = evaluateDisaggregatedHorizonWeights(
                parentUnit, cell.lagrangianMaterialOriginDirection, lagrangianColumnOrigin,
                parentCharacteristicRadiusMeters, planetRadiusMeters,
                cell.referenceElevationMeters - parentElevationMeters, unitIndex, worldSeed);
        }

        std::array<double, disaggregationChannelCount> channelScales{};
        for (std::size_t channelIndex = 0U; channelIndex < disaggregationChannelCount; ++channelIndex) {
            for (std::size_t slot = 0U; slot < memberCount; ++slot) {
                scratchTerms[slot] = memberWeights[slot].channelWeights[channelIndex] * memberAreas[slot];
            }
            const double weightedAreaSum = computeSubgridExactSum(scratchTerms);
            channelScales[channelIndex] =
                weightedAreaSum > 0.0 ? ((parentChannels[channelIndex] * coveredAreaSquareMeters) / weightedAreaSum)
                                      : 0.0;
        }

        const double depthFraction =
            activeUnits > 1U ? (1.0 - static_cast<double>(unitIndex) / static_cast<double>(activeUnits - 1U)) : 0.0;
        const float horizonTemperatureKelvin = static_cast<float>(
            surfaceTemperatureKelvin + depthFraction * (crustTemperatureKelvin - surfaceTemperatureKelvin));

        for (std::size_t slot = 0U; slot < memberCount; ++slot) {
            const auto& weights = memberWeights[slot].channelWeights;
            const double crystallineMass = std::max(0.0, channelScales[0U] * weights[0U]);
            const double coarseMass = std::max(0.0, channelScales[1U] * weights[1U]);
            const double fineMass = std::max(0.0, channelScales[2U] * weights[2U]);
            const double totalSilicateMass = crystallineMass + coarseMass + fineMass;
            const double maficMass = totalSilicateMass * maficShare;
            const double felsicMass = std::max(0.0, totalSilicateMass - maficMass);
            if (coarseMass + fineMass > maficMass + felsicMass + 1.0e-12 * std::max(1.0, totalSilicateMass)) {
                outColumnReport.hasSubpartitionViolation = true;
            }
            cells[group.subcellIndices[slot]].horizons[unitIndex] = StratigraphicSubgridHorizonUnit{
                .maficSilicateMassPerAreaKilogramsPerSquareMeter = maficMass,
                .felsicSilicateMassPerAreaKilogramsPerSquareMeter = felsicMass,
                .coarseClasticMassPerAreaKilogramsPerSquareMeter = coarseMass,
                .fineClasticMassPerAreaKilogramsPerSquareMeter = fineMass,
                .carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter =
                    std::max(0.0, channelScales[3U] * weights[3U]),
                .evaporiteMassPerAreaKilogramsPerSquareMeter = std::max(0.0, channelScales[4U] * weights[4U]),
                .surfaceIronMassPerAreaKilogramsPerSquareMeter = std::max(0.0, channelScales[5U] * weights[5U]),
                .poreFluid =
                    StratigraphicSubgridPoreFluid{
                        .carrierFluidMassPerAreaKilogramsPerSquareMeter =
                            std::max(0.0, channelScales[6U] * weights[6U]),
                        .dissolvedCarbonateSoluteFraction = parentUnit.dissolvedCarbonateSoluteFraction,
                        .dissolvedSilicaAndIronSoluteFraction = parentUnit.dissolvedSilicaAndIronSoluteFraction,
                        .dissolvedHaliteSaltsSoluteFraction = parentUnit.dissolvedHaliteSaltsSoluteFraction,
                        .dissolvedTraceReactiveSoluteFraction = 0.0F,
                    },
                .porosityFraction = parentUnit.porosityFraction,
                .cementationFraction = parentUnit.cementationFraction,
                .brittleDamageFraction = parentUnit.brittleDamageFraction,
                .fabricCoherenceFraction = parentUnit.fabricCoherenceFraction,
                .fabricStrikeRadians = parentUnit.fabricStrikeRadians,
                .depositionLocalizationFraction = parentUnit.depositionLocalizationFraction,
                .transportSourceAzimuthRadians = parentUnit.transportSourceAzimuthRadians,
                .basalUnconformitySharpness = parentUnit.basalUnconformitySharpness,
                .depositionTimeGigayears = parentUnit.depositionTimeGigayears,
                .temperatureKelvin = horizonTemperatureKelvin,
                .causalHistoryEventIdentifier = parentUnit.causalHistoryEventIdentifier,
            };
        }

        const double targetReferenceArea =
            enforceExactParentColumnArea ? parentColumnAreaSquareMeters : coveredAreaSquareMeters;
        auditDisaggregatedHorizonConservation(parentUnit, unitIndex, group.subcellIndices, memberAreas,
                                              targetReferenceArea, cells, scratchTerms, outColumnReport);
    }
}

inline void finalizeGroupsConservatively(const simulation::planetColumns::PlanetColumns& columns,
                                         const std::vector<ParentColumnCellGroup>& groups, double planetRadiusMeters,
                                         std::uint64_t worldSeed, bool enforceExactParentColumnArea,
                                         core::WorkQueue* workQueue, StratigraphicInventorySubgrid& subgrid) {
    std::vector<StratigraphicSubgridConservationReport> groupReports(groups.size());
    if (workQueue != nullptr && workQueue->threadCount() > 1U && groups.size() > 1U) {
        workQueue->runBatch(groups.size(), [&](std::size_t groupIndex) {
            disaggregateParentColumnGroup(columns, groups[groupIndex], planetRadiusMeters, worldSeed,
                                          enforceExactParentColumnArea, subgrid.cells, groupReports[groupIndex]);
        });
    } else {
        for (std::size_t groupIndex = 0U; groupIndex < groups.size(); ++groupIndex) {
            disaggregateParentColumnGroup(columns, groups[groupIndex], planetRadiusMeters, worldSeed,
                                          enforceExactParentColumnArea, subgrid.cells, groupReports[groupIndex]);
        }
    }

    subgrid.representedParentColumns.clear();
    subgrid.representedParentColumns.reserve(groups.size());
    StratigraphicSubgridConservationReport mergedReport{};
    for (std::size_t groupIndex = 0U; groupIndex < groups.size(); ++groupIndex) {
        subgrid.representedParentColumns.push_back(groups[groupIndex].parentColumnIndex);
        const auto& report = groupReports[groupIndex];
        mergedReport.maximumSolidConstituentRelativeError =
            std::max(mergedReport.maximumSolidConstituentRelativeError, report.maximumSolidConstituentRelativeError);
        mergedReport.maximumPoreFluidRelativeError =
            std::max(mergedReport.maximumPoreFluidRelativeError, report.maximumPoreFluidRelativeError);
        mergedReport.verifiedColumnCount += report.verifiedColumnCount;
        mergedReport.verifiedHorizonCount += report.verifiedHorizonCount;
        mergedReport.hasNegativeMassViolation =
            mergedReport.hasNegativeMassViolation || report.hasNegativeMassViolation;
        mergedReport.hasSubpartitionViolation =
            mergedReport.hasSubpartitionViolation || report.hasSubpartitionViolation;
    }
    subgrid.conservationReport = mergedReport;
}

} // namespace derivean::engine::stratigraphicSubgrid::detail
