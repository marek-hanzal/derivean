#include "column-stratigraphy/fn/ColumnStratigraphySummary.hpp"

#include "column-stratigraphy/fn/ColumnStratigraphyDerivedTileStorage.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>

namespace derivean::simulation::columnStratigraphy {
namespace {

void evaluateAndWriteDerivedBlockWithPointers(ColumnStratigraphyState& state,
                                              const detail::StratigraphicLayerReadPointers* layerPointers,
                                              std::uint32_t allocatedLayerCount, std::size_t blockBegin,
                                              std::size_t count, bool writeExposedSurface,
                                              bool writeEvaporiteAndSoluteTotals,
                                              const ColumnStratigraphyDerivedOutputBuffers& outputs,
                                              detail::DerivedRangeTileScratch& scratch) noexcept {
    const std::uint8_t* activeUnitCount = state.activeUnitCount.data();
    std::uint32_t maximumActiveInBlock = 0U;
    for (std::size_t offset = 0U; offset < count; ++offset) {
        const std::uint32_t active =
            std::min(static_cast<std::uint32_t>(activeUnitCount[blockBegin + offset]), allocatedLayerCount);
        scratch.activeCounts[offset] = active;
        maximumActiveInBlock = std::max(maximumActiveInBlock, active);
    }
    std::memcpy(scratch.cellAreas.data(), outputs.cellAreasSquareMeters + blockBegin, count * sizeof(double));
    if (outputs.crustTemperaturesKelvin != nullptr) {
        const double* temperatures = outputs.crustTemperaturesKelvin + blockBegin;
        for (std::size_t offset = 0U; offset < count; ++offset) {
            const double excess = std::max(0.0, temperatures[offset] - 300.0);
            scratch.sedimentaryAttenuations[offset] =
                1.0 / (1.0 + sedimentaryThermalConductivityTemperatureCoefficientPerKelvin * excess);
        }
    } else {
        std::fill_n(scratch.sedimentaryAttenuations.data(), count, 1.0);
    }
    detail::resetDerivedRangeTileAccumulators(scratch, count);

    for (std::uint32_t unitIndex = 0U; unitIndex < maximumActiveInBlock; ++unitIndex) {
        detail::gatherLayerTile(layerPointers[unitIndex], blockBegin, count, writeExposedSurface, scratch.layerTile);
        auto& currentThickness = scratch.unitThickness[unitIndex];
        auto& currentMass = scratch.unitMass[unitIndex];
        auto& currentResistance = scratch.unitResistance[unitIndex];
        for (std::size_t offset = 0U; offset < count; ++offset) {
            if (unitIndex >= scratch.activeCounts[offset]) {
                continue;
            }
            const double mafic = std::max(0.0, scratch.layerTile.mafic[offset]);
            const double felsic = std::max(0.0, scratch.layerTile.felsic[offset]);
            const double silicate = mafic + felsic;
            const double coarse = std::min(std::max(0.0, scratch.layerTile.coarse[offset]), silicate);
            const double fine =
                std::min(std::max(0.0, scratch.layerTile.fine[offset]), std::max(0.0, silicate - coarse));
            const double carbonateCarbonDioxide = std::max(0.0, scratch.layerTile.carbonateCarbonDioxide[offset]);
            const double evaporite = std::max(0.0, scratch.layerTile.evaporite[offset]);
            const double iron = std::max(0.0, scratch.layerTile.iron[offset]);
            const double poreFluid = std::max(0.0, scratch.layerTile.poreFluid[offset]);
            const double dissolvedCarbonate = std::max(0.0, scratch.layerTile.dissolvedCarbonateSolute[offset]);
            const double dissolvedSilica = std::max(0.0, scratch.layerTile.dissolvedSilicaSolute[offset]);
            const double dissolvedHalite = std::max(0.0, scratch.layerTile.dissolvedHaliteSolute[offset]);
            const double dissolvedSolute = dissolvedCarbonate + dissolvedSilica + dissolvedHalite;
            const double porosity = std::clamp(static_cast<double>(scratch.layerTile.porosity[offset]), 0.0,
                                               static_cast<double>(maximumStratigraphicPorosityFraction));

            scratch.sumMafic[offset] += mafic;
            scratch.sumFelsic[offset] += felsic;
            scratch.sumCoarse[offset] += coarse;
            scratch.sumFine[offset] += fine;
            scratch.sumCarbonate[offset] += carbonateCarbonDioxide;
            scratch.outputTile.evaporitePerArea[offset] += evaporite;
            scratch.sumIron[offset] += iron;
            scratch.sumPoreFluid[offset] += poreFluid;
            scratch.outputTile.dissolvedCarbonateSolutePerArea[offset] += dissolvedCarbonate;
            scratch.outputTile.dissolvedSilicaSolutePerArea[offset] += dissolvedSilica;
            scratch.outputTile.dissolvedHaliteSolutePerArea[offset] += dissolvedHalite;

            const double carbonateRock = carbonateCarbonDioxide * stoichiometricCarbonateMassPerCarbonDioxideMass;
            const double solidMass = silicate + carbonateRock + evaporite + iron;
            const double totalMass = solidMass + poreFluid + dissolvedSolute;
            double bulkThickness = 0.0;
            double thermalResistance = 0.0;
            if (totalMass > 0.0) {
                detail::evaluateHorizonThicknessAndResistanceFromConstituents(
                    mafic, felsic, silicate, coarse, fine, carbonateCarbonDioxide, carbonateRock, evaporite, iron,
                    poreFluid, solidMass, porosity, scratch.sedimentaryAttenuations[offset], bulkThickness,
                    thermalResistance);
            }
            currentThickness[offset] = bulkThickness;
            currentMass[offset] = totalMass;
            currentResistance[offset] = thermalResistance;
            scratch.outputTile.totalThickness[offset] += bulkThickness;
            scratch.outputTile.totalMassPerArea[offset] += totalMass;
            scratch.outputTile.thermalResistance[offset] += thermalResistance;

            const double unitSedimentMass = coarse + fine + carbonateRock + evaporite;
            if (unitSedimentMass > 0.0) {
                scratch.sumSedimentMass[offset] += unitSedimentMass;
                scratch.sumWeightedCementation[offset] +=
                    unitSedimentMass * std::clamp(static_cast<double>(scratch.layerTile.cementation[offset]), 0.0, 1.0);
            }
            if (writeExposedSurface && unitIndex + 1U == scratch.activeCounts[offset]) {
                scratch.topUnitTile.mafic[offset] = mafic;
                scratch.topUnitTile.felsic[offset] = felsic;
                scratch.topUnitTile.coarse[offset] = coarse;
                scratch.topUnitTile.fine[offset] = fine;
                scratch.topUnitTile.carbonateCarbonDioxide[offset] = carbonateRock;
                scratch.topUnitTile.evaporite[offset] = evaporite;
                scratch.topUnitTile.iron[offset] = iron;
                scratch.topUnitTile.porosity[offset] = scratch.layerTile.porosity[offset];
                scratch.topUnitTile.cementation[offset] = scratch.layerTile.cementation[offset];
                scratch.topUnitTile.damage[offset] = scratch.layerTile.damage[offset];
            }
        }
    }

    for (std::size_t offset = 0U; offset < count; ++offset) {
        const std::uint32_t activeCount = scratch.activeCounts[offset];
        const double cellArea = std::max(scratch.cellAreas[offset], 1.0);
        const double maficSilicateMass = scratch.sumMafic[offset] * cellArea;
        const double felsicMass = scratch.sumFelsic[offset] * cellArea;
        const double totalSilicate = maficSilicateMass + felsicMass;
        const double coarseMass = std::min(scratch.sumCoarse[offset] * cellArea, totalSilicate);
        scratch.outputTile.maficSilicateMass[offset] = maficSilicateMass;
        scratch.outputTile.felsicMass[offset] = felsicMass;
        scratch.outputTile.coarseMass[offset] = coarseMass;
        scratch.outputTile.fineMass[offset] =
            std::min(scratch.sumFine[offset] * cellArea, std::max(0.0, totalSilicate - coarseMass));
        scratch.outputTile.carbonateMass[offset] = scratch.sumCarbonate[offset] * cellArea;
        scratch.outputTile.evaporiteThickness[offset] =
            std::max(0.0, scratch.outputTile.evaporitePerArea[offset] * detail::inverseEvaporiteDensity);
        scratch.outputTile.ironMass[offset] = scratch.sumIron[offset] * cellArea;
        scratch.outputTile.poreFluidMass[offset] = scratch.sumPoreFluid[offset] * cellArea;
        scratch.outputTile.lithification[offset] =
            scratch.sumSedimentMass[offset] > 0.0
                ? std::clamp(scratch.sumWeightedCementation[offset] / scratch.sumSedimentMass[offset], 0.0, 1.0)
                : 0.0;
        scratch.outputTile.maficSilicateThickness[offset] = scratch.sumMafic[offset] * detail::inverseMaficDensity;
        scratch.outputTile.felsicThickness[offset] = scratch.sumFelsic[offset] * detail::inverseFelsicDensity;
        scratch.outputTile.airyElevation[offset] =
            scratch.outputTile.totalThickness[offset] -
            (scratch.outputTile.totalMassPerArea[offset] / outputs.referenceMantleDensityKilogramsPerCubicMeter);

        if (activeCount == 0U) {
            detail::clearEmptyDerivedColumnAtOffset(scratch.outputTile, offset, writeExposedSurface);
            continue;
        }
        const double halfThicknessTarget = 0.5 * scratch.outputTile.totalThickness[offset];
        double hydrostaticMoment = 0.0;
        double overburdenAbove = 0.0;
        double depthFromSurface = 0.0;
        double upperHalfResistance = 0.0;
        detail::ExposedSurfaceMaskAccumulator mask{};
        for (std::uint32_t reverseOffset = 0U; reverseOffset < activeCount; ++reverseOffset) {
            const std::uint32_t unitIndex = (activeCount - 1U) - reverseOffset;
            const double thickness = scratch.unitThickness[unitIndex][offset];
            const double mass = scratch.unitMass[unitIndex][offset];
            hydrostaticMoment += thickness * (overburdenAbove + 0.5 * mass);
            overburdenAbove += mass;
            if (thickness > 0.0 && depthFromSurface < halfThicknessTarget) {
                const double halfFraction = std::clamp((halfThicknessTarget - depthFromSurface) / thickness, 0.0, 1.0);
                upperHalfResistance += scratch.unitResistance[unitIndex][offset] * halfFraction;
            }
            depthFromSurface += thickness;
            if (writeExposedSurface) {
                if (reverseOffset == 0U) {
                    mask.accumulateHorizon(
                        thickness, scratch.topUnitTile.mafic[offset], scratch.topUnitTile.felsic[offset],
                        scratch.topUnitTile.coarse[offset], scratch.topUnitTile.fine[offset],
                        scratch.topUnitTile.carbonateCarbonDioxide[offset], scratch.topUnitTile.evaporite[offset],
                        scratch.topUnitTile.iron[offset], static_cast<double>(scratch.topUnitTile.porosity[offset]),
                        static_cast<double>(scratch.topUnitTile.cementation[offset]),
                        static_cast<double>(scratch.topUnitTile.damage[offset]));
                } else if (mask.remainingMaskDepth > 0.0) {
                    mask.accumulateHorizonFromLayerPointers(layerPointers[unitIndex], blockBegin + offset, thickness);
                }
            }
        }
        scratch.outputTile.hydrostaticMoment[offset] = hydrostaticMoment;
        scratch.outputTile.upperHalfResistance[offset] = upperHalfResistance;
        if (writeExposedSurface) {
            detail::writeExposedSampleToDerivedTile(
                scratch.outputTile, offset,
                mask.finalizeSample(static_cast<float>(scratch.unitThickness[activeCount - 1U][offset]), 0.0F));
        }
    }
    detail::scatterDerivedOutputsTile(state, outputs, writeExposedSurface, writeEvaporiteAndSoluteTotals, blockBegin,
                                      count, scratch.outputTile);
}

} // namespace

void evaluateAndWriteColumnStratigraphyDerivedRangeWithPointers(
    ColumnStratigraphyState& state, const detail::StratigraphicLayerReadPointers* layerPointers,
    std::uint32_t allocatedLayerCount, std::size_t beginIndex, std::size_t endIndex,
    const ColumnStratigraphyDerivedOutputBuffers& outputs) noexcept {
    const std::size_t columnLimit = std::min(endIndex, state.activeUnitCount.size());
    if (beginIndex >= columnLimit || outputs.cellAreasSquareMeters == nullptr) {
        return;
    }
    if (columnLimit - beginIndex == 1U) {
        evaluateAndWriteColumnStratigraphyDerivedForColumn(state, beginIndex, outputs);
        return;
    }
    const bool writeExposedSurface =
        !state.deferExposedSurfaceRefresh && state.exposedSurface.exposedThicknessMeters.size() >= columnLimit;
    const bool writeEvaporiteAndSoluteTotals =
        state.evaporiteAndSoluteTotals.evaporiteMassPerAreaKilogramsPerSquareMeter.size() >= columnLimit;
    thread_local detail::DerivedRangeTileScratch scratch{};
    for (std::size_t blockBegin = beginIndex; blockBegin < columnLimit; blockBegin += detail::cacheTileColumnCount) {
        const std::size_t count = std::min(detail::cacheTileColumnCount, columnLimit - blockBegin);
        evaluateAndWriteDerivedBlockWithPointers(state, layerPointers, allocatedLayerCount, blockBegin, count,
                                                 writeExposedSurface, writeEvaporiteAndSoluteTotals, outputs, scratch);
    }
}

void evaluateAndWriteColumnStratigraphyDerivedRange(ColumnStratigraphyState& state, std::size_t beginIndex,
                                                    std::size_t endIndex,
                                                    const ColumnStratigraphyDerivedOutputBuffers& outputs) noexcept {
    const std::size_t columnLimit = std::min(endIndex, state.activeUnitCount.size());
    if (beginIndex >= columnLimit || outputs.cellAreasSquareMeters == nullptr) {
        return;
    }
    if (columnLimit - beginIndex == 1U) {
        evaluateAndWriteColumnStratigraphyDerivedForColumn(state, beginIndex, outputs);
        return;
    }
    const std::uint32_t allocatedLayerCount =
        std::min(maximumStratigraphicUnitsPerColumn, static_cast<std::uint32_t>(state.layers.size()));
    std::array<detail::StratigraphicLayerReadPointers, maximumStratigraphicUnitsPerColumn> layerPointers{};
    for (std::uint32_t unitIndex = 0U; unitIndex < allocatedLayerCount; ++unitIndex) {
        layerPointers[unitIndex] = detail::buildLayerReadPointers(state.layers[unitIndex]);
    }
    evaluateAndWriteColumnStratigraphyDerivedRangeWithPointers(state, layerPointers.data(), allocatedLayerCount,
                                                               beginIndex, columnLimit, outputs);
}

} // namespace derivean::simulation::columnStratigraphy
