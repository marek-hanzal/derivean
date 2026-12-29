#include "column-stratigraphy/fn/ColumnStratigraphySummary.hpp"

#include "column-stratigraphy/fn/ColumnStratigraphyDerivedTileStorage.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>

namespace derivean::simulation::columnStratigraphy {
namespace {

struct DerivedRangeTileScratch {
    std::array<std::uint32_t, detail::cacheTileColumnCount> activeCounts{};
    alignas(64) std::array<double, detail::cacheTileColumnCount> cellAreas{};
    alignas(64) std::array<double, detail::cacheTileColumnCount> sedimentaryAttenuations{};
    alignas(64) std::array<double, detail::cacheTileColumnCount> sumMafic{};
    alignas(64) std::array<double, detail::cacheTileColumnCount> sumFelsic{};
    alignas(64) std::array<double, detail::cacheTileColumnCount> sumCoarse{};
    alignas(64) std::array<double, detail::cacheTileColumnCount> sumFine{};
    alignas(64) std::array<double, detail::cacheTileColumnCount> sumCarbonate{};
    alignas(64) std::array<double, detail::cacheTileColumnCount> sumEvaporite{};
    alignas(64) std::array<double, detail::cacheTileColumnCount> sumIron{};
    alignas(64) std::array<double, detail::cacheTileColumnCount> sumPoreFluid{};
    alignas(64) std::array<double, detail::cacheTileColumnCount> sumSedimentMass{};
    alignas(64) std::array<double, detail::cacheTileColumnCount> sumWeightedCementation{};
    detail::StagedLayerTile layerTile{};
    detail::StagedLayerTile topUnitTile{};
    std::array<std::array<double, detail::cacheTileColumnCount>, maximumStratigraphicUnitsPerColumn> unitThickness{};
    std::array<std::array<double, detail::cacheTileColumnCount>, maximumStratigraphicUnitsPerColumn> unitMass{};
    std::array<std::array<double, detail::cacheTileColumnCount>, maximumStratigraphicUnitsPerColumn> unitResistance{};
    detail::StagedDerivedOutputsTile outputTile{};
};

} // namespace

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
    const std::uint8_t* activeUnitCount = state.activeUnitCount.data();
    const bool writeExposedSurface = state.exposedSurface.exposedThicknessMeters.size() >= columnLimit;
    // Thread-local 64-column L1-resident cache tiles avoid per-call 52 KB stack zero-initialization while eliminating
    // 40+ stream 16 KB page-stride L1D set conflicts on large L6 grids.
    thread_local DerivedRangeTileScratch scratch{};

    for (std::size_t blockBegin = beginIndex; blockBegin < columnLimit; blockBegin += detail::cacheTileColumnCount) {
        const std::size_t count = std::min(detail::cacheTileColumnCount, columnLimit - blockBegin);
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

        std::fill_n(scratch.sumMafic.data(), count, 0.0);
        std::fill_n(scratch.sumFelsic.data(), count, 0.0);
        std::fill_n(scratch.sumCoarse.data(), count, 0.0);
        std::fill_n(scratch.sumFine.data(), count, 0.0);
        std::fill_n(scratch.sumCarbonate.data(), count, 0.0);
        std::fill_n(scratch.sumEvaporite.data(), count, 0.0);
        std::fill_n(scratch.sumIron.data(), count, 0.0);
        std::fill_n(scratch.sumPoreFluid.data(), count, 0.0);
        std::fill_n(scratch.sumSedimentMass.data(), count, 0.0);
        std::fill_n(scratch.sumWeightedCementation.data(), count, 0.0);
        std::fill_n(scratch.outputTile.totalThickness.data(), count, 0.0);
        std::fill_n(scratch.outputTile.totalMassPerArea.data(), count, 0.0);
        std::fill_n(scratch.outputTile.thermalResistance.data(), count, 0.0);

        for (std::uint32_t unitIndex = 0U; unitIndex < maximumActiveInBlock; ++unitIndex) {
            detail::gatherLayerTile(layerPointers[unitIndex], blockBegin, count, scratch.layerTile);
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
                const double porosity = std::clamp(static_cast<double>(scratch.layerTile.porosity[offset]), 0.0,
                                                   static_cast<double>(maximumStratigraphicPorosityFraction));

                scratch.sumMafic[offset] += mafic;
                scratch.sumFelsic[offset] += felsic;
                scratch.sumCoarse[offset] += coarse;
                scratch.sumFine[offset] += fine;
                scratch.sumCarbonate[offset] += carbonateCarbonDioxide;
                scratch.sumEvaporite[offset] += evaporite;
                scratch.sumIron[offset] += iron;
                scratch.sumPoreFluid[offset] += poreFluid;

                const double carbonateRock = carbonateCarbonDioxide * stoichiometricCarbonateMassPerCarbonDioxideMass;
                const double solidMass = silicate + carbonateRock + evaporite + iron;
                const double totalMass = solidMass + poreFluid + scratch.layerTile.dissolvedSolute[offset];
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
                        unitSedimentMass *
                        std::clamp(static_cast<double>(scratch.layerTile.cementation[offset]), 0.0, 1.0);
                }
                if (unitIndex + 1U == scratch.activeCounts[offset]) {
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
            const double fineMass =
                std::min(scratch.sumFine[offset] * cellArea, std::max(0.0, totalSilicate - coarseMass));
            scratch.outputTile.maficSilicateMass[offset] = maficSilicateMass;
            scratch.outputTile.felsicMass[offset] = felsicMass;
            scratch.outputTile.coarseMass[offset] = coarseMass;
            scratch.outputTile.fineMass[offset] = fineMass;
            scratch.outputTile.carbonateMass[offset] = scratch.sumCarbonate[offset] * cellArea;
            scratch.outputTile.evaporiteThickness[offset] =
                std::max(0.0, scratch.sumEvaporite[offset] * detail::inverseEvaporiteDensity);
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
                detail::clearEmptyDerivedColumnAtOffset(scratch.outputTile, offset);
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
                const double resistance = scratch.unitResistance[unitIndex][offset];

                hydrostaticMoment += thickness * (overburdenAbove + 0.5 * mass);
                overburdenAbove += mass;

                if (thickness > 0.0 && depthFromSurface < halfThicknessTarget) {
                    const double halfFraction =
                        std::clamp((halfThicknessTarget - depthFromSurface) / thickness, 0.0, 1.0);
                    upperHalfResistance += resistance * halfFraction;
                }
                depthFromSurface += thickness;

                if (reverseOffset == 0U) {
                    mask.accumulateHorizon(
                        thickness, scratch.topUnitTile.mafic[offset], scratch.topUnitTile.felsic[offset],
                        scratch.topUnitTile.coarse[offset], scratch.topUnitTile.fine[offset],
                        scratch.topUnitTile.carbonateCarbonDioxide[offset], scratch.topUnitTile.evaporite[offset],
                        scratch.topUnitTile.iron[offset], static_cast<double>(scratch.topUnitTile.porosity[offset]),
                        static_cast<double>(scratch.topUnitTile.cementation[offset]),
                        static_cast<double>(scratch.topUnitTile.damage[offset]));
                } else {
                    mask.accumulateHorizonFromLayer(layerPointers[unitIndex], blockBegin + offset, thickness);
                }
            }

            scratch.outputTile.hydrostaticMoment[offset] = hydrostaticMoment;
            scratch.outputTile.upperHalfResistance[offset] = upperHalfResistance;
            mask.writeToDerivedTile(scratch.outputTile, offset,
                                    static_cast<float>(scratch.unitThickness[activeCount - 1U][offset]));
        }

        detail::scatterDerivedOutputsTile(state, outputs, writeExposedSurface, blockBegin, count, scratch.outputTile);
    }
}

} // namespace derivean::simulation::columnStratigraphy
