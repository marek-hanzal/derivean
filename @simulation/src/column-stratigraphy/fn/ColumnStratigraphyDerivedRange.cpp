#include "column-stratigraphy/fn/ColumnStratigraphySummary.hpp"

#include "column-stratigraphy/fn/ColumnStratigraphyDerivedTileStorage.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>

namespace derivean::simulation::columnStratigraphy {

void evaluateAndWriteColumnStratigraphyDerivedRange(ColumnStratigraphyState& state, std::size_t beginIndex,
                                                    std::size_t endIndex,
                                                    const ColumnStratigraphyDerivedOutputBuffers& outputs) noexcept {
    const std::size_t columnLimit = std::min(endIndex, state.activeUnitCount.size());
    if (beginIndex >= columnLimit || outputs.cellAreasSquareMeters == nullptr) {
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
    const double maximumEvaporiteThickness = outputs.maximumEvaporiteThicknessMeters;
    const double referenceMantleDensity = outputs.referenceMantleDensityKilogramsPerCubicMeter;

    // 64-column L1-resident cache tiles eliminate 40+ stream 16 KB page-stride L1D set conflicts on large L6 grids.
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

    for (std::size_t blockBegin = beginIndex; blockBegin < columnLimit; blockBegin += detail::cacheTileColumnCount) {
        const std::size_t count = std::min(detail::cacheTileColumnCount, columnLimit - blockBegin);
        std::uint32_t maximumActiveInBlock = 0U;
        for (std::size_t offset = 0U; offset < count; ++offset) {
            const std::uint32_t active =
                std::min(static_cast<std::uint32_t>(activeUnitCount[blockBegin + offset]), allocatedLayerCount);
            activeCounts[offset] = active;
            maximumActiveInBlock = std::max(maximumActiveInBlock, active);
        }
        std::memcpy(cellAreas.data(), outputs.cellAreasSquareMeters + blockBegin, count * sizeof(double));
        if (outputs.crustTemperaturesKelvin != nullptr) {
            const double* temperatures = outputs.crustTemperaturesKelvin + blockBegin;
            for (std::size_t offset = 0U; offset < count; ++offset) {
                const double excess = std::max(0.0, temperatures[offset] - 300.0);
                sedimentaryAttenuations[offset] =
                    1.0 / (1.0 + sedimentaryThermalConductivityTemperatureCoefficientPerKelvin * excess);
            }
        } else {
            std::fill_n(sedimentaryAttenuations.data(), count, 1.0);
        }

        std::fill_n(sumMafic.data(), count, 0.0);
        std::fill_n(sumFelsic.data(), count, 0.0);
        std::fill_n(sumCoarse.data(), count, 0.0);
        std::fill_n(sumFine.data(), count, 0.0);
        std::fill_n(sumCarbonate.data(), count, 0.0);
        std::fill_n(sumEvaporite.data(), count, 0.0);
        std::fill_n(sumIron.data(), count, 0.0);
        std::fill_n(sumPoreFluid.data(), count, 0.0);
        std::fill_n(sumSedimentMass.data(), count, 0.0);
        std::fill_n(sumWeightedCementation.data(), count, 0.0);
        std::fill_n(outputTile.totalThickness.data(), count, 0.0);
        std::fill_n(outputTile.totalMassPerArea.data(), count, 0.0);
        std::fill_n(outputTile.thermalResistance.data(), count, 0.0);

        for (std::uint32_t unitIndex = 0U; unitIndex < maximumActiveInBlock; ++unitIndex) {
            detail::gatherLayerTile(layerPointers[unitIndex], blockBegin, count, layerTile);
            auto& currentThickness = unitThickness[unitIndex];
            auto& currentMass = unitMass[unitIndex];
            auto& currentResistance = unitResistance[unitIndex];
            for (std::size_t offset = 0U; offset < count; ++offset) {
                if (unitIndex >= activeCounts[offset]) {
                    continue;
                }
                const double mafic = std::max(0.0, layerTile.mafic[offset]);
                const double felsic = std::max(0.0, layerTile.felsic[offset]);
                const double silicate = mafic + felsic;
                const double coarse = std::min(std::max(0.0, layerTile.coarse[offset]), silicate);
                const double fine = std::min(std::max(0.0, layerTile.fine[offset]), std::max(0.0, silicate - coarse));
                const double carbonateCarbonDioxide = std::max(0.0, layerTile.carbonateCarbonDioxide[offset]);
                const double evaporite = std::max(0.0, layerTile.evaporite[offset]);
                const double iron = std::max(0.0, layerTile.iron[offset]);
                const double poreFluid = std::max(0.0, layerTile.poreFluid[offset]);
                const double porosity = std::clamp(static_cast<double>(layerTile.porosity[offset]), 0.0,
                                                   static_cast<double>(maximumStratigraphicPorosityFraction));

                sumMafic[offset] += mafic;
                sumFelsic[offset] += felsic;
                sumCoarse[offset] += coarse;
                sumFine[offset] += fine;
                sumCarbonate[offset] += carbonateCarbonDioxide;
                sumEvaporite[offset] += evaporite;
                sumIron[offset] += iron;
                sumPoreFluid[offset] += poreFluid;

                const double carbonateRock = carbonateCarbonDioxide * stoichiometricCarbonateMassPerCarbonDioxideMass;
                const double solidMass = silicate + carbonateRock + evaporite + iron;
                const double totalMass = solidMass + poreFluid;
                double bulkThickness = 0.0;
                double thermalResistance = 0.0;
                if (totalMass > 0.0) {
                    detail::evaluateHorizonThicknessAndResistanceFromConstituents(
                        mafic, felsic, silicate, coarse, fine, carbonateCarbonDioxide, carbonateRock, evaporite, iron,
                        poreFluid, solidMass, porosity, sedimentaryAttenuations[offset], bulkThickness,
                        thermalResistance);
                }
                currentThickness[offset] = bulkThickness;
                currentMass[offset] = totalMass;
                currentResistance[offset] = thermalResistance;
                outputTile.totalThickness[offset] += bulkThickness;
                outputTile.totalMassPerArea[offset] += totalMass;
                outputTile.thermalResistance[offset] += thermalResistance;

                const double unitSedimentMass = coarse + fine + carbonateRock + evaporite;
                if (unitSedimentMass > 0.0) {
                    sumSedimentMass[offset] += unitSedimentMass;
                    sumWeightedCementation[offset] +=
                        unitSedimentMass * std::clamp(static_cast<double>(layerTile.cementation[offset]), 0.0, 1.0);
                }
                if (unitIndex + 1U == activeCounts[offset]) {
                    topUnitTile.mafic[offset] = mafic;
                    topUnitTile.felsic[offset] = felsic;
                    topUnitTile.coarse[offset] = coarse;
                    topUnitTile.fine[offset] = fine;
                    topUnitTile.carbonateCarbonDioxide[offset] = carbonateRock;
                    topUnitTile.evaporite[offset] = evaporite;
                    topUnitTile.iron[offset] = iron;
                    topUnitTile.porosity[offset] = layerTile.porosity[offset];
                    topUnitTile.cementation[offset] = layerTile.cementation[offset];
                    topUnitTile.damage[offset] = layerTile.damage[offset];
                }
            }
        }

        for (std::size_t offset = 0U; offset < count; ++offset) {
            const std::uint32_t activeCount = activeCounts[offset];
            const double cellArea = std::max(cellAreas[offset], 1.0);
            const double basaltMass = sumMafic[offset] * cellArea;
            const double felsicMass = sumFelsic[offset] * cellArea;
            const double totalSilicate = basaltMass + felsicMass;
            const double coarseMass = std::min(sumCoarse[offset] * cellArea, totalSilicate);
            const double fineMass = std::min(sumFine[offset] * cellArea, std::max(0.0, totalSilicate - coarseMass));
            outputTile.basaltMass[offset] = basaltMass;
            outputTile.felsicMass[offset] = felsicMass;
            outputTile.coarseMass[offset] = coarseMass;
            outputTile.fineMass[offset] = fineMass;
            outputTile.carbonateMass[offset] = sumCarbonate[offset] * cellArea;
            outputTile.evaporiteThickness[offset] =
                std::clamp(sumEvaporite[offset] * detail::inverseEvaporiteDensity, 0.0, maximumEvaporiteThickness);
            outputTile.ironMass[offset] = sumIron[offset] * cellArea;
            outputTile.poreFluidMass[offset] = sumPoreFluid[offset] * cellArea;
            outputTile.lithification[offset] =
                sumSedimentMass[offset] > 0.0
                    ? std::clamp(sumWeightedCementation[offset] / sumSedimentMass[offset], 0.0, 1.0)
                    : 0.0;
            outputTile.basaltThickness[offset] = sumMafic[offset] * detail::inverseMaficDensity;
            outputTile.felsicThickness[offset] = sumFelsic[offset] * detail::inverseFelsicDensity;
            outputTile.airyElevation[offset] =
                outputTile.totalThickness[offset] - (outputTile.totalMassPerArea[offset] / referenceMantleDensity);

            if (activeCount == 0U) {
                detail::clearEmptyDerivedColumnAtOffset(outputTile, offset);
                continue;
            }

            const double halfThicknessTarget = 0.5 * outputTile.totalThickness[offset];
            double hydrostaticMoment = 0.0;
            double overburdenAbove = 0.0;
            double depthFromSurface = 0.0;
            double upperHalfResistance = 0.0;
            detail::ExposedSurfaceMaskAccumulator mask{};

            for (std::uint32_t reverseOffset = 0U; reverseOffset < activeCount; ++reverseOffset) {
                const std::uint32_t unitIndex = (activeCount - 1U) - reverseOffset;
                const double thickness = unitThickness[unitIndex][offset];
                const double mass = unitMass[unitIndex][offset];
                const double resistance = unitResistance[unitIndex][offset];

                hydrostaticMoment += thickness * (overburdenAbove + 0.5 * mass);
                overburdenAbove += mass;

                if (thickness > 0.0 && depthFromSurface < halfThicknessTarget) {
                    const double halfFraction =
                        std::clamp((halfThicknessTarget - depthFromSurface) / thickness, 0.0, 1.0);
                    upperHalfResistance += resistance * halfFraction;
                }
                depthFromSurface += thickness;

                if (reverseOffset == 0U) {
                    mask.accumulateHorizon(thickness, topUnitTile.mafic[offset], topUnitTile.felsic[offset],
                                           topUnitTile.coarse[offset], topUnitTile.fine[offset],
                                           topUnitTile.carbonateCarbonDioxide[offset], topUnitTile.evaporite[offset],
                                           topUnitTile.iron[offset], static_cast<double>(topUnitTile.porosity[offset]),
                                           static_cast<double>(topUnitTile.cementation[offset]),
                                           static_cast<double>(topUnitTile.damage[offset]));
                } else {
                    mask.accumulateHorizonFromLayer(layerPointers[unitIndex], blockBegin + offset, thickness);
                }
            }

            outputTile.hydrostaticMoment[offset] = hydrostaticMoment;
            outputTile.upperHalfResistance[offset] = upperHalfResistance;
            mask.writeToDerivedTile(outputTile, offset, static_cast<float>(unitThickness[activeCount - 1U][offset]));
        }

        detail::scatterDerivedOutputsTile(state, outputs, writeExposedSurface, blockBegin, count, outputTile);
    }
}

} // namespace derivean::simulation::columnStratigraphy
