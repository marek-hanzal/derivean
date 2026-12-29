#pragma once

#include "column-stratigraphy/fn/ColumnStratigraphySummary.hpp"
#include "column-stratigraphy/fn/ExposedSurfaceMaskAccumulator.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstring>

namespace derivean::simulation::columnStratigraphy::detail {

inline constexpr std::size_t cacheTileColumnCount = 64U;

struct StagedLayerTile {
    alignas(64) std::array<double, cacheTileColumnCount> mafic{};
    alignas(64) std::array<double, cacheTileColumnCount> felsic{};
    alignas(64) std::array<double, cacheTileColumnCount> coarse{};
    alignas(64) std::array<double, cacheTileColumnCount> fine{};
    alignas(64) std::array<double, cacheTileColumnCount> carbonateCarbonDioxide{};
    alignas(64) std::array<double, cacheTileColumnCount> evaporite{};
    alignas(64) std::array<double, cacheTileColumnCount> iron{};
    alignas(64) std::array<double, cacheTileColumnCount> poreFluid{};
    alignas(64) std::array<double, cacheTileColumnCount> dissolvedCarbonateSolute{};
    alignas(64) std::array<double, cacheTileColumnCount> dissolvedSilicaSolute{};
    alignas(64) std::array<double, cacheTileColumnCount> dissolvedHaliteSolute{};
    alignas(64) std::array<float, cacheTileColumnCount> porosity{};
    alignas(64) std::array<float, cacheTileColumnCount> cementation{};
    alignas(64) std::array<float, cacheTileColumnCount> damage{};
};

struct StagedDerivedOutputsTile {
    alignas(64) std::array<double, cacheTileColumnCount> maficSilicateMass{};
    alignas(64) std::array<double, cacheTileColumnCount> felsicMass{};
    alignas(64) std::array<double, cacheTileColumnCount> coarseMass{};
    alignas(64) std::array<double, cacheTileColumnCount> fineMass{};
    alignas(64) std::array<double, cacheTileColumnCount> carbonateMass{};
    alignas(64) std::array<double, cacheTileColumnCount> evaporiteThickness{};
    alignas(64) std::array<double, cacheTileColumnCount> ironMass{};
    alignas(64) std::array<double, cacheTileColumnCount> poreFluidMass{};
    alignas(64) std::array<double, cacheTileColumnCount> lithification{};
    alignas(64) std::array<double, cacheTileColumnCount> maficSilicateThickness{};
    alignas(64) std::array<double, cacheTileColumnCount> felsicThickness{};
    alignas(64) std::array<double, cacheTileColumnCount> totalThickness{};
    alignas(64) std::array<double, cacheTileColumnCount> totalMassPerArea{};
    alignas(64) std::array<double, cacheTileColumnCount> airyElevation{};
    alignas(64) std::array<double, cacheTileColumnCount> hydrostaticMoment{};
    alignas(64) std::array<double, cacheTileColumnCount> thermalResistance{};
    alignas(64) std::array<double, cacheTileColumnCount> upperHalfResistance{};
    alignas(64) std::array<double, cacheTileColumnCount> evaporitePerArea{};
    alignas(64) std::array<double, cacheTileColumnCount> dissolvedCarbonateSolutePerArea{};
    alignas(64) std::array<double, cacheTileColumnCount> dissolvedSilicaSolutePerArea{};
    alignas(64) std::array<double, cacheTileColumnCount> dissolvedHaliteSolutePerArea{};
    alignas(64) std::array<float, cacheTileColumnCount> exposedThickness{};
    alignas(64) std::array<float, cacheTileColumnCount> exposedMafic{};
    alignas(64) std::array<float, cacheTileColumnCount> exposedFelsic{};
    alignas(64) std::array<float, cacheTileColumnCount> exposedCoarse{};
    alignas(64) std::array<float, cacheTileColumnCount> exposedFine{};
    alignas(64) std::array<float, cacheTileColumnCount> exposedCarbonate{};
    alignas(64) std::array<float, cacheTileColumnCount> exposedEvaporite{};
    alignas(64) std::array<float, cacheTileColumnCount> exposedPorosity{};
    alignas(64) std::array<float, cacheTileColumnCount> exposedCementation{};
    alignas(64) std::array<float, cacheTileColumnCount> exposedDamage{};
};

inline void gatherLayerTile(const StratigraphicLayerReadPointers& layer, std::size_t blockBegin, std::size_t count,
                            bool includeDamage, StagedLayerTile& tile) noexcept {
    const std::size_t doubleBytes = count * sizeof(double);
    const std::size_t floatBytes = count * sizeof(float);
    std::memcpy(tile.mafic.data(), layer.maficMassPerArea + blockBegin, doubleBytes);
    std::memcpy(tile.felsic.data(), layer.felsicMassPerArea + blockBegin, doubleBytes);
    std::memcpy(tile.coarse.data(), layer.coarseClasticMassPerArea + blockBegin, doubleBytes);
    std::memcpy(tile.fine.data(), layer.fineClasticMassPerArea + blockBegin, doubleBytes);
    std::memcpy(tile.carbonateCarbonDioxide.data(), layer.carbonateCarbonDioxideMassPerArea + blockBegin, doubleBytes);
    std::memcpy(tile.evaporite.data(), layer.evaporiteMassPerArea + blockBegin, doubleBytes);
    std::memcpy(tile.iron.data(), layer.surfaceIronMassPerArea + blockBegin, doubleBytes);
    std::memcpy(tile.poreFluid.data(), layer.poreFluidMassPerArea + blockBegin, doubleBytes);
    std::memcpy(tile.dissolvedCarbonateSolute.data(), layer.dissolvedCarbonateSoluteMassPerArea + blockBegin,
                doubleBytes);
    std::memcpy(tile.dissolvedSilicaSolute.data(), layer.dissolvedSilicaAndIronSoluteMassPerArea + blockBegin,
                doubleBytes);
    std::memcpy(tile.dissolvedHaliteSolute.data(), layer.dissolvedHaliteSaltsSoluteMassPerArea + blockBegin,
                doubleBytes);
    std::memcpy(tile.porosity.data(), layer.porosityFraction + blockBegin, floatBytes);
    std::memcpy(tile.cementation.data(), layer.cementationFraction + blockBegin, floatBytes);
    if (includeDamage) {
        std::memcpy(tile.damage.data(), layer.brittleDamageFraction + blockBegin, floatBytes);
    }
}

inline void writeExposedSampleToDerivedTile(StagedDerivedOutputsTile& outputTile, std::size_t offset,
                                            const NormalizedExposedSurfaceSample& sample) noexcept {
    outputTile.exposedThickness[offset] = sample.thicknessMeters;
    outputTile.exposedMafic[offset] = sample.crystallineMaficFraction;
    outputTile.exposedFelsic[offset] = sample.crystallineFelsicFraction;
    outputTile.exposedCoarse[offset] = sample.coarseClasticFraction;
    outputTile.exposedFine[offset] = sample.fineClasticFraction;
    outputTile.exposedCarbonate[offset] = sample.carbonateFraction;
    outputTile.exposedEvaporite[offset] = sample.evaporiteFraction;
    outputTile.exposedPorosity[offset] = sample.porosityFraction;
    outputTile.exposedCementation[offset] = sample.cementationFraction;
    outputTile.exposedDamage[offset] = sample.brittleDamageFraction;
}

inline void scatterDerivedOutputsTile(ColumnStratigraphyState& state,
                                      const ColumnStratigraphyDerivedOutputBuffers& outputs, bool writeExposedSurface,
                                      bool writeEvaporiteAndSoluteTotals, std::size_t blockBegin, std::size_t count,
                                      const StagedDerivedOutputsTile& outputTile) noexcept {
    const std::size_t doubleBytes = count * sizeof(double);
    std::memcpy(outputs.maficSilicateMassKilograms + blockBegin, outputTile.maficSilicateMass.data(), doubleBytes);
    std::memcpy(outputs.felsicMassKilograms + blockBegin, outputTile.felsicMass.data(), doubleBytes);
    std::memcpy(outputs.coarseSiliciclasticMassKilograms + blockBegin, outputTile.coarseMass.data(), doubleBytes);
    std::memcpy(outputs.fineSiliciclasticMassKilograms + blockBegin, outputTile.fineMass.data(), doubleBytes);
    std::memcpy(outputs.crustCarbonateCarbonDioxideMassKilograms + blockBegin, outputTile.carbonateMass.data(),
                doubleBytes);
    std::memcpy(outputs.evaporiteThicknessMeters + blockBegin, outputTile.evaporiteThickness.data(), doubleBytes);
    std::memcpy(outputs.surfaceIronMassKilograms + blockBegin, outputTile.ironMass.data(), doubleBytes);
    std::memcpy(outputs.crustalPoreFluidMassKilograms + blockBegin, outputTile.poreFluidMass.data(), doubleBytes);
    std::memcpy(outputs.sedimentLithificationFraction + blockBegin, outputTile.lithification.data(), doubleBytes);
    std::memcpy(outputs.maficSilicateThicknessMeters + blockBegin, outputTile.maficSilicateThickness.data(),
                doubleBytes);
    std::memcpy(outputs.felsicThicknessMeters + blockBegin, outputTile.felsicThickness.data(), doubleBytes);
    std::memcpy(outputs.crustalTotalThicknessMeters + blockBegin, outputTile.totalThickness.data(), doubleBytes);
    std::memcpy(outputs.crustalTotalMassPerAreaKilogramsPerSquareMeter + blockBegin, outputTile.totalMassPerArea.data(),
                doubleBytes);
    std::memcpy(outputs.crustalAiryElevationMeters + blockBegin, outputTile.airyElevation.data(), doubleBytes);
    std::memcpy(outputs.crustalHydrostaticMomentKilogramsPerMeter + blockBegin, outputTile.hydrostaticMoment.data(),
                doubleBytes);
    std::memcpy(outputs.crustalThermalResistanceSquareMeterKelvinPerWatt + blockBegin,
                outputTile.thermalResistance.data(), doubleBytes);
    std::memcpy(outputs.crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt + blockBegin,
                outputTile.upperHalfResistance.data(), doubleBytes);
    if (writeEvaporiteAndSoluteTotals) {
        auto& totals = state.evaporiteAndSoluteTotals;
        std::memcpy(totals.evaporiteMassPerAreaKilogramsPerSquareMeter.data() + blockBegin,
                    outputTile.evaporitePerArea.data(), doubleBytes);
        std::memcpy(totals.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter.data() + blockBegin,
                    outputTile.dissolvedCarbonateSolutePerArea.data(), doubleBytes);
        std::memcpy(totals.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter.data() + blockBegin,
                    outputTile.dissolvedSilicaSolutePerArea.data(), doubleBytes);
        std::memcpy(totals.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter.data() + blockBegin,
                    outputTile.dissolvedHaliteSolutePerArea.data(), doubleBytes);
    }
    if (outputs.soilRegolithMassKilograms != nullptr) {
        double* soil = outputs.soilRegolithMassKilograms + blockBegin;
        for (std::size_t offset = 0U; offset < count; ++offset) {
            const double maximumSoil =
                std::max(0.0, (outputTile.maficSilicateMass[offset] + outputTile.felsicMass[offset]) -
                                  (outputTile.coarseMass[offset] + outputTile.fineMass[offset]));
            if (soil[offset] > maximumSoil) {
                soil[offset] = maximumSoil;
            }
        }
    }
    if (outputs.biogenicCarbonateCarbonDioxideMassKilograms != nullptr) {
        double* biogenic = outputs.biogenicCarbonateCarbonDioxideMassKilograms + blockBegin;
        for (std::size_t offset = 0U; offset < count; ++offset) {
            if (biogenic[offset] > outputTile.carbonateMass[offset]) {
                biogenic[offset] = outputTile.carbonateMass[offset];
            }
        }
    }
    if (writeExposedSurface) {
        const std::size_t floatBytes = count * sizeof(float);
        auto& exposed = state.exposedSurface;
        std::memcpy(exposed.exposedThicknessMeters.data() + blockBegin, outputTile.exposedThickness.data(), floatBytes);
        std::memcpy(exposed.exposedCrystallineMaficFraction.data() + blockBegin, outputTile.exposedMafic.data(),
                    floatBytes);
        std::memcpy(exposed.exposedCrystallineFelsicFraction.data() + blockBegin, outputTile.exposedFelsic.data(),
                    floatBytes);
        std::memcpy(exposed.exposedCoarseClasticFraction.data() + blockBegin, outputTile.exposedCoarse.data(),
                    floatBytes);
        std::memcpy(exposed.exposedFineClasticFraction.data() + blockBegin, outputTile.exposedFine.data(), floatBytes);
        std::memcpy(exposed.exposedCarbonateFraction.data() + blockBegin, outputTile.exposedCarbonate.data(),
                    floatBytes);
        std::memcpy(exposed.exposedEvaporiteFraction.data() + blockBegin, outputTile.exposedEvaporite.data(),
                    floatBytes);
        std::memcpy(exposed.exposedPorosityFraction.data() + blockBegin, outputTile.exposedPorosity.data(), floatBytes);
        std::memcpy(exposed.exposedCementationFraction.data() + blockBegin, outputTile.exposedCementation.data(),
                    floatBytes);
        std::memcpy(exposed.exposedBrittleDamageFraction.data() + blockBegin, outputTile.exposedDamage.data(),
                    floatBytes);
    }
}

inline void clearEmptyDerivedColumnAtOffset(StagedDerivedOutputsTile& outputTile, std::size_t offset,
                                            bool clearExposedSurface) noexcept {
    outputTile.hydrostaticMoment[offset] = 0.0;
    outputTile.upperHalfResistance[offset] = 0.0;
    if (clearExposedSurface) {
        writeExposedSampleToDerivedTile(outputTile, offset, NormalizedExposedSurfaceSample{});
    }
}

struct DerivedRangeTileScratch {
    std::array<std::uint32_t, cacheTileColumnCount> activeCounts{};
    alignas(64) std::array<double, cacheTileColumnCount> cellAreas{};
    alignas(64) std::array<double, cacheTileColumnCount> sedimentaryAttenuations{};
    alignas(64) std::array<double, cacheTileColumnCount> sumMafic{};
    alignas(64) std::array<double, cacheTileColumnCount> sumFelsic{};
    alignas(64) std::array<double, cacheTileColumnCount> sumCoarse{};
    alignas(64) std::array<double, cacheTileColumnCount> sumFine{};
    alignas(64) std::array<double, cacheTileColumnCount> sumCarbonate{};
    alignas(64) std::array<double, cacheTileColumnCount> sumIron{};
    alignas(64) std::array<double, cacheTileColumnCount> sumPoreFluid{};
    alignas(64) std::array<double, cacheTileColumnCount> sumSedimentMass{};
    alignas(64) std::array<double, cacheTileColumnCount> sumWeightedCementation{};
    StagedLayerTile layerTile{};
    StagedLayerTile topUnitTile{};
    std::array<std::array<double, cacheTileColumnCount>, maximumStratigraphicUnitsPerColumn> unitThickness{};
    std::array<std::array<double, cacheTileColumnCount>, maximumStratigraphicUnitsPerColumn> unitMass{};
    std::array<std::array<double, cacheTileColumnCount>, maximumStratigraphicUnitsPerColumn> unitResistance{};
    StagedDerivedOutputsTile outputTile{};
};

inline void resetDerivedRangeTileAccumulators(DerivedRangeTileScratch& scratch, std::size_t count) noexcept {
    std::fill_n(scratch.sumMafic.data(), count, 0.0);
    std::fill_n(scratch.sumFelsic.data(), count, 0.0);
    std::fill_n(scratch.sumCoarse.data(), count, 0.0);
    std::fill_n(scratch.sumFine.data(), count, 0.0);
    std::fill_n(scratch.sumCarbonate.data(), count, 0.0);
    std::fill_n(scratch.sumIron.data(), count, 0.0);
    std::fill_n(scratch.sumPoreFluid.data(), count, 0.0);
    std::fill_n(scratch.sumSedimentMass.data(), count, 0.0);
    std::fill_n(scratch.sumWeightedCementation.data(), count, 0.0);
    std::fill_n(scratch.outputTile.totalThickness.data(), count, 0.0);
    std::fill_n(scratch.outputTile.totalMassPerArea.data(), count, 0.0);
    std::fill_n(scratch.outputTile.thermalResistance.data(), count, 0.0);
    std::fill_n(scratch.outputTile.evaporitePerArea.data(), count, 0.0);
    std::fill_n(scratch.outputTile.dissolvedCarbonateSolutePerArea.data(), count, 0.0);
    std::fill_n(scratch.outputTile.dissolvedSilicaSolutePerArea.data(), count, 0.0);
    std::fill_n(scratch.outputTile.dissolvedHaliteSolutePerArea.data(), count, 0.0);
}

} // namespace derivean::simulation::columnStratigraphy::detail
