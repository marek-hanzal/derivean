#pragma once

#include "column-stratigraphy/fn/ColumnStratigraphyLayerPointers.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphySummary.hpp"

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
    alignas(64) std::array<double, cacheTileColumnCount> dissolvedSolute{};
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
                            StagedLayerTile& tile) noexcept {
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
    for (std::size_t offset = 0U; offset < count; ++offset) {
        tile.dissolvedSolute[offset] =
            std::max(0.0, layer.dissolvedCarbonateSoluteMassPerArea[blockBegin + offset]) +
            std::max(0.0, layer.dissolvedSilicaAndIronSoluteMassPerArea[blockBegin + offset]) +
            std::max(0.0, layer.dissolvedHaliteSaltsSoluteMassPerArea[blockBegin + offset]);
    }
    std::memcpy(tile.porosity.data(), layer.porosityFraction + blockBegin, floatBytes);
    std::memcpy(tile.cementation.data(), layer.cementationFraction + blockBegin, floatBytes);
    std::memcpy(tile.damage.data(), layer.brittleDamageFraction + blockBegin, floatBytes);
}

inline void scatterDerivedOutputsTile(ColumnStratigraphyState& state,
                                      const ColumnStratigraphyDerivedOutputBuffers& outputs, bool writeExposedSurface,
                                      std::size_t blockBegin, std::size_t count,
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

struct ExposedSurfaceMaskAccumulator {
    double remainingMaskDepth = surfaceExposureMaskThicknessMeters;
    double accumulatedThickness = 0.0;
    double crystallineMafic = 0.0;
    double crystallineFelsic = 0.0;
    double coarse = 0.0;
    double fine = 0.0;
    double carbonate = 0.0;
    double evaporite = 0.0;
    double totalMass = 0.0;
    double weightedPorosity = 0.0;
    double weightedCementation = 0.0;
    double weightedDamage = 0.0;

    inline void accumulateHorizon(double thickness, double mafic, double felsic, double coarseValue, double fineValue,
                                  double carbonateRock, double evaporiteValue, double ironValue, double porosityValue,
                                  double cementationValue, double damageValue) noexcept {
        if (!(thickness > 0.0) || !(remainingMaskDepth > 0.0)) {
            return;
        }
        const double sampledThickness = std::min(thickness, remainingMaskDepth);
        const double sampleFraction = sampledThickness / thickness;
        const double silicate = mafic + felsic;
        const double crystallineShare =
            silicate > 0.0 ? (std::max(0.0, silicate - (coarseValue + fineValue)) / silicate) : 0.0;
        crystallineMafic += (mafic * crystallineShare) * sampleFraction;
        crystallineFelsic += (felsic * crystallineShare) * sampleFraction;
        coarse += coarseValue * sampleFraction;
        fine += fineValue * sampleFraction;
        carbonate += carbonateRock * sampleFraction;
        evaporite += evaporiteValue * sampleFraction;
        totalMass += (silicate + carbonateRock + evaporiteValue + ironValue) * sampleFraction;
        weightedPorosity += sampledThickness * porosityValue;
        weightedCementation += sampledThickness * cementationValue;
        weightedDamage += sampledThickness * damageValue;
        accumulatedThickness += sampledThickness;
        remainingMaskDepth = std::max(0.0, remainingMaskDepth - sampledThickness);
    }

    inline void accumulateHorizonFromLayer(const StratigraphicLayerReadPointers& layer, std::size_t columnIndex,
                                           double thickness) noexcept {
        if (!(thickness > 0.0) || !(remainingMaskDepth > 0.0)) {
            return;
        }
        const double mafic = std::max(0.0, layer.maficMassPerArea[columnIndex]);
        const double felsic = std::max(0.0, layer.felsicMassPerArea[columnIndex]);
        const double silicate = mafic + felsic;
        const double coarseValue = std::min(std::max(0.0, layer.coarseClasticMassPerArea[columnIndex]), silicate);
        const double fineValue =
            std::min(std::max(0.0, layer.fineClasticMassPerArea[columnIndex]), std::max(0.0, silicate - coarseValue));
        const double carbonateRock = std::max(0.0, layer.carbonateCarbonDioxideMassPerArea[columnIndex]) *
                                     stoichiometricCarbonateMassPerCarbonDioxideMass;
        accumulateHorizon(thickness, mafic, felsic, coarseValue, fineValue, carbonateRock,
                          std::max(0.0, layer.evaporiteMassPerArea[columnIndex]),
                          std::max(0.0, layer.surfaceIronMassPerArea[columnIndex]),
                          static_cast<double>(layer.porosityFraction[columnIndex]),
                          static_cast<double>(layer.cementationFraction[columnIndex]),
                          static_cast<double>(layer.brittleDamageFraction[columnIndex]));
    }

    inline void writeToDerivedTile(StagedDerivedOutputsTile& outputTile, std::size_t offset,
                                   float topUnitThickness) const noexcept {
        outputTile.exposedThickness[offset] = topUnitThickness;
        const double inverseMaskMass = totalMass > 0.0 ? (1.0 / totalMass) : 0.0;
        outputTile.exposedMafic[offset] = static_cast<float>(std::clamp(crystallineMafic * inverseMaskMass, 0.0, 1.0));
        outputTile.exposedFelsic[offset] =
            static_cast<float>(std::clamp(crystallineFelsic * inverseMaskMass, 0.0, 1.0));
        outputTile.exposedCoarse[offset] = static_cast<float>(std::clamp(coarse * inverseMaskMass, 0.0, 1.0));
        outputTile.exposedFine[offset] = static_cast<float>(std::clamp(fine * inverseMaskMass, 0.0, 1.0));
        outputTile.exposedCarbonate[offset] = static_cast<float>(std::clamp(carbonate * inverseMaskMass, 0.0, 1.0));
        outputTile.exposedEvaporite[offset] = static_cast<float>(std::clamp(evaporite * inverseMaskMass, 0.0, 1.0));
        const double inverseMaskThickness = accumulatedThickness > 0.0 ? (1.0 / accumulatedThickness) : 0.0;
        outputTile.exposedPorosity[offset] =
            static_cast<float>(std::clamp(weightedPorosity * inverseMaskThickness, 0.0, 1.0));
        outputTile.exposedCementation[offset] =
            static_cast<float>(std::clamp(weightedCementation * inverseMaskThickness, 0.0, 1.0));
        outputTile.exposedDamage[offset] =
            static_cast<float>(std::clamp(weightedDamage * inverseMaskThickness, 0.0, 1.0));
    }
};

inline void clearEmptyDerivedColumnAtOffset(StagedDerivedOutputsTile& outputTile, std::size_t offset) noexcept {
    outputTile.hydrostaticMoment[offset] = 0.0;
    outputTile.upperHalfResistance[offset] = 0.0;
    outputTile.exposedThickness[offset] = 0.0F;
    outputTile.exposedMafic[offset] = 0.0F;
    outputTile.exposedFelsic[offset] = 0.0F;
    outputTile.exposedCoarse[offset] = 0.0F;
    outputTile.exposedFine[offset] = 0.0F;
    outputTile.exposedCarbonate[offset] = 0.0F;
    outputTile.exposedEvaporite[offset] = 0.0F;
    outputTile.exposedPorosity[offset] = 0.0F;
    outputTile.exposedCementation[offset] = 0.0F;
    outputTile.exposedDamage[offset] = 0.0F;
}

} // namespace derivean::simulation::columnStratigraphy::detail
