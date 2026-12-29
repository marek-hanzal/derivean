#pragma once

#include "column-stratigraphy/fn/ColumnStratigraphyLayerPointers.hpp"
#include "column-stratigraphy/schema/ColumnStratigraphyDerivedSummary.hpp"
#include "column-stratigraphy/schema/ExposedSurfaceHorizonSummary.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::simulation::columnStratigraphy::detail {

struct NormalizedExposedSurfaceSample {
    float thicknessMeters = 0.0F;
    float crystallineMaficFraction = 0.0F;
    float crystallineFelsicFraction = 0.0F;
    float coarseClasticFraction = 0.0F;
    float fineClasticFraction = 0.0F;
    float carbonateFraction = 0.0F;
    float evaporiteFraction = 0.0F;
    float porosityFraction = 0.0F;
    float cementationFraction = 0.0F;
    float brittleDamageFraction = 0.0F;
};

// Top-down depth-weighted accumulator over the upper surfaceExposureMaskThicknessMeters (200 m) of a column's
// stratigraphic stack for O(1) surface erodibility and weathering queries.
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

    inline void accumulateHorizonFromLayerPointers(const StratigraphicLayerReadPointers& layer, std::size_t columnIndex,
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

    [[nodiscard]] inline NormalizedExposedSurfaceSample finalizeSample(
        float topUnitThickness, float fallbackCementation = 0.0F) const noexcept {
        NormalizedExposedSurfaceSample sample{};
        sample.thicknessMeters = topUnitThickness;
        sample.cementationFraction = fallbackCementation;
        if (totalMass > 0.0) {
            const double inverseMaskMass = 1.0 / totalMass;
            sample.crystallineMaficFraction =
                static_cast<float>(std::clamp(crystallineMafic * inverseMaskMass, 0.0, 1.0));
            sample.crystallineFelsicFraction =
                static_cast<float>(std::clamp(crystallineFelsic * inverseMaskMass, 0.0, 1.0));
            sample.coarseClasticFraction = static_cast<float>(std::clamp(coarse * inverseMaskMass, 0.0, 1.0));
            sample.fineClasticFraction = static_cast<float>(std::clamp(fine * inverseMaskMass, 0.0, 1.0));
            sample.carbonateFraction = static_cast<float>(std::clamp(carbonate * inverseMaskMass, 0.0, 1.0));
            sample.evaporiteFraction = static_cast<float>(std::clamp(evaporite * inverseMaskMass, 0.0, 1.0));
        }
        if (accumulatedThickness > 0.0) {
            const double inverseMaskThickness = 1.0 / accumulatedThickness;
            sample.porosityFraction = static_cast<float>(std::clamp(weightedPorosity * inverseMaskThickness, 0.0, 1.0));
            sample.cementationFraction =
                static_cast<float>(std::clamp(weightedCementation * inverseMaskThickness, 0.0, 1.0));
            sample.brittleDamageFraction =
                static_cast<float>(std::clamp(weightedDamage * inverseMaskThickness, 0.0, 1.0));
        }
        return sample;
    }
};

inline void writeNormalizedExposedSurfaceToSummary(ColumnStratigraphyDerivedSummary& summary,
                                                   const NormalizedExposedSurfaceSample& sample) noexcept {
    summary.exposedThicknessMeters = sample.thicknessMeters;
    summary.exposedCrystallineMaficFraction = sample.crystallineMaficFraction;
    summary.exposedCrystallineFelsicFraction = sample.crystallineFelsicFraction;
    summary.exposedCoarseClasticFraction = sample.coarseClasticFraction;
    summary.exposedFineClasticFraction = sample.fineClasticFraction;
    summary.exposedCarbonateFraction = sample.carbonateFraction;
    summary.exposedEvaporiteFraction = sample.evaporiteFraction;
    summary.exposedPorosityFraction = sample.porosityFraction;
    summary.exposedCementationFraction = sample.cementationFraction;
    summary.exposedBrittleDamageFraction = sample.brittleDamageFraction;
}

inline void writeNormalizedExposedSurfaceToState(ExposedSurfaceHorizonSummary& exposed, std::size_t columnIndex,
                                                 const NormalizedExposedSurfaceSample& sample) noexcept {
    exposed.exposedThicknessMeters[columnIndex] = sample.thicknessMeters;
    exposed.exposedCrystallineMaficFraction[columnIndex] = sample.crystallineMaficFraction;
    exposed.exposedCrystallineFelsicFraction[columnIndex] = sample.crystallineFelsicFraction;
    exposed.exposedCoarseClasticFraction[columnIndex] = sample.coarseClasticFraction;
    exposed.exposedFineClasticFraction[columnIndex] = sample.fineClasticFraction;
    exposed.exposedCarbonateFraction[columnIndex] = sample.carbonateFraction;
    exposed.exposedEvaporiteFraction[columnIndex] = sample.evaporiteFraction;
    exposed.exposedPorosityFraction[columnIndex] = sample.porosityFraction;
    exposed.exposedCementationFraction[columnIndex] = sample.cementationFraction;
    exposed.exposedBrittleDamageFraction[columnIndex] = sample.brittleDamageFraction;
}

} // namespace derivean::simulation::columnStratigraphy::detail
