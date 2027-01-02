// Portable Google Highway SIMD kernel for pure-crystalline stratigraphic horizon thickness and thermal resistance (see
// docs/credits.md: Google Highway). Matches tryEvaluateSingleUnitPureCrystallineSummary bit-for-bit across 1T and NT.
#pragma once

#include "column-stratigraphy/fn/ColumnStratigraphyLayerPointers.hpp"

#include <hwy/highway.h>

namespace derivean::simulation::columnStratigraphy::detail {

using StratigraphyDoubleTag = hwy::HWY_NAMESPACE::ScalableTag<double>;
using StratigraphyFloatTag = hwy::HWY_NAMESPACE::Rebind<float, StratigraphyDoubleTag>;
using StratigraphyDoubleVector = hwy::HWY_NAMESPACE::Vec<StratigraphyDoubleTag>;

inline void evaluatePureCrystallineThicknessAndResistanceHighway(
    StratigraphyDoubleVector mafic, StratigraphyDoubleVector felsic, StratigraphyDoubleVector iron,
    StratigraphyDoubleVector solidMass, StratigraphyDoubleVector totalMass, StratigraphyDoubleVector& bulkThicknessOut,
    StratigraphyDoubleVector& thermalResistanceOut) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const StratigraphyDoubleTag doubleTag;
    const auto zero = highway::Zero(doubleTag);
    const auto one = highway::Set(doubleTag, 1.0);
    const auto positiveTotalMass = highway::Gt(totalMass, zero);
    const auto maficThickness = highway::Mul(mafic, highway::Set(doubleTag, inverseMaficDensity));
    const auto felsicThickness = highway::Mul(felsic, highway::Set(doubleTag, inverseFelsicDensity));
    const auto rawThickness = highway::MulAdd(iron, highway::Set(doubleTag, inverseIronDensity),
                                              highway::Add(maficThickness, felsicThickness));
    const auto weightedConductivity = highway::MulAdd(
        iron, highway::Set(doubleTag, surfaceIronMatrixThermalConductivityWattsPerMeterKelvin),
        highway::MulAdd(
            felsic, highway::Set(doubleTag, felsicMatrixThermalConductivityWattsPerMeterKelvin),
            highway::Mul(mafic, highway::Set(doubleTag, maficMatrixThermalConductivityWattsPerMeterKelvin))));
    const auto safeSolidMass = highway::IfThenElse(positiveTotalMass, solidMass, one);
    const auto conductivity = highway::Div(weightedConductivity, safeSolidMass);
    bulkThicknessOut = highway::IfThenElseZero(positiveTotalMass, rawThickness);
    thermalResistanceOut = highway::IfThenElseZero(
        positiveTotalMass, highway::Div(rawThickness, highway::Max(conductivity, highway::Set(doubleTag, 1.0e-3))));
}

} // namespace derivean::simulation::columnStratigraphy::detail
