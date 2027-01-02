// Portable Google Highway SIMD kernels for pure-crystalline and porous/sedimentary stratigraphic horizon thickness and
// thermal resistance (see docs/credits.md: Google Highway). Matches scalar constituent laws across all active units.
#pragma once

#include "column-stratigraphy/fn/ColumnStratigraphyLayerPointers.hpp"

#include <hwy/contrib/math/math-inl.h>
#include <hwy/highway.h>

#include <cstdint>

namespace derivean::simulation::columnStratigraphy::detail {

using StratigraphyDoubleTag = hwy::HWY_NAMESPACE::ScalableTag<double>;
using StratigraphyFloatTag = hwy::HWY_NAMESPACE::Rebind<float, StratigraphyDoubleTag>;
using StratigraphyUint32Tag = hwy::HWY_NAMESPACE::Rebind<std::uint32_t, StratigraphyDoubleTag>;
using StratigraphyInt64Tag = hwy::HWY_NAMESPACE::Rebind<std::int64_t, StratigraphyDoubleTag>;
using StratigraphyDoubleVector = hwy::HWY_NAMESPACE::Vec<StratigraphyDoubleTag>;
using StratigraphyDoubleMask = hwy::HWY_NAMESPACE::Mask<StratigraphyDoubleTag>;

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

inline void evaluatePorousOrSedimentaryThicknessAndResistanceHighway(
    StratigraphyDoubleVector mafic, StratigraphyDoubleVector felsic, StratigraphyDoubleVector silicate,
    StratigraphyDoubleVector coarse, StratigraphyDoubleVector fine, StratigraphyDoubleVector carbonateRock,
    StratigraphyDoubleVector evaporite, StratigraphyDoubleVector iron, StratigraphyDoubleVector poreFluid,
    StratigraphyDoubleVector porosity, StratigraphyDoubleVector sedimentaryAttenuation,
    StratigraphyDoubleVector totalMass, StratigraphyDoubleVector& bulkThicknessOut,
    StratigraphyDoubleVector& thermalResistanceOut) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const StratigraphyDoubleTag doubleTag;
    const auto zero = highway::Zero(doubleTag);
    const auto one = highway::Set(doubleTag, 1.0);
    const auto inverseMafic = highway::Set(doubleTag, inverseMaficDensity);
    const auto inverseFelsic = highway::Set(doubleTag, inverseFelsicDensity);
    const auto positiveTotalMass = highway::Gt(totalMass, zero);

    const auto silicateVolume = highway::MulAdd(felsic, inverseFelsic, highway::Mul(mafic, inverseMafic));
    const auto clasticMass = highway::Add(coarse, fine);
    const auto hasSilicate = highway::Gt(silicate, zero);
    const auto safeSilicate = highway::IfThenElse(hasSilicate, silicate, one);
    const auto crystallineShare = highway::IfThenElseZero(
        hasSilicate, highway::Div(highway::Max(zero, highway::Sub(silicate, clasticMass)), safeSilicate));
    const auto crystallineMaficVolume = highway::Mul(highway::Mul(mafic, crystallineShare), inverseMafic);
    const auto crystallineFelsicVolume = highway::Mul(highway::Mul(felsic, crystallineShare), inverseFelsic);
    const auto clasticSolidVolume =
        highway::Max(zero, highway::Sub(silicateVolume, highway::Add(crystallineMaficVolume, crystallineFelsicVolume)));
    const auto hasClastic = highway::Gt(clasticMass, zero);
    const auto safeClasticMass = highway::IfThenElse(hasClastic, clasticMass, one);
    const auto coarseVolume =
        highway::IfThenElseZero(hasClastic, highway::Mul(clasticSolidVolume, highway::Div(coarse, safeClasticMass)));
    const auto fineVolume =
        highway::IfThenElseZero(hasClastic, highway::Mul(clasticSolidVolume, highway::Div(fine, safeClasticMass)));
    const auto carbonateVolume = highway::Mul(carbonateRock, highway::Set(doubleTag, inverseCarbonateDensity));
    const auto evaporiteVolume = highway::Mul(evaporite, highway::Set(doubleTag, inverseEvaporiteDensity));
    const auto ironVolume = highway::Mul(iron, highway::Set(doubleTag, inverseIronDensity));
    const auto solidVolume =
        highway::Add(highway::Add(silicateVolume, carbonateVolume), highway::Add(evaporiteVolume, ironVolume));

    const auto hasSolidVolume = highway::Gt(solidVolume, zero);
    const auto safeSolidVolume = highway::IfThenElse(hasSolidVolume, solidVolume, one);
    const auto baseBulkThickness = highway::IfThenElseZero(
        hasSolidVolume,
        highway::Div(solidVolume, highway::Max(highway::Sub(one, porosity), highway::Set(doubleTag, 0.05))));
    const auto poreCapacity = highway::Mul(highway::Max(zero, highway::Sub(baseBulkThickness, solidVolume)),
                                           highway::Set(doubleTag, poreFluidReferenceDensityKilogramsPerCubicMeter));
    const auto hasPoreCapacity = highway::Gt(poreCapacity, zero);
    const auto safePoreCapacity = highway::IfThenElse(hasPoreCapacity, poreCapacity, one);
    const auto poreSaturation =
        highway::IfThenElse(hasPoreCapacity, highway::Clamp(highway::Div(poreFluid, safePoreCapacity), zero, one),
                            highway::IfThenElseZero(highway::Gt(poreFluid, zero), one));
    const auto excessFluidVolume = highway::Mul(highway::Max(zero, highway::Sub(poreFluid, poreCapacity)),
                                                highway::Set(doubleTag, inversePoreFluidDensity));
    const auto bulkThickness = highway::Add(baseBulkThickness, excessFluidVolume);

    const auto weightedMatrixConductivity = highway::MulAdd(
        ironVolume, highway::Set(doubleTag, surfaceIronMatrixThermalConductivityWattsPerMeterKelvin),
        highway::MulAdd(
            evaporiteVolume, highway::Set(doubleTag, evaporiteMatrixThermalConductivityWattsPerMeterKelvin),
            highway::MulAdd(
                carbonateVolume, highway::Set(doubleTag, carbonateMatrixThermalConductivityWattsPerMeterKelvin),
                highway::MulAdd(
                    fineVolume, highway::Set(doubleTag, fineClasticMatrixThermalConductivityWattsPerMeterKelvin),
                    highway::MulAdd(
                        coarseVolume,
                        highway::Set(doubleTag, coarseClasticMatrixThermalConductivityWattsPerMeterKelvin),
                        highway::MulAdd(
                            crystallineFelsicVolume,
                            highway::Set(doubleTag, felsicMatrixThermalConductivityWattsPerMeterKelvin),
                            highway::Mul(
                                crystallineMaficVolume,
                                highway::Set(doubleTag, maficMatrixThermalConductivityWattsPerMeterKelvin))))))));
    const auto matrixConductivity =
        highway::Max(highway::Div(weightedMatrixConductivity, safeSolidVolume), highway::Set(doubleTag, 0.1));
    auto porousConductivity = matrixConductivity;
    const auto needsPorosityDecay = highway::And(hasSolidVolume, highway::Gt(porosity, zero));
    if (!highway::AllFalse(doubleTag, needsPorosityDecay)) {
        const auto dryPore = highway::Set(doubleTag, dryPoreThermalConductivityWattsPerMeterKelvin);
        const auto poreDelta = highway::Set(doubleTag, liquidWaterPoreThermalConductivityWattsPerMeterKelvin -
                                                           dryPoreThermalConductivityWattsPerMeterKelvin);
        const auto poreConductivity =
            highway::Max(highway::MulAdd(poreSaturation, poreDelta, dryPore), highway::Set(doubleTag, 0.01));
        const auto ratio = highway::Div(poreConductivity, matrixConductivity);
        const auto decayedConductivity = highway::Mul(
            matrixConductivity, highway::Exp(doubleTag, highway::Mul(porosity, highway::Log(doubleTag, ratio))));
        porousConductivity = highway::IfThenElse(needsPorosityDecay, decayedConductivity, matrixConductivity);
    }
    const auto sedimentaryVolumeFraction = highway::Clamp(
        highway::Div(highway::Add(highway::Add(clasticSolidVolume, carbonateVolume), evaporiteVolume), safeSolidVolume),
        zero, one);
    const auto temperatureAttenuation = highway::MulAdd(sedimentaryVolumeFraction, sedimentaryAttenuation,
                                                        highway::Sub(one, sedimentaryVolumeFraction));
    const auto solidEffectiveConductivity =
        highway::Max(highway::Set(doubleTag, minimumHorizonThermalConductivityWattsPerMeterKelvin),
                     highway::Mul(porousConductivity, temperatureAttenuation));
    const auto effectiveConductivity =
        highway::IfThenElse(hasSolidVolume, solidEffectiveConductivity,
                            highway::Set(doubleTag, maficMatrixThermalConductivityWattsPerMeterKelvin));

    bulkThicknessOut = highway::IfThenElseZero(positiveTotalMass, bulkThickness);
    thermalResistanceOut = highway::IfThenElseZero(
        positiveTotalMass,
        highway::Div(bulkThickness, highway::Max(effectiveConductivity, highway::Set(doubleTag, 1.0e-3))));
}

} // namespace derivean::simulation::columnStratigraphy::detail
