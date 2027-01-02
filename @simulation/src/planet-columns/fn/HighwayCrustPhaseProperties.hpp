// Portable Google Highway SIMD crustal phase property blend (see docs/credits.md: Google Highway). Matches
// computeCrustPhaseProperties across basalt, felsic silicate, and metallic surface iron fractions.
#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <hwy/highway.h>

namespace derivean::simulation::planetColumns::detail {

struct HighwayCrustPhaseVectors {
    using DoubleTag = hwy::HWY_NAMESPACE::ScalableTag<double>;
    using DoubleVector = hwy::HWY_NAMESPACE::Vec<DoubleTag>;

    DoubleVector clampedBasaltFraction;
    DoubleVector clampedFelsicFraction;
    DoubleVector specificHeatJoulesPerKilogramKelvin;
    DoubleVector solidusTemperatureKelvin;
    DoubleVector liquidusTemperatureKelvin;
};

[[nodiscard]] inline HighwayCrustPhaseVectors evaluateCrustPhasePropertiesHighway(
    hwy::HWY_NAMESPACE::Vec<hwy::HWY_NAMESPACE::ScalableTag<double>> felsicFraction,
    hwy::HWY_NAMESPACE::Vec<hwy::HWY_NAMESPACE::ScalableTag<double>> ironFraction) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<double> doubleTag;
    const auto zero = highway::Zero(doubleTag);
    const auto one = highway::Set(doubleTag, 1.0);
    const auto basaltSpecificHeat = highway::Set(doubleTag, basaltSpecificHeatCapacityJoulesPerKilogramKelvin);
    const auto felsicSpecificHeat = highway::Set(doubleTag, felsicSpecificHeatCapacityJoulesPerKilogramKelvin);
    const auto ironSpecificHeat = highway::Set(doubleTag, coreSpecificHeatCapacityJoulesPerKilogramKelvin);
    const double ironSolidusScalar = thermodynamics::ironEquationOfState.solidus.referenceTemperatureKelvin;
    const double ironLiquidusScalar = ironSolidusScalar + thermodynamics::ironEquationOfState.meltingBandKelvin;
    const auto basaltSolidus = highway::Set(doubleTag, basaltSolidusTemperatureKelvin);
    const auto felsicSolidus = highway::Set(doubleTag, felsicSolidusTemperatureKelvin);
    const auto ironSolidus = highway::Set(doubleTag, ironSolidusScalar);
    const auto basaltLiquidus = highway::Set(doubleTag, basaltLiquidusTemperatureKelvin);
    const auto felsicLiquidus = highway::Set(doubleTag, felsicLiquidusTemperatureKelvin);
    const auto ironLiquidus = highway::Set(doubleTag, ironLiquidusScalar);

    const auto silicateShare = highway::Max(zero, highway::Sub(one, ironFraction));
    const auto clampedFelsic = highway::Clamp(felsicFraction, zero, silicateShare);
    const auto clampedBasalt = highway::Max(zero, highway::Sub(silicateShare, clampedFelsic));
    return HighwayCrustPhaseVectors{
        .clampedBasaltFraction = clampedBasalt,
        .clampedFelsicFraction = clampedFelsic,
        .specificHeatJoulesPerKilogramKelvin = highway::MulAdd(
            ironFraction, ironSpecificHeat,
            highway::MulAdd(clampedFelsic, felsicSpecificHeat, highway::Mul(clampedBasalt, basaltSpecificHeat))),
        .solidusTemperatureKelvin =
            highway::MulAdd(ironFraction, ironSolidus,
                            highway::MulAdd(clampedFelsic, felsicSolidus, highway::Mul(clampedBasalt, basaltSolidus))),
        .liquidusTemperatureKelvin = highway::MulAdd(
            ironFraction, ironLiquidus,
            highway::MulAdd(clampedFelsic, felsicLiquidus, highway::Mul(clampedBasalt, basaltLiquidus))),
    };
}

} // namespace derivean::simulation::planetColumns::detail
