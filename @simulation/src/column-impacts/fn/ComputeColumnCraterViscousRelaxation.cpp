#include "column-impacts/fn/SampleColumnImpactProperties.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "rheology/fn/MeltMobility.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::columnImpacts {

PreparedColumnCraterRelaxationState prepareColumnCraterRelaxationState(const planetColumns::PlanetColumns& columns,
                                                                       std::uint32_t cellIndex,
                                                                       double gravityMetersPerSecondSquared) noexcept {
    PreparedColumnCraterRelaxationState prepared{};
    prepared.gravityMetersPerSecondSquared = gravityMetersPerSecondSquared;
    if (!(gravityMetersPerSecondSquared > 0.0)) {
        return prepared;
    }
    const auto bulk = planetColumns::computeColumnCrustBulkProperties(columns, cellIndex);
    const auto phase = planetColumns::computeCrustPhaseProperties(bulk.felsicMassFraction, bulk.ironMassFraction);
    const double skinTemperatureKelvin = std::max(columns.surfaceTemperatureKelvin[cellIndex], 1.0);
    const double bulkCrustTemperatureKelvin =
        std::max(columns.crustTemperatureKelvin[cellIndex], skinTemperatureKelvin);
    const double mantleTemperatureKelvin =
        std::max(columns.mantleTemperatureKelvin[cellIndex], bulkCrustTemperatureKelvin);
    const double crustThicknessMeters = std::max(bulk.totalThicknessMeters, 1000.0);
    const double rawLithosphereThicknessMeters = std::max(columns.lithosphereThicknessMeters[cellIndex], 0.0);
    const double conductiveCrustFraction = std::clamp(rawLithosphereThicknessMeters / crustThicknessMeters, 0.0, 1.0);
    // Exact mean-conserving piecewise-linear crustal geotherm:
    // - When H_lith >= H_crust (mature conductive crust): linear from T_skin at z = 0 to T_Moho = 2*T_crust - T_skin
    //   at z = H_crust, then linear to T_mantle across [H_crust, H_lith].
    // - When H_lith < H_crust (quenched conductive lid over crystallizing/convecting interior crust): linear from
    //   T_skin to T_interior across [0, H_lith], then isothermal T_interior across [H_lith, H_crust], where
    //   T_interior = T_skin + (T_crust - T_skin) / (1 - 0.5 * H_lith / H_crust) preserves the exact crust mean T_crust
    //   and joins continuously (C^0) at H_lith == H_crust without fabricating mantle temperature inside a mush crust.
    const double interiorCrustTemperatureKelvin =
        std::clamp(skinTemperatureKelvin + (bulkCrustTemperatureKelvin - skinTemperatureKelvin) /
                                               std::max(1.0 - 0.5 * conductiveCrustFraction, 0.5),
                   bulkCrustTemperatureKelvin, mantleTemperatureKelvin);
    const double surfaceAccessibleLiquidFraction = planetColumns::computeSurfaceAccessibleCrustMeltFraction(
        columns.surfaceTemperatureKelvin[cellIndex], columns.surfaceLiquidFraction[cellIndex],
        columns.lithosphereThicknessMeters[cellIndex]);

    prepared.hostDensityKilogramsPerCubicMeter = bulk.bulkDensityKilogramsPerCubicMeter;
    prepared.felsicMassFraction = bulk.felsicMassFraction;
    prepared.ironMassFraction = bulk.ironMassFraction;
    prepared.solidusTemperatureKelvin = phase.solidusTemperatureKelvin;
    prepared.liquidusTemperatureKelvin = phase.liquidusTemperatureKelvin;
    prepared.skinTemperatureKelvin = skinTemperatureKelvin;
    prepared.interiorCrustTemperatureKelvin = interiorCrustTemperatureKelvin;
    prepared.mantleTemperatureKelvin = mantleTemperatureKelvin;
    prepared.crustThicknessMeters = crustThicknessMeters;
    prepared.rawLithosphereThicknessMeters = rawLithosphereThicknessMeters;
    prepared.fluidMobility = rheology::smoothMeltMobilityFactor(surfaceAccessibleLiquidFraction);
    return prepared;
}

double computePreparedColumnCraterViscousRelaxationRatePerSecond(PreparedColumnCraterRelaxationState& prepared,
                                                                 double craterDiameterMeters) noexcept {
    const double gravityMetersPerSecondSquared = prepared.gravityMetersPerSecondSquared;
    if (!(craterDiameterMeters > 0.0) || !(gravityMetersPerSecondSquared > 0.0)) {
        return 0.0;
    }
    const double hostDensity = prepared.hostDensityKilogramsPerCubicMeter;
    const double skinTemperatureKelvin = prepared.skinTemperatureKelvin;
    const double interiorCrustTemperatureKelvin = prepared.interiorCrustTemperatureKelvin;
    const double mantleTemperatureKelvin = prepared.mantleTemperatureKelvin;
    const double crustThicknessMeters = prepared.crustThicknessMeters;
    const double rawLithosphereThicknessMeters = prepared.rawLithosphereThicknessMeters;

    const double flowDepthMeters =
        std::min(crustalImpacts::craterViscousRelaxationDepthToDiameterRatio * craterDiameterMeters,
                 crustalImpacts::craterViscousRelaxationMaximumFlowDepthMeters);
    const double crustFlowDepthMeters = std::min(flowDepthMeters, crustThicknessMeters);
    const double depthFraction = [&]() noexcept {
        if (rawLithosphereThicknessMeters < crustThicknessMeters) {
            return rawLithosphereThicknessMeters > 0.0
                       ? std::clamp(crustFlowDepthMeters / rawLithosphereThicknessMeters, 0.0, 1.0)
                       : 1.0;
        }
        return std::clamp(crustFlowDepthMeters / crustThicknessMeters, 0.0, 1.0);
    }();
    const double crustFlowTemperatureKelvin =
        skinTemperatureKelvin + depthFraction * (interiorCrustTemperatureKelvin - skinTemperatureKelvin);
    const double crustFlowPressurePascals = hostDensity * gravityMetersPerSecondSquared * crustFlowDepthMeters;
    const double crustViscosityPascalSeconds = crustalImpacts::computeCrustalRelaxationViscosityPascalSeconds(
        prepared.felsicMassFraction, prepared.ironMassFraction, crustFlowPressurePascals, crustFlowTemperatureKelvin,
        prepared.solidusTemperatureKelvin, prepared.liquidusTemperatureKelvin, prepared.fluidMobility);

    double effectiveViscosityPascalSeconds = crustViscosityPascalSeconds;
    // Closed-form Cathles (1975, Ch. III) / Solomon, Comer & Head (1982, Eqs. 5-6) two-layer biharmonic Stokes
    // effective viscosity for a viscous crust (thickness H_c, viscosity eta_c) over a mantle peridotite substrate
    // (forsterite EOS, viscosity eta_m) at wavenumber-thickness product x = 2*pi*H_c / D:
    //   eta_eff / eta_c = [r^2*(cosh^2 x + x^2) + 2*r*sinh x*cosh x + (sinh^2 x - x^2)] /
    //                     [r^2*(sinh x*cosh x - x) + r*(cosh^2 x + sinh^2 x) + (sinh x*cosh x + x)], r = eta_m / eta_c.
    // Evaluated unconditionally for x < 20 with mantle depth sampled smoothly at max(flowDepth, H_c) so relaxation is
    // C^1-continuous across flowDepth == H_c and handles both stiff-crust-over-weak-mantle (r << 1) and
    // weak-crust-over-stiff-mantle channel flow (r >> 1) identically without overflow or cancellation.
    const double wavenumberThicknessProduct =
        (2.0 * std::numbers::pi * crustThicknessMeters) / std::max(craterDiameterMeters, 1.0);
    if (wavenumberThicknessProduct < 20.0) {
        const double mantleSampleDepthMeters = std::max(flowDepthMeters, crustThicknessMeters);
        double mantleViscosityPascalSeconds = 0.0;
        if (mantleSampleDepthMeters == crustThicknessMeters && prepared.hasCachedMohoMantleViscosity) {
            mantleViscosityPascalSeconds = prepared.mohoMantleViscosityPascalSeconds;
        } else {
            const double lithosphereThicknessMeters = std::max(rawLithosphereThicknessMeters, crustThicknessMeters);
            const double mantleSpanMeters = std::max(lithosphereThicknessMeters - crustThicknessMeters, 1000.0);
            const double mantleDepthFraction =
                std::clamp((mantleSampleDepthMeters - crustThicknessMeters) / mantleSpanMeters, 0.0, 1.0);
            const double mantleFlowTemperatureKelvin =
                interiorCrustTemperatureKelvin +
                mantleDepthFraction * (mantleTemperatureKelvin - interiorCrustTemperatureKelvin);
            const double mantleFlowPressurePascals =
                hostDensity * gravityMetersPerSecondSquared * crustThicknessMeters +
                thermodynamics::forsteriteEquationOfState.referenceDensityKilogramsPerCubicMeter *
                    gravityMetersPerSecondSquared * (mantleSampleDepthMeters - crustThicknessMeters);
            const auto [mantleSolidus, mantleLiquidus] = thermodynamics::solidusAndLiquidusTemperaturesKelvin(
                thermodynamics::forsteriteEquationOfState, mantleFlowPressurePascals);
            const double mantleLiquidFraction = std::clamp((mantleFlowTemperatureKelvin - mantleSolidus) /
                                                               std::max(mantleLiquidus - mantleSolidus, 50.0),
                                                           0.0, 1.0);
            mantleViscosityPascalSeconds = rheology::computeEffectiveShearViscosityFromEquationOfState(
                thermodynamics::forsteriteEquationOfState, mantleFlowPressurePascals, mantleFlowTemperatureKelvin,
                mantleLiquidFraction);
            if (mantleSampleDepthMeters == crustThicknessMeters) {
                prepared.mohoMantleViscosityPascalSeconds = mantleViscosityPascalSeconds;
                prepared.hasCachedMohoMantleViscosity = true;
            }
        }

        const double totalViscosityPascalSeconds = crustViscosityPascalSeconds + mantleViscosityPascalSeconds;
        if (totalViscosityPascalSeconds > 0.0 && std::isfinite(totalViscosityPascalSeconds)) {
            const double crustViscosityWeight = crustViscosityPascalSeconds / totalViscosityPascalSeconds;
            const double mantleViscosityWeight = mantleViscosityPascalSeconds / totalViscosityPascalSeconds;
            const double crustWeightSquared = crustViscosityWeight * crustViscosityWeight;
            const double mantleWeightSquared = mantleViscosityWeight * mantleViscosityWeight;
            const double crossViscosityWeight = crustViscosityWeight * mantleViscosityWeight;

            double scaledNumerator = 0.0;
            double scaledDenominator = 0.0;
            if (wavenumberThicknessProduct < 0.05) {
                const double productSquared = wavenumberThicknessProduct * wavenumberThicknessProduct;
                const double productCubed = productSquared * wavenumberThicknessProduct;
                const double productFourth = productSquared * productSquared;
                const double productFifth = productFourth * wavenumberThicknessProduct;
                const double productSixth = productFourth * productSquared;
                const double productSeventh = productSixth * wavenumberThicknessProduct;
                const double productEighth = productFourth * productFourth;

                const double rigidNumeratorTerm = 1.0 + 2.0 * productSquared + (1.0 / 3.0) * productFourth +
                                                  (2.0 / 45.0) * productSixth + (1.0 / 315.0) * productEighth;
                const double crossNumeratorTerm = 2.0 * wavenumberThicknessProduct + (4.0 / 3.0) * productCubed +
                                                  (4.0 / 15.0) * productFifth + (8.0 / 315.0) * productSeventh;
                const double freeNumeratorTerm =
                    (1.0 / 3.0) * productFourth + (2.0 / 45.0) * productSixth + (1.0 / 315.0) * productEighth;

                const double rigidDenominatorTerm =
                    (2.0 / 3.0) * productCubed + (2.0 / 15.0) * productFifth + (4.0 / 315.0) * productSeventh;
                const double crossDenominatorTerm = 1.0 + 2.0 * productSquared + (2.0 / 3.0) * productFourth +
                                                    (4.0 / 45.0) * productSixth + (2.0 / 315.0) * productEighth;
                const double freeDenominatorTerm = 2.0 * wavenumberThicknessProduct + (2.0 / 3.0) * productCubed +
                                                   (2.0 / 15.0) * productFifth + (4.0 / 315.0) * productSeventh;

                scaledNumerator = mantleWeightSquared * rigidNumeratorTerm + crossViscosityWeight * crossNumeratorTerm +
                                  crustWeightSquared * freeNumeratorTerm;
                scaledDenominator = mantleWeightSquared * rigidDenominatorTerm +
                                    crossViscosityWeight * crossDenominatorTerm +
                                    crustWeightSquared * freeDenominatorTerm;
            } else {
                const double productSquared = wavenumberThicknessProduct * wavenumberThicknessProduct;
                const double exponentialDecay = std::exp(-2.0 * wavenumberThicknessProduct);
                const double oneMinusDecay = -std::expm1(-2.0 * wavenumberThicknessProduct);
                const double onePlusDecay = 1.0 + exponentialDecay;
                const double oneMinusDecaySquared = oneMinusDecay * onePlusDecay;
                const double onePlusDecaySquared = 1.0 + exponentialDecay * exponentialDecay;
                const double fourProductDecay = 4.0 * wavenumberThicknessProduct * exponentialDecay;
                const double fourProductSquaredDecay = 4.0 * productSquared * exponentialDecay;

                const double rigidNumeratorTerm = onePlusDecay * onePlusDecay + fourProductSquaredDecay;
                const double crossNumeratorTerm = 2.0 * oneMinusDecaySquared;
                const double freeNumeratorTerm = std::max(0.0, oneMinusDecay * oneMinusDecay - fourProductSquaredDecay);

                const double rigidDenominatorTerm = std::max(0.0, oneMinusDecaySquared - fourProductDecay);
                const double crossDenominatorTerm = 2.0 * onePlusDecaySquared;
                const double freeDenominatorTerm = oneMinusDecaySquared + fourProductDecay;

                scaledNumerator = mantleWeightSquared * rigidNumeratorTerm + crossViscosityWeight * crossNumeratorTerm +
                                  crustWeightSquared * freeNumeratorTerm;
                scaledDenominator = mantleWeightSquared * rigidDenominatorTerm +
                                    crossViscosityWeight * crossDenominatorTerm +
                                    crustWeightSquared * freeDenominatorTerm;
            }
            if (scaledDenominator > 0.0) {
                const double candidateViscosity = crustViscosityPascalSeconds * (scaledNumerator / scaledDenominator);
                if (candidateViscosity > 0.0 && std::isfinite(candidateViscosity)) {
                    effectiveViscosityPascalSeconds = candidateViscosity;
                }
            }
        }
    }
    const double relaxationTimescaleSeconds =
        (4.0 * std::numbers::pi * effectiveViscosityPascalSeconds) /
        std::max(hostDensity * gravityMetersPerSecondSquared * craterDiameterMeters, 1.0);
    if (!(relaxationTimescaleSeconds > 0.0) || !std::isfinite(relaxationTimescaleSeconds)) {
        return 0.0;
    }
    return 1.0 / relaxationTimescaleSeconds;
}

double computeColumnCraterViscousRelaxationRatePerSecond(const planetColumns::PlanetColumns& columns,
                                                         std::uint32_t cellIndex, double craterDiameterMeters,
                                                         double gravityMetersPerSecondSquared) noexcept {
    if (!(craterDiameterMeters > 0.0) || !(gravityMetersPerSecondSquared > 0.0)) {
        return 0.0;
    }
    PreparedColumnCraterRelaxationState prepared =
        prepareColumnCraterRelaxationState(columns, cellIndex, gravityMetersPerSecondSquared);
    return computePreparedColumnCraterViscousRelaxationRatePerSecond(prepared, craterDiameterMeters);
}

} // namespace derivean::simulation::columnImpacts
