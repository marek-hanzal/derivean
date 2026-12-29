#include "stratified-daytime-coupling/fn/AerodynamicSpanDeflation.hpp"

#include "column-aeolian/fn/EvaluateAeolianTransportPhysics.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
#include "stratified-continuum/fn/EvaluateSolidMixtureProperties.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::engine::stratifiedDaytimeCoupling {

using namespace derivean::engine::stratifiedContinuum;

double computeFecanThresholdMoisturePercent(double clayMassFractionPercent) noexcept {
    const double boundedClay = std::clamp(clayMassFractionPercent, 0.0, 100.0);
    return fecanClayQuadraticCoefficient * boundedClay * boundedClay + fecanClayLinearCoefficient * boundedClay;
}

double computeFecanCapillaryThresholdMultiplier(double gravimetricMoisturePercent, double clayMassFractionPercent,
                                                double fluidSurfaceTensionNewtonsPerMeter) noexcept {
    const double thresholdMoisture = computeFecanThresholdMoisturePercent(clayMassFractionPercent);
    if (!std::isfinite(gravimetricMoisturePercent) || !(gravimetricMoisturePercent > thresholdMoisture)) {
        return 1.0;
    }
    const double tensionRatio =
        std::max(fluidSurfaceTensionNewtonsPerMeter, 0.0) / referenceFluidSurfaceTensionNewtonsPerMeter;
    const double excessMoisture = gravimetricMoisturePercent - thresholdMoisture;
    return std::sqrt(1.0 + fecanMoistureCohesionCoefficient * tensionRatio *
                               std::pow(excessMoisture, fecanMoistureCohesionExponent));
}

double computeAerodynamicCriticalShearStressPascals(const StratifiedColumnSpan& topSpan,
                                                    const StratifiedContinuumMaterialCatalog& catalog,
                                                    double airDensityKilogramsPerCubicMeter,
                                                    double clayMassFractionPercent,
                                                    double cementationShearCouplingFactor) noexcept {
    if (!std::isfinite(airDensityKilogramsPerCubicMeter) || !(airDensityKilogramsPerCubicMeter > 0.0)) {
        return std::numeric_limits<double>::infinity();
    }
    const auto solidRow = evaluateEffectiveSolidMatrixRow(topSpan, catalog);
    const auto& fluidRow = resolveCarrierFluidRow(catalog, topSpan.carrierFluidPropertyRowIndex);
    const double dryThresholdFrictionVelocity =
        simulation::columnAeolian::computeShaoLuThresholdFrictionVelocityMetersPerSecond(
            solidRow.characteristicGrainDiameterMeters,
            static_cast<double>(topSpan.effectiveSolidGrainDensityKilogramsPerCubicMeter),
            airDensityKilogramsPerCubicMeter, catalog.surfaceGravityMetersPerSecondSquared);
    if (!std::isfinite(dryThresholdFrictionVelocity)) {
        return std::numeric_limits<double>::infinity();
    }

    const double gravimetricMoisturePercent =
        topSpan.solidMassKilogramsPerSquareMeter > minimumSolidMassKilogramsPerSquareMeter
            ? (100.0 * std::max(0.0, topSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter) /
               topSpan.solidMassKilogramsPerSquareMeter)
            : 0.0;
    const double moistureMultiplier = computeFecanCapillaryThresholdMultiplier(
        gravimetricMoisturePercent, clayMassFractionPercent, fluidRow.surfaceTensionNewtonsPerMeter);
    const double wetThresholdVelocity = dryThresholdFrictionVelocity * moistureMultiplier;
    const double wetCriticalShearPascals =
        airDensityKilogramsPerCubicMeter * wetThresholdVelocity * wetThresholdVelocity;
    const double cementResistancePascals =
        std::clamp(static_cast<double>(topSpan.cementationFraction), 0.0, 1.0) *
        (1.0 - std::clamp(static_cast<double>(topSpan.brittleDamageFraction), 0.0, 1.0)) *
        std::max(0.0, solidRow.cementedTensileStrengthMegapascals) * pascalsPerMegapascal *
        std::max(0.0, cementationShearCouplingFactor);
    return wetCriticalShearPascals + cementResistancePascals;
}

} // namespace derivean::engine::stratifiedDaytimeCoupling
