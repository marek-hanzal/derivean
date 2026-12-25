#include "surface-rock-formations/fn/EvaluateRockFormationPotential.hpp"

#include "math/fn/Smoothstep.hpp"
#include "surface-rock-formations/constant/RockFormationConstants.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::engine::surfaceRockFormations {

RockFormationProvinceWeights evaluateRockFormationProvinceWeights(
    const surfaceExplorer::SurfaceProcessPointSample& processSample,
    const surfaceExplorer::MultiscaleLandformEvaluation& landformEvaluation, double localElevationMeters,
    double waterSurfaceElevationMeters, bool hasNearbyWater, double surfaceTemperatureKelvin,
    double liquidMassFraction) noexcept {
    RockFormationProvinceWeights result{};
    if (!std::isfinite(localElevationMeters) || !std::isfinite(surfaceTemperatureKelvin) ||
        !std::isfinite(liquidMassFraction) || surfaceTemperatureKelvin >= rockFormationMoltenTemperatureCeilingKelvin ||
        liquidMassFraction >= rockFormationMoltenLiquidFractionCeiling) {
        return result;
    }

    const auto ramp = [](double lowerEdge, double upperEdge, double value) noexcept {
        return simulation::math::evaluateSmoothStep(lowerEdge, upperEdge, value);
    };
    const double heightAboveWaterMeters = hasNearbyWater ? (localElevationMeters - waterSurfaceElevationMeters) : 1.0e6;
    const double coarseMeters = std::max(0.0, static_cast<double>(processSample.coarseSiliciclasticThicknessMeters));
    const double fineMeters = std::max(0.0, static_cast<double>(processSample.fineSiliciclasticThicknessMeters));
    const double carbonateMeters = std::max(0.0, static_cast<double>(processSample.carbonateThicknessMeters));
    const double totalSedimentMeters = coarseMeters + fineMeters + carbonateMeters;
    const double sandstoneShare = totalSedimentMeters > 1.0e-3 ? (coarseMeters / totalSedimentMeters) : 0.0;
    const double carbonateShare = totalSedimentMeters > 1.0e-3 ? (carbonateMeters / totalSedimentMeters) : 0.0;
    const double lithification = std::clamp(static_cast<double>(processSample.sedimentLithificationFraction), 0.0, 1.0);
    const double snowIceCover = std::clamp(static_cast<double>(std::max(processSample.equilibriumSnowIceFraction,
                                                                        processSample.equilibriumGlacierFraction)),
                                           0.0, 1.0);
    const double iceFreeGate = 1.0 - ramp(0.65, 0.92, snowIceCover);
    const double duneSuppression =
        1.0 - 0.85 * ramp(0.40, 0.80, static_cast<double>(landformEvaluation.duneSandWeight));
    const double subaerialGate =
        ramp(sandstoneSubaerialHeightLowerMeters, sandstoneSubaerialHeightUpperMeters, heightAboveWaterMeters);

    // 1. Sandstone rock city (Adrspach / Teplicke skaly / Colorado Plateau).
    const double sandstoneJointing = std::max({
        ramp(sandstoneBrittleDamageLower, sandstoneBrittleDamageUpper,
             static_cast<double>(processSample.brittleDamage)),
        ramp(sandstoneShearRateLowerPerSecond, sandstoneShearRateUpperPerSecond,
             static_cast<double>(processSample.deviatoricShearRatePerSecond)),
        ramp(sandstoneMacroSlopeLower, sandstoneMacroSlopeUpper,
             static_cast<double>(processSample.macroSlopeMagnitude)),
    });
    const double sandstoneDenudation = std::max({
        ramp(sandstonePrecipitationLowerMetersPerSecond, sandstonePrecipitationUpperMetersPerSecond,
             static_cast<double>(processSample.grossPrecipitationMetersPerSecond)),
        ramp(sandstoneCanyonExposureLower, sandstoneCanyonExposureUpper,
             static_cast<double>(landformEvaluation.canyonWallExposure)),
        ramp(sandstoneBedrockExposureLower, sandstoneBedrockExposureUpper,
             static_cast<double>(landformEvaluation.exposedBedrockBoost)),
    });
    result.sandstoneRockCityWeight =
        ramp(sandstoneCoarseThicknessLowerMeters, sandstoneCoarseThicknessUpperMeters, coarseMeters) *
        ramp(sandstoneLithificationLowerFraction, sandstoneLithificationUpperFraction, lithification) *
        ramp(sandstoneShareLowerFraction, sandstoneShareUpperFraction, sandstoneShare) * sandstoneJointing *
        subaerialGate *
        ramp(sandstoneTemperatureLowerKelvin, sandstoneTemperatureUpperKelvin, surfaceTemperatureKelvin) * iceFreeGate *
        sandstoneDenudation * duneSuppression;

    // 2. Humid karst towers and natural bridges (Guilin / Tsingy / Ha Long).
    const double karstDissolution =
        (1.0 -
         ramp(karstAridityLowerIndex, karstAridityUpperIndex, static_cast<double>(processSample.budykoAridityIndex))) *
        ramp(karstPrecipitationLowerMetersPerSecond, karstPrecipitationUpperMetersPerSecond,
             static_cast<double>(processSample.grossPrecipitationMetersPerSecond)) *
        ramp(karstTemperatureLowerKelvin, karstTemperatureUpperKelvin, surfaceTemperatureKelvin) * iceFreeGate;
    const double karstRelief = std::max({
        ramp(karstMacroSlopeLower, karstMacroSlopeUpper, static_cast<double>(processSample.macroSlopeMagnitude)),
        ramp(karstCanyonExposureLower, karstCanyonExposureUpper,
             static_cast<double>(landformEvaluation.canyonWallExposure)),
        ramp(karstBedrockExposureLower, karstBedrockExposureUpper,
             static_cast<double>(landformEvaluation.exposedBedrockBoost)),
    });
    result.karstTowerWeight =
        ramp(karstCarbonateThicknessLowerMeters, karstCarbonateThicknessUpperMeters, carbonateMeters) *
        ramp(karstLithificationLowerFraction, karstLithificationUpperFraction, lithification) *
        ramp(karstCarbonateShareLowerFraction, karstCarbonateShareUpperFraction, carbonateShare) * karstDissolution *
        subaerialGate * karstRelief;

    // 3. Wave-cut sea-cliff notches and sea arches (Etretat / Twelve Apostles).
    if (hasNearbyWater) {
        const double competentBedrock = 1.0 - 0.85 * ramp(4.0, 30.0, totalSedimentMeters * (1.0 - lithification));
        const double littoralBand =
            ramp(seaCliffLittoralLowerStartMeters, seaCliffLittoralLowerEndMeters, heightAboveWaterMeters) *
            (1.0 - ramp(seaCliffLittoralUpperStartMeters, seaCliffLittoralUpperEndMeters, heightAboveWaterMeters));
        result.seaCliffArchWeight =
            ramp(seaCliffExposureLowerWeight, seaCliffExposureUpperWeight,
                 static_cast<double>(landformEvaluation.seaCliffExposureWeight)) *
            competentBedrock *
            ramp(seaCliffTemperatureLowerKelvin, seaCliffTemperatureUpperKelvin, surfaceTemperatureKelvin) *
            iceFreeGate * littoralBand;
    }

    const auto computeScaledHeight = [&](double weight, double minimumHeight, double maximumHeight,
                                         double driverFraction) noexcept {
        if (!(weight > 0.0)) {
            return 0.0;
        }
        return (minimumHeight + (maximumHeight - minimumHeight) * driverFraction) *
               ramp(rockFormationMinimumActiveProvinceWeight, 0.45, weight);
    };
    const double sandstoneHeight =
        computeScaledHeight(result.sandstoneRockCityWeight, sandstoneMinimumPillarHeightMeters,
                            sandstoneMaximumPillarHeightMeters, ramp(50.0, 200.0, coarseMeters));
    const double karstHeight = computeScaledHeight(result.karstTowerWeight, karstMinimumTowerHeightMeters,
                                                   karstMaximumTowerHeightMeters, ramp(60.0, 240.0, carbonateMeters));
    const double seaCliffHeight =
        computeScaledHeight(result.seaCliffArchWeight, seaCliffMinimumHeightMeters, seaCliffMaximumHeightMeters,
                            ramp(0.40, 0.90, static_cast<double>(landformEvaluation.seaCliffExposureWeight)));
    result.maximumFormationHeightMeters =
        std::min(rockFormationMaximumHeightMeters, std::max({sandstoneHeight, karstHeight, seaCliffHeight}));

    const double strikeEastRaw = static_cast<double>(processSample.principalStrikeEast);
    const double strikeNorthRaw = static_cast<double>(processSample.principalStrikeNorth);
    const double strikeLength = std::hypot(strikeEastRaw, strikeNorthRaw);
    if (std::isfinite(strikeLength) && strikeLength > 1.0e-5) {
        result.strikeEast = strikeEastRaw / strikeLength;
        result.strikeNorth = strikeNorthRaw / strikeLength;
    }
    result.beddingDipRadians =
        std::clamp(std::atan(std::max(0.0, static_cast<double>(processSample.macroSlopeMagnitude))) +
                       0.35 * std::clamp(static_cast<double>(processSample.brittleDamage), 0.0, 1.0),
                   0.0, 0.5 * std::numbers::pi);
    result.waterSurfaceElevationMeters = hasNearbyWater ? waterSurfaceElevationMeters : -1.0e6;
    return result;
}

} // namespace derivean::engine::surfaceRockFormations
