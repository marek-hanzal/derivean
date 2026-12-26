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
    const double unlithifiedSedimentMeters = totalSedimentMeters * (1.0 - lithification);
    const double competentBedrockGate = 1.0 - ramp(6.0, 28.0, unlithifiedSedimentMeters);

    const double snowFraction = std::clamp(static_cast<double>(processSample.equilibriumSnowIceFraction), 0.0, 1.0);
    const double glacierFraction = std::clamp(static_cast<double>(processSample.equilibriumGlacierFraction), 0.0, 1.0);
    const double snowIceCover = std::max(snowFraction, glacierFraction);
    const double iceFreeGate = 1.0 - ramp(0.65, 0.92, snowIceCover);

    const double duneWeight = std::clamp(static_cast<double>(landformEvaluation.duneSandWeight), 0.0, 1.0);
    const double sandAccumulation = std::clamp(static_cast<double>(processSample.sandAccumulationPotential), 0.0, 1.0);
    const double duneSuppression =
        (1.0 - 0.85 * ramp(0.40, 0.80, duneWeight)) * (1.0 - ramp(0.65, 0.90, sandAccumulation));
    const double alluvialBeachSuppression =
        (1.0 -
         0.85 * ramp(0.35, 0.75, std::clamp(static_cast<double>(landformEvaluation.alluvialFloorWeight), 0.0, 1.0))) *
        (1.0 - 0.90 * ramp(0.30, 0.70, std::clamp(static_cast<double>(landformEvaluation.beachSandWeight), 0.0, 1.0)));

    const double subaerialGate =
        ramp(sandstoneSubaerialHeightLowerMeters, sandstoneSubaerialHeightUpperMeters, heightAboveWaterMeters);
    const double terrestrialSubaerialGate =
        ramp(terrestrialSubaerialHeightLowerMeters, terrestrialSubaerialHeightUpperMeters, heightAboveWaterMeters);

    const double exposedBedrock = std::clamp(static_cast<double>(landformEvaluation.exposedBedrockBoost), 0.0, 1.0);
    const double canyonExposure = std::clamp(static_cast<double>(landformEvaluation.canyonWallExposure), 0.0, 1.0);
    const double cirqueWallWeight =
        std::clamp(static_cast<double>(landformEvaluation.glacialCirqueWallWeight), 0.0, 1.0);
    const double volcanicCalderaWeight =
        std::clamp(static_cast<double>(landformEvaluation.volcanicCalderaWeight), 0.0, 1.0);
    const double volcanicConeWeight = std::clamp(static_cast<double>(landformEvaluation.volcanicConeWeight), 0.0, 1.0);
    const double fractureBrecciaWeight =
        std::clamp(static_cast<double>(landformEvaluation.fractureBrecciaWeight), 0.0, 1.0);
    const double macroSlope = std::max(0.0, static_cast<double>(processSample.macroSlopeMagnitude));
    const double reliefSlope = std::max(0.0, static_cast<double>(processSample.topographicReliefSlope));
    const double localSlope =
        landformEvaluation.combinedSlopeMagnitude >= 0.0 ? landformEvaluation.combinedSlopeMagnitude : macroSlope;
    const double soilThicknessMeters = std::max(0.0, static_cast<double>(processSample.soilThicknessMeters));
    const double vegetationBiomass =
        std::max(0.0, static_cast<double>(processSample.vegetationBiomassKilogramsPerSquareMeter));

    // 1. Sandstone rock city (Adrspach / Teplicke skaly / Colorado Plateau).
    const double sandstoneJointing = std::max({
        ramp(sandstoneBrittleDamageLower, sandstoneBrittleDamageUpper,
             static_cast<double>(processSample.brittleDamage)),
        ramp(sandstoneShearRateLowerPerSecond, sandstoneShearRateUpperPerSecond,
             static_cast<double>(processSample.deviatoricShearRatePerSecond)),
        ramp(sandstoneMacroSlopeLower, sandstoneMacroSlopeUpper, macroSlope),
    });
    const double sandstoneDenudation = std::max({
        ramp(sandstonePrecipitationLowerMetersPerSecond, sandstonePrecipitationUpperMetersPerSecond,
             static_cast<double>(processSample.grossPrecipitationMetersPerSecond)),
        ramp(sandstoneCanyonExposureLower, sandstoneCanyonExposureUpper, canyonExposure),
        ramp(sandstoneBedrockExposureLower, sandstoneBedrockExposureUpper, exposedBedrock),
    });
    const double sandstoneSnowGate = 1.0 - ramp(0.25, 0.55, snowIceCover);
    const double sandstoneSoilSuppression =
        1.0 - 0.90 * ramp(0.35, 0.85, soilThicknessMeters) *
                  (1.0 - ramp(0.25, 0.65, std::max(canyonExposure, exposedBedrock)));
    result.sandstoneRockCityWeight =
        ramp(sandstoneCoarseThicknessLowerMeters, sandstoneCoarseThicknessUpperMeters, coarseMeters) *
        ramp(sandstoneLithificationLowerFraction, sandstoneLithificationUpperFraction, lithification) *
        ramp(sandstoneShareLowerFraction, sandstoneShareUpperFraction, sandstoneShare) * sandstoneJointing *
        subaerialGate *
        ramp(sandstoneTemperatureLowerKelvin, sandstoneTemperatureUpperKelvin, surfaceTemperatureKelvin) *
        sandstoneSnowGate * sandstoneDenudation * sandstoneSoilSuppression * duneSuppression;

    // 2. Humid karst mogote crags and rare phreatic arches (Guilin / Tsingy / Ha Long).
    // Strictly warm, snow-free carbonate rock with exposed steep/canyon relief; grassy soil meadows suppress karst.
    const double karstWarmIceFreeGate = 1.0 - ramp(0.12, 0.35, snowIceCover);
    const double karstDissolution =
        (1.0 -
         ramp(karstAridityLowerIndex, karstAridityUpperIndex, static_cast<double>(processSample.budykoAridityIndex))) *
        ramp(karstPrecipitationLowerMetersPerSecond, karstPrecipitationUpperMetersPerSecond,
             static_cast<double>(processSample.grossPrecipitationMetersPerSecond)) *
        ramp(karstTemperatureLowerKelvin, karstTemperatureUpperKelvin, surfaceTemperatureKelvin) * karstWarmIceFreeGate;
    const double bareWarmKarstPlateauRelief =
        (1.0 - ramp(0.01, 0.06, soilThicknessMeters)) * (1.0 - ramp(0.02, 0.15, vegetationBiomass)) *
        ramp(280.0, 290.0, surfaceTemperatureKelvin) * ramp(karstMacroSlopeLower, karstMacroSlopeUpper, macroSlope);
    const double karstRelief = std::max({
        ramp(0.28, 0.62, localSlope),
        ramp(karstCanyonExposureLower, karstCanyonExposureUpper, canyonExposure),
        ramp(karstBedrockExposureLower, karstBedrockExposureUpper, exposedBedrock),
        bareWarmKarstPlateauRelief,
    });
    const double karstSoilSuppression =
        1.0 - 0.96 * ramp(0.20, 0.60, soilThicknessMeters) * (1.0 - ramp(0.30, 0.70, canyonExposure));
    result.karstTowerWeight =
        ramp(karstCarbonateThicknessLowerMeters, karstCarbonateThicknessUpperMeters, carbonateMeters) *
        ramp(karstLithificationLowerFraction, karstLithificationUpperFraction, lithification) *
        ramp(karstCarbonateShareLowerFraction, karstCarbonateShareUpperFraction, carbonateShare) * karstDissolution *
        subaerialGate * karstRelief * karstSoilSuppression;

    // 3. Wave-cut sea-cliff notches and sea arches (Etretat / Twelve Apostles).
    if (hasNearbyWater) {
        const double littoralCompetentBedrock = 1.0 - 0.85 * ramp(4.0, 30.0, unlithifiedSedimentMeters);
        const double littoralBand =
            ramp(seaCliffLittoralLowerStartMeters, seaCliffLittoralLowerEndMeters, heightAboveWaterMeters) *
            (1.0 - ramp(seaCliffLittoralUpperStartMeters, seaCliffLittoralUpperEndMeters, heightAboveWaterMeters));
        result.seaCliffArchWeight =
            ramp(seaCliffExposureLowerWeight, seaCliffExposureUpperWeight,
                 static_cast<double>(landformEvaluation.seaCliffExposureWeight)) *
            littoralCompetentBedrock *
            ramp(seaCliffTemperatureLowerKelvin, seaCliffTemperatureUpperKelvin, surfaceTemperatureKelvin) *
            iceFreeGate * littoralBand;
    }

    // Smoothly yield universal regimes inside specialized sandstone/karst/sea-cliff provinces so distinct structural
    // lattices never double-stack or clutter specialized corridors and roofs.
    const double specializedProvinceWeight =
        std::max({result.sandstoneRockCityWeight, result.karstTowerWeight, result.seaCliffArchWeight});
    const double universalRegimeMask = 1.0 - ramp(0.25, 0.70, specializedProvinceWeight);
    const double terrestrialUniversalGate = competentBedrockGate * terrestrialSubaerialGate * duneSuppression *
                                            alluvialBeachSuppression * universalRegimeMask;

    // 4. Alpine crystalline crags & jagged ridge buttresses (strictly steep exposed alpine slopes & sharp arêtes).
    const double highReliefSignal = std::max({
        ramp(550.0, 1'400.0, localElevationMeters),
        ramp(8.0, 45.0, std::max(0.0, static_cast<double>(processSample.glacialErosionDepthMeters))),
        ramp(0.015, 0.055, std::max(macroSlope, reliefSlope)),
        ramp(38'000.0, 48'000.0, static_cast<double>(processSample.crustalThicknessMeters)),
    });
    const double alpineSteepSlopeGate = ramp(alpineCragSlopeLower, alpineCragSlopeUpper, localSlope);
    const double alpineExposedBedrockGate =
        ramp(alpineCragBedrockExposureLower, alpineCragBedrockExposureUpper, exposedBedrock);
    const double alpineReliefContext = std::max({
        highReliefSignal,
        ramp(alpineCragCirqueLowerWeight, alpineCragCirqueUpperWeight, cirqueWallWeight),
        ramp(0.75, 1.15, localSlope),
    });
    const double alpineDriver = alpineSteepSlopeGate * alpineExposedBedrockGate * alpineReliefContext;
    const double steepSnowShedding = ramp(0.55, 0.95, localSlope);
    const double alpineIceBlanketGate =
        (1.0 - ramp(0.82, 0.94, glacierFraction) * (1.0 - steepSnowShedding)) *
        (1.0 - ramp(0.90, 0.97, snowFraction) * (1.0 - steepSnowShedding)) *
        ramp(rockFormationCryogenicTemperatureFloorKelvin, 240.0, surfaceTemperatureKelvin);
    const double alpineSoilGate =
        1.0 - 0.85 * ramp(0.35, 0.90, soilThicknessMeters) * (1.0 - ramp(0.65, 1.05, localSlope));
    result.alpineCragWeight = alpineDriver * terrestrialUniversalGate * alpineIceBlanketGate * alpineSoilGate;

    // 5. Stratified canyon caprock ledges & basalt/fault escarpment walls (strictly steep exposed cliff faces).
    const double escarpmentSteepSlopeGate = ramp(escarpmentSlopeLower, escarpmentSlopeUpper, localSlope);
    const double escarpmentExposedBedrockGate =
        ramp(escarpmentBedrockExposureLower, escarpmentBedrockExposureUpper, exposedBedrock);
    const double volcanicEdificeSignal =
        std::max(ramp(80.0, 450.0, static_cast<double>(processSample.maficVolcanicEdificeThicknessMeters)),
                 ramp(0.35, 0.75, volcanicConeWeight));
    const double escarpmentStructuralContext = std::max({
        ramp(escarpmentCanyonExposureLower, escarpmentCanyonExposureUpper, canyonExposure),
        ramp(escarpmentCalderaLowerWeight, escarpmentCalderaUpperWeight, volcanicCalderaWeight),
        ramp(escarpmentBrecciaLowerWeight, escarpmentBrecciaUpperWeight, fractureBrecciaWeight),
        volcanicEdificeSignal,
    });
    result.escarpmentLedgeWeight =
        escarpmentSteepSlopeGate * escarpmentExposedBedrockGate * escarpmentStructuralContext *
        terrestrialUniversalGate *
        ramp(sandstoneTemperatureLowerKelvin, sandstoneTemperatureUpperKelvin, surfaceTemperatureKelvin) * iceFreeGate;

    // 6. Sparse grounded bedrock outcrops & low hillslope slabs (bare rocky knolls with low soil, low snow, and
    //    moderate hillslope gradient [0.24, 0.68], capped <= 0.65 as subtle organic rocky accents).
    const double outcropExposureGate = ramp(bedrockOutcropExposureLower, bedrockOutcropExposureUpper, exposedBedrock);
    const double outcropSlopeWindow = ramp(0.24, 0.38, localSlope) * (1.0 - ramp(0.54, 0.68, localSlope));
    const double lowSoilGate =
        1.0 - ramp(bedrockOutcropSoilLowerMeters, bedrockOutcropSoilUpperMeters, soilThicknessMeters);
    const double lowSnowGate = 1.0 - ramp(0.18, 0.45, snowIceCover);
    const double nonSteeperRegimeMask =
        1.0 - ramp(0.35, 0.80, std::max(result.alpineCragWeight, result.escarpmentLedgeWeight));
    const double rawBedrockOutcropWeight =
        0.65 * outcropExposureGate * outcropSlopeWindow * lowSoilGate * lowSnowGate * terrestrialUniversalGate *
        ramp(sandstoneTemperatureLowerKelvin, sandstoneTemperatureUpperKelvin, surfaceTemperatureKelvin) * iceFreeGate *
        nonSteeperRegimeMask;
    result.bedrockOutcropTorWeight = std::clamp(rawBedrockOutcropWeight, 0.0, 0.65);

    const auto computeScaledHeight = [&](double weight, double minimumHeight, double maximumHeight,
                                         double driverFraction) noexcept {
        if (!(weight > 0.0)) {
            return 0.0;
        }
        return (minimumHeight + (maximumHeight - minimumHeight) * std::clamp(driverFraction, 0.0, 1.0)) *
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
    const double alpineHeight =
        computeScaledHeight(result.alpineCragWeight, alpineCragMinimumHeightMeters, alpineCragMaximumHeightMeters,
                            std::max({ramp(0.55, 1.20, localSlope), cirqueWallWeight, 0.75 * highReliefSignal}));
    const double escarpmentHeight = computeScaledHeight(
        result.escarpmentLedgeWeight, escarpmentMinimumHeightMeters, escarpmentMaximumHeightMeters,
        std::max({canyonExposure, volcanicCalderaWeight, fractureBrecciaWeight, ramp(0.60, 1.15, localSlope)}));
    const double outcropHeight = computeScaledHeight(result.bedrockOutcropTorWeight, bedrockOutcropMinimumHeightMeters,
                                                     bedrockOutcropMaximumHeightMeters,
                                                     0.55 * exposedBedrock + 0.45 * ramp(0.24, 0.68, localSlope));
    result.maximumFormationHeightMeters = std::min(
        rockFormationMaximumHeightMeters,
        std::max({sandstoneHeight, karstHeight, seaCliffHeight, alpineHeight, escarpmentHeight, outcropHeight}));

    const double strikeEastRaw = static_cast<double>(processSample.principalStrikeEast);
    const double strikeNorthRaw = static_cast<double>(processSample.principalStrikeNorth);
    const double strikeLength = std::hypot(strikeEastRaw, strikeNorthRaw);
    if (std::isfinite(strikeLength) && strikeLength > 1.0e-5) {
        result.strikeEast = strikeEastRaw / strikeLength;
        result.strikeNorth = strikeNorthRaw / strikeLength;
    }
    result.beddingDipRadians = std::clamp(
        std::atan(macroSlope) + 0.35 * std::clamp(static_cast<double>(processSample.brittleDamage), 0.0, 1.0), 0.0,
        0.5 * std::numbers::pi);
    result.waterSurfaceElevationMeters = hasNearbyWater ? waterSurfaceElevationMeters : -1.0e6;
    return result;
}

} // namespace derivean::engine::surfaceRockFormations
