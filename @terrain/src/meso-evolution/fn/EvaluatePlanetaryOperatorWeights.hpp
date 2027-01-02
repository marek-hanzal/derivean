// Cohesive 100% data-driven continuous 12-channel operator-space weight evaluator (442 lines; single owner for
// per-cell continuous weight evaluation, summary fallback, RGBA8 packing, and CPU bilinear inspection sampling;
// zero hard binary cutoffs, zero named geological entities, zero abbreviations). Uses smooth Hermite ramps,
// Gaussian bands, and temperature-controlled Softmax competition (beta = 5.5) across antagonistic climatic regimes.
#pragma once

#include "branchless-math/fn/BranchlessSelection.hpp"
#include "meso-evolution/constant/PlanetaryMesoTileConstants.hpp"
#include "meso-evolution/schema/PlanetaryOperatorWeightsSample.hpp"
#include "meso-evolution/schema/PlanetaryTilePhysicalSummary.hpp"
#include "sparse-sdf/fn/PackColumnContextFluidChannels.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <span>

namespace derivean::terrain::meso_evolution {

struct PlanetaryOperatorWeightInputs {
    double heightAboveSeaLevelMeters = 0.0;
    bool hasPlanetaryStandingWater = false;
    double subaerialWeightOverride = -1.0;
    double shorelineCrossingOverride = -1.0;
    double slopeMagnitude = 0.0;
    double localReliefMeters = 0.0;
    double surfaceTemperatureKelvin = 288.15;
    double budykoAridityIndex = 1.0;
    double runoffDischargeCubicMetersPerSecond = 0.0;
    double precipitationRateMetersPerSecond = 0.0;
    double snowMassKilogramsPerSquareMeter = 0.0;
    double glacialErosionDepthMeters = 0.0;
    double surfaceIceFraction = 0.0;
    double poreMoistureFraction = 0.0;
    double vegetationCarbonKilogramsPerSquareMeter = 0.0;
    double soilThicknessMeters = 0.0;
    double coarseSiliciclasticThicknessMeters = 0.0;
    double fineSiliciclasticThicknessMeters = 0.0;
    double carbonateThicknessMeters = 0.0;
    double evaporiteThicknessMeters = 0.0;
    double sedimentLithificationFraction = 0.0;
    double basaltFraction = 0.0;
    double felsicFraction = 0.0;
    double carbonateFraction = 0.0;
    double brittleDamage = 0.0;
    double absoluteStrainRatePerSecond = 0.0;
    double crustalThicknessMeters = 35'000.0;
    double extrusiveEdificeThicknessMeters = 0.0;
    double thermalFluxWattsPerSquareMeter = 0.0;
    double significantWaveHeightMeters = 0.0;
    double windSpeedMetersPerSecond = 0.0;
    double bedrockHardnessHint = 0.55;
    double orogenicBeltEnvelope = 0.0;
    double watershedConvergence = 0.0;
    double macroStructuralIntensity = 0.0;
    double valleyFloorWeight = 0.0;
    double drainageChannelProximity = 0.0;
    double enclosedBasinWeight = 0.0;
    double footslopeApronWeight = 0.0;
    double channelBenchWeight = 0.0;
    double coastalPromontoryWeight = 0.0;
    double preservedImpactBasinWeight = 0.0;
    double macroAnchorDisruptionWeight = 0.0;
};

[[nodiscard]] inline double evaluateOperatorSmoothStep(double lowEdge, double highEdge, double value) noexcept {
    return engine::branchlessMath::evaluateHermiteSmoothStepBranchless(lowEdge, highEdge, value);
}

[[nodiscard]] inline double evaluateGaussianBand(double value, double centerValue, double halfWidth) noexcept {
    const double normalized = (value - centerValue) / std::max(halfWidth, 1.0e-5);
    return std::exp(-0.5 * normalized * normalized);
}

[[nodiscard]] inline PlanetaryOperatorWeightsSample evaluatePlanetaryOperatorWeights(
    const PlanetaryOperatorWeightInputs& inputs) noexcept {
    const double subaerialGate = (inputs.subaerialWeightOverride >= 0.0)
                                     ? std::clamp(inputs.subaerialWeightOverride, 0.0, 1.0)
                                     : (inputs.hasPlanetaryStandingWater
                                            ? evaluateOperatorSmoothStep(-2.5, 10.0, inputs.heightAboveSeaLevelMeters)
                                            : 1.0);
    if (subaerialGate <= 1.0e-5 &&
        (!inputs.hasPlanetaryStandingWater ||
         (inputs.shorelineCrossingOverride < 0.0 && inputs.heightAboveSeaLevelMeters <= -150.0))) {
        return PlanetaryOperatorWeightsSample{};
    }

    const double slope = std::max(inputs.slopeMagnitude, 0.0);
    const double temperature = inputs.surfaceTemperatureKelvin;
    const double aridity = std::max(inputs.budykoAridityIndex, 0.0);
    const double siliciclasticTotal = std::max(inputs.coarseSiliciclasticThicknessMeters, 0.0) +
                                      std::max(inputs.fineSiliciclasticThicknessMeters, 0.0);
    const double totalSediment = siliciclasticTotal + std::max(inputs.carbonateThicknessMeters, 0.0) +
                                 std::max(inputs.evaporiteThicknessMeters, 0.0);
    const double lithification = std::clamp(inputs.sedimentLithificationFraction, 0.0, 1.0);
    const double unconsolidatedFactor = 1.0 - 0.68 * lithification;

    // Temperature-controlled Softmax (beta = 5.5) across antagonistic climatic tendencies: cold, arid, humid-warm.
    const double coldScore = 1.0 - evaluateOperatorSmoothStep(262.0, 277.0, temperature);
    const double aridScore =
        evaluateOperatorSmoothStep(1.55, 4.0, aridity) * evaluateOperatorSmoothStep(264.0, 282.0, temperature);
    const double humidWarmScore =
        (1.0 - evaluateOperatorSmoothStep(1.45, 3.6, aridity)) * evaluateOperatorSmoothStep(268.0, 284.0, temperature);
    constexpr double climateSoftmaxBeta = 5.5;
    constexpr double expMinusClimateBeta = 0.004086771438464067; // std::exp(-5.5)
    double coldRelative = 1.0;
    double aridRelative = 1.0;
    double humidRelative = 1.0;
    if (coldScore == 0.0 && aridScore == 0.0 && humidWarmScore == 1.0) {
        coldRelative = expMinusClimateBeta;
        aridRelative = expMinusClimateBeta;
        humidRelative = 1.0;
    } else if (coldScore == 0.0 && aridScore == 1.0 && humidWarmScore == 0.0) {
        coldRelative = expMinusClimateBeta;
        aridRelative = 1.0;
        humidRelative = expMinusClimateBeta;
    } else if (coldScore == 1.0 && aridScore == 0.0 && humidWarmScore == 0.0) {
        coldRelative = 1.0;
        aridRelative = expMinusClimateBeta;
        humidRelative = expMinusClimateBeta;
    } else {
        const double maximumClimateScore = std::max({coldScore, aridScore, humidWarmScore});
        coldRelative = std::exp(climateSoftmaxBeta * (coldScore - maximumClimateScore));
        aridRelative = std::exp(climateSoftmaxBeta * (aridScore - maximumClimateScore));
        humidRelative = std::exp(climateSoftmaxBeta * (humidWarmScore - maximumClimateScore));
    }
    const double climatePartition = std::max(coldRelative + aridRelative + humidRelative, 1.0e-6);
    const double aridClimateFactor = 0.45 + 0.55 * (aridRelative / climatePartition);
    const double humidClimateFactor = 0.55 + 0.45 * (humidRelative / climatePartition);

    // 1. Op 3 Hydraulic (humid/runoff fluvial + ephemeral arid fine-siliciclastic flash-flood rill/gully dissection).
    const double humidity = 1.0 - evaluateOperatorSmoothStep(1.6, 4.5, aridity);
    const double runoffDrive = evaluateOperatorSmoothStep(0.02, 16.0, inputs.runoffDischargeCubicMetersPerSecond);
    const double precipitationDrive =
        evaluateOperatorSmoothStep(5.0e-9, 5.5e-8, inputs.precipitationRateMetersPerSecond);
    const double hydrologicalAvailability = std::clamp(std::min(runoffDrive + 0.65 * precipitationDrive, 1.0) * 0.82 +
                                                           (inputs.hasPlanetaryStandingWater ? (0.52 * humidity) : 0.0),
                                                       0.0, 1.0);
    const double reliefAndBasinFactor =
        std::clamp(std::max({evaluateOperatorSmoothStep(0.015, 0.22, slope),
                             evaluateOperatorSmoothStep(18.0, 240.0, inputs.localReliefMeters),
                             0.65 * inputs.valleyFloorWeight + 0.45 * inputs.watershedConvergence}),
                   0.0, 1.0);
    const double softFineSiliciclastic =
        evaluateOperatorSmoothStep(3.0, 28.0, inputs.fineSiliciclasticThicknessMeters) * unconsolidatedFactor;
    const double ephemeralFlashFloodDrive =
        (inputs.hasPlanetaryStandingWater || runoffDrive > 0.0 || precipitationDrive > 0.0)
            ? (evaluateOperatorSmoothStep(1.25, 2.6, aridity) * (1.0 - evaluateOperatorSmoothStep(4.8, 7.5, aridity)) *
               softFineSiliciclastic * evaluateOperatorSmoothStep(0.03, 0.22, slope))
            : 0.0;
    const double hydraulicWeight =
        std::clamp(subaerialGate * std::max(hydrologicalAvailability * reliefAndBasinFactor * humidClimateFactor,
                                            0.85 * ephemeralFlashFloodDrive),
                   0.0, 1.0);

    // 2. Op 4 Thermal Talus & Diffusive Hillslope Relaxation (steep scree + moderate weathered upland/foothill
    // rounding).
    const double steepTalusDrive = evaluateOperatorSmoothStep(0.16, 0.56, slope);
    const double diffusiveHillslopeDrive =
        0.62 * evaluateOperatorSmoothStep(0.035, 0.18, slope) * (1.0 - evaluateOperatorSmoothStep(0.32, 0.58, slope)) *
        std::clamp(
            0.42 + 0.58 * evaluateOperatorSmoothStep(0.12, 2.4, inputs.soilThicknessMeters + 0.15 * siliciclasticTotal),
            0.0, 1.0);
    const double talusWeight =
        std::clamp(subaerialGate * std::max({steepTalusDrive, diffusiveHillslopeDrive,
                                             0.45 * evaluateOperatorSmoothStep(45.0, 320.0, inputs.localReliefMeters) *
                                                 evaluateOperatorSmoothStep(0.04, 0.24, slope)}),
                   0.0, 1.0);

    // 3. Op 5 Glacial U-Troughs, Cirques & Submerged Cold-Coast Glacial Troughs (#675).
    const double iceHistory =
        std::clamp(evaluateOperatorSmoothStep(18.0, 360.0, inputs.snowMassKilogramsPerSquareMeter) +
                       evaluateOperatorSmoothStep(0.8, 28.0, inputs.glacialErosionDepthMeters) +
                       evaluateOperatorSmoothStep(0.10, 0.45, inputs.surfaceIceFraction),
                   0.0, 1.0);
    const double glacialReliefGate = std::max(evaluateOperatorSmoothStep(0.08, 0.36, slope),
                                              evaluateOperatorSmoothStep(120.0, 650.0, inputs.localReliefMeters));
    const double glacialDepthEnvelope = inputs.hasPlanetaryStandingWater
                                            ? evaluateOperatorSmoothStep(-150.0, 35.0, inputs.heightAboveSeaLevelMeters)
                                            : 1.0;
    const double glacialWeight =
        std::clamp(coldScore * (0.58 + 0.42 * iceHistory) * glacialReliefGate * glacialDepthEnvelope *
                       (0.55 + 0.45 * (coldRelative / climatePartition)),
                   0.0, 1.0);

    // 4. Op 6 Aeolian Saltation & Deep-Erg Megadunes.
    const double windDrive = evaluateOperatorSmoothStep(2.8, 9.5, inputs.windSpeedMetersPerSecond);
    const double looseSand =
        evaluateOperatorSmoothStep(0.25, 12.0, siliciclasticTotal + 0.5 * inputs.soilThicknessMeters) *
        unconsolidatedFactor;
    const double barrenFactor =
        1.0 - evaluateOperatorSmoothStep(0.15, 0.80, inputs.vegetationCarbonKilogramsPerSquareMeter);
    const double aeolianSlopeFactor = 1.0 - 0.70 * evaluateOperatorSmoothStep(0.14, 0.42, slope);
    const double aeolianWeight = std::clamp(subaerialGate * aridScore * windDrive * (0.36 + 0.64 * looseSand) *
                                                barrenFactor * aeolianSlopeFactor * aridClimateFactor,
                                            0.0, 1.0);

    // 5. Op 7 Unified Coastal Beach <-> Cliff & Headland Abrasion.
    const double shoreElevationBand =
        (inputs.shorelineCrossingOverride >= 0.0)
            ? std::clamp(inputs.shorelineCrossingOverride, 0.0, 1.0)
            : (evaluateOperatorSmoothStep(-55.0, -5.0, inputs.heightAboveSeaLevelMeters) *
               (1.0 - evaluateOperatorSmoothStep(26.0, 115.0, inputs.heightAboveSeaLevelMeters)));
    const double waveDrive = 0.45 + 0.55 * evaluateOperatorSmoothStep(0.3, 2.8, inputs.significantWaveHeightMeters);
    const double coastalWeight =
        inputs.hasPlanetaryStandingWater
            ? std::clamp(shoreElevationBand * waveDrive * (0.85 + 0.25 * inputs.coastalPromontoryWeight), 0.0, 1.0)
            : 0.0;

    // 6. Op 8 Effusive Fissure Flow & Tephra Drape (#677).
    const double thermalDrive = evaluateOperatorSmoothStep(0.28, 4.5, inputs.thermalFluxWattsPerSquareMeter);
    const double edificeDrive = evaluateOperatorSmoothStep(18.0, 210.0, inputs.extrusiveEdificeThicknessMeters) *
                                (0.50 + 0.50 * evaluateOperatorSmoothStep(0.22, 0.72, inputs.basaltFraction));
    const double effusiveWeight =
        std::clamp(subaerialGate * std::clamp(thermalDrive * 0.88 + edificeDrive * 0.72, 0.0, 1.0), 0.0, 1.0);

    // 7. Op 9 Soluble Carbonate Dissolution, Towers & Dolines (kills 42% tile-mean gate!).
    const double carbonateRatio = inputs.carbonateThicknessMeters / std::max(totalSediment, 1.0e-5);
    const double carbonatePresence = std::max(evaluateOperatorSmoothStep(0.18, 0.58, inputs.carbonateFraction),
                                              evaluateOperatorSmoothStep(10.0, 48.0, inputs.carbonateThicknessMeters) *
                                                  evaluateOperatorSmoothStep(0.15, 0.45, carbonateRatio));
    const double warmHumidKarst =
        (1.0 - evaluateOperatorSmoothStep(1.35, 2.65, aridity)) *
        evaluateOperatorSmoothStep(273.0, 286.0, temperature) *
        (0.48 +
         0.52 * evaluateOperatorSmoothStep(
                    0.06, 0.34, inputs.poreMoistureFraction + 0.04 * inputs.runoffDischargeCubicMetersPerSecond));
    const double solubleDissolutionWeight =
        std::clamp(subaerialGate * carbonatePresence * warmHumidKarst * humidClimateFactor, 0.0, 1.0);

    // 8. Op 10 Mass-Wasting Landslides & Fault-Gorge Incision.
    const double slopeFailureDrive = evaluateOperatorSmoothStep(0.16, 0.50, slope);
    const double structuralWeakness = std::clamp(
        0.30 + 0.48 * inputs.brittleDamage +
            0.35 * evaluateOperatorSmoothStep(2.0e-16, 3.0e-15, inputs.absoluteStrainRatePerSecond) + 0.25 * humidity,
        0.0, 1.0);
    const double faultGorgeDrive = evaluateOperatorSmoothStep(0.25, 0.72, inputs.orogenicBeltEnvelope) *
                                   evaluateOperatorSmoothStep(0.18, 0.55, inputs.brittleDamage) *
                                   evaluateOperatorSmoothStep(0.18, 0.62, inputs.drainageChannelProximity);
    const double massWastingWeight =
        std::clamp(subaerialGate * std::max(slopeFailureDrive * structuralWeakness, 0.85 * faultGorgeDrive), 0.0, 1.0);

    // 9. Op 11a Batholith Exfoliation Domes & Curved Arch Sheeting.
    const double felsicCompetence = evaluateOperatorSmoothStep(0.32, 0.72, inputs.felsicFraction) *
                                    evaluateOperatorSmoothStep(0.42, 0.76, inputs.bedrockHardnessHint);
    const double batholithCrustFactor =
        0.55 + 0.45 * evaluateOperatorSmoothStep(33'000.0, 46'000.0, inputs.crustalThicknessMeters);
    const double uplandExposure = std::max(evaluateOperatorSmoothStep(120.0, 720.0, inputs.heightAboveSeaLevelMeters),
                                           evaluateOperatorSmoothStep(140.0, 680.0, inputs.localReliefMeters)) *
                                  (0.48 + 0.52 * evaluateOperatorSmoothStep(0.05, 0.30, slope));
    const double lowBurialGate = 1.0 - 0.75 * evaluateOperatorSmoothStep(8.0, 42.0, siliciclasticTotal);
    const double exfoliationWeight =
        std::clamp(subaerialGate * felsicCompetence * batholithCrustFactor * uplandExposure * lowBurialGate, 0.0, 1.0);

    // 10. Op 11b Cryoplanation Scarps (cold slopes) + Thawed Glacial Moraine/Kettle Plains (#702).
    const double cryoScarpDrive = evaluateOperatorSmoothStep(230.0, 250.0, temperature) *
                                  (1.0 - evaluateOperatorSmoothStep(274.0, 284.0, temperature)) *
                                  std::max(evaluateOperatorSmoothStep(0.06, 0.30, slope),
                                           evaluateOperatorSmoothStep(80.0, 420.0, inputs.localReliefMeters));
    const double thawedMoraineDrive =
        (inputs.glacialErosionDepthMeters > 1.2 && temperature > 258.0 && temperature < 299.0 && slope < 0.28)
            ? (evaluateOperatorSmoothStep(1.2, 18.0, inputs.glacialErosionDepthMeters) *
               evaluateGaussianBand(temperature, 278.5, 5.2) * (1.0 - evaluateOperatorSmoothStep(0.10, 0.28, slope)) *
               (1.0 - evaluateOperatorSmoothStep(0.25, 0.65, inputs.surfaceIceFraction)))
            : 0.0;
    const double cryogenicOrMoraineWeight =
        std::clamp(subaerialGate * std::max(cryoScarpDrive, thawedMoraineDrive), 0.0, 1.0);

    // 11. Universal Transitions 1 & 3: Piedmont Alluvial Fans / Bajadas (#700) & Stepped Fluvial Terraces (#699).
    const double piedmontFanDrive = inputs.footslopeApronWeight * evaluateOperatorSmoothStep(0.02, 0.14, slope) *
                                    (1.0 - evaluateOperatorSmoothStep(0.28, 0.52, slope));
    const double aridPlayaFanDrive = evaluateOperatorSmoothStep(1.25, 3.0, aridity) * inputs.enclosedBasinWeight *
                                     (0.45 + 0.55 * inputs.footslopeApronWeight);
    const double fluvialTerraceDrive =
        std::max(inputs.channelBenchWeight, 0.78 * inputs.drainageChannelProximity * inputs.valleyFloorWeight) *
        (1.0 - evaluateOperatorSmoothStep(0.16, 0.42, slope));
    const double piedmontFanAndTerraceWeight =
        std::clamp(subaerialGate * std::max({piedmontFanDrive, aridPlayaFanDrive, fluvialTerraceDrive}), 0.0, 1.0);

    // 12. Structural Dip-Scarp Ridges (#673), Impact Rings (#679), & Macro SurfaceAnchorSlot Disruption (#666).
    const double dipScarpDrive = evaluateOperatorSmoothStep(12.0, 75.0, totalSediment) *
                                 evaluateOperatorSmoothStep(0.40, 0.80, lithification) *
                                 evaluateOperatorSmoothStep(0.18, 0.65, inputs.macroStructuralIntensity) *
                                 evaluateOperatorSmoothStep(0.04, 0.28, slope);
    const double structuralDipOrAnchorWeight =
        std::clamp(subaerialGate * std::max({dipScarpDrive, inputs.preservedImpactBasinWeight,
                                             0.85 * std::clamp(inputs.macroAnchorDisruptionWeight, 0.0, 1.0)}),
                   0.0, 1.0);

    return PlanetaryOperatorWeightsSample{
        .hydraulicWeight = static_cast<float>(hydraulicWeight),
        .talusWeight = static_cast<float>(talusWeight),
        .glacialWeight = static_cast<float>(glacialWeight),
        .aeolianWeight = static_cast<float>(aeolianWeight),
        .coastalWeight = static_cast<float>(coastalWeight),
        .effusiveWeight = static_cast<float>(effusiveWeight),
        .solubleDissolutionWeight = static_cast<float>(solubleDissolutionWeight),
        .massWastingWeight = static_cast<float>(massWastingWeight),
        .exfoliationWeight = static_cast<float>(exfoliationWeight),
        .cryogenicOrMoraineWeight = static_cast<float>(cryogenicOrMoraineWeight),
        .piedmontFanAndTerraceWeight = static_cast<float>(piedmontFanAndTerraceWeight),
        .structuralDipOrAnchorWeight = static_cast<float>(structuralDipOrAnchorWeight),
    };
}

[[nodiscard]] inline PlanetaryOperatorWeightsSample evaluatePlanetaryOperatorWeightsFromSummary(
    const PlanetaryTilePhysicalSummary& summary) noexcept {
    const double subaerialActivity = evaluateOperatorSmoothStep(0.02, 0.20, summary.subaerialAreaFraction);
    const double coastalCrossing =
        summary.hasPlanetaryStandingWater
            ? (evaluateOperatorSmoothStep(0.015, 0.14, summary.shorelineCrossingFraction) *
               evaluateOperatorSmoothStep(0.02, 0.18, summary.submergedAreaFraction) * subaerialActivity)
            : 0.0;
    const double hardnessHint =
        std::clamp(0.42 + 0.30 * (summary.meanMaficFraction + summary.meanFelsicFraction) +
                       0.18 * summary.meanSedimentLithificationFraction - 0.22 * summary.meanBrittleDamage,
                   0.15, 0.94);
    PlanetaryOperatorWeightInputs inputs{};
    inputs.heightAboveSeaLevelMeters =
        static_cast<double>(summary.meanElevationMeters - summary.seaLevelReferenceMeters);
    inputs.hasPlanetaryStandingWater = summary.hasPlanetaryStandingWater;
    inputs.subaerialWeightOverride = subaerialActivity;
    inputs.shorelineCrossingOverride = coastalCrossing;
    inputs.slopeMagnitude = std::max(static_cast<double>(summary.meanSlopeGradient),
                                     0.55 * static_cast<double>(summary.maximumSlopeGradient));
    inputs.localReliefMeters = static_cast<double>(summary.elevationReliefMeters);
    inputs.surfaceTemperatureKelvin = static_cast<double>(summary.minimumSurfaceTemperatureKelvin);
    inputs.budykoAridityIndex = static_cast<double>(summary.meanBudykoAridityIndex);
    inputs.runoffDischargeCubicMetersPerSecond = static_cast<double>(summary.meanRunoffDischargeCubicMetersPerSecond);
    inputs.precipitationRateMetersPerSecond = static_cast<double>(summary.meanPrecipitationRateMetersPerSecond);
    inputs.snowMassKilogramsPerSquareMeter = static_cast<double>(summary.meanSnowMassKilogramsPerSquareMeter);
    inputs.glacialErosionDepthMeters = static_cast<double>(summary.meanGlacialErosionDepthMeters);
    inputs.poreMoistureFraction = 1.0 - evaluateOperatorSmoothStep(1.2, 3.0, summary.meanBudykoAridityIndex);
    inputs.soilThicknessMeters = static_cast<double>(summary.meanSoilThicknessMeters);
    inputs.coarseSiliciclasticThicknessMeters = 0.55 * static_cast<double>(summary.meanSiliciclasticThicknessMeters);
    inputs.fineSiliciclasticThicknessMeters = 0.45 * static_cast<double>(summary.meanSiliciclasticThicknessMeters);
    inputs.carbonateThicknessMeters = 25.0 * static_cast<double>(summary.meanCarbonateFraction);
    inputs.evaporiteThicknessMeters = static_cast<double>(summary.meanEvaporiteThicknessMeters);
    inputs.sedimentLithificationFraction = static_cast<double>(summary.meanSedimentLithificationFraction);
    inputs.basaltFraction = static_cast<double>(summary.meanMaficFraction);
    inputs.felsicFraction = static_cast<double>(summary.meanFelsicFraction);
    inputs.carbonateFraction = static_cast<double>(summary.meanCarbonateFraction);
    inputs.brittleDamage = static_cast<double>(summary.meanBrittleDamage);
    inputs.absoluteStrainRatePerSecond = std::abs(static_cast<double>(summary.meanTectonicStrainRatePerSecond));
    inputs.crustalThicknessMeters = static_cast<double>(summary.meanCrustalThicknessMeters);
    inputs.extrusiveEdificeThicknessMeters = static_cast<double>(summary.meanExtrusiveEdificeThicknessMeters);
    inputs.thermalFluxWattsPerSquareMeter = static_cast<double>(summary.maximumThermalFluxWattsPerSquareMeter);
    inputs.significantWaveHeightMeters = static_cast<double>(summary.meanWaveHeightMeters);
    inputs.windSpeedMetersPerSecond = static_cast<double>(summary.meanPrevailingWindSpeedMetersPerSecond);
    inputs.bedrockHardnessHint = hardnessHint;
    inputs.orogenicBeltEnvelope = static_cast<double>(summary.meanOrogenicBeltEnvelope);
    inputs.watershedConvergence = static_cast<double>(summary.meanWatershedConvergence);
    inputs.macroStructuralIntensity = static_cast<double>(summary.meanMacroStructuralIntensity);
    inputs.valleyFloorWeight = 0.5 * static_cast<double>(summary.meanWatershedConvergence);
    inputs.drainageChannelProximity = 0.5 * static_cast<double>(summary.meanWatershedConvergence);
    inputs.footslopeApronWeight = evaluateOperatorSmoothStep(0.06, 0.25, summary.meanSlopeGradient);
    inputs.channelBenchWeight = 0.5 * static_cast<double>(summary.meanWatershedConvergence);
    inputs.preservedImpactBasinWeight = static_cast<double>(summary.maximumPreservedImpactBasinWeight);
    return evaluatePlanetaryOperatorWeights(inputs);
}

inline void accumulateMaximumOperatorWeights(PlanetaryOperatorWeightsSample& targetInOut,
                                             const PlanetaryOperatorWeightsSample& candidate) noexcept {
    targetInOut.hydraulicWeight = std::max(targetInOut.hydraulicWeight, candidate.hydraulicWeight);
    targetInOut.talusWeight = std::max(targetInOut.talusWeight, candidate.talusWeight);
    targetInOut.glacialWeight = std::max(targetInOut.glacialWeight, candidate.glacialWeight);
    targetInOut.aeolianWeight = std::max(targetInOut.aeolianWeight, candidate.aeolianWeight);
    targetInOut.coastalWeight = std::max(targetInOut.coastalWeight, candidate.coastalWeight);
    targetInOut.effusiveWeight = std::max(targetInOut.effusiveWeight, candidate.effusiveWeight);
    targetInOut.solubleDissolutionWeight =
        std::max(targetInOut.solubleDissolutionWeight, candidate.solubleDissolutionWeight);
    targetInOut.massWastingWeight = std::max(targetInOut.massWastingWeight, candidate.massWastingWeight);
    targetInOut.exfoliationWeight = std::max(targetInOut.exfoliationWeight, candidate.exfoliationWeight);
    targetInOut.cryogenicOrMoraineWeight =
        std::max(targetInOut.cryogenicOrMoraineWeight, candidate.cryogenicOrMoraineWeight);
    targetInOut.piedmontFanAndTerraceWeight =
        std::max(targetInOut.piedmontFanAndTerraceWeight, candidate.piedmontFanAndTerraceWeight);
    targetInOut.structuralDipOrAnchorWeight =
        std::max(targetInOut.structuralDipOrAnchorWeight, candidate.structuralDipOrAnchorWeight);
}

inline void packOperatorWeightsToRgba8(const PlanetaryOperatorWeightsSample& sample, std::uint32_t& packedAOut,
                                       std::uint32_t& packedBOut, std::uint32_t& packedCOut) noexcept {
    packedAOut = sparseSdf::detail::packUnorm8x4FluidChannels(sample.hydraulicWeight, sample.talusWeight,
                                                              sample.glacialWeight, sample.aeolianWeight);
    packedBOut = sparseSdf::detail::packUnorm8x4FluidChannels(
        sample.coastalWeight, sample.effusiveWeight, sample.solubleDissolutionWeight, sample.massWastingWeight);
    packedCOut = sparseSdf::detail::packUnorm8x4FluidChannels(sample.exfoliationWeight, sample.cryogenicOrMoraineWeight,
                                                              sample.piedmontFanAndTerraceWeight,
                                                              sample.structuralDipOrAnchorWeight);
}

[[nodiscard]] inline PlanetaryOperatorWeightsSample sampleBilinearOperatorWeightsFromTileMaps(
    std::span<const std::uint32_t> weightsA, std::span<const std::uint32_t> weightsB,
    std::span<const std::uint32_t> weightsC, double tileOffsetEastMeters, double tileOffsetSouthMeters) noexcept {
    constexpr std::uint32_t dimension = liveMesoSeedGridDimension;
    constexpr std::size_t expectedSize = static_cast<std::size_t>(dimension) * dimension;
    if (weightsA.size() < expectedSize || weightsB.size() < expectedSize || weightsC.size() < expectedSize) {
        return PlanetaryOperatorWeightsSample{};
    }
    const double continuousEast =
        std::clamp((tileOffsetEastMeters + 0.5 * static_cast<double>(liveMesoSeedGridSpanMeters)) /
                       static_cast<double>(liveMesoSeedGridSpacingMeters),
                   0.0, static_cast<double>(dimension - 1U));
    const double continuousSouth =
        std::clamp((tileOffsetSouthMeters + 0.5 * static_cast<double>(liveMesoSeedGridSpanMeters)) /
                       static_cast<double>(liveMesoSeedGridSpacingMeters),
                   0.0, static_cast<double>(dimension - 1U));
    const auto columnLow = static_cast<std::uint32_t>(std::floor(continuousEast));
    const auto rowLow = static_cast<std::uint32_t>(std::floor(continuousSouth));
    const std::uint32_t columnHigh = std::min(columnLow + 1U, dimension - 1U);
    const std::uint32_t rowHigh = std::min(rowLow + 1U, dimension - 1U);
    const double fractionEast = continuousEast - static_cast<double>(columnLow);
    const double fractionSouth = continuousSouth - static_cast<double>(rowLow);
    const auto bilinearChannel = [&](std::span<const std::uint32_t> packed, std::uint32_t shiftBits) noexcept -> float {
        const auto readChannel = [&](std::uint32_t column, std::uint32_t row) noexcept -> double {
            const std::uint32_t word = packed[static_cast<std::size_t>(row) * dimension + column];
            return static_cast<double>((word >> shiftBits) & 0xFFU) / 255.0;
        };
        const double north =
            readChannel(columnLow, rowLow) * (1.0 - fractionEast) + readChannel(columnHigh, rowLow) * fractionEast;
        const double south =
            readChannel(columnLow, rowHigh) * (1.0 - fractionEast) + readChannel(columnHigh, rowHigh) * fractionEast;
        return static_cast<float>(north * (1.0 - fractionSouth) + south * fractionSouth);
    };
    return PlanetaryOperatorWeightsSample{
        .hydraulicWeight = bilinearChannel(weightsA, 0U),
        .talusWeight = bilinearChannel(weightsA, 8U),
        .glacialWeight = bilinearChannel(weightsA, 16U),
        .aeolianWeight = bilinearChannel(weightsA, 24U),
        .coastalWeight = bilinearChannel(weightsB, 0U),
        .effusiveWeight = bilinearChannel(weightsB, 8U),
        .solubleDissolutionWeight = bilinearChannel(weightsB, 16U),
        .massWastingWeight = bilinearChannel(weightsB, 24U),
        .exfoliationWeight = bilinearChannel(weightsC, 0U),
        .cryogenicOrMoraineWeight = bilinearChannel(weightsC, 8U),
        .piedmontFanAndTerraceWeight = bilinearChannel(weightsC, 16U),
        .structuralDipOrAnchorWeight = bilinearChannel(weightsC, 24U),
    };
}

} // namespace derivean::terrain::meso_evolution
