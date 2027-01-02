// Cohesive geochemical surface material classifier (260 lines): pure continuous suitability scoring projecting
// conserved mineralogical shares, burial P-T grade, strain/damage, and #661 multiscale fields into classes 0..27.
#include "terrain-archetypes/fn/ClassifyGeochemicalSurfaceMaterial.hpp"

#include "branchless-math/fn/BranchlessClassification.hpp"
#include "branchless-math/fn/BranchlessSelection.hpp"
#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"
#include "surface-relief/constant/SurfaceMatterOpticalTable.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>

namespace derivean::engine::terrainArchetypes {
namespace {

struct CandidateMatterScore {
    std::uint8_t matterClass = surfaceExplorer::surfaceMatterClassIgneousGranite;
    double suitabilityScore = 0.0;
};

[[nodiscard]] GeochemicalMaterialClassificationResult finalizeCandidateScores(std::uint8_t baselineMatterClass,
                                                                              double baselineScore,
                                                                              const CandidateMatterScore* candidates,
                                                                              std::size_t candidateCount) noexcept {
    using namespace surfaceExplorer;

    std::uint8_t winningClass =
        static_cast<std::uint8_t>(std::min<std::uint32_t>(baselineMatterClass, surfaceMatterClassCount - 1U));
    double winningScore = baselineScore;
    std::uint8_t runnerUpClass = winningClass;
    double runnerUpScore = 0.0;

    for (std::size_t index = 0U; index < candidateCount; ++index) {
        const double score = branchlessMath::sanitizeNonNegativeBranchlessDouble(candidates[index].suitabilityScore);
        branchlessMath::updateTopTwoCandidatesBranchlessUint8Double(candidates[index].matterClass, score, winningClass,
                                                                    winningScore, runnerUpClass, runnerUpScore);
    }

    const SurfaceMatterOpticalPropertyRow& primaryRow = lookupSurfaceMatterOpticalPropertyRow(winningClass);
    const SurfaceMatterOpticalPropertyRow& secondaryRow = lookupSurfaceMatterOpticalPropertyRow(runnerUpClass);
    const double scoreMargin = branchlessMath::maximumBranchlessDouble(winningScore - runnerUpScore, 0.0);
    const bool applySecondaryBlend = branchlessMath::allConditionsBranchless(runnerUpClass != winningClass,
                                                                             runnerUpScore > 0.35, scoreMargin < 0.25);
    const float candidateSecondaryBlend =
        static_cast<float>(branchlessMath::clampBranchlessDouble(0.45 * (1.0 - scoreMargin / 0.25), 0.0, 0.45));
    const float secondaryBlend =
        branchlessMath::selectBranchlessFloat(applySecondaryBlend, candidateSecondaryBlend, 0.0f);

    return GeochemicalMaterialClassificationResult{
        .primaryMatterClass = winningClass,
        .secondaryMatterClass = runnerUpClass,
        .secondaryMatterBlend = secondaryBlend,
        .linearAlbedoRgb =
            glm::mix(primaryRow.primaryLinearAlbedoRgb, secondaryRow.primaryLinearAlbedoRgb, secondaryBlend),
        .roughness = primaryRow.primaryRoughness +
                     secondaryBlend * (secondaryRow.primaryRoughness - primaryRow.primaryRoughness),
        .metallic = primaryRow.metallic + secondaryBlend * (secondaryRow.metallic - primaryRow.metallic),
        .overriddenFromBaseline = (winningClass != baselineMatterClass),
    };
}

} // namespace

GeochemicalMaterialClassificationResult classifyStratigraphicHorizonMaterial(
    const GeochemicalMaterialClassificationInput& input) noexcept {
    using namespace surfaceExplorer;
    using detail::evaluateHermiteSmoothStep;
    using detail::sanitizeClampedUnitDouble;
    using detail::sanitizeFiniteDouble;
    using detail::sanitizeNonNegativeDouble;

    const double mafic = sanitizeClampedUnitDouble(input.maficSilicateShare);
    const double felsic = sanitizeClampedUnitDouble(input.felsicSilicateShare);
    const double coarseClastic = sanitizeClampedUnitDouble(input.coarseClasticShare);
    const double fineClastic = sanitizeClampedUnitDouble(input.fineClasticShare);
    const double carbonate = sanitizeClampedUnitDouble(input.carbonateShare);
    const double biogenicCarbonate = sanitizeClampedUnitDouble(input.biogenicCarbonateShare);
    const double surfaceIron = sanitizeClampedUnitDouble(input.surfaceIronShare);
    const double organicCarbon = sanitizeNonNegativeDouble(input.organicCarbonKilogramsPerSquareMeter);
    const double crustalThicknessMeters = sanitizeNonNegativeDouble(input.crustalThicknessMeters);
    const double strainRate = sanitizeNonNegativeDouble(input.tectonicStrainRatePerSecond);
    const double brittleDamage = sanitizeClampedUnitDouble(input.brittleDamageFraction);
    const double lithification = sanitizeClampedUnitDouble(input.lithifiedStrataFraction);
    const double heatFlux = sanitizeNonNegativeDouble(input.volcanicHeatFluxWattsPerSquareMeter);
    const double edificeThicknessMeters = sanitizeNonNegativeDouble(input.extrusiveEdificeThicknessMeters);
    const double aridityIndex = sanitizeNonNegativeDouble(input.budykoAridityIndex);
    const double depthMeters = sanitizeNonNegativeDouble(input.stratigraphicDepthMeters);
    const double porosity = sanitizeClampedUnitDouble(input.porosityFraction);
    const double cementation = sanitizeClampedUnitDouble(input.cementationFraction);

    // Continuous pressure-temperature metamorphic grade proxy in [0, 1] from crustal burial, depth, strain, and heat.
    const double burialPressureProxy = evaluateHermiteSmoothStep(28'000.0, 52'000.0, crustalThicknessMeters) * 0.65 +
                                       evaluateHermiteSmoothStep(60.0, 320.0, depthMeters) * 0.55;
    const double tectonicMetamorphicProxy = evaluateHermiteSmoothStep(0.5e-15, 2.2e-15, strainRate) * 0.65 +
                                            evaluateHermiteSmoothStep(0.08, 0.24, heatFlux) * 0.45;
    const double metamorphicGrade = std::clamp(std::max(burialPressureProxy, tectonicMetamorphicProxy), 0.0, 1.0);

    const double crystallineTotal = mafic + felsic;
    const bool hasCrystallineTotal = crystallineTotal > 1.0e-4;
    const double safeCrystallineTotal =
        branchlessMath::selectBranchlessDouble(hasCrystallineTotal, crystallineTotal, 1.0);
    const double bandedContrast = branchlessMath::selectBranchlessDouble(
        hasCrystallineTotal,
        branchlessMath::clampBranchlessDouble(
            branchlessMath::minimumBranchlessDouble(mafic, felsic) / safeCrystallineTotal, 0.0, 0.5) *
            2.0,
        0.0);

    // Evaluate continuous physical suitability scores across all specialized bedrock/ore/metamorphic classes.
    const double gneissScore = evaluateHermiteSmoothStep(0.50, 0.85, crystallineTotal) *
                               evaluateHermiteSmoothStep(0.28, 0.65, bandedContrast) *
                               evaluateHermiteSmoothStep(0.45, 0.78, metamorphicGrade) * 0.92;
    const double marbleScore = evaluateHermiteSmoothStep(0.50, 0.80, carbonate) *
                               evaluateHermiteSmoothStep(0.46, 0.76, metamorphicGrade) *
                               (1.0 - evaluateHermiteSmoothStep(0.14, 0.32, porosity)) * 0.92;
    const double quartziteScore = evaluateHermiteSmoothStep(0.50, 0.80, coarseClastic) *
                                  evaluateHermiteSmoothStep(0.70, 0.92, std::max(cementation, lithification)) *
                                  evaluateHermiteSmoothStep(0.44, 0.75, metamorphicGrade) * 0.90;
    const double darkSlateScore = evaluateHermiteSmoothStep(0.48, 0.78, fineClastic) *
                                  evaluateHermiteSmoothStep(0.55, 0.85, std::max(cementation, lithification)) *
                                  evaluateHermiteSmoothStep(0.32, 0.65, metamorphicGrade) * 0.88;
    const double coalSeamScore = evaluateHermiteSmoothStep(0.42, 0.75, fineClastic) *
                                 evaluateHermiteSmoothStep(0.48, 0.84, std::max(lithification, cementation)) *
                                 evaluateHermiteSmoothStep(24.0, 72.0, depthMeters) *
                                 evaluateHermiteSmoothStep(0.55, 1.25, organicCarbon) * 0.90;
    const double lateriteScore = evaluateHermiteSmoothStep(0.06, 0.16, surfaceIron) *
                                 (1.0 - evaluateHermiteSmoothStep(0.20, 0.30, surfaceIron)) *
                                 (1.0 - evaluateHermiteSmoothStep(24.0, 65.0, depthMeters)) *
                                 evaluateHermiteSmoothStep(0.50, 1.30, aridityIndex) * 0.88;
    const double hematiteScore = evaluateHermiteSmoothStep(0.18, 0.34, surfaceIron) * 0.96;

    // Bulk hydrothermal mineralized fault horizons require an active thermal source alongside high brittle strain;
    // cold mountain belts keep host granite/gneiss while 3D volumetric veins cut sparse sheets through the rock.
    const double hydrothermalFaultFactor = evaluateHermiteSmoothStep(0.72, 0.94, brittleDamage) *
                                           evaluateHermiteSmoothStep(1.6e-15, 3.2e-15, strainRate) *
                                           evaluateHermiteSmoothStep(0.14, 0.28, heatFlux) *
                                           evaluateHermiteSmoothStep(0.48, 0.82, crystallineTotal + coarseClastic);
    const double quartzVeinScore = hydrothermalFaultFactor *
                                   evaluateHermiteSmoothStep(0.35, 0.75, felsic + coarseClastic) *
                                   (1.0 - evaluateHermiteSmoothStep(0.12, 0.24, surfaceIron)) * 0.82;
    const double copperSulfideScore = hydrothermalFaultFactor * evaluateHermiteSmoothStep(0.08, 0.18, surfaceIron) *
                                      evaluateHermiteSmoothStep(0.20, 0.55, mafic) * 0.88;
    const double nativeMetalScore = hydrothermalFaultFactor * evaluateHermiteSmoothStep(0.16, 0.30, surfaceIron) *
                                    evaluateHermiteSmoothStep(35.0, 120.0, depthMeters) * 0.94;

    const double chalkTravertineScore = evaluateHermiteSmoothStep(0.52, 0.82, carbonate) *
                                        (1.0 - evaluateHermiteSmoothStep(18.0, 50.0, depthMeters)) *
                                        evaluateHermiteSmoothStep(0.18, 0.36, porosity) *
                                        std::max(evaluateHermiteSmoothStep(0.25, 0.60, biogenicCarbonate),
                                                 1.0 - evaluateHermiteSmoothStep(0.65, 1.20, aridityIndex)) *
                                        0.86;

    const double volcanicTuffScore = evaluateHermiteSmoothStep(30.0, 120.0, edificeThicknessMeters) *
                                     (1.0 - evaluateHermiteSmoothStep(32.0, 90.0, depthMeters)) *
                                     evaluateHermiteSmoothStep(0.30, 0.68, mafic) *
                                     evaluateHermiteSmoothStep(0.08, 0.24, porosity) * 0.88;

    const std::array<CandidateMatterScore, 12U> candidates{{
        {surfaceMatterClassMetamorphicGneiss, gneissScore},
        {surfaceMatterClassMetamorphicMarble, marbleScore},
        {surfaceMatterClassMetamorphicQuartzite, quartziteScore},
        {surfaceMatterClassDarkSlate, darkSlateScore},
        {surfaceMatterClassCarbonaceousCoalSeam, coalSeamScore},
        {surfaceMatterClassFerruginousLaterite, lateriteScore},
        {surfaceMatterClassIronOxideHematite, hematiteScore},
        {surfaceMatterClassCrystallineQuartzVein, quartzVeinScore},
        {surfaceMatterClassCopperSulfideOre, copperSulfideScore},
        {surfaceMatterClassNativeMetalQuartzVein, nativeMetalScore},
        {surfaceMatterClassChalkTravertine, chalkTravertineScore},
        {surfaceMatterClassVolcanicTuffScoria, volcanicTuffScore},
    }};
    return finalizeCandidateScores(input.baselineMatterClass, 0.56, candidates.data(), candidates.size());
}

GeochemicalMaterialClassificationResult classifySurficialCoverMaterial(
    const WorldArchetypeContext& worldContext, const multiscaleField::MultiscaleFieldContext& multiscaleContext,
    std::uint8_t baselineMatterClass) noexcept {
    using namespace surfaceExplorer;
    using detail::evaluateHermiteSmoothStep;
    using detail::sanitizeClampedUnitDouble;
    using detail::sanitizeFiniteDouble;
    using detail::sanitizeNonNegativeDouble;

    const double temperatureKelvin = sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, 288.15);
    const double liquidThermalGate = evaluateHermiteSmoothStep(271.5, 275.5, temperatureKelvin) *
                                     (1.0 - evaluateHermiteSmoothStep(345.0, 365.0, temperatureKelvin));
    const double slope = sanitizeNonNegativeDouble(worldContext.localSlopeGradient);
    const double moisture = sanitizeClampedUnitDouble(worldContext.poreMoistureFraction);
    const double vegetationCarbon = sanitizeNonNegativeDouble(worldContext.vegetationCarbonKilogramsPerSquareMeter);
    const double aridity = sanitizeNonNegativeDouble(worldContext.budykoAridityIndex);
    const double runoff = sanitizeNonNegativeDouble(worldContext.runoffDischargeCubicMetersPerSecond);
    const double fineSediment = sanitizeNonNegativeDouble(worldContext.fineSiliciclasticThicknessMeters);
    const double surfaceIron = sanitizeClampedUnitDouble(worldContext.surfaceIronFraction);
    const double soilThickness = sanitizeNonNegativeDouble(worldContext.soilThicknessMeters);
    const double edificeThickness = sanitizeNonNegativeDouble(worldContext.extrusiveEdificeThicknessMeters);
    const double carbonate = sanitizeClampedUnitDouble(worldContext.carbonateFraction);
    const double basalt = sanitizeClampedUnitDouble(worldContext.basaltFraction);
    const double dryLandGate =
        1.0 - evaluateHermiteSmoothStep(0.05, 0.35, sanitizeNonNegativeDouble(worldContext.waterDepthMeters));
    const double snowFreeGate =
        1.0 -
        evaluateHermiteSmoothStep(40.0, 140.0, sanitizeNonNegativeDouble(worldContext.snowMassKilogramsPerSquareMeter));
    const double subaerialGate = liquidThermalGate * dryLandGate * snowFreeGate;

    const double depressionWeight = std::max(sanitizeClampedUnitDouble(multiscaleContext.meso.valleyFloorWeight),
                                             sanitizeClampedUnitDouble(multiscaleContext.meso.enclosedBasinWeight));
    const double channelWeight = std::max(sanitizeClampedUnitDouble(multiscaleContext.meso.drainageChannelProximity),
                                          sanitizeClampedUnitDouble(multiscaleContext.site.channelBenchWeight));

    const double peatHumusScore = subaerialGate * evaluateHermiteSmoothStep(0.32, 0.68, depressionWeight) *
                                  evaluateHermiteSmoothStep(0.42, 0.78, moisture) *
                                  evaluateHermiteSmoothStep(0.25, 0.85, vegetationCarbon) *
                                  (1.0 - evaluateHermiteSmoothStep(0.10, 0.24, slope)) * 0.90;

    const double riverCobbleScore = subaerialGate * evaluateHermiteSmoothStep(0.38, 0.72, channelWeight) *
                                    evaluateHermiteSmoothStep(1.2, 12.0, runoff) *
                                    (1.0 - evaluateHermiteSmoothStep(0.24, 0.48, slope)) * 0.92;

    const double desiccatedClayScore = subaerialGate * evaluateHermiteSmoothStep(0.36, 0.70, depressionWeight) *
                                       evaluateHermiteSmoothStep(1.9, 3.6, aridity) *
                                       evaluateHermiteSmoothStep(0.8, 6.0, fineSediment) *
                                       (1.0 - evaluateHermiteSmoothStep(0.14, 0.30, moisture)) *
                                       (1.0 - evaluateHermiteSmoothStep(0.05, 0.18, vegetationCarbon)) *
                                       (1.0 - evaluateHermiteSmoothStep(0.08, 0.20, slope)) * 0.92;

    const double ferruginousLateriteScore = subaerialGate *
                                            std::max(evaluateHermiteSmoothStep(0.06, 0.16, surfaceIron),
                                                     evaluateHermiteSmoothStep(294.0, 308.0, temperatureKelvin) *
                                                         evaluateHermiteSmoothStep(0.85, 2.2, aridity) *
                                                         evaluateHermiteSmoothStep(0.30, 1.2, soilThickness)) *
                                            (1.0 - evaluateHermiteSmoothStep(0.18, 0.45, vegetationCarbon)) *
                                            (1.0 - evaluateHermiteSmoothStep(0.35, 0.70, slope)) * 0.84;

    const double chalkTravertineScore =
        subaerialGate * evaluateHermiteSmoothStep(0.50, 0.80, carbonate) *
        std::max(evaluateHermiteSmoothStep(0.28, 0.62, moisture), evaluateHermiteSmoothStep(2.0, 18.0, runoff)) *
        (1.0 - evaluateHermiteSmoothStep(1.0, 1.8, aridity)) * 0.88;

    const double volcanicTuffScore = dryLandGate * snowFreeGate *
                                     evaluateHermiteSmoothStep(45.0, 160.0, edificeThickness) *
                                     evaluateHermiteSmoothStep(0.42, 0.78, basalt) *
                                     (1.0 - evaluateHermiteSmoothStep(0.12, 0.35, vegetationCarbon)) * 0.88;

    const std::array<CandidateMatterScore, 6U> candidates{{
        {surfaceMatterClassPeatHumus, peatHumusScore},
        {surfaceMatterClassRiverCobbleGravel, riverCobbleScore},
        {surfaceMatterClassDesiccatedClayCrust, desiccatedClayScore},
        {surfaceMatterClassFerruginousLaterite, ferruginousLateriteScore},
        {surfaceMatterClassChalkTravertine, chalkTravertineScore},
        {surfaceMatterClassVolcanicTuffScoria, volcanicTuffScore},
    }};
    return finalizeCandidateScores(baselineMatterClass, 0.60, candidates.data(), candidates.size());
}

} // namespace derivean::engine::terrainArchetypes
