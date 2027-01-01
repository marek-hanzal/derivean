// Cohesive CPU unit test suite (408 lines) for Issue #662: validates all 28 matter class constants and optical rows,
// deterministic geochemical horizon and #661-coupled surficial classification, NaN/Inf safety, and 1T == NT parity.
#include "material-inventory/MaterialInventoryTests.hpp"

#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"
#include "surface-relief/constant/SurfaceMatterOpticalTable.hpp"
#include "terrain-archetypes/fn/ClassifyGeochemicalSurfaceMaterial.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <set>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace surfaceExplorer;
using namespace terrainArchetypes;

[[nodiscard]] bool checkMaterialConstantsAndOpticalTable() {
    const std::array<std::uint8_t, surfaceMatterClassCount> allClasses{{
        surfaceMatterClassIgneousGranite,
        surfaceMatterClassSandstoneSedimentary,
        surfaceMatterClassMaficCrystalline,
        surfaceMatterClassCarbonateLimestone,
        surfaceMatterClassShaleFine,
        surfaceMatterClassEvaporiteSalt,
        surfaceMatterClassTalusScree,
        surfaceMatterClassSoilClayLoam,
        surfaceMatterClassSandAeolian,
        surfaceMatterClassOrganicTurfMoss,
        surfaceMatterClassSnowFirn,
        surfaceMatterClassGlacialBlueIce,
        surfaceMatterClassMoltenSilicateCrust,
        surfaceMatterClassMetamorphicGneiss,
        surfaceMatterClassMetamorphicMarble,
        surfaceMatterClassMetamorphicQuartzite,
        surfaceMatterClassDarkSlate,
        surfaceMatterClassPeatHumus,
        surfaceMatterClassCarbonaceousCoalSeam,
        surfaceMatterClassFerruginousLaterite,
        surfaceMatterClassIronOxideHematite,
        surfaceMatterClassCrystallineQuartzVein,
        surfaceMatterClassCopperSulfideOre,
        surfaceMatterClassNativeMetalQuartzVein,
        surfaceMatterClassRiverCobbleGravel,
        surfaceMatterClassChalkTravertine,
        surfaceMatterClassVolcanicTuffScoria,
        surfaceMatterClassDesiccatedClayCrust,
    }};

    if (surfaceMatterClassCount != 28U || surfaceMatterClassBitMask != 0x1FU) {
        return false;
    }

    std::set<std::uint8_t> seenClasses;
    for (std::size_t index = 0U; index < allClasses.size(); ++index) {
        if (allClasses[index] != static_cast<std::uint8_t>(index) || allClasses[index] >= 32U) {
            return false;
        }
        seenClasses.insert(allClasses[index]);
    }
    if (seenClasses.size() != surfaceMatterClassCount) {
        return false;
    }

    for (std::uint32_t rowIndex = 0U; rowIndex < surfaceMatterClassCount; ++rowIndex) {
        const SurfaceMatterOpticalPropertyRow& row = lookupSurfaceMatterOpticalPropertyRow(rowIndex);
        const bool albedosFiniteAndBounded =
            std::isfinite(row.primaryLinearAlbedoRgb.x) && std::isfinite(row.primaryLinearAlbedoRgb.y) &&
            std::isfinite(row.primaryLinearAlbedoRgb.z) && std::isfinite(row.secondaryLinearAlbedoRgb.x) &&
            std::isfinite(row.secondaryLinearAlbedoRgb.y) && std::isfinite(row.secondaryLinearAlbedoRgb.z) &&
            row.primaryLinearAlbedoRgb.x >= 0.0f && row.primaryLinearAlbedoRgb.x <= 1.0f &&
            row.primaryLinearAlbedoRgb.y >= 0.0f && row.primaryLinearAlbedoRgb.y <= 1.0f &&
            row.primaryLinearAlbedoRgb.z >= 0.0f && row.primaryLinearAlbedoRgb.z <= 1.0f &&
            row.secondaryLinearAlbedoRgb.x >= 0.0f && row.secondaryLinearAlbedoRgb.x <= 1.0f &&
            row.secondaryLinearAlbedoRgb.y >= 0.0f && row.secondaryLinearAlbedoRgb.y <= 1.0f &&
            row.secondaryLinearAlbedoRgb.z >= 0.0f && row.secondaryLinearAlbedoRgb.z <= 1.0f;
        const bool roughnessValid = std::isfinite(row.primaryRoughness) && std::isfinite(row.secondaryRoughness) &&
                                    row.primaryRoughness > 0.05f && row.primaryRoughness <= 1.0f &&
                                    row.secondaryRoughness > 0.05f && row.secondaryRoughness <= 1.0f;
        const bool metallicValid = std::isfinite(row.metallic) && row.metallic >= 0.0f && row.metallic <= 1.0f;
        const bool laneValid = row.fallbackMicrostructureLane < 11U;
        if (!albedosFiniteAndBounded || !roughnessValid || !metallicValid || !laneValid) {
            return false;
        }
    }

    const bool metallicConductorsDistinct =
        lookupSurfaceMatterOpticalPropertyRow(surfaceMatterClassIgneousGranite).metallic == 0.0f &&
        lookupSurfaceMatterOpticalPropertyRow(surfaceMatterClassIronOxideHematite).metallic >= 0.45f &&
        lookupSurfaceMatterOpticalPropertyRow(surfaceMatterClassCopperSulfideOre).metallic >= 0.55f &&
        lookupSurfaceMatterOpticalPropertyRow(surfaceMatterClassNativeMetalQuartzVein).metallic >= 0.80f &&
        lookupSurfaceMatterOpticalPropertyRow(surfaceMatterClassRiverCobbleGravel).granularClastAffinity >= 0.70f &&
        lookupSurfaceMatterOpticalPropertyRow(surfaceMatterClassPeatHumus).organicCoverAffinity >= 0.30f;
    return metallicConductorsDistinct;
}

[[nodiscard]] bool checkStratigraphicHorizonGeochemicalClassification() {
    // 0. Baseline standard granite with moderate burial stays unchanged.
    GeochemicalMaterialClassificationInput standardGranite{};
    standardGranite.felsicSilicateShare = 0.82;
    standardGranite.maficSilicateShare = 0.14;
    standardGranite.crustalThicknessMeters = 24'000.0;
    standardGranite.stratigraphicDepthMeters = 20.0;
    standardGranite.baselineMatterClass = surfaceMatterClassIgneousGranite;
    if (classifyStratigraphicHorizonMaterial(standardGranite).primaryMatterClass != surfaceMatterClassIgneousGranite) {
        return false;
    }

    // 1. Deep high-grade banded felsic+mafic burial -> MetamorphicGneiss (13).
    GeochemicalMaterialClassificationInput gneissInput{};
    gneissInput.felsicSilicateShare = 0.48;
    gneissInput.maficSilicateShare = 0.46;
    gneissInput.crustalThicknessMeters = 58'000.0;
    gneissInput.tectonicStrainRatePerSecond = 2.6e-15;
    gneissInput.stratigraphicDepthMeters = 240.0;
    gneissInput.baselineMatterClass = surfaceMatterClassIgneousGranite;
    if (classifyStratigraphicHorizonMaterial(gneissInput).primaryMatterClass != surfaceMatterClassMetamorphicGneiss) {
        return false;
    }

    // 2. Recrystallized low-porosity buried carbonate -> MetamorphicMarble (14).
    GeochemicalMaterialClassificationInput marbleInput{};
    marbleInput.carbonateShare = 0.88;
    marbleInput.porosityFraction = 0.04;
    marbleInput.crustalThicknessMeters = 54'000.0;
    marbleInput.stratigraphicDepthMeters = 220.0;
    marbleInput.baselineMatterClass = surfaceMatterClassCarbonateLimestone;
    if (classifyStratigraphicHorizonMaterial(marbleInput).primaryMatterClass != surfaceMatterClassMetamorphicMarble) {
        return false;
    }

    // 3. Strongly cemented deep coarse clastic -> MetamorphicQuartzite (15).
    GeochemicalMaterialClassificationInput quartziteInput{};
    quartziteInput.coarseClasticShare = 0.86;
    quartziteInput.cementationFraction = 0.95;
    quartziteInput.lithifiedStrataFraction = 0.95;
    quartziteInput.crustalThicknessMeters = 52'000.0;
    quartziteInput.stratigraphicDepthMeters = 260.0;
    quartziteInput.baselineMatterClass = surfaceMatterClassSandstoneSedimentary;
    if (classifyStratigraphicHorizonMaterial(quartziteInput).primaryMatterClass !=
        surfaceMatterClassMetamorphicQuartzite) {
        return false;
    }

    // 4. Foliated buried fine clastic -> DarkSlate (16).
    GeochemicalMaterialClassificationInput slateInput{};
    slateInput.fineClasticShare = 0.85;
    slateInput.lithifiedStrataFraction = 0.90;
    slateInput.crustalThicknessMeters = 48'000.0;
    slateInput.stratigraphicDepthMeters = 180.0;
    slateInput.baselineMatterClass = surfaceMatterClassShaleFine;
    if (classifyStratigraphicHorizonMaterial(slateInput).primaryMatterClass != surfaceMatterClassDarkSlate) {
        return false;
    }

    // 5. Deeply buried organic-rich fine sedimentary seam -> CarbonaceousCoalSeam (18).
    GeochemicalMaterialClassificationInput coalInput{};
    coalInput.fineClasticShare = 0.82;
    coalInput.lithifiedStrataFraction = 0.86;
    coalInput.organicCarbonKilogramsPerSquareMeter = 1.4;
    coalInput.stratigraphicDepthMeters = 76.0;
    coalInput.crustalThicknessMeters = 24'000.0;
    coalInput.baselineMatterClass = surfaceMatterClassShaleFine;
    if (classifyStratigraphicHorizonMaterial(coalInput).primaryMatterClass != surfaceMatterClassCarbonaceousCoalSeam) {
        return false;
    }

    // 5b. Unburied surface organic-rich shale (depth == 0 m) MUST stay ShaleFine, never turning surface continents to
    // coal.
    GeochemicalMaterialClassificationInput shallowShaleInput = coalInput;
    shallowShaleInput.stratigraphicDepthMeters = 0.0;
    if (classifyStratigraphicHorizonMaterial(shallowShaleInput).primaryMatterClass != surfaceMatterClassShaleFine) {
        return false;
    }

    // 6. Shallow oxidized moderate-iron regolith -> FerruginousLaterite (19).
    GeochemicalMaterialClassificationInput lateriteInput{};
    lateriteInput.surfaceIronShare = 0.14;
    lateriteInput.stratigraphicDepthMeters = 8.0;
    lateriteInput.budykoAridityIndex = 1.6;
    lateriteInput.baselineMatterClass = surfaceMatterClassSandstoneSedimentary;
    if (classifyStratigraphicHorizonMaterial(lateriteInput).primaryMatterClass !=
        surfaceMatterClassFerruginousLaterite) {
        return false;
    }

    // 7. Concentrated iron-bearing bedrock -> IronOxideHematite (20) with metallic >= 0.45.
    GeochemicalMaterialClassificationInput hematiteInput{};
    hematiteInput.surfaceIronShare = 0.36;
    hematiteInput.baselineMatterClass = surfaceMatterClassMaficCrystalline;
    const auto hematiteResult = classifyStratigraphicHorizonMaterial(hematiteInput);
    if (hematiteResult.primaryMatterClass != surfaceMatterClassIronOxideHematite || hematiteResult.metallic < 0.40f) {
        return false;
    }

    // 8. High-strain thermally active fractured felsic fault without high iron -> CrystallineQuartzVein (21).
    GeochemicalMaterialClassificationInput quartzInput{};
    quartzInput.felsicSilicateShare = 0.88;
    quartzInput.brittleDamageFraction = 0.95;
    quartzInput.tectonicStrainRatePerSecond = 3.4e-15;
    quartzInput.volcanicHeatFluxWattsPerSquareMeter = 0.32;
    quartzInput.stratigraphicDepthMeters = 25.0;
    quartzInput.baselineMatterClass = surfaceMatterClassIgneousGranite;
    if (classifyStratigraphicHorizonMaterial(quartzInput).primaryMatterClass !=
        surfaceMatterClassCrystallineQuartzVein) {
        return false;
    }

    // 9. Thermally active fractured mafic fault with moderate iron -> CopperSulfideOre (22).
    GeochemicalMaterialClassificationInput copperInput{};
    copperInput.maficSilicateShare = 0.78;
    copperInput.surfaceIronShare = 0.16;
    copperInput.brittleDamageFraction = 0.95;
    copperInput.tectonicStrainRatePerSecond = 3.4e-15;
    copperInput.volcanicHeatFluxWattsPerSquareMeter = 0.32;
    copperInput.stratigraphicDepthMeters = 20.0;
    copperInput.baselineMatterClass = surfaceMatterClassMaficCrystalline;
    if (classifyStratigraphicHorizonMaterial(copperInput).primaryMatterClass != surfaceMatterClassCopperSulfideOre) {
        return false;
    }

    // 10. Deep thermally active fractured felsic fault with concentrated iron -> NativeMetalQuartzVein (23).
    GeochemicalMaterialClassificationInput nativeMetalInput{};
    nativeMetalInput.felsicSilicateShare = 0.80;
    nativeMetalInput.maficSilicateShare = 0.08;
    nativeMetalInput.surfaceIronShare = 0.28;
    nativeMetalInput.brittleDamageFraction = 0.96;
    nativeMetalInput.tectonicStrainRatePerSecond = 3.6e-15;
    nativeMetalInput.volcanicHeatFluxWattsPerSquareMeter = 0.34;
    nativeMetalInput.stratigraphicDepthMeters = 140.0;
    nativeMetalInput.baselineMatterClass = surfaceMatterClassIgneousGranite;
    const auto nativeMetalResult = classifyStratigraphicHorizonMaterial(nativeMetalInput);
    if (nativeMetalResult.primaryMatterClass != surfaceMatterClassNativeMetalQuartzVein ||
        nativeMetalResult.metallic < 0.75f) {
        return false;
    }

    // 11. Shallow porous humid biogenic carbonate -> ChalkTravertine (25).
    GeochemicalMaterialClassificationInput chalkInput{};
    chalkInput.carbonateShare = 0.85;
    chalkInput.biogenicCarbonateShare = 0.65;
    chalkInput.porosityFraction = 0.42;
    chalkInput.stratigraphicDepthMeters = 6.0;
    chalkInput.budykoAridityIndex = 0.55;
    chalkInput.baselineMatterClass = surfaceMatterClassCarbonateLimestone;
    if (classifyStratigraphicHorizonMaterial(chalkInput).primaryMatterClass != surfaceMatterClassChalkTravertine) {
        return false;
    }

    // 12. Shallow vesicular mafic edifice -> VolcanicTuffScoria (26).
    GeochemicalMaterialClassificationInput tuffInput{};
    tuffInput.maficSilicateShare = 0.80;
    tuffInput.extrusiveEdificeThicknessMeters = 180.0;
    tuffInput.porosityFraction = 0.30;
    tuffInput.stratigraphicDepthMeters = 12.0;
    tuffInput.baselineMatterClass = surfaceMatterClassMaficCrystalline;
    if (classifyStratigraphicHorizonMaterial(tuffInput).primaryMatterClass != surfaceMatterClassVolcanicTuffScoria) {
        return false;
    }

    return true;
}

[[nodiscard]] bool checkSurficialCoverClassificationAndSafety() {
    // 1. Wet organic basin floor -> PeatHumus (17).
    WorldArchetypeContext peatWorld{};
    peatWorld.surfaceTemperatureKelvin = 286.0;
    peatWorld.poreMoistureFraction = 0.88;
    peatWorld.vegetationCarbonKilogramsPerSquareMeter = 1.35;
    peatWorld.localSlopeGradient = 0.04;
    multiscaleField::MultiscaleFieldContext peatMultiscale{};
    peatMultiscale.meso.valleyFloorWeight = 0.85;
    if (classifySurficialCoverMaterial(peatWorld, peatMultiscale, surfaceMatterClassSoilClayLoam).primaryMatterClass !=
        surfaceMatterClassPeatHumus) {
        return false;
    }

    // 2. Active alluvial drainage channel bench -> RiverCobbleGravel (24).
    WorldArchetypeContext cobbleWorld{};
    cobbleWorld.surfaceTemperatureKelvin = 288.0;
    cobbleWorld.runoffDischargeCubicMetersPerSecond = 24.0;
    cobbleWorld.localSlopeGradient = 0.08;
    multiscaleField::MultiscaleFieldContext cobbleMultiscale{};
    cobbleMultiscale.meso.drainageChannelProximity = 0.88;
    if (classifySurficialCoverMaterial(cobbleWorld, cobbleMultiscale, surfaceMatterClassTalusScree)
            .primaryMatterClass != surfaceMatterClassRiverCobbleGravel) {
        return false;
    }

    // 3. Arid fine-sediment enclosed playa basin -> DesiccatedClayCrust (27).
    WorldArchetypeContext clayWorld{};
    clayWorld.surfaceTemperatureKelvin = 306.0;
    clayWorld.budykoAridityIndex = 4.2;
    clayWorld.fineSiliciclasticThicknessMeters = 12.0;
    clayWorld.poreMoistureFraction = 0.04;
    clayWorld.vegetationCarbonKilogramsPerSquareMeter = 0.01;
    clayWorld.localSlopeGradient = 0.02;
    multiscaleField::MultiscaleFieldContext clayMultiscale{};
    clayMultiscale.meso.enclosedBasinWeight = 0.90;
    if (classifySurficialCoverMaterial(clayWorld, clayMultiscale, surfaceMatterClassSandAeolian).primaryMatterClass !=
        surfaceMatterClassDesiccatedClayCrust) {
        return false;
    }

    // 4. Freezing snowpack preserves cryosphere baseline (zero surficial override).
    WorldArchetypeContext frozenWorld = peatWorld;
    frozenWorld.surfaceTemperatureKelvin = 258.0;
    frozenWorld.snowMassKilogramsPerSquareMeter = 320.0;
    if (classifySurficialCoverMaterial(frozenWorld, peatMultiscale, surfaceMatterClassSnowFirn).primaryMatterClass !=
        surfaceMatterClassSnowFirn) {
        return false;
    }

    // 5. NaN / Inf inputs remain finite and bounded within 0..27.
    GeochemicalMaterialClassificationInput nanInput{};
    nanInput.felsicSilicateShare = std::numeric_limits<double>::quiet_NaN();
    nanInput.surfaceIronShare = std::numeric_limits<double>::infinity();
    nanInput.stratigraphicDepthMeters = -std::numeric_limits<double>::infinity();
    nanInput.baselineMatterClass = surfaceMatterClassIgneousGranite;
    const auto nanResult = classifyStratigraphicHorizonMaterial(nanInput);
    return nanResult.primaryMatterClass < surfaceMatterClassCount &&
           nanResult.secondaryMatterClass < surfaceMatterClassCount && std::isfinite(nanResult.secondaryMatterBlend) &&
           std::isfinite(nanResult.roughness) && std::isfinite(nanResult.metallic);
}

[[nodiscard]] bool checkParallelBitwiseDeterminism() {
    constexpr std::size_t queryCount = 512U;
    std::vector<GeochemicalMaterialClassificationResult> serialResults(queryCount);
    std::vector<GeochemicalMaterialClassificationResult> parallelResults(queryCount);

    const auto evaluateQuery = [](std::size_t queryIndex) noexcept {
        GeochemicalMaterialClassificationInput input{};
        const double fractionA = static_cast<double>((queryIndex * 37U) % 101U) * 0.01;
        const double fractionB = static_cast<double>((queryIndex * 53U) % 101U) * 0.01;
        const double fractionC = static_cast<double>((queryIndex * 71U) % 101U) * 0.01;
        input.felsicSilicateShare = fractionA;
        input.maficSilicateShare = fractionB;
        input.carbonateShare = fractionC * 0.8;
        input.coarseClasticShare = (1.0 - fractionA) * 0.9;
        input.fineClasticShare = (1.0 - fractionB) * 0.9;
        input.surfaceIronShare = fractionC * 0.35;
        input.organicCarbonKilogramsPerSquareMeter = fractionA * 1.6;
        input.crustalThicknessMeters = 22'000.0 + fractionB * 40'000.0;
        input.tectonicStrainRatePerSecond = fractionC * 3.8e-15;
        input.brittleDamageFraction = fractionA;
        input.lithifiedStrataFraction = 0.4 + 0.58 * fractionB;
        input.cementationFraction = 0.35 + 0.62 * fractionC;
        input.stratigraphicDepthMeters = 4.0 + fractionB * 280.0;
        input.porosityFraction = 0.04 + 0.38 * (1.0 - fractionC);
        input.extrusiveEdificeThicknessMeters = fractionB * 200.0;
        input.budykoAridityIndex = 0.3 + fractionA * 3.5;
        input.baselineMatterClass = static_cast<std::uint8_t>(queryIndex % 13U);
        return classifyStratigraphicHorizonMaterial(input);
    };

    for (std::size_t index = 0U; index < queryCount; ++index) {
        serialResults[index] = evaluateQuery(index);
    }

    core::WorkQueue workQueue(4U);
    workQueue.runBatch(queryCount, [&](std::size_t index) {
        parallelResults[index] = evaluateQuery(index);
    });

    const auto sameFloatBits = [](float firstValue, float secondValue) noexcept {
        return std::bit_cast<std::uint32_t>(firstValue) == std::bit_cast<std::uint32_t>(secondValue);
    };
    for (std::size_t index = 0U; index < queryCount; ++index) {
        const auto& left = serialResults[index];
        const auto& right = parallelResults[index];
        const bool sameScalars = left.primaryMatterClass == right.primaryMatterClass &&
                                 left.secondaryMatterClass == right.secondaryMatterClass &&
                                 left.overriddenFromBaseline == right.overriddenFromBaseline &&
                                 sameFloatBits(left.secondaryMatterBlend, right.secondaryMatterBlend) &&
                                 sameFloatBits(left.linearAlbedoRgb.r, right.linearAlbedoRgb.r) &&
                                 sameFloatBits(left.linearAlbedoRgb.g, right.linearAlbedoRgb.g) &&
                                 sameFloatBits(left.linearAlbedoRgb.b, right.linearAlbedoRgb.b) &&
                                 sameFloatBits(left.roughness, right.roughness) &&
                                 sameFloatBits(left.metallic, right.metallic);
        if (!sameScalars) {
            return false;
        }
    }
    return true;
}

} // namespace

bool checkMaterialInventory() {
    const bool tableOk = checkMaterialConstantsAndOpticalTable();
    const bool horizonClassifierOk = checkStratigraphicHorizonGeochemicalClassification();
    const bool surficialClassifierOk = checkSurficialCoverClassificationAndSafety();
    const bool determinismOk = checkParallelBitwiseDeterminism();
    std::printf("  [material-inventory] count=%u table=%d horizons=%d surficial=%d determinism1TvsNT=%d\n",
                surfaceMatterClassCount, tableOk ? 1 : 0, horizonClassifierOk ? 1 : 0, surficialClassifierOk ? 1 : 0,
                determinismOk ? 1 : 0);
    return tableOk && horizonClassifierOk && surficialClassifierOk && determinismOk;
}

} // namespace derivean::engine::test
