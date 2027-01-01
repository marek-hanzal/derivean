#include "meso-evolution/fn/InspectLiveMesoRecipe.hpp"

#include "meso-evolution/constant/MesoEvolutionRecipePresets.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "surface-inspection/constant/SurfaceInspectionConstants.hpp"

#include <array>
#include <cmath>
#include <format>
#include <string_view>

namespace derivean::terrain::meso_evolution {
namespace {

// Parity guard between @engine Band B clipmap handoff radius and @terrain 9-ring clipmap ring 6 (384 m * 64 = 24,576
// m).
static_assert(static_cast<double>(sparseSdf::sparseSdfClipmapRingCellSpacingsMeters[6U]) *
                  (0.5 * static_cast<double>(sparseSdf::sparseSdfClipmapRingSide)) ==
              engine::surfaceInspection::surfaceInspectionBandBMaximumDistanceMeters);

using SculptingWeightVector = std::array<double, 9U>;

[[nodiscard]] SculptingWeightVector extractSculptingWeightVector(const MesoEvolutionRecipe& recipe) noexcept {
    return SculptingWeightVector{{
        static_cast<double>(recipe.hydraulicErosionAndAlluvial.weight),
        static_cast<double>(recipe.thermalTalus.weight),
        static_cast<double>(recipe.glacialTrough.weight),
        static_cast<double>(recipe.aeolianTransport.weight),
        static_cast<double>(recipe.coastalAbrasionAndDrift.weight),
        static_cast<double>(recipe.effusiveFlowAndTephra.weight),
        static_cast<double>(recipe.karstDissolution.weight),
        static_cast<double>(recipe.massWastingLandslide.weight),
        static_cast<double>(recipe.freezeThawAndExfoliation.weight),
    }};
}

[[nodiscard]] double computeCosineSimilarity(const SculptingWeightVector& first,
                                             const SculptingWeightVector& second) noexcept {
    double dotProduct = 0.0;
    double firstNormSquared = 0.0;
    double secondNormSquared = 0.0;
    for (std::size_t index = 0U; index < first.size(); ++index) {
        dotProduct += first[index] * second[index];
        firstNormSquared += first[index] * first[index];
        secondNormSquared += second[index] * second[index];
    }
    if (!(firstNormSquared > 1.0e-8) || !(secondNormSquared > 1.0e-8)) {
        return 0.0;
    }
    return std::clamp(dotProduct / std::sqrt(firstNormSquared * secondNormSquared), 0.0, 1.0);
}

struct CatalogMesoPresetEntry {
    std::uint32_t presetIndex = 0U;
    std::string_view recipeName;
    std::string_view specimenIdentifier;
};

inline constexpr std::array<CatalogMesoPresetEntry, 12U> catalogMesoPresetEntries{{
    {0U, "dendritic-crest", "macro_alpine_massif"},
    {1U, "diffusive-upland", "macro_eroded_highlands"},
    {2U, "stepped-block", "macro_faulted_tableland"},
    {3U, "concentric-rim-cone", "macro_caldera_cone"},
    {4U, "alluvial-basin", "macro_alluvial_basin"},
    {5U, "coastal-abrasion-embayment", "macro_coastal_headland"},
    {6U, "aeolian-saltation-erg", "macro_aeolian_dunes"},
    {7U, "effusive-fissure-landslide", "macro_effusive_fissure"},
    {8U, "soluble-towers-polje", "macro_soluble_towers"},
    {9U, "exfoliation-dome-frost-scarps", "macro_exfoliation_dome"},
    {10U, "fault-gorge-landslide", "macro_alpine_fault_gorge"},
    {11U, "rolling-foothills", "macro_rolling_foothills"},
}};

} // namespace

std::vector<engine::surfaceInspection::MesoOperatorInspection> summarizeActiveMesoOperators(
    const MesoEvolutionRecipe& recipe) {
    using engine::surfaceInspection::MesoOperatorInspection;
    std::vector<MesoOperatorInspection> active;
    active.reserve(11U);

    if (recipe.tectonicUpliftAndFault.weight > 0.0F) {
        active.push_back(MesoOperatorInspection{
            .operatorName = "tectonicUplift",
            .weight = static_cast<double>(recipe.tectonicUpliftAndFault.weight),
            .iterationCount = 1U,
            .parameterSummary =
                std::format("uplift={:.0f}m fault={:.0f}m", recipe.tectonicUpliftAndFault.upliftAmplitudeMeters,
                            recipe.tectonicUpliftAndFault.faultThrowMeters),
        });
    }
    if (recipe.bedrockStratigraphyHardness.weight > 0.0F) {
        active.push_back(MesoOperatorInspection{
            .operatorName = "bedrockStratigraphy",
            .weight = static_cast<double>(recipe.bedrockStratigraphyHardness.weight),
            .iterationCount = 1U,
            .parameterSummary = std::format("hard={:.2f} contrast={:.2f} thick={:.0f}m",
                                            recipe.bedrockStratigraphyHardness.baseHardness,
                                            recipe.bedrockStratigraphyHardness.strataContrast,
                                            recipe.bedrockStratigraphyHardness.strataThicknessMeters),
        });
    }
    if (recipe.hydraulicErosionAndAlluvial.weight > 0.0F) {
        active.push_back(MesoOperatorInspection{
            .operatorName = "hydraulicErosion",
            .weight = static_cast<double>(recipe.hydraulicErosionAndAlluvial.weight),
            .iterationCount = recipe.hydraulicErosionAndAlluvial.coarseIterationCount +
                              recipe.hydraulicErosionAndAlluvial.fineIterationCount,
            .parameterSummary = std::format(
                "coarse={} fine={} rain={:.2f} inc={:.2f}", recipe.hydraulicErosionAndAlluvial.coarseIterationCount,
                recipe.hydraulicErosionAndAlluvial.fineIterationCount, recipe.hydraulicErosionAndAlluvial.rainfallRate,
                recipe.hydraulicErosionAndAlluvial.incisionCoefficient),
        });
    }
    if (recipe.thermalTalus.weight > 0.0F) {
        active.push_back(MesoOperatorInspection{
            .operatorName = "thermalTalus",
            .weight = static_cast<double>(recipe.thermalTalus.weight),
            .iterationCount = recipe.thermalTalus.iterationCount,
            .parameterSummary = std::format("repose={:.2f} diff={:.3f}", recipe.thermalTalus.reposeSlopeTangent,
                                            recipe.thermalTalus.diffusionRate),
        });
    }
    if (recipe.glacialTrough.weight > 0.0F) {
        active.push_back(MesoOperatorInspection{
            .operatorName = "glacialTrough",
            .weight = static_cast<double>(recipe.glacialTrough.weight),
            .iterationCount = recipe.glacialTrough.iterationCount,
            .parameterSummary = std::format("scour={:.2f} widen={:.2f}", recipe.glacialTrough.scourStrength,
                                            recipe.glacialTrough.troughWideningFactor),
        });
    }
    if (recipe.aeolianTransport.weight > 0.0F) {
        active.push_back(MesoOperatorInspection{
            .operatorName = "aeolianTransport",
            .weight = static_cast<double>(recipe.aeolianTransport.weight),
            .iterationCount = recipe.aeolianTransport.iterationCount,
            .parameterSummary = std::format("sand={:.1f}m wave={:.0f}m", recipe.aeolianTransport.sandSupplyMeters,
                                            recipe.aeolianTransport.duneWavelengthMeters),
        });
    }
    if (recipe.coastalAbrasionAndDrift.weight > 0.0F) {
        active.push_back(MesoOperatorInspection{
            .operatorName = "coastalAbrasion",
            .weight = static_cast<double>(recipe.coastalAbrasionAndDrift.weight),
            .iterationCount = recipe.coastalAbrasionAndDrift.iterationCount,
            .parameterSummary = std::format("wave={:.2f} drift={:.2f}", recipe.coastalAbrasionAndDrift.waveEnergy,
                                            recipe.coastalAbrasionAndDrift.longshoreDriftRate),
        });
    }
    if (recipe.effusiveFlowAndTephra.weight > 0.0F) {
        active.push_back(MesoOperatorInspection{
            .operatorName = "effusiveFlow",
            .weight = static_cast<double>(recipe.effusiveFlowAndTephra.weight),
            .iterationCount = recipe.effusiveFlowAndTephra.iterationCount,
            .parameterSummary =
                std::format("vol={:.2f} tephra={:.1f}m", recipe.effusiveFlowAndTephra.effusionVolumeRate,
                            recipe.effusiveFlowAndTephra.tephraFalloutDepthMeters),
        });
    }
    if (recipe.karstDissolution.weight > 0.0F) {
        active.push_back(MesoOperatorInspection{
            .operatorName = "karstDissolution",
            .weight = static_cast<double>(recipe.karstDissolution.weight),
            .iterationCount = recipe.karstDissolution.iterationCount,
            .parameterSummary = std::format("rate={:.2f} doline={:.1f}m", recipe.karstDissolution.dissolutionRate,
                                            recipe.karstDissolution.dolineCollapseDepthMeters),
        });
    }
    if (recipe.massWastingLandslide.weight > 0.0F) {
        active.push_back(MesoOperatorInspection{
            .operatorName = "massWasting",
            .weight = static_cast<double>(recipe.massWastingLandslide.weight),
            .iterationCount = recipe.massWastingLandslide.iterationCount,
            .parameterSummary =
                std::format("drop={:.1f}m mobility={:.2f}", recipe.massWastingLandslide.headscarpDropMeters,
                            recipe.massWastingLandslide.runoutMobilityFactor),
        });
    }
    if (recipe.freezeThawAndExfoliation.weight > 0.0F) {
        active.push_back(MesoOperatorInspection{
            .operatorName = "freezeThawExfoliation",
            .weight = static_cast<double>(recipe.freezeThawAndExfoliation.weight),
            .iterationCount = recipe.freezeThawAndExfoliation.iterationCount,
            .parameterSummary =
                std::format("cryo={:.2f} exfol={:.2f}", recipe.freezeThawAndExfoliation.cryogenicScarpStrength,
                            recipe.freezeThawAndExfoliation.exfoliationSheetingStrength),
        });
    }
    return active;
}

MatchedCatalogMesoRecipe matchNearestCatalogMesoRecipe(const MesoEvolutionRecipe& recipe, bool hasSubaerialEvolution) {
    if (!hasSubaerialEvolution) {
        return MatchedCatalogMesoRecipe{
            .recipeLabel = "submerged-seed-only",
            .nearestCatalogRecipeName = "coastal-abrasion-embayment",
            .catalogSpecimenIdentifier = "macro_coastal_headland",
            .similarity = 0.0,
        };
    }

    const SculptingWeightVector queryWeights = extractSculptingWeightVector(recipe);
    double bestSimilarity = -1.0;
    const CatalogMesoPresetEntry* bestPreset = &catalogMesoPresetEntries[4U];
    for (const CatalogMesoPresetEntry& entry : catalogMesoPresetEntries) {
        const MesoEvolutionRecipe presetRecipe = resolveMesoEvolutionRecipePreset(entry.presetIndex);
        double similarity = computeCosineSimilarity(queryWeights, extractSculptingWeightVector(presetRecipe));
        // Prefer pure data-driven general presets (4..11) over legacy external-seed regime presets (0..3) on close
        // ties.
        if (entry.presetIndex >= 4U) {
            similarity += 0.02;
        }
        if (similarity > bestSimilarity) {
            bestSimilarity = similarity;
            bestPreset = &entry;
        }
    }

    std::string primaryDriver = "planetary-meso";
    double maximumSculptingWeight = 0.0;
    const std::array<std::pair<std::string_view, double>, 9U> namedDrivers{{
        {"hydraulic", queryWeights[0U]},
        {"talus", queryWeights[1U]},
        {"glacial", queryWeights[2U]},
        {"aeolian", queryWeights[3U]},
        {"coastal", queryWeights[4U]},
        {"effusive", queryWeights[5U]},
        {"karst", queryWeights[6U]},
        {"landslide", queryWeights[7U]},
        {"cryo-exfol", queryWeights[8U]},
    }};
    for (const auto& [label, weight] : namedDrivers) {
        if (weight > maximumSculptingWeight) {
            maximumSculptingWeight = weight;
            primaryDriver = std::format("planetary-{}", label);
        }
    }

    return MatchedCatalogMesoRecipe{
        .recipeLabel = std::move(primaryDriver),
        .nearestCatalogRecipeName = std::string(bestPreset->recipeName),
        .catalogSpecimenIdentifier = std::string(bestPreset->specimenIdentifier),
        .similarity = std::clamp(bestSimilarity - (bestPreset->presetIndex >= 4U ? 0.02 : 0.0), 0.0, 1.0),
    };
}

} // namespace derivean::terrain::meso_evolution
