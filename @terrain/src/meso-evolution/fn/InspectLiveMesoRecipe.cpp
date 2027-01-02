// Cohesive honest [I] live Meso operator inspection & @catalog matcher (336 lines): evaluates TRUE per-cell local
// operator weights from 128x128 bilinear operator-space maps (eliminating tile-mean guesses) and matches all 12
// canonical @catalog Meso specimens by local physical mechanism signature.
#include "meso-evolution/fn/InspectLiveMesoRecipe.hpp"

#include "meso-evolution/constant/MesoEvolutionRecipePresets.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "surface-inspection/constant/SurfaceInspectionConstants.hpp"

#include <algorithm>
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
constexpr double localInspectionActiveWeightThreshold = 0.02;

[[nodiscard]] SculptingWeightVector extractRecipeSculptingWeightVector(const MesoEvolutionRecipe& recipe) noexcept {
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

[[nodiscard]] SculptingWeightVector extractLocalSculptingWeightVector(
    const MesoEvolutionRecipe& recipe, const PlanetaryOperatorWeightsSample& localWeights) noexcept {
    const auto resolveWeight = [](float recipeWeight, float localWeight) noexcept -> double {
        return (recipeWeight > 0.0F) ? static_cast<double>(std::clamp(localWeight, 0.0F, 1.0F)) : 0.0;
    };
    const float localWeathering = std::max(localWeights.exfoliationWeight, localWeights.cryogenicOrMoraineWeight);
    return SculptingWeightVector{{
        resolveWeight(recipe.hydraulicErosionAndAlluvial.weight, localWeights.hydraulicWeight),
        resolveWeight(recipe.thermalTalus.weight, localWeights.talusWeight),
        resolveWeight(recipe.glacialTrough.weight, localWeights.glacialWeight),
        resolveWeight(recipe.aeolianTransport.weight, localWeights.aeolianWeight),
        resolveWeight(recipe.coastalAbrasionAndDrift.weight, localWeights.coastalWeight),
        resolveWeight(recipe.effusiveFlowAndTephra.weight, localWeights.effusiveWeight),
        resolveWeight(recipe.karstDissolution.weight, localWeights.solubleDissolutionWeight),
        resolveWeight(recipe.massWastingLandslide.weight, localWeights.massWastingWeight),
        resolveWeight(recipe.freezeThawAndExfoliation.weight, localWeathering),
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

[[nodiscard]] std::vector<engine::surfaceInspection::MesoOperatorInspection> buildActiveOperatorList(
    const MesoEvolutionRecipe& recipe, const SculptingWeightVector& sculptingWeights,
    const PlanetaryOperatorWeightsSample* localWeights) {
    using engine::surfaceInspection::MesoOperatorInspection;
    std::vector<MesoOperatorInspection> active;
    active.reserve(11U);
    const double minimumWeight = (localWeights != nullptr) ? localInspectionActiveWeightThreshold : 0.0;

    if (recipe.tectonicUpliftAndFault.weight > 0.0F) {
        const std::string detail =
            (localWeights != nullptr)
                ? std::format("dipAnchor={:.2f} impact={:.2f}", localWeights->structuralDipOrAnchorWeight,
                              recipe.impactBasinWeight)
                : std::format("uplift={:.0f}m fault={:.0f}m", recipe.tectonicUpliftAndFault.upliftAmplitudeMeters,
                              recipe.tectonicUpliftAndFault.faultThrowMeters);
        active.push_back(MesoOperatorInspection{
            .operatorName = "tectonicUplift",
            .weight = static_cast<double>(recipe.tectonicUpliftAndFault.weight),
            .iterationCount = 1U,
            .parameterSummary = detail,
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
    if (sculptingWeights[0U] > minimumWeight) {
        const std::string detail = (localWeights != nullptr)
                                       ? std::format("coarse={} fine={} fanTerrace={:.2f}",
                                                     recipe.hydraulicErosionAndAlluvial.coarseIterationCount,
                                                     recipe.hydraulicErosionAndAlluvial.fineIterationCount,
                                                     localWeights->piedmontFanAndTerraceWeight)
                                       : std::format("coarse={} fine={} rain={:.2f} inc={:.2f}",
                                                     recipe.hydraulicErosionAndAlluvial.coarseIterationCount,
                                                     recipe.hydraulicErosionAndAlluvial.fineIterationCount,
                                                     recipe.hydraulicErosionAndAlluvial.rainfallRate,
                                                     recipe.hydraulicErosionAndAlluvial.incisionCoefficient);
        active.push_back(MesoOperatorInspection{
            .operatorName = "hydraulicErosion",
            .weight = sculptingWeights[0U],
            .iterationCount = recipe.hydraulicErosionAndAlluvial.coarseIterationCount +
                              recipe.hydraulicErosionAndAlluvial.fineIterationCount,
            .parameterSummary = detail,
        });
    }
    if (sculptingWeights[1U] > minimumWeight) {
        active.push_back(MesoOperatorInspection{
            .operatorName = "thermalTalus",
            .weight = sculptingWeights[1U],
            .iterationCount = recipe.thermalTalus.iterationCount,
            .parameterSummary = std::format("repose={:.2f} diff={:.3f}", recipe.thermalTalus.reposeSlopeTangent,
                                            recipe.thermalTalus.diffusionRate),
        });
    }
    if (sculptingWeights[2U] > minimumWeight) {
        active.push_back(MesoOperatorInspection{
            .operatorName = "glacialTrough",
            .weight = sculptingWeights[2U],
            .iterationCount = recipe.glacialTrough.iterationCount,
            .parameterSummary = std::format("scour={:.2f} widen={:.2f}", recipe.glacialTrough.scourStrength,
                                            recipe.glacialTrough.troughWideningFactor),
        });
    }
    if (sculptingWeights[3U] > minimumWeight) {
        active.push_back(MesoOperatorInspection{
            .operatorName = "aeolianTransport",
            .weight = sculptingWeights[3U],
            .iterationCount = recipe.aeolianTransport.iterationCount,
            .parameterSummary = std::format("sand={:.1f}m wave={:.0f}m", recipe.aeolianTransport.sandSupplyMeters,
                                            recipe.aeolianTransport.duneWavelengthMeters),
        });
    }
    if (sculptingWeights[4U] > minimumWeight) {
        active.push_back(MesoOperatorInspection{
            .operatorName = "coastalAbrasion",
            .weight = sculptingWeights[4U],
            .iterationCount = recipe.coastalAbrasionAndDrift.iterationCount,
            .parameterSummary = std::format("wave={:.2f} drift={:.2f}", recipe.coastalAbrasionAndDrift.waveEnergy,
                                            recipe.coastalAbrasionAndDrift.longshoreDriftRate),
        });
    }
    if (sculptingWeights[5U] > minimumWeight) {
        active.push_back(MesoOperatorInspection{
            .operatorName = "effusiveFlow",
            .weight = sculptingWeights[5U],
            .iterationCount = recipe.effusiveFlowAndTephra.iterationCount,
            .parameterSummary =
                std::format("vol={:.2f} tephra={:.1f}m", recipe.effusiveFlowAndTephra.effusionVolumeRate,
                            recipe.effusiveFlowAndTephra.tephraFalloutDepthMeters),
        });
    }
    if (sculptingWeights[6U] > minimumWeight) {
        active.push_back(MesoOperatorInspection{
            .operatorName = "karstDissolution",
            .weight = sculptingWeights[6U],
            .iterationCount = recipe.karstDissolution.iterationCount,
            .parameterSummary = std::format("rate={:.2f} doline={:.1f}m", recipe.karstDissolution.dissolutionRate,
                                            recipe.karstDissolution.dolineCollapseDepthMeters),
        });
    }
    if (sculptingWeights[7U] > minimumWeight) {
        active.push_back(MesoOperatorInspection{
            .operatorName = "massWasting",
            .weight = sculptingWeights[7U],
            .iterationCount = recipe.massWastingLandslide.iterationCount,
            .parameterSummary =
                std::format("drop={:.1f}m mobility={:.2f}", recipe.massWastingLandslide.headscarpDropMeters,
                            recipe.massWastingLandslide.runoutMobilityFactor),
        });
    }
    if (sculptingWeights[8U] > minimumWeight) {
        const std::string detail =
            (localWeights != nullptr)
                ? std::format("exfol={:.2f} cryoMoraine={:.2f}", localWeights->exfoliationWeight,
                              localWeights->cryogenicOrMoraineWeight)
                : std::format("cryo={:.2f} exfol={:.2f}", recipe.freezeThawAndExfoliation.cryogenicScarpStrength,
                              recipe.freezeThawAndExfoliation.exfoliationSheetingStrength);
        active.push_back(MesoOperatorInspection{
            .operatorName = "freezeThawExfoliation",
            .weight = sculptingWeights[8U],
            .iterationCount = recipe.freezeThawAndExfoliation.iterationCount,
            .parameterSummary = detail,
        });
    }
    return active;
}

[[nodiscard]] MatchedCatalogMesoRecipe resolveNearestCatalogMatch(const MesoEvolutionRecipe& recipe,
                                                                  const SculptingWeightVector& queryWeights,
                                                                  const PlanetaryOperatorWeightsSample* localWeights,
                                                                  bool hasSubaerialEvolution) {
    if (!hasSubaerialEvolution) {
        return MatchedCatalogMesoRecipe{
            .recipeLabel = "submerged-seed-only",
            .nearestCatalogRecipeName = "coastal-abrasion-embayment",
            .catalogSpecimenIdentifier = "macro_coastal_headland",
            .similarity = 0.0,
        };
    }

    double bestScore = -1.0;
    double bestRawSimilarity = 0.0;
    const CatalogMesoPresetEntry* bestPreset = &catalogMesoPresetEntries[4U];
    for (const CatalogMesoPresetEntry& entry : catalogMesoPresetEntries) {
        const MesoEvolutionRecipe presetRecipe = resolveMesoEvolutionRecipePreset(entry.presetIndex);
        const double rawSimilarity =
            computeCosineSimilarity(queryWeights, extractRecipeSculptingWeightVector(presetRecipe));
        double score = rawSimilarity + (entry.presetIndex >= 4U ? 0.02 : 0.0);
        if (localWeights != nullptr) {
            if (entry.presetIndex == 4U) {
                score += 0.16 * static_cast<double>(localWeights->piedmontFanAndTerraceWeight);
            } else if (entry.presetIndex == 5U) {
                score += 0.22 * static_cast<double>(localWeights->coastalWeight);
            } else if (entry.presetIndex == 6U) {
                score += 0.22 * static_cast<double>(localWeights->aeolianWeight);
            } else if (entry.presetIndex == 7U) {
                score += 0.24 * static_cast<double>(localWeights->effusiveWeight);
            } else if (entry.presetIndex == 8U) {
                score += 0.24 * static_cast<double>(localWeights->solubleDissolutionWeight);
            } else if (entry.presetIndex == 9U) {
                score += 0.24 * static_cast<double>(localWeights->exfoliationWeight);
            } else if (entry.presetIndex == 10U) {
                score += 0.20 * static_cast<double>(localWeights->massWastingWeight) *
                         static_cast<double>(localWeights->structuralDipOrAnchorWeight);
            } else if (entry.presetIndex == 11U) {
                score += 0.14 * static_cast<double>(localWeights->talusWeight) *
                         (1.0 - static_cast<double>(localWeights->massWastingWeight));
            } else if (entry.presetIndex == 2U) {
                score += 0.16 * static_cast<double>(recipe.dipScarpAsymmetry) *
                         static_cast<double>(localWeights->structuralDipOrAnchorWeight);
            }
        }
        if (score > bestScore) {
            bestScore = score;
            bestRawSimilarity = rawSimilarity;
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
        .similarity = std::clamp(bestRawSimilarity, 0.0, 1.0),
    };
}

} // namespace

std::vector<engine::surfaceInspection::MesoOperatorInspection> summarizeActiveMesoOperators(
    const MesoEvolutionRecipe& recipe) {
    return buildActiveOperatorList(recipe, extractRecipeSculptingWeightVector(recipe), nullptr);
}

std::vector<engine::surfaceInspection::MesoOperatorInspection> summarizeActiveMesoOperatorsAtPoint(
    const MesoEvolutionRecipe& recipe, const PlanetaryOperatorWeightsSample& localWeights) {
    return buildActiveOperatorList(recipe, extractLocalSculptingWeightVector(recipe, localWeights), &localWeights);
}

MatchedCatalogMesoRecipe matchNearestCatalogMesoRecipe(const MesoEvolutionRecipe& recipe, bool hasSubaerialEvolution) {
    return resolveNearestCatalogMatch(recipe, extractRecipeSculptingWeightVector(recipe), nullptr,
                                      hasSubaerialEvolution);
}

MatchedCatalogMesoRecipe matchNearestCatalogMesoRecipeAtPoint(const MesoEvolutionRecipe& recipe,
                                                              const PlanetaryOperatorWeightsSample& localWeights,
                                                              bool hasSubaerialEvolution) {
    return resolveNearestCatalogMatch(recipe, extractLocalSculptingWeightVector(recipe, localWeights), &localWeights,
                                      hasSubaerialEvolution);
}

} // namespace derivean::terrain::meso_evolution
