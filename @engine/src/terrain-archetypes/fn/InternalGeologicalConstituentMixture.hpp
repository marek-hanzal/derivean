#pragma once

#include "terrain-archetypes/constant/GeologicalVolumeStackConstants.hpp"
#include "terrain-archetypes/fn/ClassifyGeochemicalSurfaceMaterial.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalHorizon.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

using GeologicalConstituentMassArray = std::array<double, geologicalConstituentCount>;

// Evaluates uniform data-driven mechanical and optical horizon properties directly from conserved constituent masses
// and optional planetary burial/geochemical context (zero hardcoded per-material conditionals).
[[nodiscard]] inline PreparedGeologicalHorizon evaluateHorizonFromConstituentMasses(
    const GeologicalConstituentMassArray& constituentMasses, double topDepthMeters, double thicknessMeters,
    double porosityFraction, double cementationFraction, double brittleDamageFraction, std::uint8_t sourceHorizonIndex,
    float basalUnconformitySharpness, const WorldArchetypeContext* worldContext = nullptr) noexcept {
    double totalMass = 0.0;
    double highestMass = -1.0;
    std::size_t dominantConstituentIndex = geologicalConstituentIndexCrystallineMafic;
    for (std::size_t constituentIndex = 0U; constituentIndex < geologicalConstituentCount; ++constituentIndex) {
        const double nonNegativeMass = sanitizeNonNegativeDouble(constituentMasses[constituentIndex]);
        totalMass += nonNegativeMass;
        if (nonNegativeMass > highestMass) {
            highestMass = nonNegativeMass;
            dominantConstituentIndex = constituentIndex;
        }
    }

    if (!(totalMass > 1.0e-12)) {
        const auto& fallbackRow = geologicalConstituentPropertyTable[geologicalConstituentIndexCrystallineMafic];
        return PreparedGeologicalHorizon{
            .horizonTopDepthMeters = topDepthMeters,
            .thicknessMeters = std::max(thicknessMeters, geologicalStackMinimumHorizonThicknessMeters),
            .hardness = fallbackRow.intrinsicHardness,
            .brittleness = fallbackRow.intrinsicBrittleness,
            .linearAlbedoRgb = fallbackRow.linearAlbedoRgb,
            .roughness = fallbackRow.roughness,
            .matterClass = fallbackRow.volumetricMatterClass,
            .sourceHorizonIndex = sourceHorizonIndex,
            .basalUnconformitySharpness = basalUnconformitySharpness,
        };
    }

    const double inverseTotalMass = 1.0 / totalMass;
    double weightedHardness = 0.0;
    double weightedBrittleness = 0.0;
    double weightedRoughness = 0.0;
    glm::vec3 weightedAlbedoRgb{0.0f, 0.0f, 0.0f};
    for (std::size_t constituentIndex = 0U; constituentIndex < geologicalConstituentCount; ++constituentIndex) {
        const double weight = sanitizeNonNegativeDouble(constituentMasses[constituentIndex]) * inverseTotalMass;
        const auto& row = geologicalConstituentPropertyTable[constituentIndex];
        weightedHardness += weight * static_cast<double>(row.intrinsicHardness);
        weightedBrittleness += weight * static_cast<double>(row.intrinsicBrittleness);
        weightedRoughness += weight * static_cast<double>(row.roughness);
        weightedAlbedoRgb += row.linearAlbedoRgb * static_cast<float>(weight);
    }

    const double crystallineMass =
        sanitizeNonNegativeDouble(constituentMasses[geologicalConstituentIndexCrystallineMafic]) +
        sanitizeNonNegativeDouble(constituentMasses[geologicalConstituentIndexCrystallineFelsic]) +
        sanitizeNonNegativeDouble(constituentMasses[geologicalConstituentIndexSurfaceIron]);
    const double crystallineShare = std::clamp(crystallineMass * inverseTotalMass, 0.0, 1.0);
    const double clampedPorosity = std::clamp(sanitizeFiniteDouble(porosityFraction, 0.0), 0.0, 0.80);
    const double clampedCementation = sanitizeClampedUnitDouble(cementationFraction);
    const double clampedDamage = sanitizeClampedUnitDouble(brittleDamageFraction);
    const double effectiveConsolidation = crystallineShare + (1.0 - crystallineShare) * clampedCementation;

    const double effectiveHardness = std::clamp(weightedHardness * (0.45 + 0.55 * effectiveConsolidation) *
                                                    (1.0 - 0.55 * clampedPorosity) * (1.0 - 0.35 * clampedDamage),
                                                0.05, 0.98);
    const double effectiveBrittleness =
        std::clamp(weightedBrittleness * (0.35 + 0.65 * effectiveConsolidation) + 0.25 * clampedDamage, 0.02, 0.98);

    std::uint8_t resolvedMatterClass =
        geologicalConstituentPropertyTable[dominantConstituentIndex].volumetricMatterClass;
    glm::vec3 resolvedAlbedoRgb = sanitizeLinearAlbedoRgb(weightedAlbedoRgb);
    float resolvedRoughness = static_cast<float>(std::clamp(weightedRoughness, 0.10, 0.98));
    if (worldContext != nullptr) {
        const GeochemicalMaterialClassificationInput classificationInput{
            .maficSilicateShare =
                sanitizeNonNegativeDouble(constituentMasses[geologicalConstituentIndexCrystallineMafic]) *
                inverseTotalMass,
            .felsicSilicateShare =
                sanitizeNonNegativeDouble(constituentMasses[geologicalConstituentIndexCrystallineFelsic]) *
                inverseTotalMass,
            .coarseClasticShare =
                sanitizeNonNegativeDouble(constituentMasses[geologicalConstituentIndexCoarseClastic]) *
                inverseTotalMass,
            .fineClasticShare =
                sanitizeNonNegativeDouble(constituentMasses[geologicalConstituentIndexFineClastic]) * inverseTotalMass,
            .carbonateShare =
                sanitizeNonNegativeDouble(constituentMasses[geologicalConstituentIndexCarbonate]) * inverseTotalMass,
            .biogenicCarbonateShare = sanitizeClampedUnitDouble(worldContext->biogenicCarbonateFraction),
            .evaporiteShare =
                sanitizeNonNegativeDouble(constituentMasses[geologicalConstituentIndexEvaporite]) * inverseTotalMass,
            .surfaceIronShare = std::max(
                sanitizeNonNegativeDouble(constituentMasses[geologicalConstituentIndexSurfaceIron]) * inverseTotalMass,
                sanitizeClampedUnitDouble(worldContext->surfaceIronFraction)),
            .organicCarbonKilogramsPerSquareMeter =
                sanitizeNonNegativeDouble(worldContext->vegetationCarbonKilogramsPerSquareMeter),
            .waterDepthMeters = sanitizeNonNegativeDouble(worldContext->waterDepthMeters),
            .poreMoistureFraction = sanitizeClampedUnitDouble(worldContext->poreMoistureFraction),
            .surfaceTemperatureKelvin = sanitizeFiniteDouble(worldContext->surfaceTemperatureKelvin, 288.15),
            .crustalThicknessMeters = sanitizeNonNegativeDouble(worldContext->crustalTotalThicknessMeters),
            .tectonicStrainRatePerSecond = sanitizeNonNegativeDouble(worldContext->strainRatePerSecond),
            .brittleDamageFraction = std::max(clampedDamage, sanitizeClampedUnitDouble(worldContext->brittleDamage)),
            .sedimentThicknessMeters = sanitizeNonNegativeDouble(worldContext->coarseSiliciclasticThicknessMeters) +
                                       sanitizeNonNegativeDouble(worldContext->fineSiliciclasticThicknessMeters) +
                                       sanitizeNonNegativeDouble(worldContext->carbonateThicknessMeters) +
                                       sanitizeNonNegativeDouble(worldContext->evaporiteThicknessMeters),
            .lithifiedStrataFraction = sanitizeClampedUnitDouble(worldContext->sedimentLithificationFraction),
            .volcanicHeatFluxWattsPerSquareMeter =
                sanitizeNonNegativeDouble(worldContext->liveThermalFluxWattsPerSquareMeter),
            .extrusiveEdificeThicknessMeters = sanitizeNonNegativeDouble(worldContext->extrusiveEdificeThicknessMeters),
            .budykoAridityIndex = sanitizeNonNegativeDouble(worldContext->budykoAridityIndex),
            .runoffDischargeCubicMetersPerSecond =
                sanitizeNonNegativeDouble(worldContext->runoffDischargeCubicMetersPerSecond),
            .localSlopeGradient = sanitizeNonNegativeDouble(worldContext->localSlopeGradient),
            .soilThicknessMeters = sanitizeNonNegativeDouble(worldContext->soilThicknessMeters),
            .stratigraphicDepthMeters = sanitizeNonNegativeDouble(topDepthMeters),
            .porosityFraction = clampedPorosity,
            .cementationFraction = clampedCementation,
            .baselineMatterClass = resolvedMatterClass,
        };
        const GeochemicalMaterialClassificationResult classified =
            classifyStratigraphicHorizonMaterial(classificationInput);
        if (classified.overriddenFromBaseline) {
            resolvedMatterClass = classified.primaryMatterClass;
            resolvedAlbedoRgb = sanitizeLinearAlbedoRgb(glm::mix(resolvedAlbedoRgb, classified.linearAlbedoRgb, 0.72f));
            resolvedRoughness = std::clamp(std::lerp(resolvedRoughness, classified.roughness, 0.72f), 0.10f, 0.98f);
        }
    }

    return PreparedGeologicalHorizon{
        .horizonTopDepthMeters = topDepthMeters,
        .thicknessMeters = std::max(thicknessMeters, geologicalStackMinimumHorizonThicknessMeters),
        .hardness = static_cast<float>(effectiveHardness),
        .brittleness = static_cast<float>(effectiveBrittleness),
        .linearAlbedoRgb = resolvedAlbedoRgb,
        .roughness = resolvedRoughness,
        .matterClass = resolvedMatterClass,
        .sourceHorizonIndex = sourceHorizonIndex,
        .basalUnconformitySharpness = std::clamp(basalUnconformitySharpness, 0.0f, 1.0f),
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
