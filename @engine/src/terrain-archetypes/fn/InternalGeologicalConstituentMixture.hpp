#pragma once

#include "terrain-archetypes/constant/GeologicalVolumeStackConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalHorizon.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

using GeologicalConstituentMassArray = std::array<double, geologicalConstituentCount>;

// Evaluates uniform data-driven mechanical and optical horizon properties directly from conserved constituent masses.
[[nodiscard]] inline PreparedGeologicalHorizon evaluateHorizonFromConstituentMasses(
    const GeologicalConstituentMassArray& constituentMasses, double topDepthMeters, double thicknessMeters,
    double porosityFraction, double cementationFraction, double brittleDamageFraction, std::uint8_t sourceHorizonIndex,
    float basalUnconformitySharpness) noexcept {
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

    return PreparedGeologicalHorizon{
        .horizonTopDepthMeters = topDepthMeters,
        .thicknessMeters = std::max(thicknessMeters, geologicalStackMinimumHorizonThicknessMeters),
        .hardness = static_cast<float>(effectiveHardness),
        .brittleness = static_cast<float>(effectiveBrittleness),
        .linearAlbedoRgb = sanitizeLinearAlbedoRgb(weightedAlbedoRgb),
        .roughness = static_cast<float>(std::clamp(weightedRoughness, 0.10, 0.98)),
        .matterClass = geologicalConstituentPropertyTable[dominantConstituentIndex].volumetricMatterClass,
        .sourceHorizonIndex = sourceHorizonIndex,
        .basalUnconformitySharpness = std::clamp(basalUnconformitySharpness, 0.0f, 1.0f),
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
