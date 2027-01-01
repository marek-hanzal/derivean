#pragma once

#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "terrain-archetypes/constant/GeologicalVolumeStackConstants.hpp"
#include "terrain-archetypes/constant/InternalGeologicalCyclicityTables.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalConstituentMixture.hpp"
#include "terrain-archetypes/schema/SharedColumnHorizonProfile.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>

namespace derivean::engine::terrainArchetypes::detail {

inline void appendPreparedHorizonBounded(SharedColumnHorizonProfile& profileOut,
                                         const PreparedGeologicalHorizon& horizon) noexcept {
    if (profileOut.horizonCount >= maximumPreparedGeologicalHorizons) {
        return;
    }
    profileOut.horizons[profileOut.horizonCount] = horizon;
    ++profileOut.horizonCount;
}

// Populates conserved alternating sedimentary cycles + crystalline basement (with metamorphic banding when crystalline
// rock dominates) strictly from column constituent thicknesses and oxidation climate (Kokaly et al. 2017; Rye &
// Holland 1998; docs/credits.md).
inline void populateConservedCyclicFallbackHorizons(const WorldArchetypeContext& worldContext,
                                                    SharedColumnHorizonProfile& profileOut) noexcept {
    const double evaporiteMeters = sanitizeNonNegativeDouble(worldContext.evaporiteThicknessMeters);
    const double carbonateMeters = sanitizeNonNegativeDouble(worldContext.carbonateThicknessMeters);
    const double coarseMeters = sanitizeNonNegativeDouble(worldContext.coarseSiliciclasticThicknessMeters);
    const double fineMeters = sanitizeNonNegativeDouble(worldContext.fineSiliciclasticThicknessMeters);
    const double totalSedimentMeters = evaporiteMeters + carbonateMeters + coarseMeters + fineMeters;
    const double lithification = sanitizeClampedUnitDouble(worldContext.sedimentLithificationFraction);
    const double damage = sanitizeClampedUnitDouble(worldContext.brittleDamage);
    const double aridityOxidation = std::clamp(
        0.35 + 0.65 * evaluateHermiteSmoothStep(0.75, 2.4, sanitizeFiniteDouble(worldContext.budykoAridityIndex, 1.2)),
        0.25, 1.0);

    double currentDepthMeters = 0.0;
    std::uint8_t syntheticIndex = 0U;

    const auto emitPartitionedRows = [&](const auto& partitionRows) noexcept {
        for (const SedimentaryCyclePartitionRow& row : partitionRows) {
            const double layerCoarseMeters = coarseMeters * row.coarseShare;
            const double layerFineMeters = fineMeters * row.fineShare;
            const double layerCarbonateMeters = carbonateMeters * row.carbonateShare;
            const double layerEvaporiteMeters = evaporiteMeters * row.evaporiteShare;
            const double layerThicknessMeters =
                layerCoarseMeters + layerFineMeters + layerCarbonateMeters + layerEvaporiteMeters;
            if (!(layerThicknessMeters >= geologicalStackMinimumHorizonThicknessMeters) ||
                profileOut.horizonCount + 1U >= maximumPreparedGeologicalHorizons) {
                continue;
            }
            GeologicalConstituentMassArray masses{};
            masses[geologicalConstituentIndexCoarseClastic] =
                layerCoarseMeters * geologicalConstituentPropertyTable[geologicalConstituentIndexCoarseClastic]
                                        .grainDensityKilogramsPerCubicMeter;
            masses[geologicalConstituentIndexFineClastic] =
                layerFineMeters * geologicalConstituentPropertyTable[geologicalConstituentIndexFineClastic]
                                      .grainDensityKilogramsPerCubicMeter;
            masses[geologicalConstituentIndexCarbonate] =
                layerCarbonateMeters * geologicalConstituentPropertyTable[geologicalConstituentIndexCarbonate]
                                           .grainDensityKilogramsPerCubicMeter;
            masses[geologicalConstituentIndexEvaporite] =
                layerEvaporiteMeters * geologicalConstituentPropertyTable[geologicalConstituentIndexEvaporite]
                                           .grainDensityKilogramsPerCubicMeter;
            const double fineFraction = layerFineMeters / layerThicknessMeters;
            const double basePorosity =
                std::clamp((0.28 + 0.14 * fineFraction) * (1.0 - 0.62 * lithification) + row.porosityBias, 0.02, 0.55);
            const double layerCementation = std::clamp(lithification * (1.0 - 0.45 * fineFraction), 0.12, 0.98);
            PreparedGeologicalHorizon horizon = evaluateHorizonFromConstituentMasses(
                masses, currentDepthMeters, layerThicknessMeters, basePorosity, layerCementation, damage,
                syntheticIndex, row.unconformitySharpness, &worldContext);
            // Hematite/goethite aridity oxidation tinting on subaerial siliciclastic/carbonate horizons (Rye & Holland
            // 1998; Kokaly et al. 2017): warm sunlit buff caprock -> oxidized redbed terracotta -> crimson precipice.
            if (row.oxidationTintWeight > 1.0e-3f) {
                const glm::vec3 oxidizedTargetRgb = row.carbonateShare > 0.25
                                                        ? glm::mix(surfaceExplorer::ironOxideHematiteBandAlbedoRgb,
                                                                   surfaceExplorer::redbedSandstoneAlbedoRgb, 0.50f)
                                                        : glm::mix(surfaceExplorer::aridSandstoneOchreAlbedoRgb,
                                                                   surfaceExplorer::redbedSandstoneAlbedoRgb, 0.62f);
                const float tintBlend = static_cast<float>(
                    std::clamp(static_cast<double>(row.oxidationTintWeight) * aridityOxidation * 0.25, 0.0, 0.25));
                horizon.linearAlbedoRgb =
                    sanitizeLinearAlbedoRgb(glm::mix(horizon.linearAlbedoRgb, oxidizedTargetRgb, tintBlend));
            }
            // Keep arid mixed-sediment caprock sunlit buff sandstone/limestone rather than pure chalk white.
            if (syntheticIndex == 0U && layerCarbonateMeters > 0.0 && layerCoarseMeters > 0.0) {
                horizon.linearAlbedoRgb = sanitizeLinearAlbedoRgb(
                    glm::mix(horizon.linearAlbedoRgb, surfaceExplorer::buffQuartzSandstoneAlbedoRgb * 0.86f, 0.52f));
            }
            appendPreparedHorizonBounded(profileOut, horizon);
            currentDepthMeters += layerThicknessMeters;
            ++syntheticIndex;
        }
    };

    const bool useMixedCyclicStratigraphy = totalSedimentMeters >= 45.0 && lithification >= 0.45 && fineMeters >= 45.0;
    const bool useCoarseDominatedCyclicStratigraphy =
        !useMixedCyclicStratigraphy && totalSedimentMeters >= 45.0 && lithification >= 0.45 && coarseMeters >= 40.0;
    const bool useCarbonateDominatedCyclicStratigraphy =
        !useMixedCyclicStratigraphy && !useCoarseDominatedCyclicStratigraphy && totalSedimentMeters >= 45.0 &&
        lithification >= 0.45 && carbonateMeters >= 60.0;

    if (useMixedCyclicStratigraphy) {
        emitPartitionedRows(mixedSedimentaryCyclePartitions);
    } else if (useCoarseDominatedCyclicStratigraphy) {
        emitPartitionedRows(coarseClasticDominatedCyclePartitions);
    } else if (useCarbonateDominatedCyclicStratigraphy) {
        emitPartitionedRows(carbonateDominatedCyclePartitions);
    } else {
        const auto appendSingleConstituentLayer = [&](std::size_t constituentIndex, double thicknessMeters,
                                                      double porosityFraction, double cementationFraction) noexcept {
            // Skip sub-meter trace cover over thick crystalline basement when total sediment cover is negligible.
            const double effectiveMinimumMeters =
                totalSedimentMeters < 2.0 ? 1.5 : geologicalStackMinimumHorizonThicknessMeters;
            if (!(thicknessMeters >= effectiveMinimumMeters) ||
                profileOut.horizonCount >= maximumPreparedGeologicalHorizons) {
                return;
            }
            GeologicalConstituentMassArray masses{};
            masses[constituentIndex] =
                thicknessMeters *
                geologicalConstituentPropertyTable[constituentIndex].grainDensityKilogramsPerCubicMeter;
            appendPreparedHorizonBounded(
                profileOut, evaluateHorizonFromConstituentMasses(masses, currentDepthMeters, thicknessMeters,
                                                                 porosityFraction, cementationFraction, damage,
                                                                 syntheticIndex, 0.25f, &worldContext));
            currentDepthMeters += thicknessMeters;
            ++syntheticIndex;
        };
        appendSingleConstituentLayer(geologicalConstituentIndexEvaporite, evaporiteMeters, 0.05,
                                     std::max(0.5, lithification));
        appendSingleConstituentLayer(geologicalConstituentIndexCarbonate, carbonateMeters,
                                     0.30 * (1.0 - 0.65 * lithification), lithification);
        appendSingleConstituentLayer(geologicalConstituentIndexCoarseClastic, coarseMeters,
                                     0.32 * (1.0 - 0.65 * lithification), lithification);
        appendSingleConstituentLayer(geologicalConstituentIndexFineClastic, fineMeters,
                                     0.40 * (1.0 - 0.65 * lithification), lithification);
    }

    const double maficShare = sanitizeClampedUnitDouble(worldContext.basaltFraction);
    const double felsicShare = sanitizeClampedUnitDouble(worldContext.felsicFraction);
    const double carbonateBasementShare = sanitizeClampedUnitDouble(worldContext.carbonateFraction);
    const double basementWeightSum = maficShare + felsicShare;
    const double normalizedMafic = basementWeightSum > 1.0e-6 ? (maficShare / basementWeightSum) : 0.60;
    const double normalizedFelsic = basementWeightSum > 1.0e-6 ? (felsicShare / basementWeightSum) : 0.40;
    const double basementThicknessMeters =
        std::max(geologicalStackDefaultBasementThicknessMeters,
                 sanitizeNonNegativeDouble(worldContext.crustalTotalThicknessMeters) +
                     sanitizeNonNegativeDouble(worldContext.extrusiveEdificeThicknessMeters));

    // When crystalline rock is exposed at the surface (e.g. thickened deformed orogenic belts), partition the upper
    // ~1,040 m into 12 uneven alternating metamorphic gneiss/amphibolite/carbonate-nappe slabs conserving exact column
    // ratios so steep 48 deg dipping strata (///\\) read crisply across full mountain walls.
    if (totalSedimentMeters < 2.0 && profileOut.horizonCount == 0U &&
        profileOut.horizonCount + 12U < maximumPreparedGeologicalHorizons) {
        const std::array<double, 12U> bandThicknessMeters{
            {72.0, 96.0, 64.0, 112.0, 78.0, 92.0, 68.0, 108.0, 82.0, 98.0, 74.0, 96.0}};
        const std::array<double, 12U> maficBiasFactor{
            {1.35, 0.55, 1.42, 0.52, 1.32, 0.58, 1.38, 0.54, 1.34, 0.56, 1.40, 0.54}};
        const std::array<double, 12U> porosityValues{
            {0.05, 0.01, 0.06, 0.01, 0.04, 0.01, 0.05, 0.01, 0.04, 0.01, 0.05, 0.01}};
        double allocatedBasementMeters = 0.0;
        for (std::size_t bandIndex = 0U; bandIndex < bandThicknessMeters.size(); ++bandIndex) {
            const double bandMafic = std::clamp(normalizedMafic * maficBiasFactor[bandIndex], 0.05, 0.95);
            const double bandFelsic = 1.0 - bandMafic;
            const double bandCarbonate = carbonateBasementShare > 0.20 ? carbonateBasementShare : 0.0;
            GeologicalConstituentMassArray bandMasses{};
            bandMasses[geologicalConstituentIndexCrystallineMafic] =
                bandMafic * (1.0 - bandCarbonate) * bandThicknessMeters[bandIndex];
            bandMasses[geologicalConstituentIndexCrystallineFelsic] =
                bandFelsic * (1.0 - bandCarbonate) * bandThicknessMeters[bandIndex];
            bandMasses[geologicalConstituentIndexCarbonate] = bandCarbonate * bandThicknessMeters[bandIndex];
            PreparedGeologicalHorizon bandHorizon = evaluateHorizonFromConstituentMasses(
                bandMasses, currentDepthMeters, bandThicknessMeters[bandIndex], porosityValues[bandIndex], 1.0, damage,
                syntheticIndex, 0.78f, &worldContext);
            // Alternate darker fractured biotite-gneiss/schist shear bands against pale crystalline dolomitic slabs.
            if ((bandIndex & 1U) == 0U && carbonateBasementShare <= 0.35) {
                bandHorizon.linearAlbedoRgb = sanitizeLinearAlbedoRgb(
                    glm::mix(bandHorizon.linearAlbedoRgb, surfaceExplorer::darkFracturedGneissAlbedoRgb, 0.30f));
                bandHorizon.hardness = std::clamp(bandHorizon.hardness * 0.68f, 0.30f, 0.74f);
            } else if ((bandIndex % 4U) == 1U) {
                bandHorizon.linearAlbedoRgb = sanitizeLinearAlbedoRgb(
                    glm::mix(bandHorizon.linearAlbedoRgb, surfaceExplorer::paleLimestoneChalkAlbedoRgb * 0.70f, 0.22f));
                bandHorizon.hardness = std::clamp(bandHorizon.hardness * 1.05f, 0.72f, 0.95f);
            }
            appendPreparedHorizonBounded(profileOut, bandHorizon);
            currentDepthMeters += bandThicknessMeters[bandIndex];
            allocatedBasementMeters += bandThicknessMeters[bandIndex];
            ++syntheticIndex;
        }
        const double remainingBasementMeters =
            std::max(geologicalStackDefaultBasementThicknessMeters, basementThicknessMeters - allocatedBasementMeters);
        GeologicalConstituentMassArray deepBasementMasses{};
        deepBasementMasses[geologicalConstituentIndexCrystallineMafic] = normalizedMafic * remainingBasementMeters;
        deepBasementMasses[geologicalConstituentIndexCrystallineFelsic] = normalizedFelsic * remainingBasementMeters;
        appendPreparedHorizonBounded(profileOut, evaluateHorizonFromConstituentMasses(
                                                     deepBasementMasses, currentDepthMeters, remainingBasementMeters,
                                                     0.02, 1.0, damage, syntheticIndex, 0.80f, &worldContext));
        return;
    }

    GeologicalConstituentMassArray basementMasses{};
    basementMasses[geologicalConstituentIndexCrystallineMafic] = normalizedMafic * basementThicknessMeters;
    basementMasses[geologicalConstituentIndexCrystallineFelsic] = normalizedFelsic * basementThicknessMeters;
    PreparedGeologicalHorizon basementHorizon =
        evaluateHorizonFromConstituentMasses(basementMasses, currentDepthMeters, basementThicknessMeters, 0.02, 1.0,
                                             damage, syntheticIndex, 0.80f, &worldContext);
    if (useMixedCyclicStratigraphy) {
        basementHorizon.linearAlbedoRgb = sanitizeLinearAlbedoRgb(
            glm::mix(basementHorizon.linearAlbedoRgb, surfaceExplorer::darkFracturedGneissAlbedoRgb * 0.72f, 0.55f));
    }
    appendPreparedHorizonBounded(profileOut, basementHorizon);
}

} // namespace derivean::engine::terrainArchetypes::detail
