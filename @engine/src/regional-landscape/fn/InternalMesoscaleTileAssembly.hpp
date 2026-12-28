#pragma once

#include "brittle-discontinuity/fn/ShellLatticePrimitives.hpp"
#include "mesoscale-incision/constant/MesoscaleIncisionConstants.hpp"
#include "mesoscale-incision/fn/EvaluateHorizonMaterialProperties.hpp"
#include "mesoscale-incision/schema/DifferentialIncisionTile.hpp"
#include "mesoscale-incision/schema/MesoscaleIncisionParameters.hpp"
#include "regional-landscape/fn/MesoscaleTileBlendSet.hpp"
#include "regional-landscape/schema/MesoscaleStratifiedTileData.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <span>

namespace derivean::engine::regionalLandscape::detail {

[[nodiscard]] inline std::array<std::uint8_t, 7U> packHorizonConstituentFractions(
    const mesoscaleIncision::StratifiedHorizonDescriptor& horizon) noexcept {
    const std::array<double, 7U> rawMasses{
        std::max(0.0, horizon.maficSilicateMassPerAreaKilogramsPerSquareMeter),
        std::max(0.0, horizon.felsicSilicateMassPerAreaKilogramsPerSquareMeter),
        std::max(0.0, horizon.coarseClasticMassPerAreaKilogramsPerSquareMeter),
        std::max(0.0, horizon.fineClasticMassPerAreaKilogramsPerSquareMeter),
        std::max(0.0, horizon.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter) *
            mesoscaleIncision::constituentMaterialPropertyTable[4U].massConversionFactorFromStoredSpecies,
        std::max(0.0, horizon.evaporiteMassPerAreaKilogramsPerSquareMeter),
        std::max(0.0, horizon.surfaceIronMassPerAreaKilogramsPerSquareMeter),
    };
    double totalMass = 0.0;
    for (const double mass : rawMasses) {
        totalMass += mass;
    }
    std::array<std::uint8_t, 7U> packed{};
    if (totalMass > 0.0) {
        const double inverseTotal = 1.0 / totalMass;
        for (std::size_t slot = 0U; slot < 7U; ++slot) {
            packed[slot] = packMesoscaleUnitByte(rawMasses[slot] * inverseTotal);
        }
    }
    return packed;
}

inline void packSolvedMesoscaleTileNodes(const mesoscaleIncision::DifferentialIncisionTile& solvedTile,
                                         std::span<const double> regionalBaselineElevationMeters,
                                         const mesoscaleIncision::MesoscaleIncisionParameters& parameters,
                                         MesoscaleStratifiedTileData& outTileData) {
    const std::uint32_t gridSide = solvedTile.gridSide;
    const std::size_t nodeCount = static_cast<std::size_t>(gridSide) * static_cast<std::size_t>(gridSide);
    outTileData.uniformZero = false;
    outTileData.gridSide = gridSide;
    outTileData.coreOffset = mesoscaleTileApronCells;
    outTileData.coreCells = mesoscaleTileCoreCells;
    outTileData.nodeSpacingMeters = solvedTile.nodeSpacingMeters;
    outTileData.nodes.resize(nodeCount);

    const double spacingMeters = std::max(solvedTile.nodeSpacingMeters, 1.0);

    for (std::uint32_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
        const std::uint32_t rowBase = rowIndex * gridSide;
        const std::uint32_t upRow = rowIndex > 0U ? (rowIndex - 1U) : 0U;
        const std::uint32_t downRow = rowIndex + 1U < gridSide ? (rowIndex + 1U) : (gridSide - 1U);
        for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowBase + columnIndex;
            const std::uint32_t leftColumn = columnIndex > 0U ? (columnIndex - 1U) : 0U;
            const std::uint32_t rightColumn = columnIndex + 1U < gridSide ? (columnIndex + 1U) : (gridSide - 1U);

            const std::uint32_t edgeDistance =
                std::min({rowIndex, columnIndex, gridSide - 1U - rowIndex, gridSide - 1U - columnIndex});
            double apronRelaxation = 1.0;
            if (edgeDistance < mesoscaleTileOuterRelaxationCells) {
                const double fraction =
                    static_cast<double>(edgeDistance) / static_cast<double>(mesoscaleTileOuterRelaxationCells);
                apronRelaxation = fraction * fraction * (3.0 - 2.0 * fraction);
            }

            const double solvedElevation = solvedTile.surfaceElevationMeters[nodeIndex];
            const double mesoscaleDelta =
                (solvedElevation - regionalBaselineElevationMeters[nodeIndex]) * apronRelaxation;

            const std::uint32_t exposedIndex =
                nodeIndex < solvedTile.permeabilityField.exposedHorizonIndices.size()
                    ? solvedTile.permeabilityField.exposedHorizonIndices[nodeIndex]
                    : (nodeIndex < solvedTile.exposedHorizonIndices.size() ? solvedTile.exposedHorizonIndices[nodeIndex]
                                                                           : 0U);
            const auto neighborHorizonDiffers = [&](std::uint32_t neighborIndex) noexcept -> bool {
                const std::uint32_t neighborExposed =
                    neighborIndex < solvedTile.permeabilityField.exposedHorizonIndices.size()
                        ? solvedTile.permeabilityField.exposedHorizonIndices[neighborIndex]
                        : exposedIndex;
                return neighborExposed != exposedIndex;
            };
            const bool horizonContactEdge = neighborHorizonDiffers(rowBase + leftColumn) ||
                                            neighborHorizonDiffers(rowBase + rightColumn) ||
                                            neighborHorizonDiffers(upRow * gridSide + columnIndex) ||
                                            neighborHorizonDiffers(downRow * gridSide + columnIndex) ||
                                            neighborHorizonDiffers(upRow * gridSide + leftColumn) ||
                                            neighborHorizonDiffers(upRow * gridSide + rightColumn) ||
                                            neighborHorizonDiffers(downRow * gridSide + leftColumn) ||
                                            neighborHorizonDiffers(downRow * gridSide + rightColumn);

            const double laplacianU =
                std::abs(solvedTile.surfaceElevationMeters[rowBase + leftColumn] - 2.0 * solvedElevation +
                         solvedTile.surfaceElevationMeters[rowBase + rightColumn]);
            const double laplacianV =
                std::abs(solvedTile.surfaceElevationMeters[upRow * gridSide + columnIndex] - 2.0 * solvedElevation +
                         solvedTile.surfaceElevationMeters[downRow * gridSide + columnIndex]);
            // Smooth lower curvature deadzone preserves pure C^1 Catmull-Rom gradients on gentle parabolic slopes,
            // while lowering the onset across stratigraphic contacts with genuine bench/scarp curvature breaks.
            const double maximumLaplacianMeters = std::max(laplacianU, laplacianV);
            const double lowerCurvatureThresholdMeters = (horizonContactEdge ? 0.025 : 0.06) * spacingMeters;
            const double upperCurvatureThresholdMeters = (horizonContactEdge ? 0.12 : 0.24) * spacingMeters;
            const double curvatureBreakline = brittleDiscontinuity::evaluateSmoothRamp(
                lowerCurvatureThresholdMeters, upperCurvatureThresholdMeters, maximumLaplacianMeters);
            const double shearBreakline =
                nodeIndex < solvedTile.structuralEvaluations.size()
                    ? brittleDiscontinuity::evaluateSmoothRamp(
                          0.08, 0.35, solvedTile.structuralEvaluations[nodeIndex].crushedZoneDamageAddition)
                    : 0.0;
            const double breaklineStrength = std::clamp(std::max(curvatureBreakline, shearBreakline), 0.0, 1.0);

            std::array<std::uint8_t, 7U> speciesBytes{};
            double porosity = 0.0;
            double cementation = 1.0;
            double brittleDamage = 0.0;
            double competence = 0.5;
            const std::uint32_t profileIndex =
                nodeIndex < solvedTile.nodeProfileIndices.size() ? solvedTile.nodeProfileIndices[nodeIndex] : 0U;
            if (!solvedTile.horizonProfiles.empty() && profileIndex < solvedTile.horizonProfiles.size()) {
                const auto& profile = solvedTile.horizonProfiles[profileIndex];
                if (profile.horizonCount > 0U) {
                    const std::uint32_t clampedHorizon = std::min(exposedIndex, profile.horizonCount - 1U);
                    const auto& descriptor = profile.horizons[clampedHorizon];
                    speciesBytes = packHorizonConstituentFractions(descriptor);
                    const double addedDamage =
                        nodeIndex < solvedTile.structuralEvaluations.size()
                            ? solvedTile.structuralEvaluations[nodeIndex].crushedZoneDamageAddition
                            : 0.0;
                    const double addedCement =
                        nodeIndex < solvedTile.structuralEvaluations.size()
                            ? solvedTile.structuralEvaluations[nodeIndex].intrusionBody.contactCementationBoost
                            : 0.0;
                    const brittleDiscontinuity::TectonicStrainRegimeInput& activeRegime =
                        nodeIndex < solvedTile.nodeRegimeInputs.size() ? solvedTile.nodeRegimeInputs[nodeIndex]
                                                                       : solvedTile.baseRegimeInput;
                    const glm::dvec3 beddingNormalUnit = nodeIndex < solvedTile.nodeRegimeInputs.size()
                                                             ? activeRegime.crustMaterialOriginDirection
                                                             : solvedTile.radialUpUnitDirection;
                    const auto properties = mesoscaleIncision::evaluateStratifiedHorizonProperties(
                        descriptor, beddingNormalUnit, activeRegime.principalStrikeUnitDirection,
                        activeRegime.signedHorizontalConvergencePerSecond, addedDamage, addedCement,
                        parameters.carrierFluidDensityKilogramsPerCubicMeter,
                        parameters.carrierFluidDynamicViscosityPascalSeconds,
                        parameters.surfaceGravityMetersPerSecondSquared);
                    porosity = properties.effectivePorosityFraction;
                    cementation = properties.effectiveCementationFraction;
                    brittleDamage = properties.effectiveBrittleDamageFraction;
                    competence = properties.competenceFraction;
                }
            }

            const double headMeters = nodeIndex < solvedTile.subsurfaceFluidTable.hydraulicHeadMeters.size()
                                          ? solvedTile.subsurfaceFluidTable.hydraulicHeadMeters[nodeIndex]
                                          : solvedElevation;
            const double saturatedThickness =
                nodeIndex < solvedTile.subsurfaceFluidTable.saturatedThicknessMeters.size()
                    ? solvedTile.subsurfaceFluidTable.saturatedThicknessMeters[nodeIndex]
                    : 0.0;
            const mesoscaleIncision::SeepageFaceDischarge seepage =
                nodeIndex < solvedTile.subsurfaceFluidTable.seepageFaces.size()
                    ? solvedTile.subsurfaceFluidTable.seepageFaces[nodeIndex]
                    : mesoscaleIncision::SeepageFaceDischarge{};
            const double seepageWetness =
                seepage.dischargeCubicMetersPerSecond > 0.0
                    ? std::clamp(seepage.dischargeCubicMetersPerSecond /
                                     (seepage.dischargeCubicMetersPerSecond +
                                      mesoscaleIncision::referenceSeepageSappingFluxCubicMetersPerSecond),
                                 0.0, 1.0)
                    : 0.0;
            std::uint16_t flags = 0U;
            if (seepage.isActiveOutcropSeepage) {
                flags |= mesoscaleNodeFlagActiveOutcropSeepage;
            }
            if (nodeIndex < solvedTile.submergedMask.size() && solvedTile.submergedMask[nodeIndex] != 0U) {
                flags |= mesoscaleNodeFlagSubmerged;
            }

            outTileData.nodes[nodeIndex] = MesoscaleStratifiedNode{
                .mesoscaleElevationDeltaMeters = static_cast<float>(mesoscaleDelta),
                .subsurfaceFluidTableHeadMeters = static_cast<float>(headMeters),
                .subsurfaceSaturatedThicknessMeters = static_cast<float>(std::max(0.0, saturatedThickness)),
                .seepageFaceDischargeCubicMetersPerSecond =
                    static_cast<float>(std::max(0.0, seepage.dischargeCubicMetersPerSecond)),
                .exposedHorizonIndex = static_cast<std::uint16_t>(exposedIndex),
                .flagsMask = flags,
                .exposedSpeciesFractionBytes = speciesBytes,
                .exposedPorosityByte = packMesoscaleUnitByte(porosity),
                .exposedCementationByte = packMesoscaleUnitByte(cementation),
                .exposedBrittleDamageByte = packMesoscaleUnitByte(brittleDamage),
                .exposedCompetenceByte = packMesoscaleUnitByte(competence),
                .seepageFaceWetnessByte = packMesoscaleUnitByte(seepageWetness),
                .breaklineStrengthByte = packMesoscaleUnitByte(breaklineStrength),
            };
        }
    }
}

} // namespace derivean::engine::regionalLandscape::detail
