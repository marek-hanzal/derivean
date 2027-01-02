#include "mesoscale-incision/fn/BuildPorousPermeabilityField.hpp"

#include "mesoscale-incision/constant/MesoscaleIncisionConstants.hpp"
#include "mesoscale-incision/fn/EvaluateHorizonMaterialProperties.hpp"

#include "work-queue/service/WorkQueue.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>

namespace derivean::engine::mesoscaleIncision {

namespace {

void populatePermeabilityRow(std::uint32_t rowIndex, DifferentialIncisionTile& tile,
                             const MesoscaleIncisionParameters& parameters) noexcept {
    const std::uint32_t gridSide = tile.gridSide;
    const double halfSpanMeters = 0.5 * static_cast<double>(gridSide - 1U) * tile.nodeSpacingMeters;
    const double localNorthMeters = static_cast<double>(rowIndex) * tile.nodeSpacingMeters - halfSpanMeters;
    const std::uint32_t rowBaseIndex = rowIndex * gridSide;

    PorousPermeabilityField& field = tile.permeabilityField;
    for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
        const std::uint32_t nodeIndex = rowBaseIndex + columnIndex;
        const double localEastMeters = static_cast<double>(columnIndex) * tile.nodeSpacingMeters - halfSpanMeters;

        const std::uint32_t profileIndex =
            nodeIndex < tile.nodeProfileIndices.size() ? tile.nodeProfileIndices[nodeIndex] : 0U;
        if (tile.horizonProfiles.empty() || profileIndex >= tile.horizonProfiles.size()) {
            field.activePermeableMask[nodeIndex] = 0U;
            field.sealingBaseElevationMeters[nodeIndex] = tile.surfaceElevationMeters[nodeIndex];
            field.permeableThicknessMeters[nodeIndex] = 0.0;
            continue;
        }

        const StratifiedHorizonProfile& profile = tile.horizonProfiles[profileIndex];
        const std::uint32_t boundedCount = std::min(profile.horizonCount, maximumStratigraphicHorizonsPerColumn);
        if (boundedCount == 0U) {
            field.activePermeableMask[nodeIndex] = 0U;
            field.sealingBaseElevationMeters[nodeIndex] = tile.surfaceElevationMeters[nodeIndex];
            field.permeableThicknessMeters[nodeIndex] = 0.0;
            continue;
        }

        const brittleDiscontinuity::StructuralFieldEvaluation& structural = tile.structuralEvaluations[nodeIndex];
        const double surfaceElevationMeters = tile.surfaceElevationMeters[nodeIndex];
        const double restoredEastMeters =
            localEastMeters - glm::dot(structural.totalMaterialDisplacementMeters, tile.eastUnitDirection);
        const double restoredNorthMeters =
            localNorthMeters - glm::dot(structural.totalMaterialDisplacementMeters, tile.northUnitDirection);
        const double beddingTiltOffsetMeters =
            restoredEastMeters * profile.beddingDipGradientEast + restoredNorthMeters * profile.beddingDipGradientNorth;
        const double totalStratigraphicShiftMeters = structural.verticalShearOffsetMeters +
                                                     structural.foldField.stratigraphicVerticalWarpMeters +
                                                     beddingTiltOffsetMeters;
        const double stratigraphicSurfaceElevationMeters = surfaceElevationMeters - totalStratigraphicShiftMeters;

        std::array<double, maximumStratigraphicHorizonsPerColumn> horizonBottomElevations{};
        std::array<double, maximumStratigraphicHorizonsPerColumn> horizonTopElevations{};
        const double profileTopShiftMeters =
            nodeIndex < tile.nodeProfileTopElevationMeters.size() ? tile.nodeProfileTopElevationMeters[nodeIndex] : 0.0;
        double runningBottomMeters = profile.baseElevationMeters + profileTopShiftMeters;
        std::uint32_t exposedIndex = boundedCount - 1U;
        bool locatedExposed = false;
        for (std::uint32_t horizonIndex = 0U; horizonIndex < boundedCount; ++horizonIndex) {
            const double thicknessMeters = computeStratifiedHorizonThicknessMeters(profile.horizons[horizonIndex]);
            horizonBottomElevations[horizonIndex] = runningBottomMeters;
            horizonTopElevations[horizonIndex] = runningBottomMeters + thicknessMeters;
            if (!locatedExposed && (stratigraphicSurfaceElevationMeters <= horizonTopElevations[horizonIndex] ||
                                    horizonIndex + 1U == boundedCount)) {
                exposedIndex = horizonIndex;
                locatedExposed = true;
            }
            runningBottomMeters = horizonTopElevations[horizonIndex];
        }

        field.exposedHorizonIndices[nodeIndex] = exposedIndex;
        const brittleDiscontinuity::TectonicStrainRegimeInput& activeRegime =
            nodeIndex < tile.nodeRegimeInputs.size() ? tile.nodeRegimeInputs[nodeIndex] : tile.baseRegimeInput;
        const glm::dvec3 beddingNormalUnit = nodeIndex < tile.nodeRegimeInputs.size()
                                                 ? activeRegime.crustMaterialOriginDirection
                                                 : tile.radialUpUnitDirection;

        EvaluatedHorizonProperties exposedProperties = evaluateStratifiedHorizonProperties(
            profile.horizons[exposedIndex], beddingNormalUnit, activeRegime.principalStrikeUnitDirection,
            activeRegime.signedHorizontalConvergencePerSecond, structural.crushedZoneDamageAddition,
            structural.intrusionBody.contactCementationBoost, parameters.carrierFluidDensityKilogramsPerCubicMeter,
            parameters.carrierFluidDynamicViscosityPascalSeconds, parameters.surfaceGravityMetersPerSecondSquared);
        applyIntrusionMaterialOverride(exposedProperties, structural.intrusionBody.intrusionOccupancyFraction,
                                       parameters.carrierFluidDensityKilogramsPerCubicMeter,
                                       parameters.carrierFluidDynamicViscosityPascalSeconds,
                                       parameters.surfaceGravityMetersPerSecondSquared);

        if (!(exposedProperties.horizontalHydraulicConductivityMetersPerSecond >=
              minimumActivePermeableConductivityMetersPerSecond) ||
            (nodeIndex < tile.submergedMask.size() && tile.submergedMask[nodeIndex] != 0U)) {
            field.activePermeableMask[nodeIndex] = 0U;
            field.sealingBaseElevationMeters[nodeIndex] = surfaceElevationMeters;
            field.permeableThicknessMeters[nodeIndex] = 0.0;
            field.effectiveHorizontalConductivityMetersPerSecond[nodeIndex] =
                exposedProperties.horizontalHydraulicConductivityMetersPerSecond;
            field.effectiveVerticalConductivityMetersPerSecond[nodeIndex] =
                exposedProperties.verticalHydraulicConductivityMetersPerSecond;
            field.matrixPermeabilitySquareMeters[nodeIndex] = exposedProperties.matrixPermeabilitySquareMeters;
            field.fracturePermeabilitySquareMeters[nodeIndex] =
                exposedProperties.horizontalFracturePermeabilitySquareMeters;
            continue;
        }

        double peakHorizontalConductivity = 0.0;
        const double phreaticFloorStratigraphicElevation =
            stratigraphicSurfaceElevationMeters - maximumShallowPhreaticDepthMeters;
        double sealingStratigraphicElevation =
            std::max(horizonBottomElevations[0U], phreaticFloorStratigraphicElevation);
        double accumulatedThicknessMeters = 0.0;
        double horizontalConductivityThicknessSum = 0.0;
        double verticalResistanceSum = 0.0;
        double matrixPermeabilityThicknessSum = 0.0;
        double fracturePermeabilityThicknessSum = 0.0;

        for (std::int32_t signedIndex = static_cast<std::int32_t>(exposedIndex); signedIndex >= 0; --signedIndex) {
            const auto horizonIndex = static_cast<std::uint32_t>(signedIndex);
            const double upperClippedMeters =
                std::min(stratigraphicSurfaceElevationMeters, horizonTopElevations[horizonIndex]);
            const double lowerClippedMeters =
                std::max(horizonBottomElevations[horizonIndex], phreaticFloorStratigraphicElevation);
            const double clippedThicknessMeters = std::max(0.0, upperClippedMeters - lowerClippedMeters);
            // Evaluate all horizons uniformly at clipped midpoint burial depth so exhuming a horizon across the final
            // millimeter of overlying cover never causes a step jump in underlying fracture conductivity.
            const double burialDepthMeters =
                std::max(0.0, stratigraphicSurfaceElevationMeters - 0.5 * (upperClippedMeters + lowerClippedMeters));
            const double depthAttenuatedCrushedDamage =
                structural.crushedZoneDamageAddition *
                std::exp(-burialDepthMeters / fractureOverburdenClosureDepthMeters);
            EvaluatedHorizonProperties horizonProperties = evaluateStratifiedHorizonProperties(
                profile.horizons[horizonIndex], beddingNormalUnit, activeRegime.principalStrikeUnitDirection,
                activeRegime.signedHorizontalConvergencePerSecond, depthAttenuatedCrushedDamage,
                structural.intrusionBody.contactCementationBoost, parameters.carrierFluidDensityKilogramsPerCubicMeter,
                parameters.carrierFluidDynamicViscosityPascalSeconds, parameters.surfaceGravityMetersPerSecondSquared);
            applyIntrusionMaterialOverride(horizonProperties, structural.intrusionBody.intrusionOccupancyFraction,
                                           parameters.carrierFluidDensityKilogramsPerCubicMeter,
                                           parameters.carrierFluidDynamicViscosityPascalSeconds,
                                           parameters.surfaceGravityMetersPerSecondSquared);

            const double horizontalConductivity = horizonProperties.horizontalHydraulicConductivityMetersPerSecond;
            if (horizonIndex != exposedIndex &&
                (horizontalConductivity < minimumActivePermeableConductivityMetersPerSecond ||
                 horizontalConductivity < sealingHorizonPermeabilityRatioThreshold * peakHorizontalConductivity)) {
                sealingStratigraphicElevation = horizonTopElevations[horizonIndex];
                break;
            }

            peakHorizontalConductivity = std::max(peakHorizontalConductivity, horizontalConductivity);
            if (clippedThicknessMeters > 0.0) {
                accumulatedThicknessMeters += clippedThicknessMeters;
                horizontalConductivityThicknessSum += clippedThicknessMeters * horizontalConductivity;
                verticalResistanceSum +=
                    clippedThicknessMeters /
                    std::max(horizonProperties.verticalHydraulicConductivityMetersPerSecond, 1.0e-18);
                matrixPermeabilityThicknessSum +=
                    clippedThicknessMeters * horizonProperties.matrixPermeabilitySquareMeters;
                fracturePermeabilityThicknessSum +=
                    clippedThicknessMeters * horizonProperties.horizontalFracturePermeabilitySquareMeters;
            }
            if (horizonBottomElevations[horizonIndex] <= phreaticFloorStratigraphicElevation) {
                sealingStratigraphicElevation = phreaticFloorStratigraphicElevation;
                break;
            }
            if (horizonIndex == 0U) {
                sealingStratigraphicElevation = horizonBottomElevations[0U];
            }
        }

        const double worldSealingBaseElevationMeters = sealingStratigraphicElevation + totalStratigraphicShiftMeters;
        const double permeableThicknessMeters = std::max(0.0, surfaceElevationMeters - worldSealingBaseElevationMeters);
        const bool isActive = permeableThicknessMeters > 1.0e-4 && accumulatedThicknessMeters > 1.0e-4;

        field.activePermeableMask[nodeIndex] = isActive ? 1U : 0U;
        field.sealingBaseElevationMeters[nodeIndex] =
            isActive ? worldSealingBaseElevationMeters : surfaceElevationMeters;
        field.permeableThicknessMeters[nodeIndex] = isActive ? permeableThicknessMeters : 0.0;
        if (isActive) {
            const double inverseThickness = 1.0 / accumulatedThicknessMeters;
            field.effectiveHorizontalConductivityMetersPerSecond[nodeIndex] =
                horizontalConductivityThicknessSum * inverseThickness;
            field.effectiveVerticalConductivityMetersPerSecond[nodeIndex] =
                verticalResistanceSum > 0.0 ? (accumulatedThicknessMeters / verticalResistanceSum) : 0.0;
            field.matrixPermeabilitySquareMeters[nodeIndex] = matrixPermeabilityThicknessSum * inverseThickness;
            field.fracturePermeabilitySquareMeters[nodeIndex] = fracturePermeabilityThicknessSum * inverseThickness;
        } else {
            field.effectiveHorizontalConductivityMetersPerSecond[nodeIndex] =
                exposedProperties.horizontalHydraulicConductivityMetersPerSecond;
            field.effectiveVerticalConductivityMetersPerSecond[nodeIndex] =
                exposedProperties.verticalHydraulicConductivityMetersPerSecond;
            field.matrixPermeabilitySquareMeters[nodeIndex] = exposedProperties.matrixPermeabilitySquareMeters;
            field.fracturePermeabilitySquareMeters[nodeIndex] =
                exposedProperties.horizontalFracturePermeabilitySquareMeters;
        }
    }
}

} // namespace

void buildPorousPermeabilityField(DifferentialIncisionTile& tile, const MesoscaleIncisionParameters& parameters) {
    const std::uint32_t gridSide = tile.gridSide;
    const std::size_t nodeCount = static_cast<std::size_t>(gridSide) * static_cast<std::size_t>(gridSide);
    PorousPermeabilityField& field = tile.permeabilityField;
    field.gridSide = gridSide;
    field.activePermeableMask.assign(nodeCount, 0U);
    field.sealingBaseElevationMeters.assign(nodeCount, 0.0);
    field.permeableThicknessMeters.assign(nodeCount, 0.0);
    field.effectiveHorizontalConductivityMetersPerSecond.assign(nodeCount, 0.0);
    field.effectiveVerticalConductivityMetersPerSecond.assign(nodeCount, 0.0);
    field.matrixPermeabilitySquareMeters.assign(nodeCount, 0.0);
    field.fracturePermeabilitySquareMeters.assign(nodeCount, 0.0);
    field.exposedHorizonIndices.assign(nodeCount, 0U);

    if (gridSide == 0U) {
        return;
    }

    if (parameters.workQueue != nullptr && parameters.workQueue->threadCount() > 1U) {
        parameters.workQueue->runBatch(gridSide, [&](std::size_t rowIndex) {
            populatePermeabilityRow(static_cast<std::uint32_t>(rowIndex), tile, parameters);
        });
    } else {
        for (std::uint32_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
            populatePermeabilityRow(rowIndex, tile, parameters);
        }
    }
}

} // namespace derivean::engine::mesoscaleIncision
