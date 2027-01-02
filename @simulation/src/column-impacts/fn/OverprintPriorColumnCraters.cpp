#include "column-impacts/fn/ColumnImpactExcavation.hpp"

#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/AccumulateImpactCraterSample.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::columnImpacts {

// Overprints pre-existing explicit macro craters and mesoscale crater fluence/history across a newly excavated
// resolved basin: excavated bowl cells reset their surface generation and obliterate interior macro craters, while
// rim and continuous ejecta blanket cells bury and attenuate prior craters proportionally to ejecta thickness vs depth.
void overprintPriorCratersUnderResolvedBasin(planetColumns::PlanetColumns& columns,
                                             const crustalImpacts::ImpactCraterRecord& freshCrater,
                                             double surfaceGravityMetersPerSecondSquared,
                                             ColumnImpactApplicationWorkspace& workspace,
                                             bool compactObliteratedMacroCraters) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = grid.totalCellCount;
    const double planetRadiusMeters = columns.parameters.referenceRadiusMeters;
    const auto preparedGeometry =
        crustalImpacts::prepareObliqueCraterGeometry(freshCrater, surfaceGravityMetersPerSecondSquared);
    if (!(preparedGeometry.rimRadiusMeters > 0.0) || !(planetRadiusMeters > 0.0)) {
        return;
    }

    auto& catalog = columns.impactCraters;
    const bool hasBandArrays = catalog.cellMesoscaleBandFluencePerSquareKilometer.size() == cellCount &&
                               catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer.size() == cellCount &&
                               catalog.cellMesoscaleBandHistoryTracks.size() == cellCount;

    const auto referenceOneKilometerDimensions = crustalImpacts::computeVolumeConservingCraterDimensions(
        crustalImpacts::craterMesoscaleThermalRelaxationReferenceDiameterMeters, surfaceGravityMetersPerSecondSquared);
    const double referenceOneKilometerTotalDepthMeters = std::max(
        referenceOneKilometerDimensions.excavationDepthMeters + referenceOneKilometerDimensions.rimHeightMeters, 1.0);
    std::array<double, crustalImpacts::mesoscaleBandCount> bandCharacteristicTotalDepthMeters{};
    for (std::uint32_t bandIndex = 0U; bandIndex < crustalImpacts::mesoscaleBandCount; ++bandIndex) {
        const double characteristicDiameterMeters =
            std::sqrt(crustalImpacts::mesoscaleBandMinimumDiameterMeters[bandIndex] *
                      crustalImpacts::mesoscaleBandMaximumDiameterMeters[bandIndex]);
        const auto bandDimensions = crustalImpacts::computeVolumeConservingCraterDimensions(
            characteristicDiameterMeters, surfaceGravityMetersPerSecondSquared);
        bandCharacteristicTotalDepthMeters[bandIndex] =
            std::max(bandDimensions.excavationDepthMeters + bandDimensions.rimHeightMeters, 1.0);
    }

    const auto computeEllipticalNormalizedRadius = [&](const core::Vector3Double& queryDirection,
                                                       double geodesicDistanceMeters) noexcept -> double {
        if (!preparedGeometry.isElliptical) {
            return geodesicDistanceMeters * preparedGeometry.inverseRimRadiusMeters;
        }
        const double rawAlong = core::computeDotProduct(queryDirection, preparedGeometry.downrangeAxis);
        const double rawCross = core::computeDotProduct(queryDirection, preparedGeometry.crossrangeAxis);
        const double projectedSine = std::sqrt(rawAlong * rawAlong + rawCross * rawCross);
        if (!(projectedSine > 1.0e-15)) {
            return geodesicDistanceMeters * preparedGeometry.inverseRimRadiusMeters;
        }
        const double scaleToMeters = geodesicDistanceMeters / projectedSine;
        const double downrangeMeters = rawAlong * scaleToMeters;
        const double crossrangeMeters = rawCross * scaleToMeters;
        return std::hypot(downrangeMeters * preparedGeometry.inverseSemiMajorAxisMeters,
                          crossrangeMeters * preparedGeometry.inverseSemiMinorAxisMeters);
    };

    // 1. Overprint mesoscale fluence, burial, and surface generations across excavated bowl & ejecta blanket cells.
    if (catalog.cellImpactFluencePerSquareKilometer.size() == cellCount &&
        catalog.cellImpactBurialDepthMeters.size() == cellCount && catalog.cellImpactDegradation.size() == cellCount &&
        catalog.cellImpactHistoryTracks.size() == cellCount && catalog.cellSurfaceGenerationId.size() == cellCount &&
        catalog.cellMaterialOriginX.size() == cellCount && catalog.cellMaterialOriginY.size() == cellCount &&
        catalog.cellMaterialOriginZ.size() == cellCount) {
        for (std::size_t entry = 0U; entry < workspace.quadratureCells.size(); ++entry) {
            const std::uint32_t cellIndex = workspace.quadratureCells[entry];
            const double deltaMeters = workspace.quadratureElevationDeltasMeters[entry];
            const auto& cellDirection = grid.cellDirections[cellIndex];
            const double dotCenter =
                std::clamp(core::computeDotProduct(cellDirection, preparedGeometry.centerDirection), -1.0, 1.0);
            const double geodesicDistanceMeters = planetRadiusMeters * std::acos(dotCenter);
            const double ellipticalNormalizedRadius =
                computeEllipticalNormalizedRadius(cellDirection, geodesicDistanceMeters);
            const bool insideExcavatedBowl = (deltaMeters < 0.0) || (ellipticalNormalizedRadius <= 1.0);

            if (insideExcavatedBowl) {
                const std::uint32_t previousGeneration = catalog.cellSurfaceGenerationId[cellIndex];
                catalog.cellSurfaceGenerationId[cellIndex] =
                    (previousGeneration & 1U) == 0U ? (previousGeneration + 2U) : (previousGeneration + 1U);
                catalog.cellMaterialOriginX[cellIndex] = static_cast<float>(cellDirection.coordinateX);
                catalog.cellMaterialOriginY[cellIndex] = static_cast<float>(cellDirection.coordinateY);
                catalog.cellMaterialOriginZ[cellIndex] = static_cast<float>(cellDirection.coordinateZ);
                catalog.cellImpactFluencePerSquareKilometer[cellIndex] = 0.0F;
                catalog.cellImpactBurialDepthMeters[cellIndex] = 0.0F;
                catalog.cellImpactDegradation[cellIndex] = 0.0F;
                catalog.cellImpactHistoryTracks[cellIndex] = crustalImpacts::CellImpactHistoryTrack{};
                if (hasBandArrays) {
                    catalog.cellMesoscaleBandFluencePerSquareKilometer[cellIndex].fill(0.0F);
                    catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer[cellIndex] = 0.0F;
                    catalog.cellMesoscaleBandHistoryTracks[cellIndex].fill(crustalImpacts::CellImpactHistoryTrack{});
                }
            } else if (deltaMeters > 0.0) {
                const double ejectaThicknessMeters = deltaMeters;
                const double currentScalarFluence =
                    std::max(static_cast<double>(catalog.cellImpactFluencePerSquareKilometer[cellIndex]), 0.0);
                const double updatedBurialMeters = std::min(
                    static_cast<double>(catalog.cellImpactBurialDepthMeters[cellIndex]) + ejectaThicknessMeters,
                    crustalImpacts::maximumCumulativeBurialDepthMeters);
                const double priorOpticalDepth = readPriorDegradationOpticalDepth(
                    catalog.cellImpactHistoryTracks[cellIndex], catalog.cellImpactDegradation[cellIndex]);
                const double ejectaOpticalIncrement = ejectaThicknessMeters / referenceOneKilometerTotalDepthMeters;
                const double updatedOpticalDepth = priorOpticalDepth + ejectaOpticalIncrement;
                catalog.cellImpactBurialDepthMeters[cellIndex] = static_cast<float>(updatedBurialMeters);
                catalog.cellImpactDegradation[cellIndex] =
                    static_cast<float>(std::clamp(1.0 - std::exp(-std::min(updatedOpticalDepth, 60.0)), 0.0, 1.0));
                crustalImpacts::appendCellImpactHistoryKnot(catalog.cellImpactHistoryTracks[cellIndex],
                                                            currentScalarFluence, updatedBurialMeters,
                                                            updatedOpticalDepth);
                if (hasBandArrays && crustalImpacts::hasCellSynchronizedMesoscaleBandData(catalog, cellIndex)) {
                    for (std::uint32_t bandIndex = 0U; bandIndex < crustalImpacts::mesoscaleBandCount; ++bandIndex) {
                        const double bandFluence =
                            std::max(static_cast<double>(
                                         catalog.cellMesoscaleBandFluencePerSquareKilometer[cellIndex][bandIndex]),
                                     0.0);
                        auto& bandTrack = catalog.cellMesoscaleBandHistoryTracks[cellIndex][bandIndex];
                        const double priorBandOpticalDepth =
                            bandTrack.knotCount > 0U
                                ? readPriorDegradationOpticalDepth(bandTrack, catalog.cellImpactDegradation[cellIndex])
                                : priorOpticalDepth;
                        const double bandOpticalIncrement =
                            ejectaThicknessMeters / bandCharacteristicTotalDepthMeters[bandIndex];
                        crustalImpacts::appendCellImpactHistoryKnot(bandTrack, bandFluence, updatedBurialMeters,
                                                                    priorBandOpticalDepth + bandOpticalIncrement);
                    }
                    catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer[cellIndex] =
                        catalog.cellImpactFluencePerSquareKilometer[cellIndex];
                }
            }
        }
    }

    // 2. Obliterate prior macro craters inside the excavated basin bowl and bury/attenuate rim & ejecta craters.
    const std::size_t macroCount = catalog.macroCraters.size();
    if (macroCount == 0U) {
        return;
    }
    bool anyObliterated = false;
    const double outerBoundingAngleRadians =
        planetRadiusMeters > 0.0 ? (preparedGeometry.outerBoundingRadiusMeters / planetRadiusMeters) : std::numbers::pi;
    const double outerBoundingCosine =
        (outerBoundingAngleRadians < std::numbers::pi) ? std::cos(outerBoundingAngleRadians) : -1.0;
    for (std::size_t craterIndex = 0U; craterIndex < macroCount; ++craterIndex) {
        auto& priorCrater = catalog.macroCraters[craterIndex];
        const core::Vector3Double rawPriorCenter{static_cast<double>(priorCrater.centerDirectionX),
                                                 static_cast<double>(priorCrater.centerDirectionY),
                                                 static_cast<double>(priorCrater.centerDirectionZ)};
        const double centerLengthSquared = core::computeDotProduct(rawPriorCenter, rawPriorCenter);
        if (!(centerLengthSquared > 1.0e-12)) {
            continue;
        }
        const core::Vector3Double priorCenter = core::scaleVector(rawPriorCenter, 1.0 / std::sqrt(centerLengthSquared));
        const double dotCenter =
            std::clamp(core::computeDotProduct(priorCenter, preparedGeometry.centerDirection), -1.0, 1.0);
        if (dotCenter < outerBoundingCosine) {
            continue;
        }
        const double geodesicDistanceMeters = planetRadiusMeters * std::acos(dotCenter);
        if (geodesicDistanceMeters > preparedGeometry.outerBoundingRadiusMeters) {
            continue;
        }
        const double ellipticalNormalizedRadius =
            computeEllipticalNormalizedRadius(priorCenter, geodesicDistanceMeters);
        if (ellipticalNormalizedRadius <= 1.0) {
            priorCrater.degradationFraction = static_cast<float>(crustalImpacts::maximumCraterDegradationFraction);
            anyObliterated = true;
            continue;
        }
        const auto basinProfile = crustalImpacts::evaluatePreparedObliqueCraterAtDirection(
            freshCrater, preparedGeometry, priorCenter, planetRadiusMeters, nullptr,
            surfaceGravityMetersPerSecondSquared, false);
        if (basinProfile.elevationDeltaMeters < 0.0) {
            priorCrater.degradationFraction = static_cast<float>(crustalImpacts::maximumCraterDegradationFraction);
            anyObliterated = true;
            continue;
        }
        const double localEjectaThicknessMeters = std::max(0.0, basinProfile.elevationDeltaMeters);
        if (!(localEjectaThicknessMeters > 0.0)) {
            continue;
        }
        const double updatedBurialMeters =
            std::min(static_cast<double>(priorCrater.burialFillMeters) + localEjectaThicknessMeters,
                     crustalImpacts::maximumCumulativeBurialDepthMeters);
        priorCrater.burialFillMeters = static_cast<float>(updatedBurialMeters);
        const double priorTotalReliefMeters = std::max(static_cast<double>(priorCrater.excavationDepthMeters) +
                                                           static_cast<double>(priorCrater.rimHeightMeters),
                                                       1.0);
        const double priorRetention =
            std::max(1.0 - std::clamp(static_cast<double>(priorCrater.degradationFraction), 0.0, 1.0), 0.0);
        const double updatedRetention =
            priorRetention * std::exp(-std::min(localEjectaThicknessMeters / priorTotalReliefMeters, 60.0));
        priorCrater.degradationFraction = static_cast<float>(
            std::clamp(1.0 - updatedRetention, 0.0, crustalImpacts::maximumCraterDegradationFraction));
        const double residualReliefMeters =
            std::max(0.0, priorTotalReliefMeters * updatedRetention - updatedBurialMeters);
        if (residualReliefMeters < crustalImpacts::minimumSurvivingCraterReliefMeters) {
            priorCrater.degradationFraction = static_cast<float>(crustalImpacts::maximumCraterDegradationFraction);
            anyObliterated = true;
        }
    }

    if (anyObliterated && compactObliteratedMacroCraters) {
        workspace.survivingMacroCraters.clear();
        workspace.survivingMacroCraters.reserve(macroCount);
        for (std::size_t craterIndex = 0U; craterIndex < macroCount; ++craterIndex) {
            const auto& priorCrater = catalog.macroCraters[craterIndex];
            const double retentionScale =
                std::max(1.0 - std::clamp(static_cast<double>(priorCrater.degradationFraction), 0.0, 1.0), 0.0);
            const double totalRelief = (static_cast<double>(priorCrater.excavationDepthMeters) +
                                        static_cast<double>(priorCrater.rimHeightMeters)) *
                                       retentionScale;
            const double residualRelief =
                std::max(0.0, totalRelief - std::max(static_cast<double>(priorCrater.burialFillMeters), 0.0));
            if (residualRelief >= crustalImpacts::minimumSurvivingCraterReliefMeters) {
                workspace.survivingMacroCraters.push_back(priorCrater);
            }
        }
        catalog.macroCraters.clear();
        for (const auto& survivingCrater : workspace.survivingMacroCraters) {
            if (!catalog.macroCraters.append(survivingCrater)) {
                break;
            }
        }
    }
}

} // namespace derivean::simulation::columnImpacts
