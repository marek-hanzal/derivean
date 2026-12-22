#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"

#include "crustal-impacts/fn/AccumulateImpactCraterSample.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <glm/vec2.hpp>
#include <utility>

namespace derivean::engine::surfaceBolides {

std::shared_ptr<const LiveBolideCraterLedger> reconcileLiveBolideCraterLedgerWithCommittedBombardment(
    const std::shared_ptr<const LiveBolideCraterLedger>& ledger,
    const ExactBolideTimestamp& committedBombardmentTimestamp) {
    if (!ledger || (ledger->craters.empty() && ledger->depositedVoxelPatches.empty()) ||
        (committedBombardmentTimestamp.wholeSeconds <= 0 && !(committedBombardmentTimestamp.fractionalSeconds > 0.0))) {
        return ledger;
    }
    bool anyRetiredMacroItem = false;
    for (const auto& craterEdit : ledger->craters) {
        if (craterEdit.isMacroStreamEvent && craterEdit.impactTimestamp < committedBombardmentTimestamp) {
            anyRetiredMacroItem = true;
            break;
        }
    }
    if (!anyRetiredMacroItem) {
        for (const auto& patch : ledger->depositedVoxelPatches) {
            if (patch.isMacroStreamEvent && patch.sourceImpactTimestamp < committedBombardmentTimestamp) {
                anyRetiredMacroItem = true;
                break;
            }
        }
    }
    if (!anyRetiredMacroItem) {
        return ledger;
    }
    auto reconciled = std::make_shared<LiveBolideCraterLedger>();
    reconciled->ledgerRevision = ledger->ledgerRevision + 1U;
    reconciled->thermalBucketRevision = ledger->thermalBucketRevision;
    reconciled->currentTimestamp = ledger->currentTimestamp;
    reconciled->craters.setMaximumRecordCount(ledger->craters.maximumRecordCount());
    reconciled->depositedVoxelPatches.setMaximumRecordCount(ledger->depositedVoxelPatches.maximumRecordCount());
    for (const auto& craterEdit : ledger->craters) {
        if (craterEdit.isMacroStreamEvent && craterEdit.impactTimestamp < committedBombardmentTimestamp) {
            continue;
        }
        if (auto appended = reconciled->craters.append(craterEdit); !appended) {
            return ledger;
        }
    }
    for (const auto& patch : ledger->depositedVoxelPatches) {
        if (patch.isMacroStreamEvent && patch.sourceImpactTimestamp < committedBombardmentTimestamp) {
            continue;
        }
        if (auto appended = reconciled->depositedVoxelPatches.append(patch); !appended) {
            return ledger;
        }
    }
    return hasActiveLiveBolideCraters(reconciled.get()) ? std::move(reconciled) : nullptr;
}

bool chartBoundsOverlapLiveBolideCraters(const LiveBolideCraterLedger& ledger,
                                         const surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                         glm::dvec2 minimumChartMeters, glm::dvec2 maximumChartMeters,
                                         bool incandescentOnly) noexcept {
    const double minimumInvalidationTemperatureKelvin =
        craterFloorVisibleIncandescenceThresholdKelvin - craterFloorThermalInvalidationHysteresisKelvin;
    for (const auto& craterEdit : ledger.craters) {
        if (incandescentOnly && evaluateBolideCraterFloorTemperatureKelvin(craterEdit, ledger.currentTimestamp) <
                                    minimumInvalidationTemperatureKelvin) {
            continue;
        }
        if (chartBoundsOverlapSphericalCap(explorer, radiusMeters, craterEdit.preparedGeometry.centerDirection,
                                           craterEdit.outerBoundingRadiusMeters, minimumChartMeters,
                                           maximumChartMeters)) {
            return true;
        }
    }
    for (const auto& patch : ledger.depositedVoxelPatches) {
        if (chartBoundsOverlapDepositedPatch(patch, ledger.currentTimestamp, explorer, radiusMeters, minimumChartMeters,
                                             maximumChartMeters, incandescentOnly)) {
            return true;
        }
    }
    return false;
}

double computeLiveBolideCraterVerticalExpansionMeters(const LiveBolideCraterLedger& ledger,
                                                      const surfaceExplorer::SurfaceExplorer& explorer,
                                                      double radiusMeters, glm::dvec2 minimumChartMeters,
                                                      glm::dvec2 maximumChartMeters) noexcept {
    double maximumExpansionMeters = 0.0;
    for (const auto& craterEdit : ledger.craters) {
        if (chartBoundsOverlapSphericalCap(explorer, radiusMeters, craterEdit.preparedGeometry.centerDirection,
                                           craterEdit.outerBoundingRadiusMeters, minimumChartMeters,
                                           maximumChartMeters)) {
            const double reliefExtent = 1.25 * std::max(static_cast<double>(craterEdit.crater.excavationDepthMeters),
                                                        static_cast<double>(craterEdit.crater.rimHeightMeters)) +
                                        4.0;
            maximumExpansionMeters = std::max(maximumExpansionMeters, reliefExtent);
        }
    }
    for (const auto& patch : ledger.depositedVoxelPatches) {
        if (chartBoundsOverlapDepositedPatch(patch, ledger.currentTimestamp, explorer, radiusMeters, minimumChartMeters,
                                             maximumChartMeters, false)) {
            maximumExpansionMeters =
                std::max(maximumExpansionMeters, static_cast<double>(patch.maximumAddedHeightMeters) + 1.0);
        }
    }
    return maximumExpansionMeters;
}

bool applyLiveBolideCraterLedgerOverlay(const LiveBolideCraterLedger& ledger, glm::dvec3 surfaceDirection,
                                        double& elevationMetersInOut, float& surfaceTemperatureKelvinInOut,
                                        glm::vec3& matteAlbedoRgbInOut, bool includeDepositedVoxels,
                                        surfaceExplorer::ImpactCraterOpticalState* sharedOpticalStateInOut) noexcept {
    if (ledger.craters.empty() && (!includeDepositedVoxels || ledger.depositedVoxelPatches.empty())) {
        return false;
    }
    const core::Vector3Double queryDirection{surfaceDirection.x, surfaceDirection.y, surfaceDirection.z};
    bool modified = false;
    double aggregatedExcavationDepthMeters = 0.0;
    double aggregatedWallTalusFraction = 0.0;
    double aggregatedEjectaThicknessMeters = 0.0;
    double aggregatedEjectaRayIntensity = 0.0;
    double aggregatedBrecciaDamageBoost = 0.0;
    double aggregatedBoulderCoverage = 0.0;
    bool hasOpticalOverlay = false;

    for (const auto& craterEdit : ledger.craters) {
        const auto& geometry = craterEdit.preparedGeometry;
        const double normalDot = core::computeDotProduct(queryDirection, geometry.centerDirection);
        if (normalDot < craterEdit.minimumNormalDot) {
            continue;
        }
        double radialDistanceMeters = 0.0;
        const auto profile = simulation::crustalImpacts::evaluatePreparedObliqueCraterAtDirection(
            craterEdit.crater, geometry, queryDirection, craterEdit.planetRadiusMeters, &radialDistanceMeters,
            craterEdit.surfaceGravityMetersPerSecondSquared, true,
            std::max(craterEdit.analyticalEjectaVolumeScale, 0.0), false);
        const double excavationProgress = evaluateBolideCraterExcavationProgress(craterEdit, ledger.currentTimestamp);
        if (profile.elevationDeltaMeters == 0.0 && profile.ejectaThicknessMeters == 0.0 &&
            profile.brecciaDamageBoost == 0.0 && profile.wallTalusFraction == 0.0 &&
            profile.ejectaRayIntensity == 0.0 && profile.boulderCoverage == 0.0) {
            continue;
        }
        if (excavationProgress > 0.0) {
            elevationMetersInOut += profile.elevationDeltaMeters * excavationProgress;
            modified = true;
        }

        double ellipticalNormalizedRadius = radialDistanceMeters / std::max(geometry.rimRadiusMeters, 1.0e-6);
        if (geometry.isOblique) {
            const double rawAlong = core::computeDotProduct(queryDirection, geometry.downrangeAxis);
            const double rawCross = core::computeDotProduct(queryDirection, geometry.crossrangeAxis);
            const double projectedSine = std::hypot(rawAlong, rawCross);
            if (projectedSine > 1.0e-15) {
                const double scaleToMeters = radialDistanceMeters / projectedSine;
                const double normalizedAlong = (rawAlong * scaleToMeters) / geometry.semiMajorAxisMeters;
                const double normalizedCross = (rawCross * scaleToMeters) / geometry.semiMinorAxisMeters;
                ellipticalNormalizedRadius = std::hypot(normalizedAlong, normalizedCross);
            } else {
                ellipticalNormalizedRadius = 0.0;
            }
        }

        if (ellipticalNormalizedRadius < 1.15) {
            const double centerFloorKelvin =
                evaluateBolideCraterFloorTemperatureKelvin(craterEdit, ledger.currentTimestamp);
            const double ambientKelvin =
                std::max(craterEdit.ambientFloorTemperatureKelvin, static_cast<double>(surfaceTemperatureKelvinInOut));
            const double thermalRadialWeight =
                1.0 - simulation::crustalImpacts::evaluateCubicSmoothstep(0.45, 1.12, ellipticalNormalizedRadius);
            const double localTemperatureKelvin =
                ambientKelvin + thermalRadialWeight * std::max(0.0, centerFloorKelvin - ambientKelvin);
            surfaceTemperatureKelvinInOut =
                std::max(surfaceTemperatureKelvinInOut, static_cast<float>(localTemperatureKelvin));
            modified = true;
        }

        if (excavationProgress > 0.0) {
            aggregatedExcavationDepthMeters = std::max(
                aggregatedExcavationDepthMeters, profile.exposedOpticalExcavationDepthMeters * excavationProgress);
            aggregatedWallTalusFraction =
                std::max(aggregatedWallTalusFraction, profile.wallTalusFraction * excavationProgress);
            aggregatedEjectaThicknessMeters += profile.ejectaThicknessMeters * excavationProgress;
            aggregatedEjectaRayIntensity =
                std::max(aggregatedEjectaRayIntensity, profile.ejectaRayIntensity * excavationProgress);
            aggregatedBrecciaDamageBoost =
                std::max(aggregatedBrecciaDamageBoost, profile.brecciaDamageBoost * excavationProgress);
            aggregatedBoulderCoverage =
                std::max(aggregatedBoulderCoverage, profile.boulderCoverage * excavationProgress);
            hasOpticalOverlay = true;
        }
    }

    if (hasOpticalOverlay) {
        if (sharedOpticalStateInOut != nullptr) {
            surfaceExplorer::composeImpactCraterOpticalWithLiveOverlay(
                *sharedOpticalStateInOut, matteAlbedoRgbInOut, aggregatedExcavationDepthMeters,
                aggregatedWallTalusFraction, aggregatedEjectaThicknessMeters, aggregatedEjectaRayIntensity,
                aggregatedBrecciaDamageBoost, aggregatedBoulderCoverage);
        } else {
            surfaceExplorer::applyImpactCraterOpticalOverlay(
                aggregatedExcavationDepthMeters, aggregatedWallTalusFraction, aggregatedEjectaThicknessMeters,
                aggregatedEjectaRayIntensity, aggregatedBrecciaDamageBoost, aggregatedBoulderCoverage, 0.0,
                matteAlbedoRgbInOut);
        }
    }

    if (!includeDepositedVoxels) {
        return modified;
    }

    for (const auto& patch : ledger.depositedVoxelPatches) {
        if (patch.columns.empty() ||
            core::computeDotProduct(queryDirection, patch.boundingCenterDirection) < patch.minimumNormalDot) {
            continue;
        }
        glm::dvec2 chartMeters{0.0, 0.0};
        if (!projectDirectionToPatchChartMeters(patch.chartEastUnit, patch.chartUpUnit, patch.chartSouthUnit,
                                                surfaceDirection, patch.planetRadiusMeters, chartMeters)) {
            continue;
        }
        const std::int32_t cellX = static_cast<std::int32_t>(std::floor(chartMeters.x * depositedVoxelCellsPerMeter));
        const std::int32_t cellY = static_cast<std::int32_t>(std::floor(chartMeters.y * depositedVoxelCellsPerMeter));
        if (cellX < patch.minimumCellX || cellX > patch.maximumCellX || cellY < patch.minimumCellY ||
            cellY > patch.maximumCellY) {
            continue;
        }
        if (const auto* deposited = findDepositedVoxelColumn(patch, cellX, cellY); deposited != nullptr) {
            elevationMetersInOut += static_cast<double>(deposited->addedHeightMeters);
            matteAlbedoRgbInOut = deposited->matteAlbedoRgb;
            const double cooledKelvin = evaluateDepositedVoxelTemperatureKelvin(*deposited, ledger.currentTimestamp);
            surfaceTemperatureKelvinInOut = std::max(surfaceTemperatureKelvinInOut, static_cast<float>(cooledKelvin));
            modified = true;
        }
    }

    return modified;
}

} // namespace derivean::engine::surfaceBolides
