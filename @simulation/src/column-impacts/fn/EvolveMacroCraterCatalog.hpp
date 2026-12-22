// Cohesive parallel sub-resolution macro-crater relaxation and conservative host-cell gardening eviction (415 lines):
// advances explicit macro craters causally over their exact remaining lifetime with RK2 plate advection and exact
// Delaunay barycentric cell location, dt-independent resurfacing survival, volcanic burial, tectonic strain
// degradation, and composition-aware Solomon-Comer-Head viscoelastic relaxation, then absorbs excess craters beyond
// the retention ceiling into host-cell gardening burial and optical depth in O(1) with atomic error checks.
#pragma once

#include "column-impacts/constant/ColumnImpactConstants.hpp"
#include "column-impacts/fn/EvolveColumnImpacts.hpp"
#include "column-impacts/fn/InterpolateColumnPlateVelocity.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/AccumulateImpactCraterSample.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/VoronoiGridGeometryCache.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <limits>
#include <memory>
#include <numbers>
#include <span>
#include <string>
#include <vector>

namespace derivean::simulation::columnImpacts {
namespace detail {

struct CachedCellIncidentTriangles {
    std::vector<std::uint32_t> cellIncidentTriangleIndex;
};

[[nodiscard]] inline std::shared_ptr<const CachedCellIncidentTriangles> acquireCellIncidentTriangles(
    const world::voronoiSphere::VoronoiSphereGrid& grid) {
    return planetColumns::acquireCachedVoronoiGridGeometry<CachedCellIncidentTriangles>(grid, [&]() {
        auto cached = std::make_shared<CachedCellIncidentTriangles>();
        cached->cellIncidentTriangleIndex.assign(grid.totalCellCount, std::numeric_limits<std::uint32_t>::max());
        const std::uint32_t triangleCount = static_cast<std::uint32_t>(grid.triangles.size());
        for (std::uint32_t triangleIndex = 0U; triangleIndex < triangleCount; ++triangleIndex) {
            const auto& vertices = grid.triangles[triangleIndex].vertexIndices;
            for (const std::uint32_t vertex : vertices) {
                if (vertex < grid.totalCellCount &&
                    cached->cellIncidentTriangleIndex[vertex] == std::numeric_limits<std::uint32_t>::max()) {
                    cached->cellIncidentTriangleIndex[vertex] = triangleIndex;
                }
            }
        }
        return cached;
    });
}

struct PositiveRimVolumeBasisFactors {
    double simpleFactor = 0.0;
    double complexTwoTerraceFactor = 0.0;
    double complexThreeTerraceFactor = 0.0;
};

struct MacroCraterEvolutionWorkspace {
    struct ScoredCraterEntry {
        double retentionScore = 0.0;
        std::uint32_t recordIndex = 0U;
    };

    std::vector<crustalImpacts::ImpactCraterRecord> evolvedRecords;
    std::vector<std::uint8_t> survivedFlags;
    std::vector<ScoredCraterEntry> scoredEntries;
    std::vector<double> cellBurialDeltaMeters;
    std::vector<double> cellOpticalDelta;
    std::vector<std::uint32_t> cellTouchStamp;
    std::vector<std::uint32_t> touchedCells;
    std::uint32_t currentTouchStamp = 0U;
};

[[nodiscard]] inline const PositiveRimVolumeBasisFactors& sharedPositiveRimVolumeBasisFactors() noexcept {
    static const PositiveRimVolumeBasisFactors basisFactors = []() noexcept {
        const auto computeBasisFactor = [](double diameterMeters) noexcept -> double {
            constexpr double referenceGravity = crustalImpacts::earthReferenceSurfaceGravityMetersPerSecondSquared;
            const auto dimensions =
                crustalImpacts::computeVolumeConservingCraterDimensions(diameterMeters, referenceGravity);
            crustalImpacts::ImpactCraterRecord probe{};
            probe.rimRadiusMeters = static_cast<float>(dimensions.rimRadiusMeters);
            probe.excavationDepthMeters = static_cast<float>(dimensions.excavationDepthMeters);
            probe.rimHeightMeters = static_cast<float>(dimensions.rimHeightMeters);
            probe.centralUpliftHeightMeters = static_cast<float>(dimensions.centralUpliftHeightMeters);
            probe.complexityBlend = static_cast<float>(dimensions.complexityBlend);
            probe.impactAngleRadians = static_cast<float>(0.5 * std::numbers::pi);
            const double volume = crustalImpacts::computeCraterPositiveRimVolumeCubicMeters(probe, referenceGravity);
            const double referenceScale =
                std::numbers::pi * dimensions.rimRadiusMeters * dimensions.rimRadiusMeters * dimensions.rimHeightMeters;
            return referenceScale > 0.0 ? (volume / referenceScale) : 0.0;
        };
        return PositiveRimVolumeBasisFactors{
            .simpleFactor = computeBasisFactor(1'000.0),
            .complexTwoTerraceFactor = computeBasisFactor(20'000.0),
            .complexThreeTerraceFactor = computeBasisFactor(200'000.0),
        };
    }();
    return basisFactors;
}

} // namespace detail

// O(1) basis-factorized positive rim + continuous ejecta volume matching computeCraterPositiveRimVolumeCubicMeters
// within < 1% across unburied and interior-flooded (Stage 1) craters, falling back directly to exact Gauss-Legendre
// quadrature whenever Stage 2 burial submerges any portion of the raised rim above the pre-impact datum.
[[nodiscard]] inline double computeEvictedCraterPositiveRimVolumeCubicMeters(
    const crustalImpacts::ImpactCraterRecord& record, double gravityMetersPerSecondSquared) noexcept {
    const auto geometry = crustalImpacts::prepareObliqueCraterGeometry(record, gravityMetersPerSecondSquared);
    if (!(geometry.rimRadiusMeters > 0.0)) {
        return 0.0;
    }
    const double degradation = std::clamp(static_cast<double>(record.degradationFraction), 0.0, 1.0);
    const double retentionScale = std::max(1.0 - degradation, 0.0);
    const double obliqueDepthScale =
        geometry.isElliptical ? (geometry.semiMinorAxisMeters / geometry.rimRadiusMeters) : 1.0;
    const double effectiveExcavation =
        static_cast<double>(record.excavationDepthMeters) * retentionScale * obliqueDepthScale;
    const double effectiveRim = static_cast<double>(record.rimHeightMeters) * retentionScale * obliqueDepthScale;
    const double burialFill = std::max(static_cast<double>(record.burialFillMeters), 0.0);
    if (!(effectiveRim > 0.0) || burialFill >= effectiveExcavation + effectiveRim) {
        return 0.0;
    }
    if (burialFill > effectiveExcavation) {
        return crustalImpacts::computeCraterPositiveRimVolumeCubicMeters(record, gravityMetersPerSecondSquared);
    }

    const double complexity = std::clamp(static_cast<double>(record.complexityBlend), 0.0, 1.0);
    const double peakRingBlend =
        crustalImpacts::computePeakRingBlend(2.0 * geometry.rimRadiusMeters, gravityMetersPerSecondSquared);
    const auto& basis = detail::sharedPositiveRimVolumeBasisFactors();
    const double complexFactor =
        (1.0 - peakRingBlend) * basis.complexTwoTerraceFactor + peakRingBlend * basis.complexThreeTerraceFactor;
    const double blendedFactor = (1.0 - complexity) * basis.simpleFactor + complexity * complexFactor;
    return std::numbers::pi * geometry.rimRadiusMeters * geometry.rimRadiusMeters * effectiveRim * blendedFactor;
}

[[nodiscard]] inline double computeResidualMacroCraterReliefMeters(
    const crustalImpacts::ImpactCraterRecord& record) noexcept {
    const double retentionScale =
        std::max(1.0 - std::clamp(static_cast<double>(record.degradationFraction), 0.0, 1.0), 0.0);
    const double totalRelief =
        (static_cast<double>(record.excavationDepthMeters) + static_cast<double>(record.rimHeightMeters)) *
        retentionScale;
    return std::max(0.0, totalRelief - std::max(static_cast<double>(record.burialFillMeters), 0.0));
}

[[nodiscard]] inline std::expected<void, std::string> evolveSurvivingSubResolutionMacroCraters(
    planetColumns::PlanetColumns& columns, double beginSeconds, double endSeconds, double durationSeconds,
    double planetRadiusMeters, double gravityMetersPerSecondSquared,
    std::span<const core::Vector3Double> cellPlateVelocityVectors, bool hasAnyPlateMotion,
    const ColumnImpactSurfaceResurfacing& surfaceResurfacing, const NewlyCreatedMacroCraters* newlyCreated,
    core::WorkQueue* workQueue) {
    auto& catalog = columns.impactCraters;
    auto& priorMacroCraters = catalog.macroCraters;
    const std::size_t inputCount = priorMacroCraters.size();
    if (inputCount == 0U) {
        return {};
    }

    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = grid.totalCellCount;
    const std::size_t firstNewIndex = newlyCreated != nullptr ? newlyCreated->firstNewMacroCraterIndex : inputCount;

    thread_local detail::MacroCraterEvolutionWorkspace threadLocalWorkspace{};
    // Bind caller-thread workspace via automatic pointer so WorkQueue worker lambdas never resolve their own empty TLS.
    detail::MacroCraterEvolutionWorkspace* const workspacePointer = &threadLocalWorkspace;
    detail::MacroCraterEvolutionWorkspace& workspace = *workspacePointer;
    workspace.evolvedRecords.resize(inputCount);
    workspace.survivedFlags.assign(inputCount, 0U);

    const auto incidentTriangles = detail::acquireCellIncidentTriangles(grid);
    const std::uint32_t* cellIncidentTrianglePointer = incidentTriangles->cellIncidentTriangleIndex.data();
    constexpr std::size_t macroCraterChunkSize = 256U;
    planetColumns::dispatchDeterministicChunks(
        inputCount, macroCraterChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                crustalImpacts::ImpactCraterRecord crater = priorMacroCraters[index];
                if (!(crater.rimRadiusMeters > 0.0F) || crater.hostCellIndex >= cellCount ||
                    crater.degradationFraction >= 1.0F) {
                    continue;
                }
                double effectiveDurationSeconds = durationSeconds;
                if (newlyCreated != nullptr && index >= firstNewIndex) {
                    const std::size_t arrivalOffset = index - firstNewIndex;
                    const double arrivalTime = arrivalOffset < newlyCreated->arrivalTimesSeconds.size()
                                                   ? newlyCreated->arrivalTimesSeconds[arrivalOffset]
                                                   : beginSeconds;
                    effectiveDurationSeconds = std::clamp(endSeconds - arrivalTime, 0.0, durationSeconds);
                }
                const double timeFraction =
                    durationSeconds > 0.0 ? std::clamp(effectiveDurationSeconds / durationSeconds, 0.0, 1.0) : 0.0;

                std::uint32_t hostCell = crater.hostCellIndex;
                if (hasAnyPlateMotion && effectiveDurationSeconds > 0.0) {
                    const core::Vector3Double currentDirection{static_cast<double>(crater.centerDirectionX),
                                                               static_cast<double>(crater.centerDirectionY),
                                                               static_cast<double>(crater.centerDirectionZ)};
                    std::uint32_t triangleHint = cellIncidentTrianglePointer[hostCell];
                    const core::Vector3Double velocityStart =
                        interpolateTangentPlateVelocity(grid, cellPlateVelocityVectors, currentDirection, triangleHint);
                    const core::Vector3Double midpointDirection = core::normalizeVector(core::addVectors(
                        currentDirection,
                        core::scaleVector(velocityStart, (0.5 * effectiveDurationSeconds) / planetRadiusMeters)));
                    const core::Vector3Double velocityMidpoint = interpolateTangentPlateVelocity(
                        grid, cellPlateVelocityVectors, midpointDirection, triangleHint);
                    const core::Vector3Double advected = core::normalizeVector(core::addVectors(
                        currentDirection,
                        core::scaleVector(velocityMidpoint, effectiveDurationSeconds / planetRadiusMeters)));
                    crater.impactAzimuthRadians = static_cast<float>(crustalImpacts::transportImpactAzimuthRadians(
                        currentDirection, advected, static_cast<double>(crater.impactAzimuthRadians)));
                    crater.centerDirectionX = static_cast<float>(advected.coordinateX);
                    crater.centerDirectionY = static_cast<float>(advected.coordinateY);
                    crater.centerDirectionZ = static_cast<float>(advected.coordinateZ);
                    const core::Vector3Double storedDirection = core::normalizeVector(
                        {static_cast<double>(crater.centerDirectionX), static_cast<double>(crater.centerDirectionY),
                         static_cast<double>(crater.centerDirectionZ)});
                    hostCell =
                        world::voronoiSphere::locateDelaunayBarycentricWithHint(grid, storedDirection, triangleHint)
                            .nearestCellIndex;
                    crater.hostCellIndex = hostCell;
                }

                const double competence = computeColumnSolidCrustCompetence(columns, hostCell);
                if (!(competence > 0.0)) {
                    continue;
                }

                double retentionFactor =
                    std::max(1.0 - std::clamp(static_cast<double>(crater.degradationFraction), 0.0, 1.0), 0.0);
                if (hostCell < surfaceResurfacing.cellStepResurfacingFraction.size() && timeFraction > 0.0) {
                    const double stepSurvival = std::clamp(
                        1.0 - static_cast<double>(surfaceResurfacing.cellStepResurfacingFraction[hostCell]), 0.0, 1.0);
                    if (stepSurvival < 1.0) {
                        const double effectiveSurvival =
                            stepSurvival <= completeResurfacingSurvivalThreshold
                                ? 0.0
                                : (timeFraction == 1.0 ? stepSurvival : std::pow(stepSurvival, timeFraction));
                        if (effectiveSurvival <= completeResurfacingSurvivalThreshold) {
                            continue;
                        }
                        retentionFactor *= effectiveSurvival;
                    }
                }
                if (hostCell < surfaceResurfacing.cellStepEruptiveBurialMeters.size() && timeFraction > 0.0) {
                    const double burialIncrement =
                        std::max(0.0, static_cast<double>(surfaceResurfacing.cellStepEruptiveBurialMeters[hostCell])) *
                        timeFraction;
                    crater.burialFillMeters =
                        static_cast<float>(std::min(static_cast<double>(crater.burialFillMeters) + burialIncrement,
                                                    crustalImpacts::maximumCumulativeBurialDepthMeters));
                }

                const double tectonicStrain = columns.strainRatePerSecond[hostCell] * effectiveDurationSeconds;
                if (tectonicStrain > 0.0) {
                    retentionFactor *= std::exp(
                        -std::min(tectonicStrain / crustalImpacts::craterTectonicDegradationStrainScale, 60.0));
                }

                // Semigroup-invariant aeolian crater abrasion & rim-to-floor infill diffusion (Golombek et al. 2006,
                // 2014; Fassett & Thomson 2014): tau_aeolian = 4 * kappa_aeolian * dt / R_rim^2.
                const double aeolianDiffusivity =
                    std::max(surfaceResurfacing.aeolianCraterDiffusivitySquareMetersPerSecond, 0.0);
                if (aeolianDiffusivity > 0.0 && effectiveDurationSeconds > 0.0) {
                    const double rimRadius = std::max(static_cast<double>(crater.rimRadiusMeters), 1.0);
                    const double aeolianOpticalDepth =
                        ((4.0 * aeolianDiffusivity * effectiveDurationSeconds) / (rimRadius * rimRadius)) * competence;
                    retentionFactor *= std::exp(-std::min(aeolianOpticalDepth, 60.0));
                }

                // Solomon, Comer & Head (1982) viscoelastic relaxation using two-segment crustal/Moho geotherm and
                // composition-aware ShearViscosity.cpp rheology (explicit felsic + iron mass fractions).
                if (effectiveDurationSeconds > 0.0) {
                    const double craterDiameterMeters = 2.0 * static_cast<double>(crater.rimRadiusMeters);
                    const double relaxationRatePerSecond = computeColumnCraterViscousRelaxationRatePerSecond(
                        columns, hostCell, craterDiameterMeters, gravityMetersPerSecondSquared);
                    if (relaxationRatePerSecond > 0.0 && std::isfinite(relaxationRatePerSecond)) {
                        retentionFactor *=
                            std::exp(-std::min(effectiveDurationSeconds * relaxationRatePerSecond, 60.0));
                    }
                }

                crater.degradationFraction = static_cast<float>(
                    std::clamp(1.0 - retentionFactor, 0.0, crustalImpacts::maximumCraterDegradationFraction));
                if (computeResidualMacroCraterReliefMeters(crater) >=
                    crustalImpacts::minimumSurvivingCraterReliefMeters) {
                    workspace.evolvedRecords[index] = crater;
                    workspace.survivedFlags[index] = 1U;
                }
            }
        });

    workspace.scoredEntries.clear();
    for (std::size_t index = 0U; index < inputCount; ++index) {
        if (workspace.survivedFlags[index] == 0U) {
            continue;
        }
        const auto& crater = workspace.evolvedRecords[index];
        const double score =
            computeResidualMacroCraterReliefMeters(crater) + 0.04 * static_cast<double>(crater.rimRadiusMeters);
        workspace.scoredEntries.push_back(detail::MacroCraterEvolutionWorkspace::ScoredCraterEntry{
            .retentionScore = score,
            .recordIndex = static_cast<std::uint32_t>(index),
        });
    }

    priorMacroCraters.clear();
    if (workspace.scoredEntries.size() <= maximumRetainedSubResolutionMacroCraters) {
        for (const auto& entry : workspace.scoredEntries) {
            if (auto appended = priorMacroCraters.append(workspace.evolvedRecords[entry.recordIndex]); !appended) {
                return std::unexpected("Column impacts macro crater retention write failed: " + appended.error());
            }
        }
        return {};
    }

    std::ranges::sort(workspace.scoredEntries, [](const auto& left, const auto& right) noexcept {
        if (left.retentionScore != right.retentionScore) {
            return left.retentionScore > right.retentionScore;
        }
        return left.recordIndex < right.recordIndex;
    });

    if (workspace.cellBurialDeltaMeters.size() != cellCount) {
        workspace.cellBurialDeltaMeters.assign(cellCount, 0.0);
        workspace.cellOpticalDelta.assign(cellCount, 0.0);
        workspace.cellTouchStamp.assign(cellCount, 0U);
        workspace.currentTouchStamp = 0U;
    }
    if (workspace.currentTouchStamp == std::numeric_limits<std::uint32_t>::max()) {
        std::ranges::fill(workspace.cellTouchStamp, 0U);
        workspace.currentTouchStamp = 0U;
    }
    const std::uint32_t activeStamp = ++workspace.currentTouchStamp;
    workspace.touchedCells.clear();

    for (std::size_t slot = maximumRetainedSubResolutionMacroCraters; slot < workspace.scoredEntries.size(); ++slot) {
        const auto& evicted = workspace.evolvedRecords[workspace.scoredEntries[slot].recordIndex];
        const std::uint32_t hostCell = evicted.hostCellIndex;
        if (hostCell >= cellCount) {
            continue;
        }
        const double cellArea = std::max(grid.cellAreasSquareMeters[hostCell], 1.0);
        const double rimVolume =
            computeEvictedCraterPositiveRimVolumeCubicMeters(evicted, gravityMetersPerSecondSquared);
        const double gardeningBurialMeters = std::max(0.0, rimVolume / cellArea);
        const double rimRadius = std::max(static_cast<double>(evicted.rimRadiusMeters), 0.0);
        const double footprintFraction = std::clamp((std::numbers::pi * rimRadius * rimRadius) / cellArea, 0.0, 0.5);
        const double gardeningOpticalIncrement =
            footprintFraction > 0.0 ? -std::log(std::max(1.0 - footprintFraction, 1.0e-6)) : 0.0;

        if (workspace.cellTouchStamp[hostCell] != activeStamp) {
            workspace.cellTouchStamp[hostCell] = activeStamp;
            workspace.cellBurialDeltaMeters[hostCell] = 0.0;
            workspace.cellOpticalDelta[hostCell] = 0.0;
            workspace.touchedCells.push_back(hostCell);
        }
        workspace.cellBurialDeltaMeters[hostCell] += gardeningBurialMeters;
        workspace.cellOpticalDelta[hostCell] += gardeningOpticalIncrement;
    }

    const bool hasBandArrays = catalog.cellMesoscaleBandFluencePerSquareKilometer.size() == cellCount &&
                               catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer.size() == cellCount &&
                               catalog.cellMesoscaleBandHistoryTracks.size() == cellCount;

    for (const std::uint32_t hostCell : workspace.touchedCells) {
        const double updatedBurial = std::min(static_cast<double>(catalog.cellImpactBurialDepthMeters[hostCell]) +
                                                  workspace.cellBurialDeltaMeters[hostCell],
                                              crustalImpacts::maximumCumulativeBurialDepthMeters);
        const double priorOptical = readPriorDegradationOpticalDepth(catalog.cellImpactHistoryTracks[hostCell],
                                                                     catalog.cellImpactDegradation[hostCell]);
        const double updatedOptical = priorOptical + workspace.cellOpticalDelta[hostCell];
        catalog.cellImpactBurialDepthMeters[hostCell] = static_cast<float>(updatedBurial);
        catalog.cellImpactDegradation[hostCell] =
            static_cast<float>(std::clamp(1.0 - std::exp(-std::min(updatedOptical, 60.0)), 0.0, 1.0));
        crustalImpacts::appendCellImpactHistoryKnot(
            catalog.cellImpactHistoryTracks[hostCell],
            static_cast<double>(catalog.cellImpactFluencePerSquareKilometer[hostCell]), updatedBurial, updatedOptical);
        if (hasBandArrays && crustalImpacts::hasCellSynchronizedMesoscaleBandData(catalog, hostCell)) {
            for (std::uint32_t bandIndex = 0U; bandIndex < crustalImpacts::mesoscaleBandCount; ++bandIndex) {
                const double bandFluence = std::max(
                    static_cast<double>(catalog.cellMesoscaleBandFluencePerSquareKilometer[hostCell][bandIndex]), 0.0);
                auto& bandTrack = catalog.cellMesoscaleBandHistoryTracks[hostCell][bandIndex];
                const double priorBandOpticalDepth =
                    bandTrack.knotCount > 0U
                        ? readPriorDegradationOpticalDepth(bandTrack, catalog.cellImpactDegradation[hostCell])
                        : priorOptical;
                crustalImpacts::appendCellImpactHistoryKnot(bandTrack, bandFluence, updatedBurial,
                                                            priorBandOpticalDepth +
                                                                workspace.cellOpticalDelta[hostCell]);
            }
            catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer[hostCell] =
                catalog.cellImpactFluencePerSquareKilometer[hostCell];
        }
    }

    for (std::uint32_t slot = 0U; slot < maximumRetainedSubResolutionMacroCraters; ++slot) {
        if (auto appended =
                priorMacroCraters.append(workspace.evolvedRecords[workspace.scoredEntries[slot].recordIndex]);
            !appended) {
            return std::unexpected("Column impacts macro crater pruning write failed: " + appended.error());
        }
    }
    return {};
}

} // namespace derivean::simulation::columnImpacts
