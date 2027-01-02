#include "column-impacts/fn/EvolveMacroCraterCatalog.hpp"

#include "column-impacts/constant/ColumnImpactConstants.hpp"
#include "column-impacts/fn/EvolveMacroCraterCatalogInternal.hpp"
#include "column-impacts/fn/InterpolateColumnPlateVelocity.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/VoronoiGridGeometryCache.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>

namespace derivean::simulation::columnImpacts {
namespace detail {

std::shared_ptr<const CachedCellIncidentTriangles> acquireCellIncidentTriangles(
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

} // namespace detail

double computeResidualMacroCraterReliefMeters(const crustalImpacts::ImpactCraterRecord& record) noexcept {
    const double retentionScale =
        std::max(1.0 - std::clamp(static_cast<double>(record.degradationFraction), 0.0, 1.0), 0.0);
    const double totalRelief =
        (static_cast<double>(record.excavationDepthMeters) + static_cast<double>(record.rimHeightMeters)) *
        retentionScale;
    return std::max(0.0, totalRelief - std::max(static_cast<double>(record.burialFillMeters), 0.0));
}

std::expected<void, std::string> evolveSurvivingSubResolutionMacroCraters(
    planetColumns::PlanetColumns& columns, double beginSeconds, double endSeconds, double durationSeconds,
    double planetRadiusMeters, double gravityMetersPerSecondSquared,
    std::span<const core::Vector3Double> cellPlateVelocityVectors, bool hasAnyPlateMotion,
    const ColumnImpactSurfaceResurfacing& surfaceResurfacing, const NewlyCreatedMacroCraters* newlyCreated,
    core::WorkQueue* workQueue) {
    auto& catalog = columns.impactCraters;
    const auto& priorMacroCraters = catalog.macroCraters;
    const std::size_t inputCount = priorMacroCraters.size();
    if (inputCount == 0U) {
        return {};
    }

    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = grid.totalCellCount;
    const std::size_t firstNewIndex = newlyCreated != nullptr ? newlyCreated->firstNewMacroCraterIndex : inputCount;

    thread_local scratchMemory::ManagedThreadLocalScratch<detail::MacroCraterEvolutionWorkspace>
        threadLocalWorkspaceScratch{};
    // Bind caller-thread workspace via automatic pointer so WorkQueue worker lambdas never resolve their own empty TLS.
    detail::MacroCraterEvolutionWorkspace* const workspacePointer = &threadLocalWorkspaceScratch.get();
    detail::MacroCraterEvolutionWorkspace& workspace = *workspacePointer;
    workspace.evolvedRecords.resize(inputCount);
    workspace.survivedFlags.assign(inputCount, 0U);

    const auto incidentTriangles = detail::acquireCellIncidentTriangles(grid);
    const std::uint32_t* cellIncidentTrianglePointer = incidentTriangles->cellIncidentTriangleIndex.data();
    const double aeolianDiffusivity = std::max(surfaceResurfacing.aeolianCraterDiffusivitySquareMetersPerSecond, 0.0);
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
                if (timeFraction > 0.0) {
                    double burialIncrementMeters = 0.0;
                    if (hostCell < surfaceResurfacing.cellStepEruptiveBurialMeters.size()) {
                        const double eruptiveMeters =
                            static_cast<double>(surfaceResurfacing.cellStepEruptiveBurialMeters[hostCell]);
                        if (std::isfinite(eruptiveMeters) && eruptiveMeters > 0.0) {
                            burialIncrementMeters += eruptiveMeters * timeFraction;
                        }
                    }
                    if (hostCell < surfaceResurfacing.cellStepSedimentBurialMeters.size()) {
                        const double sedimentMeters =
                            static_cast<double>(surfaceResurfacing.cellStepSedimentBurialMeters[hostCell]);
                        if (std::isfinite(sedimentMeters) && sedimentMeters > 0.0) {
                            burialIncrementMeters += sedimentMeters * timeFraction;
                        }
                    }
                    if (burialIncrementMeters > 0.0) {
                        crater.burialFillMeters = static_cast<float>(
                            std::min(static_cast<double>(crater.burialFillMeters) + burialIncrementMeters,
                                     crustalImpacts::maximumCumulativeBurialDepthMeters));
                    }
                }

                // Merge semigroup-invariant denudation, tectonic strain, aeolian abrasion, and Solomon-Comer-Head
                // viscoelastic relaxation optical depths into a single std::exp evaluation per macro crater.
                double stepOpticalDepthIncrement = 0.0;
                if (hostCell < surfaceResurfacing.cellStepErodedRockDepthMeters.size() && timeFraction > 0.0) {
                    const double rawErodedRockDepthMeters =
                        static_cast<double>(surfaceResurfacing.cellStepErodedRockDepthMeters[hostCell]);
                    if (std::isfinite(rawErodedRockDepthMeters) && rawErodedRockDepthMeters > 0.0) {
                        const double erodedRockDepthIncrementMeters = rawErodedRockDepthMeters * timeFraction;
                        const double craterReliefScaleMeters =
                            computeCraterDenudationReliefScaleMeters(static_cast<double>(crater.rimHeightMeters),
                                                                     static_cast<double>(crater.excavationDepthMeters));
                        stepOpticalDepthIncrement += erodedRockDepthIncrementMeters / craterReliefScaleMeters;
                    }
                }

                const double tectonicStrain = columns.strainRatePerSecond[hostCell] * effectiveDurationSeconds;
                if (tectonicStrain > 0.0) {
                    stepOpticalDepthIncrement += tectonicStrain / crustalImpacts::craterTectonicDegradationStrainScale;
                }

                if (aeolianDiffusivity > 0.0 && effectiveDurationSeconds > 0.0) {
                    const double aeolianExposure =
                        resolveColumnAeolianCraterExposure(columns, surfaceResurfacing, hostCell);
                    if (aeolianExposure > 0.0) {
                        const double rimRadius = std::max(static_cast<double>(crater.rimRadiusMeters), 1.0);
                        stepOpticalDepthIncrement +=
                            ((4.0 * aeolianDiffusivity * effectiveDurationSeconds) / (rimRadius * rimRadius)) *
                            competence * aeolianExposure;
                    }
                }

                if (effectiveDurationSeconds > 0.0) {
                    const double craterDiameterMeters = 2.0 * static_cast<double>(crater.rimRadiusMeters);
                    const double relaxationRatePerSecond = computeColumnCraterViscousRelaxationRatePerSecond(
                        columns, hostCell, craterDiameterMeters, gravityMetersPerSecondSquared);
                    if (relaxationRatePerSecond > 0.0 && std::isfinite(relaxationRatePerSecond)) {
                        stepOpticalDepthIncrement += effectiveDurationSeconds * relaxationRatePerSecond;
                    }
                }

                if (stepOpticalDepthIncrement > 0.0) {
                    retentionFactor *= std::exp(-std::min(stepOpticalDepthIncrement, 60.0));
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

    return detail::retainOrEvictMacroCraters(columns, inputCount, gravityMetersPerSecondSquared, workspace);
}

} // namespace derivean::simulation::columnImpacts
