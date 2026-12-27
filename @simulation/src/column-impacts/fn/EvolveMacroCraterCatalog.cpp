#include "column-impacts/fn/EvolveMacroCraterCatalog.hpp"

#include "column-impacts/constant/ColumnImpactConstants.hpp"
#include "column-impacts/fn/EvaluateColumnAeolianCraterExposure.hpp"
#include "column-impacts/fn/EvolveMacroCraterCatalogInternal.hpp"
#include "column-impacts/fn/InterpolateColumnPlateVelocity.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/VoronoiGridGeometryCache.hpp"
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
    const double aeolianDiffusivity = std::max(surfaceResurfacing.aeolianCraterDiffusivitySquareMetersPerSecond, 0.0);
    const double unroutedAeolianSeaLevelElevationMeters =
        aeolianDiffusivity > 0.0 ? resolveUnroutedAeolianSeaLevelElevationMeters(columns, workQueue)
                                 : -std::numeric_limits<double>::infinity();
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

                // Semigroup-invariant fluvial, glacial, and coastal bedrock denudation (Craddock & Howard 2002; Howard
                // 2007): removing one relief scale H = max(10 m, 0.65 * (h_rim + 0.5 * d_exc)) lowers rim by 1 - 1/e.
                if (hostCell < surfaceResurfacing.cellStepErodedRockDepthMeters.size() && timeFraction > 0.0) {
                    const double rawErodedRockDepthMeters =
                        static_cast<double>(surfaceResurfacing.cellStepErodedRockDepthMeters[hostCell]);
                    if (std::isfinite(rawErodedRockDepthMeters) && rawErodedRockDepthMeters > 0.0) {
                        const double erodedRockDepthIncrementMeters = rawErodedRockDepthMeters * timeFraction;
                        const double craterReliefScaleMeters =
                            computeCraterDenudationReliefScaleMeters(static_cast<double>(crater.rimHeightMeters),
                                                                     static_cast<double>(crater.excavationDepthMeters));
                        retentionFactor *=
                            std::exp(-std::min(erodedRockDepthIncrementMeters / craterReliefScaleMeters, 60.0));
                    }
                }

                const double tectonicStrain = columns.strainRatePerSecond[hostCell] * effectiveDurationSeconds;
                if (tectonicStrain > 0.0) {
                    retentionFactor *= std::exp(
                        -std::min(tectonicStrain / crustalImpacts::craterTectonicDegradationStrainScale, 60.0));
                }

                // Semigroup-invariant aeolian crater abrasion & rim-to-floor infill diffusion (Golombek et al. 2006,
                // 2014; Fassett & Thomson 2014): tau_aeolian = 4 * kappa_aeolian * dt / R_rim^2, strictly masked to
                // subaerial, ice-free, bare or sparsely vegetated host columns (0.0 underwater).
                if (aeolianDiffusivity > 0.0 && effectiveDurationSeconds > 0.0) {
                    const double aeolianExposure = computeColumnAeolianCraterExposureFactor(
                        columns, hostCell, unroutedAeolianSeaLevelElevationMeters);
                    if (aeolianExposure > 0.0) {
                        const double rimRadius = std::max(static_cast<double>(crater.rimRadiusMeters), 1.0);
                        const double aeolianOpticalDepth =
                            ((4.0 * aeolianDiffusivity * effectiveDurationSeconds) / (rimRadius * rimRadius)) *
                            competence * aeolianExposure;
                        retentionFactor *= std::exp(-std::min(aeolianOpticalDepth, 60.0));
                    }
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

    return detail::retainOrEvictMacroCraters(columns, inputCount, gravityMetersPerSecondSquared, workspace);
}

} // namespace derivean::simulation::columnImpacts
