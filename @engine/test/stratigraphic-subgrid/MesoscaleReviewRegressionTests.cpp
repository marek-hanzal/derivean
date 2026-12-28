#include "brittle-discontinuity/constant/BrittleDiscontinuityConstants.hpp"
#include "brittle-discontinuity/schema/ShearDiscontinuityPlane.hpp"
#include "regional-landscape/fn/MesoscaleTileBlendSet.hpp"
#include "regional-landscape/fn/SolveMesoscaleStratifiedTile.hpp"
#include "regional-landscape/service/RegionalLandscapeCache.hpp"
#include "stratigraphic-subgrid/MesoscaleCouplingTestFixture.hpp"
#include "stratigraphic-subgrid/MesoscaleRegressionHelpers.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/EvaluatePlanetaryCascadePoint.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>

namespace derivean::engine::test {

// Verifies [P1-2], [P1-3], [P1-4], [P2-2], and [P3-1] regressions end-to-end.
[[nodiscard]] bool verifyMesoscaleReviewRegressions() {
    using namespace derivean::engine::brittleDiscontinuity;
    using namespace derivean::engine::regionalLandscape;
    using namespace derivean::engine::surfaceExplorer;

    if (!detail::verifySmoothParabolicHillGradientContinuity()) {
        return false;
    }

    core::WorkQueue fourThreadQueue(4U);
    const planetRun::Snapshot snapshot = detail::buildStratifiedMountainSnapshot(fourThreadQueue);
    const auto& columns = *snapshot.columns();
    const double radiusMeters = columns.parameters.referenceRadiusMeters;
    const auto reliefData = acquireAuthoritativeCrustalReliefData(snapshot, &fourThreadQueue);
    if (!reliefData || !reliefData->relief.processFields.regionalLandscapeCache) {
        return false;
    }

    const glm::dvec3 highlandCenter = glm::normalize(glm::dvec3{1.0, 0.15, 0.12});
    const glm::dvec3 flankAnchor = detail::offsetDirectionOnSphere(highlandCenter, radiusMeters, 220'000.0, 80'000.0);
    if (!detail::verifyLagrangianPlateRotationInvariance(snapshot, *reliefData, flankAnchor)) {
        return false;
    }

    // [P1-2] & [P3-1]: Unblended adjacent-tile seam agreement across an active oblique 50 km 3D discontinuity scarp
    // on a mountain flank, verifying tight unblended node parity and zero 2 km rectilinear step cliffs.
    const std::uint32_t mesoscaleTilesPerFace =
        computeMesoscaleTilesPerCubeFace(reliefData->relief.processFields.regionalLandscapeCache->tilesPerCubeFace());
    const RegionalTileBlendSet anchorBlend =
        evaluateMesoscaleTileBlendSet(flankAnchor, radiusMeters, mesoscaleTilesPerFace);
    const RegionalLandscapeTileKey leftKey = anchorBlend.entries[0U].tileKey;
    const RegionalLandscapeTileKey rightKey{
        .cubeFaceIndex = leftKey.cubeFaceIndex,
        .tileColumn = leftKey.tileColumn + 1U,
        .tileRow = leftKey.tileRow,
    };
    const glm::dvec3 seamCenterDirection = mesoscaleTileGridNodeToUnitDirection(
        rightKey, mesoscaleTilesPerFace, static_cast<double>(mesoscaleTileApronCells),
        static_cast<double>(mesoscaleTileApronCells) + 0.5 * static_cast<double>(mesoscaleTileCoreCells));
    glm::dvec3 eastUnit{1.0, 0.0, 0.0};
    glm::dvec3 northUnit{0.0, 1.0, 0.0};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(seamCenterDirection, eastUnit, northUnit);
    const glm::dvec3 obliqueStrike = glm::normalize(eastUnit * 0.72 + northUnit * 0.694);
    const double dipRadians = 52.0 * degreesToRadiansFactor;
    const auto seamLocation = world::voronoiSphere::locateDelaunayBarycentric(
        *columns.grid, core::Vector3Double{seamCenterDirection.x, seamCenterDirection.y, seamCenterDirection.z});
    double seamBaseElevation = 0.0;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        seamBaseElevation +=
            seamLocation.barycentricWeights[corner] * columns.elevationMeters[seamLocation.vertexCellIndices[corner]];
    }
    const std::array<ShearDiscontinuityPlane, 1U> seamTestPlane{ShearDiscontinuityPlane{
        .centerOriginDirection = seamCenterDirection,
        .strikeUnitDirection = obliqueStrike,
        .upDipHorizontalUnitDirection = glm::normalize(glm::cross(seamCenterDirection, obliqueStrike)),
        .radialUpUnitDirection = seamCenterDirection,
        .referenceElevationMeters = seamBaseElevation,
        .strikeLengthMeters = 50'000.0,
        .downDipWidthMeters = 18'000.0,
        .lowerEdgeDepthMeters = 18'000.0 * std::sin(dipRadians),
        .dipAngleRadians = dipRadians,
        .strikeSlipMeters = 100.0,
        .dipSlipMeters = 280.0,
        .poissonRatio = 0.25,
    }};
    const RegionalLandscapeCache unblendedCache(RegionalLandscapeCacheConfiguration{
        .grid = columns.grid,
        .sourceColumns = snapshot.sample->columns,
        .planetRadiusMeters = radiusMeters,
        .planetSeed = snapshot.planetSeed,
    });
    const RegionalLandscapeQueryContext tileContext{
        .processFields = &reliefData->relief.processFields,
        .hydrosphere = &reliefData->relief.hydrosphere,
        .cellPlasticDamages = reliefData->relief.cellPlasticDamages,
        .cellLiquidMassFractions = reliefData->relief.cellLiquidMassFractions,
        .hasAuthoritativeSurfaceWater = reliefData->relief.hasAuthoritativeSurfaceWater,
        .filterWidthMeters = 0.0,
        .mesoscaleFilterWidthMeters = 0.0,
        .workQueue = &fourThreadQueue,
        .explicitDiscontinuityPlanes = seamTestPlane,
        .enableMesoscaleStratifiedRefinement = true,
    };
    const MesoscaleTileSolveInputs solveInputs{
        .grid = columns.grid.get(),
        .sourceColumns = snapshot.sample->columns.get(),
        .regionalCache = &unblendedCache,
        .queryContext = &tileContext,
        .planetRadiusMeters = radiusMeters,
        .planetSeed = snapshot.planetSeed,
        .mesoscaleTilesPerCubeFace = mesoscaleTilesPerFace,
    };
    const MesoscaleStratifiedTileData leftTile = solveMesoscaleStratifiedTile(leftKey, solveInputs);
    const MesoscaleStratifiedTileData rightTile = solveMesoscaleStratifiedTile(rightKey, solveInputs);

    double maximumUnblendedElevationDelta = 0.0;
    std::vector<double> unblendedHeadDeltas;
    unblendedHeadDeltas.reserve(mesoscaleTileCoreCells + 1U);
    std::uint32_t matchingHorizonCount = 0U;
    double minimumSeamDelta = 1.0e9;
    double maximumSeamDelta = -1.0e9;
    for (std::uint32_t rowIndex = mesoscaleTileApronCells; rowIndex <= mesoscaleTileApronCells + mesoscaleTileCoreCells;
         ++rowIndex) {
        const auto& leftNode =
            leftTile.nodes[rowIndex * mesoscaleTileGridSide + (mesoscaleTileApronCells + mesoscaleTileCoreCells)];
        const auto& rightNode = rightTile.nodes[rowIndex * mesoscaleTileGridSide + mesoscaleTileApronCells];
        minimumSeamDelta = std::min<double>(minimumSeamDelta, leftNode.mesoscaleElevationDeltaMeters);
        maximumSeamDelta = std::max<double>(maximumSeamDelta, leftNode.mesoscaleElevationDeltaMeters);
        maximumUnblendedElevationDelta =
            std::max<double>(maximumUnblendedElevationDelta, std::abs(leftNode.mesoscaleElevationDeltaMeters -
                                                                      rightNode.mesoscaleElevationDeltaMeters));
        unblendedHeadDeltas.push_back(
            std::abs(leftNode.subsurfaceFluidTableHeadMeters - rightNode.subsurfaceFluidTableHeadMeters));
        if (leftNode.exposedHorizonIndex == rightNode.exposedHorizonIndex) {
            ++matchingHorizonCount;
        }
    }
    std::sort(unblendedHeadDeltas.begin(), unblendedHeadDeltas.end());
    const double medianUnblendedHeadDelta = unblendedHeadDeltas[unblendedHeadDeltas.size() / 2U];
    const double matchingHorizonFraction =
        static_cast<double>(matchingHorizonCount) / static_cast<double>(unblendedHeadDeltas.size());
    const double unblendedScarpSpanMeters = maximumSeamDelta - minimumSeamDelta;

    // [P1-4]: Un-remapped mesoscaleFilterWidthMeters cascade sweep across {8, 16, 32, 64, 96, 128} m over an active
    // relief scarp/valley, verifying non-trivial monotone attenuation and exact zero mesoscaleStore misses at >= 96 m.
    const auto freshReliefData = acquireAuthoritativeCrustalReliefData(snapshot, &fourThreadQueue);
    const auto& freshCache = *freshReliefData->relief.processFields.regionalLandscapeCache;
    // Locate a real active shell-lattice fault scarp on the convergent highland (zero explicit-plane injection).
    glm::dvec3 activeCascadeProbe = seamCenterDirection;
    double activeCascadeBaseElevation = seamBaseElevation;
    auto activeCascadeLocation = seamLocation;
    const auto evalCascadeAtPoint = [&](const glm::dvec3& probeDirection, double widthMeters,
                                        const world::voronoiSphere::DelaunayBarycentricLocation& probeLocation,
                                        double baseElevation) -> double {
        UnifiedCrustalPointEvaluation evaluation{};
        evaluation.elevationMeters = baseElevation;
        applyPlanetaryCrustCratersAndHydrosphere(
            freshReliefData->relief, core::Vector3Double{probeDirection.x, probeDirection.y, probeDirection.z},
            probeLocation.nearestCellIndex, probeLocation.barycentricWeights, 285.0f, nullptr,
            &probeLocation.vertexCellIndices, true, widthMeters, evaluation);
        return evaluation.landformEvaluation.mesoscaleStratified.elevationDeltaMeters;
    };
    const double deltaAt128 =
        evalCascadeAtPoint(activeCascadeProbe, 128.0, activeCascadeLocation, activeCascadeBaseElevation);
    const double deltaAt96 =
        evalCascadeAtPoint(activeCascadeProbe, 96.0, activeCascadeLocation, activeCascadeBaseElevation);
    const std::uint64_t missesAtCoarse = freshCache.mesoscaleStatistics().cacheMisses;

    // Probe highland fault zone to pick a high-relief (> 5 m) mesoscale point for the octave sweep.
    double bestFineMagnitude = 0.0;
    for (int offsetStep = 0; offsetStep < 8; ++offsetStep) {
        const glm::dvec3 candidate =
            detail::offsetDirectionOnSphere(highlandCenter, radiusMeters, 30'000.0 * static_cast<double>(offsetStep),
                                            18'000.0 * static_cast<double>(offsetStep - 3));
        const auto candidateLocation = world::voronoiSphere::locateDelaunayBarycentric(
            *columns.grid, core::Vector3Double{candidate.x, candidate.y, candidate.z});
        double candidateBase = 0.0;
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            candidateBase += candidateLocation.barycentricWeights[corner] *
                             columns.elevationMeters[candidateLocation.vertexCellIndices[corner]];
        }
        const double candidateDelta = std::abs(evalCascadeAtPoint(candidate, 8.0, candidateLocation, candidateBase));
        if (candidateDelta > bestFineMagnitude) {
            bestFineMagnitude = candidateDelta;
            activeCascadeProbe = candidate;
            activeCascadeBaseElevation = candidateBase;
            activeCascadeLocation = candidateLocation;
        }
    }

    const std::array<double, 6U> widths{8.0, 16.0, 32.0, 64.0, 96.0, 128.0};
    std::array<double, 6U> handoffWeights{};
    std::array<double, 6U> mesoscaleDeltas{};
    for (std::size_t index = 0U; index < widths.size(); ++index) {
        handoffWeights[index] = computeMesoscaleFilterWidthHandoffWeight(widths[index]);
        mesoscaleDeltas[index] =
            evalCascadeAtPoint(activeCascadeProbe, widths[index], activeCascadeLocation, activeCascadeBaseElevation);
    }
    const bool hasActiveFineDelta = std::abs(mesoscaleDeltas[0U]) > 1.0;
    bool monotoneAttenuation = (missesAtCoarse == 0U) && (std::abs(deltaAt96) == 0.0) &&
                               (std::abs(deltaAt128) == 0.0) && hasActiveFineDelta &&
                               (std::abs(mesoscaleDeltas[0U]) > std::abs(mesoscaleDeltas[3U])) &&
                               (std::abs(mesoscaleDeltas[4U]) == 0.0) && (std::abs(mesoscaleDeltas[5U]) == 0.0);
    for (std::size_t index = 1U; index < widths.size(); ++index) {
        if (handoffWeights[index] > handoffWeights[index - 1U] + 1.0e-12 ||
            std::abs(mesoscaleDeltas[index]) > std::abs(mesoscaleDeltas[index - 1U]) + 1.0e-9) {
            monotoneAttenuation = false;
        }
    }

    if (!(!leftTile.uniformZero && !rightTile.uniformZero && unblendedScarpSpanMeters > 100.0 &&
          maximumUnblendedElevationDelta < 2.5 && medianUnblendedHeadDelta < 0.5 && matchingHorizonFraction > 0.90 &&
          monotoneAttenuation)) {
        std::printf("[MesoscaleRegressions] FAIL: scarpSpan=%.1f unblendedDz=%.3f medDh=%.3f horizMatch=%.3f "
                    "coarseMiss=%llu mono=%d deltas=[%.3f,%.3f,%.3f,%.3f,%.3f,%.3f]\n",
                    unblendedScarpSpanMeters, maximumUnblendedElevationDelta, medianUnblendedHeadDelta,
                    matchingHorizonFraction, static_cast<unsigned long long>(missesAtCoarse),
                    monotoneAttenuation ? 1 : 0, mesoscaleDeltas[0U], mesoscaleDeltas[1U], mesoscaleDeltas[2U],
                    mesoscaleDeltas[3U], mesoscaleDeltas[4U], mesoscaleDeltas[5U]);
        return false;
    }
    std::printf("[mesoscale-regressions] scarpSpan=%.1f m unblendedDz=%.3f m medDh=%.3f m horizMatch=%.3f "
                "lodDeltas=[%.2f,%.2f,%.2f,%.2f,0,0] coarseMiss=0 smoothHill=1 plateRot15deg=1 PASS\n",
                unblendedScarpSpanMeters, maximumUnblendedElevationDelta, medianUnblendedHeadDelta,
                matchingHorizonFraction, mesoscaleDeltas[0U], mesoscaleDeltas[1U], mesoscaleDeltas[2U],
                mesoscaleDeltas[3U]);
    return true;
}

} // namespace derivean::engine::test
