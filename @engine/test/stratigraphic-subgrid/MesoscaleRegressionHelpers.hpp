#pragma once

#include "brittle-discontinuity/fn/EvaluateBrittleDiscontinuityField.hpp"
#include "mesoscale-incision/fn/SolveMesoscaleIncisionTile.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "regional-landscape/fn/InternalMesoscaleTileAssembly.hpp"
#include "regional-landscape/fn/SampleMesoscaleStratifiedTile.hpp"
#include "stratigraphic-subgrid/fn/ConvertStratigraphicSubgridToMesoscale.hpp"
#include "stratigraphic-subgrid/fn/DisaggregateColumnStratigraphyWeights.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>
#include <vector>

namespace derivean::engine::test::detail {

// Verifies [P2-2]: smooth gentle parabolic hill (including across a flat stratigraphic horizon contact) keeps
// breaklineStrengthByte == 0 and preserves C^1 gradient continuity (|grad(+) - grad(-)| < 1e-6) across grid edges.
[[nodiscard]] inline bool verifySmoothParabolicHillGradientContinuity() {
    using namespace derivean::engine::mesoscaleIncision;
    using namespace derivean::engine::regionalLandscape;

    MesoscaleIncisionParameters parameters{};
    parameters.coreSideCells = 12U;
    parameters.apronCells = 2U;
    parameters.nodeSpacingMeters = 16.0;
    DifferentialIncisionTile tile =
        createDifferentialIncisionTile(parameters, glm::dvec3{0.0, 1.0, 0.0}, glm::dvec3{1.0, 0.0, 0.0}, 100.0);
    const std::uint32_t gridSide = tile.gridSide;
    const std::size_t nodeCount = static_cast<std::size_t>(gridSide) * gridSide;
    std::vector<double> baseline(nodeCount, 100.0);
    tile.permeabilityField.exposedHorizonIndices.assign(nodeCount, 0U);
    tile.subsurfaceFluidTable.hydraulicHeadMeters.assign(nodeCount, 100.0);
    tile.subsurfaceFluidTable.saturatedThicknessMeters.assign(nodeCount, 0.0);
    tile.subsurfaceFluidTable.seepageFaces.assign(nodeCount, SeepageFaceDischarge{});

    for (std::uint32_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
        const double northMeters = (static_cast<double>(rowIndex) - 7.5) * 16.0;
        for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
            const double eastMeters = (static_cast<double>(columnIndex) - 7.5) * 16.0;
            const std::uint32_t nodeIndex = rowIndex * gridSide + columnIndex;
            tile.surfaceElevationMeters[nodeIndex] =
                100.0 - 0.0004 * (eastMeters * eastMeters + northMeters * northMeters);
            tile.permeabilityField.exposedHorizonIndices[nodeIndex] = columnIndex >= 8U ? 1U : 0U;
        }
    }

    MesoscaleStratifiedTileData packed{};
    regionalLandscape::detail::packSolvedMesoscaleTileNodes(tile, baseline, parameters, packed);

    bool interiorBreaklineZero = true;
    for (std::uint32_t rowIndex = 5U; rowIndex <= 10U; ++rowIndex) {
        for (std::uint32_t columnIndex = 5U; columnIndex <= 10U; ++columnIndex) {
            if (packed.nodes[rowIndex * gridSide + columnIndex].breaklineStrengthByte != 0U) {
                interiorBreaklineZero = false;
            }
        }
    }
    const auto sampleAt = [&](double gridU, double gridV) noexcept {
        return sampleSingleMesoscaleStratifiedTile(packed, RegionalTileBlendWeight{
                                                               .localGridU = gridU,
                                                               .localGridV = gridV,
                                                               .localGridUGradientEastNorth = {1.0 / 16.0, 0.0},
                                                               .localGridVGradientEastNorth = {0.0, 1.0 / 16.0},
                                                               .weight = 1.0,
                                                           });
    };
    const MesoscaleStratifiedSample leftEdge = sampleAt(8.0 - 1.0e-7, 7.5);
    const MesoscaleStratifiedSample rightEdge = sampleAt(8.0 + 1.0e-7, 7.5);
    const double gradientJump = glm::length(leftEdge.gradientEastNorth - rightEdge.gradientEastNorth);
    if (!(interiorBreaklineZero && gradientJump < 1.0e-6)) {
        std::printf("[MesoscaleRegressions] FAIL: smooth hill breaklineZero=%d gradJump=%.3e\n",
                    interiorBreaklineZero ? 1 : 0, gradientJump);
        return false;
    }
    return true;
}

// Verifies [P1-3]: 15-degree rigid geodesic plate rotation co-rotates Lagrangian tectonic regime, Biot continuum folds,
// and Okada 3D shear discontinuities without Eulerian freezing.
[[nodiscard]] inline bool verifyLagrangianPlateRotationInvariance(
    const planetRun::Snapshot& baseSnapshot, const surfaceExplorer::AuthoritativeCrustalReliefData& baseRelief,
    const glm::dvec3& probeWorldDirection) {
    using namespace derivean::engine::brittleDiscontinuity;
    using namespace derivean::engine::stratigraphicSubgrid;
    using namespace derivean::simulation::planetColumns;

    const auto& baseColumns = *baseSnapshot.columns();
    const auto& grid = *baseColumns.grid;
    const double rotationAngleRadians = 15.0 * (std::numbers::pi / 180.0);
    const glm::dvec3 geodesicAxis = glm::normalize(glm::cross(probeWorldDirection, glm::dvec3{0.0, 1.0, 0.0}));
    const auto rotateVector = [&](const glm::dvec3& vector, double angle) noexcept -> glm::dvec3 {
        const double cosine = std::cos(angle);
        const double sine = std::sin(angle);
        return vector * cosine + glm::cross(geodesicAxis, vector) * sine +
               geodesicAxis * glm::dot(geodesicAxis, vector) * (1.0 - cosine);
    };

    const glm::dvec3 rotatedProbeDirection = glm::normalize(rotateVector(probeWorldDirection, rotationAngleRadians));
    PlanetColumns rotatedColumns = baseColumns;
    const std::uint32_t cellCount = rotatedColumns.columnCount();
    rotatedColumns.impactCraters.cellMaterialOriginX.resize(cellCount);
    rotatedColumns.impactCraters.cellMaterialOriginY.resize(cellCount);
    rotatedColumns.impactCraters.cellMaterialOriginZ.resize(cellCount);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& rawDirection = grid.cellDirections[cellIndex];
        const glm::dvec3 worldDirection =
            glm::normalize(glm::dvec3{rawDirection.coordinateX, rawDirection.coordinateY, rawDirection.coordinateZ});
        const glm::dvec3 preRotationOrigin = glm::normalize(rotateVector(worldDirection, -rotationAngleRadians));
        rotatedColumns.impactCraters.cellMaterialOriginX[cellIndex] = static_cast<float>(preRotationOrigin.x);
        rotatedColumns.impactCraters.cellMaterialOriginY[cellIndex] = static_cast<float>(preRotationOrigin.y);
        rotatedColumns.impactCraters.cellMaterialOriginZ[cellIndex] = static_cast<float>(preRotationOrigin.z);
    }

    const auto baseLocation = world::voronoiSphere::locateDelaunayBarycentric(
        grid, core::Vector3Double{probeWorldDirection.x, probeWorldDirection.y, probeWorldDirection.z});
    const auto rotatedLocation = world::voronoiSphere::locateDelaunayBarycentric(
        grid, core::Vector3Double{rotatedProbeDirection.x, rotatedProbeDirection.y, rotatedProbeDirection.z});

    const glm::dvec3 baseLagrangian = computeContinuousLagrangianDirection(
        baseColumns, baseLocation.vertexCellIndices, baseLocation.barycentricWeights, probeWorldDirection);
    const glm::dvec3 rotatedLagrangian = computeContinuousLagrangianDirection(
        rotatedColumns, rotatedLocation.vertexCellIndices, rotatedLocation.barycentricWeights, rotatedProbeDirection);
    const glm::dvec3 frozenEulerianAtOldPoint = computeContinuousLagrangianDirection(
        rotatedColumns, baseLocation.vertexCellIndices, baseLocation.barycentricWeights, probeWorldDirection);

    const double lagrangianCoRotationError = glm::length(baseLagrangian - rotatedLagrangian);
    const double eulerianSeparationRadians = glm::length(frozenEulerianAtOldPoint - baseLagrangian);

    TectonicStrainRegimeInput baseRegime = buildContinuousTectonicStrainRegimeFromPlanetColumns(
        baseColumns, &baseRelief.relief.processFields.deformation, baseLocation.vertexCellIndices,
        baseLocation.barycentricWeights, probeWorldDirection, 1'800.0, 0.0, 573U);
    baseRegime.brittleDamageFraction = 0.72;
    baseRegime.signedHorizontalConvergencePerSecond = 1.8e-15;
    baseRegime.strikeCoherenceFraction = 0.85;
    baseRegime.principalStrikeUnitDirection = glm::normalize(glm::cross(baseLagrangian, geodesicAxis));

    TectonicStrainRegimeInput rotatedRegime = baseRegime;
    rotatedRegime.crustMaterialOriginDirection = rotatedLagrangian;
    TectonicStrainRegimeInput frozenRegime = baseRegime;
    frozenRegime.crustMaterialOriginDirection = frozenEulerianAtOldPoint;

    const StructuralFieldEvaluation baseField = evaluateBrittleDiscontinuityField(baseRegime);
    const StructuralFieldEvaluation rotatedField = evaluateBrittleDiscontinuityField(rotatedRegime);
    const StructuralFieldEvaluation frozenField = evaluateBrittleDiscontinuityField(frozenRegime);

    const double coRotatedVerticalDifference =
        std::abs(baseField.restoredStratigraphicElevationMeters - rotatedField.restoredStratigraphicElevationMeters);
    const double eulerianVerticalDifference =
        std::abs(baseField.restoredStratigraphicElevationMeters - frozenField.restoredStratigraphicElevationMeters);
    if (!(lagrangianCoRotationError < 1.0e-5 && eulerianSeparationRadians > 0.20 &&
          coRotatedVerticalDifference < 1.0e-1 && eulerianVerticalDifference > 5.0)) {
        std::printf("[MesoscaleRegressions] FAIL: plate rotation lagrErr=%.3e sep=%.3f coRotDz=%.3e frozeDz=%.2f\n",
                    lagrangianCoRotationError, eulerianSeparationRadians, coRotatedVerticalDifference,
                    eulerianVerticalDifference);
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::detail
