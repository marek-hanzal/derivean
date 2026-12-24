#include "column-aeolian/fn/EvaluateColumnAeolianBedformPotentials.hpp"

#include "column-aeolian/fn/EvaluateAeolianSubaerialExposure.hpp"
#include "crustal-impacts/fn/EvaluateImpactGardenedRegolith.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <span>

namespace derivean::simulation::columnAeolian::detail {
namespace {

[[nodiscard]] double computeLocalTopographicSlopeGradient(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                          std::span<const double> elevationMeters,
                                                          std::uint32_t cellIndex) noexcept {
    const auto& center = grid.cellDirections[cellIndex];
    const auto& eastAxis = grid.cellEastTangents[cellIndex];
    const auto& northAxis = grid.cellNorthTangents[cellIndex];
    const double radiusMeters = std::max(grid.planetRadiusMeters, 1.0);
    const double selfElevation = elevationMeters[cellIndex];
    double eastCross = 0.0;
    double eastSquaredOffsetSum = 0.0;
    double northCross = 0.0;
    double northSquaredOffsetSum = 0.0;
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighbor = grid.cellNeighborIndices[cellIndex][slot];
        if (neighbor >= grid.totalCellCount) {
            continue;
        }
        const core::Vector3Double offset = core::subtractVectors(grid.cellDirections[neighbor], center);
        const double deltaEast = core::computeDotProduct(offset, eastAxis) * radiusMeters;
        const double deltaNorth = core::computeDotProduct(offset, northAxis) * radiusMeters;
        const double deltaHeight = elevationMeters[neighbor] - selfElevation;
        eastCross += deltaHeight * deltaEast;
        eastSquaredOffsetSum += deltaEast * deltaEast;
        northCross += deltaHeight * deltaNorth;
        northSquaredOffsetSum += deltaNorth * deltaNorth;
    }
    const double slopeEast = eastSquaredOffsetSum > 1.0 ? (eastCross / eastSquaredOffsetSum) : 0.0;
    const double slopeNorth = northSquaredOffsetSum > 1.0 ? (northCross / northSquaredOffsetSum) : 0.0;
    return std::hypot(slopeEast, slopeNorth);
}

} // namespace

double computeLocalShorelineFreeboardExposure(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                              const planetColumns::PlanetColumns& columns,
                                              std::uint32_t cellIndex) noexcept {
    if (columns.waterMassKilograms[cellIndex] > 0.0) {
        return 0.0;
    }
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    double highestAdjacentWaterLevel = -std::numeric_limits<double>::infinity();
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighbor = grid.cellNeighborIndices[cellIndex][slot];
        if (neighbor < grid.totalCellCount && columns.waterMassKilograms[neighbor] > 0.0) {
            const double neighborDepth = columns.waterMassKilograms[neighbor] /
                                         (std::max(grid.cellAreasSquareMeters[neighbor], 1.0) * waterDensity);
            highestAdjacentWaterLevel =
                std::max(highestAdjacentWaterLevel, columns.elevationMeters[neighbor] + neighborDepth);
        }
    }
    return computeSubaerialShorelineExposureFactor(columns.elevationMeters[cellIndex], highestAdjacentWaterLevel);
}

void evaluateColumnAeolianBedformPotentials(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const planetColumns::PlanetColumns& columns,
    const columnHydrosphere::ColumnHydrologicDrainageSnapshot& drainageSnapshot, std::uint32_t columnIndex,
    double exposedSurfaceFactor, double localFrictionVelocityMetersPerSecond, double wetImpactThresholdMetersPerSecond,
    double localSaltationMassFluxKilogramsPerMeterSecond, double referenceFluxScaleKilogramsPerMeterSecond,
    bool hasImpactFluence, bool hasPrecipitationField, double localPrecipitationMetersPerSecond,
    double localAridityIndex, float& sandAccumulationPotentialOut, float& deflationLagPotentialOut) noexcept {
    constexpr double inverseBasaltDensity = 1.0 / planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double inverseFelsicDensity = 1.0 / planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double inverseIronDensity = 1.0 / planetColumns::referenceIronDensityKilogramsPerCubicMeter;

    const double silicateVolume = columns.basaltMassKilograms[columnIndex] * inverseBasaltDensity +
                                  columns.felsicMassKilograms[columnIndex] * inverseFelsicDensity;
    const double ironVolume = columns.surfaceIronMassKilograms[columnIndex] * inverseIronDensity;
    const double totalCrustVolume = silicateVolume + ironVolume;
    const double silicateExposure =
        totalCrustVolume > 0.0 ? std::clamp(silicateVolume / totalCrustVolume, 0.0, 1.0) : 0.0;
    const double ironLagFraction = totalCrustVolume > 0.0 ? std::clamp(ironVolume / totalCrustVolume, 0.0, 1.0) : 0.0;

    const double damage = std::clamp(columns.brittleDamage[columnIndex], 0.0, 1.0);
    const double regolithStrength =
        hasImpactFluence ? crustalImpacts::computeVertexGardenedRegolithStrength(columns.impactCraters, columnIndex)
                         : 0.0;
    const double looseSandSupply = silicateExposure * std::min(1.0, 0.35 + 0.45 * damage + 0.50 * regolithStrength);

    const double aridityFactor = (hasPrecipitationField && localPrecipitationMetersPerSecond == 0.0)
                                     ? 1.0
                                     : math::evaluateSmoothStep(0.8, 3.0, localAridityIndex);
    const double fluxIntensity =
        localSaltationMassFluxKilogramsPerMeterSecond /
        (localSaltationMassFluxKilogramsPerMeterSecond + 0.25 * referenceFluxScaleKilogramsPerMeterSecond);
    const double localSlope = computeLocalTopographicSlopeGradient(grid, columns.elevationMeters, columnIndex);
    double trappingFactor = 1.0 - math::evaluateSmoothStep(0.005, 0.035, localSlope);
    if (columnIndex < drainageSnapshot.downhillFlowEast.size() &&
        columnIndex < drainageSnapshot.downhillFlowNorth.size() &&
        drainageSnapshot.downhillFlowEast[columnIndex] == 0.0f &&
        drainageSnapshot.downhillFlowNorth[columnIndex] == 0.0f) {
        trappingFactor = std::max(trappingFactor, 0.85);
    }

    sandAccumulationPotentialOut = static_cast<float>(
        std::clamp(exposedSurfaceFactor * aridityFactor * fluxIntensity * looseSandSupply * trappingFactor, 0.0, 1.0));

    const double shearRatio =
        std::isfinite(wetImpactThresholdMetersPerSecond) && wetImpactThresholdMetersPerSecond > 0.0
            ? (localFrictionVelocityMetersPerSecond / wetImpactThresholdMetersPerSecond)
            : 0.0;
    const double shearIntensity = math::evaluateSmoothStep(0.25, 1.50, shearRatio);
    const double steepSlopeFactor = math::evaluateSmoothStep(0.004, 0.030, localSlope);
    const double scourAndLagFactor =
        std::clamp(steepSlopeFactor + 0.85 * ironLagFraction + 0.25 * (1.0 - looseSandSupply), 0.0, 1.0);
    deflationLagPotentialOut = static_cast<float>(
        std::clamp(exposedSurfaceFactor * aridityFactor * shearIntensity * scourAndLagFactor, 0.0, 1.0));
}

} // namespace derivean::simulation::columnAeolian::detail
