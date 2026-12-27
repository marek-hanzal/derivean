#include "column-tectonics/fn/CellStrainRateTensor.hpp"

#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>

namespace derivean::simulation::columnTectonics {
namespace {

[[nodiscard]] CellVelocityGradient2D evaluateCellIntactWeightedGradient(
    const StaticOrthographicCellStencil& stencil, const core::Vector3Double& east, const core::Vector3Double& north,
    const core::Vector3Double* velocities, const double* damageData, std::size_t cellIndex) noexcept {
    const std::uint8_t neighborCount = stencil.neighborCount;
    const auto& velocitySelf = velocities[cellIndex];
    const double selfEast = core::computeDotProduct(velocitySelf, east);
    const double selfNorth = core::computeDotProduct(velocitySelf, north);

    bool uniformIncidentEdgeDamage = true;
    if (damageData != nullptr && neighborCount > 0U) {
        const double firstEdgeDamage = damageData[stencil.edgeIndices[0U]];
        for (std::uint8_t slot = 1U; slot < neighborCount; ++slot) {
            if (damageData[stencil.edgeIndices[slot]] != firstEdgeDamage) {
                uniformIncidentEdgeDamage = false;
                break;
            }
        }
    }

    if (uniformIncidentEdgeDamage) {
        if (stencil.unweightedValid == 0U) {
            return {};
        }
        CellVelocityGradient2D gradient{};
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const auto& velocityNeighbor = velocities[stencil.neighborIndices[slot]];
            const double cosineAngle = stencil.cosineAngles[slot];
            const double deltaEast = core::computeDotProduct(velocityNeighbor, east) - cosineAngle * selfEast;
            const double deltaNorth = core::computeDotProduct(velocityNeighbor, north) - cosineAngle * selfNorth;
            const double weightEast = stencil.unweightedGradientWeightEast[slot];
            const double weightNorth = stencil.unweightedGradientWeightNorth[slot];
            gradient.rateEastEastPerSecond += deltaEast * weightEast;
            gradient.rateEastNorthPerSecond += deltaEast * weightNorth;
            gradient.rateNorthEastPerSecond += deltaNorth * weightEast;
            gradient.rateNorthNorthPerSecond += deltaNorth * weightNorth;
        }
        return gradient;
    }

    double gramEastEast = 0.0;
    double gramEastNorth = 0.0;
    double gramNorthNorth = 0.0;
    double rightEastEast = 0.0;
    double rightEastNorth = 0.0;
    double rightNorthEast = 0.0;
    double rightNorthNorth = 0.0;
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const double intactFraction = std::clamp(1.0 - damageData[stencil.edgeIndices[slot]], 0.0, 1.0);
        const double weight = intactFraction * intactFraction + 1.0e-10;
        const auto& velocityNeighbor = velocities[stencil.neighborIndices[slot]];
        const double cosineAngle = stencil.cosineAngles[slot];
        const double displacementEast = stencil.displacementEast[slot];
        const double displacementNorth = stencil.displacementNorth[slot];
        const double deltaEast = core::computeDotProduct(velocityNeighbor, east) - cosineAngle * selfEast;
        const double deltaNorth = core::computeDotProduct(velocityNeighbor, north) - cosineAngle * selfNorth;
        const double weightedEast = weight * displacementEast;
        const double weightedNorth = weight * displacementNorth;
        gramEastEast += weightedEast * displacementEast;
        gramEastNorth += weightedEast * displacementNorth;
        gramNorthNorth += weightedNorth * displacementNorth;
        rightEastEast += deltaEast * weightedEast;
        rightEastNorth += deltaEast * weightedNorth;
        rightNorthEast += deltaNorth * weightedEast;
        rightNorthNorth += deltaNorth * weightedNorth;
    }
    const double determinant = gramEastEast * gramNorthNorth - gramEastNorth * gramEastNorth;
    const double trace = gramEastEast + gramNorthNorth;
    if (!(determinant > 1.0e-12 * trace * trace)) {
        return {};
    }
    const double inverseDeterminant = 1.0 / determinant;
    return CellVelocityGradient2D{
        .rateEastEastPerSecond = (gramNorthNorth * rightEastEast - gramEastNorth * rightEastNorth) * inverseDeterminant,
        .rateEastNorthPerSecond = (gramEastEast * rightEastNorth - gramEastNorth * rightEastEast) * inverseDeterminant,
        .rateNorthEastPerSecond =
            (gramNorthNorth * rightNorthEast - gramEastNorth * rightNorthNorth) * inverseDeterminant,
        .rateNorthNorthPerSecond =
            (gramEastEast * rightNorthNorth - gramEastNorth * rightNorthEast) * inverseDeterminant,
    };
}

template <typename CellGradientConsumer>
void dispatchCellIntactWeightedGradients(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                         std::span<const core::Vector3Double> plateVelocityVectorsMetersPerSecond,
                                         std::span<const double> edgeDamage,
                                         const StaticStrainRateGeometry* cachedGeometry, core::WorkQueue* workQueue,
                                         CellGradientConsumer&& consumer) {
    const std::uint32_t cellCount = grid.totalCellCount;
    std::shared_ptr<const StaticStrainRateGeometry> ownedGeometry;
    if (cachedGeometry == nullptr) {
        ownedGeometry = acquireStaticStrainRateGeometry(grid);
        cachedGeometry = ownedGeometry.get();
    }
    const auto* stencils = cachedGeometry->cellStencils.data();
    const auto* eastTangents = grid.cellEastTangents.data();
    const auto* northTangents = grid.cellNorthTangents.data();
    const auto* velocities = plateVelocityVectorsMetersPerSecond.data();
    const double* damageData = edgeDamage.empty() ? nullptr : edgeDamage.data();
    const std::size_t chunkSize = (cellCount >= 16384U) ? 2048U : planetColumns::deterministicColumnChunkSize;

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const auto gradient =
                    evaluateCellIntactWeightedGradient(stencils[cellIndex], eastTangents[cellIndex],
                                                       northTangents[cellIndex], velocities, damageData, cellIndex);
                consumer(cellIndex, gradient);
            }
        });
}

} // namespace

void computeCellStrainRateSecondInvariant(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                          std::span<const core::Vector3Double> plateVelocityVectorsMetersPerSecond,
                                          std::vector<double>& cellStrainRatePerSecondOutput,
                                          core::WorkQueue* workQueue) {
    cellStrainRatePerSecondOutput.assign(grid.totalCellCount, 0.0);
    double* strainRateOutputPointer = cellStrainRatePerSecondOutput.data();
    dispatchCellIntactWeightedGradients(
        grid, plateVelocityVectorsMetersPerSecond, {}, nullptr, workQueue,
        [strainRateOutputPointer](std::size_t cellIndex, const CellVelocityGradient2D& gradient) noexcept {
            const double rateShear = 0.5 * (gradient.rateEastNorthPerSecond + gradient.rateNorthEastPerSecond);
            strainRateOutputPointer[cellIndex] =
                std::sqrt(0.5 * (gradient.rateEastEastPerSecond * gradient.rateEastEastPerSecond +
                                 gradient.rateNorthNorthPerSecond * gradient.rateNorthNorthPerSecond +
                                 2.0 * rateShear * rateShear));
        });
}

void computeIntactWeightedCellVelocityGradientsPerSecond(
    const world::voronoiSphere::VoronoiSphereGrid& grid,
    std::span<const core::Vector3Double> plateVelocityVectorsMetersPerSecond, std::span<const double> edgeDamage,
    std::vector<CellVelocityGradient2D>& cellVelocityGradientsPerSecondOutput, core::WorkQueue* workQueue,
    const StaticStrainRateGeometry* cachedGeometry) {
    cellVelocityGradientsPerSecondOutput.resize(grid.totalCellCount);
    CellVelocityGradient2D* gradientOutputPointer = cellVelocityGradientsPerSecondOutput.data();
    dispatchCellIntactWeightedGradients(
        grid, plateVelocityVectorsMetersPerSecond, edgeDamage, cachedGeometry, workQueue,
        [gradientOutputPointer](std::size_t cellIndex, const CellVelocityGradient2D& gradient) noexcept {
            gradientOutputPointer[cellIndex] = gradient;
        });
}

void computeIntactWeightedCellVorticityPerSecond(
    const world::voronoiSphere::VoronoiSphereGrid& grid,
    std::span<const core::Vector3Double> plateVelocityVectorsMetersPerSecond, std::span<const double> edgeDamage,
    std::vector<double>& cellVorticityPerSecondOutput, core::WorkQueue* workQueue,
    const StaticStrainRateGeometry* cachedGeometry) {
    cellVorticityPerSecondOutput.resize(grid.totalCellCount);
    double* vorticityOutputPointer = cellVorticityPerSecondOutput.data();
    dispatchCellIntactWeightedGradients(
        grid, plateVelocityVectorsMetersPerSecond, edgeDamage, cachedGeometry, workQueue,
        [vorticityOutputPointer](std::size_t cellIndex, const CellVelocityGradient2D& gradient) noexcept {
            vorticityOutputPointer[cellIndex] =
                0.5 * (gradient.rateNorthEastPerSecond - gradient.rateEastNorthPerSecond);
        });
}

} // namespace derivean::simulation::columnTectonics
