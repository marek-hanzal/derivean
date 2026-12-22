#pragma once

#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnFracture::detail {

inline void addOuterProductToMatrixBlock(double* matrixData, std::size_t dimension, std::size_t rowOffset,
                                         std::size_t columnOffset, const core::Vector3Double& rowVector,
                                         const core::Vector3Double& columnVector, double scale) noexcept {
    const double rowValues[3] = {rowVector.coordinateX, rowVector.coordinateY, rowVector.coordinateZ};
    const double columnValues[3] = {columnVector.coordinateX, columnVector.coordinateY, columnVector.coordinateZ};
    for (std::size_t row = 0U; row < 3U; ++row) {
        const double scaledRow = scale * rowValues[row];
        double* destinationRow = matrixData + (rowOffset + row) * dimension + columnOffset;
        destinationRow[0U] += scaledRow * columnValues[0U];
        destinationRow[1U] += scaledRow * columnValues[1U];
        destinationRow[2U] += scaledRow * columnValues[2U];
    }
}

inline void accumulateCrossPlateEdgeCoupling(const world::voronoiSphere::VoronoiSphereEdge& edge,
                                             std::uint32_t firstCell, std::uint32_t secondCell, std::int32_t firstPlate,
                                             std::int32_t secondPlate, double springStiffness,
                                             const core::Vector3Double* directionsData, double* targetMatrix,
                                             std::size_t dimension) noexcept {
    const core::Vector3Double firstTorqueAxis =
        core::computeCrossProduct(directionsData[firstCell], edge.outwardTangentFromFirst);
    const core::Vector3Double secondTorqueAxis =
        core::computeCrossProduct(directionsData[secondCell], edge.outwardTangentFromSecond);
    if (firstPlate >= 0) {
        const std::size_t firstOffset = static_cast<std::size_t>(firstPlate) * 3U;
        addOuterProductToMatrixBlock(targetMatrix, dimension, firstOffset, firstOffset, firstTorqueAxis,
                                     firstTorqueAxis, springStiffness);
    }
    if (secondPlate >= 0) {
        const std::size_t secondOffset = static_cast<std::size_t>(secondPlate) * 3U;
        addOuterProductToMatrixBlock(targetMatrix, dimension, secondOffset, secondOffset, secondTorqueAxis,
                                     secondTorqueAxis, springStiffness);
    }
    if (firstPlate >= 0 && secondPlate >= 0) {
        const std::size_t firstOffset = static_cast<std::size_t>(firstPlate) * 3U;
        const std::size_t secondOffset = static_cast<std::size_t>(secondPlate) * 3U;
        addOuterProductToMatrixBlock(targetMatrix, dimension, firstOffset, secondOffset, firstTorqueAxis,
                                     secondTorqueAxis, springStiffness);
        addOuterProductToMatrixBlock(targetMatrix, dimension, secondOffset, firstOffset, secondTorqueAxis,
                                     firstTorqueAxis, springStiffness);
    }
}

} // namespace derivean::simulation::columnFracture::detail
