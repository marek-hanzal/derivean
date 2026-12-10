#include "tectonic-plates/fn/ProjectPlatesNoNetRotation.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"
#include "tectonic-plates/constant/TectonicPlateConstants.hpp"
#include "tectonic-plates/fn/SymmetricTensor3x3Operations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::simulation::tectonicPlates {

void projectPlatesOntoNoNetRotationFrame(const sphere::VoronoiSphereGrid& grid,
                                         const std::unordered_map<std::uint32_t, std::size_t>& plateSlotByIdentifier,
                                         TectonicPlatePlanetState& plateState) {
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t plateCount = plateState.plates.size();
    const double radiusMeters = grid.planetRadiusMeters;
    if (cellCount == 0U || plateCount == 0U || radiusMeters <= 0.0 || grid.totalSurfaceAreaSquareMeters <= 0.0) {
        return;
    }

    SymmetricTensor3x3 globalInertiaTensor{};
    math::Vector3Double globalAngularMomentum{0.0, 0.0, 0.0};
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto slotIterator = plateSlotByIdentifier.find(plateState.cells[cellIndex].plateIdentifier);
        if (slotIterator == plateSlotByIdentifier.end()) {
            continue;
        }
        const double area = grid.cellAreasSquareMeters[cellIndex];
        const auto positionMeters = math::scaleVector(grid.cellDirections[cellIndex], radiusMeters);
        const auto& angularVelocity = plateState.plates[slotIterator->second].eulerPoleAngularVelocityRadiansPerSecond;
        accumulateRotationResistanceTensor(globalInertiaTensor, positionMeters, area);
        globalAngularMomentum = math::addVectors(
            globalAngularMomentum,
            math::scaleVector(
                math::computeCrossProduct(positionMeters, math::computeCrossProduct(angularVelocity, positionMeters)),
                area));
    }

    const auto netRotationAngularVelocity =
        solveSymmetricPositiveDefinite3x3(globalInertiaTensor, globalAngularMomentum);
    for (auto& record : plateState.plates) {
        record.eulerPoleAngularVelocityRadiansPerSecond =
            math::subtractVectors(record.eulerPoleAngularVelocityRadiansPerSecond, netRotationAngularVelocity);
    }

    // Cap continuous spherical speed upper bound R * |omega_p| uniformly so published speed stays within the sanity
    // cap everywhere on the sphere (including L=5 resampled points between L=4 centers) while keeping NNR exact.
    double continuousMaximumSurfaceSpeed = 0.0;
    for (auto& record : plateState.plates) {
        record.maximumSpeedMetersPerSecond = 0.0;
        const double plateBoundSpeed =
            radiusMeters * math::computeVectorLength(record.eulerPoleAngularVelocityRadiansPerSecond);
        continuousMaximumSurfaceSpeed = std::max(continuousMaximumSurfaceSpeed, plateBoundSpeed);
    }
    if (continuousMaximumSurfaceSpeed > maximumPlateSurfaceSpeedMetersPerSecond &&
        continuousMaximumSurfaceSpeed > 0.0) {
        const double uniformScale = maximumPlateSurfaceSpeedMetersPerSecond / continuousMaximumSurfaceSpeed;
        for (auto& record : plateState.plates) {
            record.eulerPoleAngularVelocityRadiansPerSecond =
                math::scaleVector(record.eulerPoleAngularVelocityRadiansPerSecond, uniformScale);
        }
    }

    std::vector<double> plateSpeedSquaredAreaSums(plateCount, 0.0);
    double globalSpeedSquaredAreaSum = 0.0;
    double globalMaximumSpeed = 0.0;
    math::Vector3Double residualAngularMomentum{0.0, 0.0, 0.0};

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        auto& cellState = plateState.cells[cellIndex];
        const auto slotIterator = plateSlotByIdentifier.find(cellState.plateIdentifier);
        if (slotIterator == plateSlotByIdentifier.end()) {
            cellState.plateVelocityMetersPerSecond = {};
            cellState.plateSpeedMetersPerSecond = 0.0;
            continue;
        }
        const std::size_t slot = slotIterator->second;
        const auto positionMeters = math::scaleVector(grid.cellDirections[cellIndex], radiusMeters);
        const auto velocity =
            math::computeCrossProduct(plateState.plates[slot].eulerPoleAngularVelocityRadiansPerSecond, positionMeters);
        const double speed = math::computeVectorLength(velocity);
        const double area = grid.cellAreasSquareMeters[cellIndex];
        cellState.plateVelocityMetersPerSecond = velocity;
        cellState.plateSpeedMetersPerSecond = speed;
        plateSpeedSquaredAreaSums[slot] += speed * speed * area;
        plateState.plates[slot].maximumSpeedMetersPerSecond =
            std::max(plateState.plates[slot].maximumSpeedMetersPerSecond, speed);
        globalSpeedSquaredAreaSum += speed * speed * area;
        globalMaximumSpeed = std::max(globalMaximumSpeed, speed);
        residualAngularMomentum = math::addVectors(
            residualAngularMomentum, math::scaleVector(math::computeCrossProduct(positionMeters, velocity), area));
    }

    for (std::size_t slot = 0U; slot < plateCount; ++slot) {
        auto& record = plateState.plates[slot];
        record.rootMeanSquareSpeedMetersPerSecond =
            record.areaSquareMeters > 0.0 ? std::sqrt(plateSpeedSquaredAreaSums[slot] / record.areaSquareMeters) : 0.0;
    }

    plateState.netLithosphereRotationRadiansPerSecond =
        math::computeVectorLength(solveSymmetricPositiveDefinite3x3(globalInertiaTensor, residualAngularMomentum));
    plateState.activePlateCount = static_cast<std::uint32_t>(plateCount);
    plateState.rootMeanSquarePlateSpeedMetersPerSecond =
        std::sqrt(globalSpeedSquaredAreaSum / grid.totalSurfaceAreaSquareMeters);
    plateState.maximumPlateSpeedMetersPerSecond = globalMaximumSpeed;
}

} // namespace derivean::simulation::tectonicPlates
