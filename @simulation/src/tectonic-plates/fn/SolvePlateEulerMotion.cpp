#include "tectonic-plates/fn/SolvePlateEulerMotion.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "tectonic-plates/constant/TectonicPlateConstants.hpp"
#include "tectonic-plates/fn/ApplyPlateEdgeCrustForcing.hpp"
#include "tectonic-plates/fn/ClassifyPlateBoundaries.hpp"
#include "tectonic-plates/fn/ProjectPlatesNoNetRotation.hpp"
#include "tectonic-plates/fn/SolveCoupledPlateTorques.hpp"
#include "tectonic-plates/fn/SymmetricTensor3x3Operations.hpp"
#include "tectonic-plates/schema/PlatePairMarginCoupling.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <unordered_map>
#include <utility>
#include <vector>

namespace derivean::simulation::tectonicPlates {

bool solvePlateEulerMotionAndBoundaries(const sphere::VoronoiSphereGrid& grid,
                                        std::span<const secularThermal::SecularThermalCellState> thermalCells,
                                        double surfaceGravityMetersPerSecondSquared,
                                        TectonicPlatePlanetState& plateState,
                                        std::span<const PlateEdgeCrustForcing> edgeCrustForcings,
                                        std::span<const double> cellGravitationalPotentialsNewtonsPerMeter) {
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();
    const double radiusMeters = grid.planetRadiusMeters;

    plateState.plates.clear();
    plateState.activePlateCount = 0U;
    plateState.rootMeanSquarePlateSpeedMetersPerSecond = 0.0;
    plateState.maximumPlateSpeedMetersPerSecond = 0.0;
    plateState.netLithosphereRotationRadiansPerSecond = 0.0;
    plateState.divergentBoundaryLengthMeters = 0.0;
    plateState.convergentBoundaryLengthMeters = 0.0;
    plateState.transformBoundaryLengthMeters = 0.0;
    if (cellCount == 0U || thermalCells.size() != cellCount || plateState.cells.size() != cellCount ||
        plateState.edges.size() != edgeCount || (!edgeCrustForcings.empty() && edgeCrustForcings.size() != edgeCount) ||
        (!cellGravitationalPotentialsNewtonsPerMeter.empty() &&
         cellGravitationalPotentialsNewtonsPerMeter.size() != cellCount) ||
        !std::isfinite(radiusMeters) || radiusMeters <= 0.0 || !std::isfinite(grid.totalSurfaceAreaSquareMeters) ||
        grid.totalSurfaceAreaSquareMeters <= 0.0 || !std::isfinite(surfaceGravityMetersPerSecondSquared) ||
        surfaceGravityMetersPerSecondSquared < 0.0) {
        return false;
    }

    std::unordered_map<std::uint32_t, std::size_t> plateSlotByIdentifier;
    std::vector<std::uint32_t> sortedIdentifiers;
    for (const auto& cellState : plateState.cells) {
        if (cellState.plateIdentifier != 0U && !plateSlotByIdentifier.contains(cellState.plateIdentifier)) {
            plateSlotByIdentifier.emplace(cellState.plateIdentifier, 0U);
            sortedIdentifiers.push_back(cellState.plateIdentifier);
        }
    }
    if (sortedIdentifiers.empty()) {
        for (auto& cellState : plateState.cells) {
            cellState.plateVelocityMetersPerSecond = {};
            cellState.plateSpeedMetersPerSecond = 0.0;
        }
        classifyTectonicPlateBoundaries(grid, plateSlotByIdentifier, plateState);
        return true;
    }

    std::sort(sortedIdentifiers.begin(), sortedIdentifiers.end());
    const std::size_t plateCount = sortedIdentifiers.size();
    plateState.plates.resize(plateCount);
    for (std::size_t slot = 0U; slot < plateCount; ++slot) {
        plateSlotByIdentifier[sortedIdentifiers[slot]] = slot;
        plateState.plates[slot].plateIdentifier = sortedIdentifiers[slot];
    }

    // Any single rigid plate (whether a full global stagnant lid or a sole floating solid island) has mathematically
    // identical zero angular velocity in the solid-lithosphere no-net-rotation (NNR) frame (docs/architecture.md).
    if (plateCount == 1U) {
        auto& lid = plateState.plates.front();
        math::Vector3Double weightedCentroid{0.0, 0.0, 0.0};
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            auto& cellState = plateState.cells[cellIndex];
            cellState.plateVelocityMetersPerSecond = {};
            cellState.plateSpeedMetersPerSecond = 0.0;
            if (cellState.plateIdentifier == lid.plateIdentifier) {
                ++lid.cellCount;
                const double area = grid.cellAreasSquareMeters[cellIndex];
                lid.areaSquareMeters += area;
                weightedCentroid =
                    math::addVectors(weightedCentroid, math::scaleVector(grid.cellDirections[cellIndex], area));
            }
        }
        lid.areaFraction = lid.areaSquareMeters / grid.totalSurfaceAreaSquareMeters;
        lid.centroidDirection = math::computeVectorLength(weightedCentroid) > 1.0e-12
                                    ? math::normalizeVector(weightedCentroid)
                                    : math::Vector3Double{0.0, 1.0, 0.0};
        plateState.activePlateCount = 1U;
        classifyTectonicPlateBoundaries(grid, plateSlotByIdentifier, plateState);
        return true;
    }

    // 1. Isostatic gravitational potential energy Pi [N/m] (Artyushkov 1973; Forsyth & Uyeda 1975; Turcotte & Schubert
    // 2014 Ch. 6 §6.22): uses full Airy-compensated crust + thermal GPE when crust evolution supplies per-cell
    // potentials, falling back to pure cooling-lithosphere thermal potential -(1/6)*rho_lith*g*alpha*dT*h^2 otherwise.
    std::vector<double> cellRidgePushPotentialNewtonsPerMeter(cellCount, 0.0);
    if (!cellGravitationalPotentialsNewtonsPerMeter.empty()) {
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double potential = cellGravitationalPotentialsNewtonsPerMeter[cellIndex];
            if (!std::isfinite(potential)) {
                return false;
            }
            cellRidgePushPotentialNewtonsPerMeter[cellIndex] = potential;
        }
    } else {
        const double ridgePushPrefactor = -(1.0 / 6.0) * lithosphereReferenceDensityKilogramsPerCubicMeter *
                                          surfaceGravityMetersPerSecondSquared *
                                          secularThermal::mantleThermalExpansivityPerKelvin;
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& thermal = thermalCells[cellIndex];
            const double temperatureDropKelvin =
                std::max(0.0, thermal.mantlePotentialTemperatureKelvin - thermal.surfaceTemperatureKelvin);
            const double thickness = thermal.thermalLithosphereThicknessMeters;
            const double potential = ridgePushPrefactor * temperatureDropKelvin * thickness * thickness;
            if (!std::isfinite(potential)) {
                return false;
            }
            cellRidgePushPotentialNewtonsPerMeter[cellIndex] = potential;
        }
    }

    std::vector<math::Vector3Double> cellRidgePushForceNewtons(cellCount, math::Vector3Double{0.0, 0.0, 0.0});
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const double potentialDifference = cellRidgePushPotentialNewtonsPerMeter[edge.firstCellIndex] -
                                           cellRidgePushPotentialNewtonsPerMeter[edge.secondCellIndex];
        const double edgeForceWeight = 0.5 * edge.edgeLengthMeters * potentialDifference;
        cellRidgePushForceNewtons[edge.firstCellIndex] =
            math::addVectors(cellRidgePushForceNewtons[edge.firstCellIndex],
                             math::scaleVector(edge.outwardTangentFromFirst, edgeForceWeight));
        cellRidgePushForceNewtons[edge.secondCellIndex] =
            math::addVectors(cellRidgePushForceNewtons[edge.secondCellIndex],
                             math::scaleVector(edge.outwardTangentFromSecond, -edgeForceWeight));
    }

    // 2. Assemble basal drag, ridge-push driving torques, and coupled equal-and-opposite margin resistance tensors.
    std::vector<SymmetricTensor3x3> plateBasalResistanceTensors(plateCount);
    std::vector<math::Vector3Double> plateDrivingTorques(plateCount, math::Vector3Double{0.0, 0.0, 0.0});
    std::vector<math::Vector3Double> plateWeightedCentroids(plateCount, math::Vector3Double{0.0, 0.0, 0.0});

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto slotIterator = plateSlotByIdentifier.find(plateState.cells[cellIndex].plateIdentifier);
        if (slotIterator == plateSlotByIdentifier.end()) {
            continue;
        }
        const std::size_t slot = slotIterator->second;
        const auto& thermal = thermalCells[cellIndex];
        const double area = grid.cellAreasSquareMeters[cellIndex];
        const auto positionMeters = math::scaleVector(grid.cellDirections[cellIndex], radiusMeters);
        const double basalCouplingCoefficient =
            (asthenosphereViscosityScaleRatio * thermal.mantleDynamicViscosityPascalSeconds) /
            asthenosphereChannelThicknessMeters;
        const auto ridgeTractionPascals = math::projectOntoTangentPlane(
            math::scaleVector(cellRidgePushForceNewtons[cellIndex], grid.cellInverseAreasPerSquareMeter[cellIndex]),
            grid.cellDirections[cellIndex]);
        const auto basalDriveTraction = math::addVectors(
            math::scaleVector(thermal.mantleHorizontalVelocityMetersPerSecond, basalCouplingCoefficient),
            ridgeTractionPascals);
        accumulateRotationResistanceTensor(plateBasalResistanceTensors[slot], positionMeters,
                                           basalCouplingCoefficient * area);
        accumulateFiniteCellNormalResistanceTensor(plateBasalResistanceTensors[slot], grid.cellDirections[cellIndex],
                                                   basalCouplingCoefficient *
                                                       ((area * area) / (2.0 * std::numbers::pi)));
        plateDrivingTorques[slot] =
            math::addVectors(plateDrivingTorques[slot],
                             math::scaleVector(math::computeCrossProduct(positionMeters, basalDriveTraction), area));
        plateWeightedCentroids[slot] =
            math::addVectors(plateWeightedCentroids[slot], math::scaleVector(grid.cellDirections[cellIndex], area));
        ++plateState.plates[slot].cellCount;
        plateState.plates[slot].areaSquareMeters += area;
    }

    std::unordered_map<std::uint64_t, std::size_t> couplingIndexByPair;
    std::vector<PlatePairMarginCoupling> marginCouplings;
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t firstIdentifier = plateState.cells[edge.firstCellIndex].plateIdentifier;
        const std::uint32_t secondIdentifier = plateState.cells[edge.secondCellIndex].plateIdentifier;
        if (firstIdentifier == 0U || secondIdentifier == 0U || firstIdentifier == secondIdentifier) {
            continue;
        }
        const std::size_t firstSlot = plateSlotByIdentifier[firstIdentifier];
        const std::size_t secondSlot = plateSlotByIdentifier[secondIdentifier];
        const std::size_t orderedFirst = std::min(firstSlot, secondSlot);
        const std::size_t orderedSecond = std::max(firstSlot, secondSlot);

        const double firstViscosity = thermalCells[edge.firstCellIndex].mantleDynamicViscosityPascalSeconds;
        const double secondViscosity = thermalCells[edge.secondCellIndex].mantleDynamicViscosityPascalSeconds;
        const double viscositySum = firstViscosity + secondViscosity;
        const double harmonicViscosity =
            viscositySum > 0.0 ? (2.0 * firstViscosity * secondViscosity) / viscositySum : 0.0;
        const auto& edgeState = plateState.edges[edgeIndex];
        const double damageFactor =
            edgeState.yieldStrengthPascals > 0.0
                ? (1.0 - (1.0 - plateBoundaryDamagedResistanceRetentionFraction) * edgeState.damage)
                : plateBoundaryDamagedResistanceRetentionFraction;
        const auto edgePositionMeters = math::scaleVector(edge.midpointDirection, radiusMeters);
        const double marginResistanceMultiplier =
            applyPlateEdgeCrustForcing(grid, edgeIndex, firstIdentifier, secondIdentifier, firstSlot, secondSlot,
                                       edgePositionMeters, edgeCrustForcings, plateDrivingTorques);
        const double edgeDragWeight =
            (asthenosphereViscosityScaleRatio * harmonicViscosity / asthenosphereChannelThicknessMeters) *
            plateBoundaryResistanceLengthScaleMeters * edge.edgeLengthMeters * damageFactor *
            marginResistanceMultiplier;

        const std::uint64_t pairKey =
            (static_cast<std::uint64_t>(orderedFirst) << 32U) | static_cast<std::uint64_t>(orderedSecond);
        auto [pairIterator, inserted] = couplingIndexByPair.emplace(pairKey, marginCouplings.size());
        if (inserted) {
            marginCouplings.push_back(PlatePairMarginCoupling{orderedFirst, orderedSecond, {}});
        }
        accumulateRotationResistanceTensor(marginCouplings[pairIterator->second].resistanceTensor, edgePositionMeters,
                                           edgeDragWeight);
    }

    std::vector<math::Vector3Double> solvedAngularVelocities;
    if (!solveCoupledPlateAngularVelocities(plateBasalResistanceTensors, marginCouplings, plateDrivingTorques,
                                            solvedAngularVelocities)) {
        return false;
    }

    for (std::size_t slot = 0U; slot < plateCount; ++slot) {
        auto& record = plateState.plates[slot];
        record.areaFraction = record.areaSquareMeters / grid.totalSurfaceAreaSquareMeters;
        record.centroidDirection = math::computeVectorLength(plateWeightedCentroids[slot]) > 1.0e-12
                                       ? math::normalizeVector(plateWeightedCentroids[slot])
                                       : math::Vector3Double{0.0, 1.0, 0.0};
        record.eulerPoleAngularVelocityRadiansPerSecond = solvedAngularVelocities[slot];
    }

    // 3. Project onto exact NNR frame with uniform post-projection sanity speed cap, then classify boundaries.
    projectPlatesOntoNoNetRotationFrame(grid, plateSlotByIdentifier, plateState);
    classifyTectonicPlateBoundaries(grid, plateSlotByIdentifier, plateState);
    return true;
}

} // namespace derivean::simulation::tectonicPlates
