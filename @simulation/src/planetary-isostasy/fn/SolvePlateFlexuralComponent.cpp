#include "planetary-isostasy/fn/SolvePlateFlexuralComponent.hpp"

#include "planetary-isostasy/constant/PlanetaryIsostasyConstants.hpp"
#include "planetary-isostasy/fn/BuildFlexuralGraph.hpp"
#include "planetary-isostasy/fn/SolveFlexuralHelmholtzSystem.hpp"
#include "planetary-isostasy/schema/CompressedFlexuralGraph.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::simulation::planetaryIsostasy {

namespace {

// Conservatively projects sub-tolerance negative far-field CG residual noise to 0 within a single connected plate
// component, rescaling only that component's positive entries to preserve exact component-local total force.
[[nodiscard]] bool projectNonNegativeConservativeForces(double totalScaledRawForce,
                                                        std::vector<double>& scaledDistributedForces) noexcept {
    double negativeMagnitudeSum = 0.0;
    double positiveForceSum = 0.0;
    for (const double value : scaledDistributedForces) {
        if (!std::isfinite(value)) {
            return false;
        }
        if (value < 0.0) {
            negativeMagnitudeSum -= value;
        } else {
            positiveForceSum += value;
        }
    }
    if (negativeMagnitudeSum == 0.0) {
        return true;
    }
    if (negativeMagnitudeSum > trenchFlexureNegativeResidualProjectionLimit * totalScaledRawForce ||
        positiveForceSum <= 0.0) {
        return false;
    }
    const double conservationScale = totalScaledRawForce / positiveForceSum;
    for (double& value : scaledDistributedForces) {
        value = value > 0.0 ? (value * conservationScale) : 0.0;
    }
    return true;
}

} // namespace

bool solveConnectedPlateFlexuralComponent(const sphere::VoronoiSphereGrid& grid,
                                          std::span<const std::uint32_t> componentGlobalCells,
                                          std::span<const FlexuralConductingEdge> componentEdges,
                                          std::vector<double>& candidateDistributedForces) {
    const std::size_t componentCellCount = componentGlobalCells.size();
    std::vector<double> componentAreas(componentCellCount);
    std::vector<double> componentScaledForces(componentCellCount);
    double componentMaximumRawForce = 0.0;
    for (std::size_t localIndex = 0U; localIndex < componentCellCount; ++localIndex) {
        const std::uint32_t globalCellIndex = componentGlobalCells[localIndex];
        componentAreas[localIndex] = grid.cellAreasSquareMeters[globalCellIndex];
        const double rawForce = candidateDistributedForces[globalCellIndex];
        componentScaledForces[localIndex] = rawForce;
        componentMaximumRawForce = std::max(componentMaximumRawForce, rawForce);
    }
    if (componentMaximumRawForce <= 0.0) {
        return true;
    }

    double componentTotalScaledForce = 0.0;
    for (double& forceEntry : componentScaledForces) {
        forceEntry /= componentMaximumRawForce;
        componentTotalScaledForce += forceEntry;
    }

    CompressedFlexuralGraph componentGraph{};
    if (!buildComponentFlexuralGraph(componentCellCount, componentAreas, componentEdges, componentGraph)) {
        return false;
    }
    std::vector<double> componentScaledStress(componentCellCount, 0.0);
    if (!solveFlexuralHelmholtzSystem(componentCellCount, componentAreas.data(), componentGraph,
                                      componentScaledForces.data(), componentScaledStress.data())) {
        return false;
    }
    for (const auto& edge : componentEdges) {
        const double scaledTransfer = edge.conductanceSquareMeters * (componentScaledStress[edge.firstCellIndex] -
                                                                      componentScaledStress[edge.secondCellIndex]);
        componentScaledForces[edge.firstCellIndex] -= scaledTransfer;
        componentScaledForces[edge.secondCellIndex] += scaledTransfer;
    }
    if (!projectNonNegativeConservativeForces(componentTotalScaledForce, componentScaledForces)) {
        return false;
    }
    double rescaledScaledForceSum = 0.0;
    for (std::size_t localIndex = 0U; localIndex < componentCellCount; ++localIndex) {
        const double distributedForceNewtons = componentScaledForces[localIndex] * componentMaximumRawForce;
        if (!std::isfinite(distributedForceNewtons)) {
            return false;
        }
        rescaledScaledForceSum += distributedForceNewtons / componentMaximumRawForce;
        candidateDistributedForces[componentGlobalCells[localIndex]] = distributedForceNewtons;
    }
    if (!std::isfinite(rescaledScaledForceSum) ||
        std::abs(rescaledScaledForceSum - componentTotalScaledForce) >
            trenchFlexureNegativeResidualProjectionLimit * componentTotalScaledForce) {
        return false;
    }
    return true;
}

} // namespace derivean::simulation::planetaryIsostasy
