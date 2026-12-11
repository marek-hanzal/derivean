#pragma once

#include "crust-evolution/fn/EvaluateCrustBoundaries.hpp"
#include "secular-thermal/schema/SecularThermalSubstepWorkspace.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "tectonic-plates/fn/AdvanceTectonicPlates.hpp"
#include "tectonic-plates/fn/SolvePlateEulerMotion.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::secularThermal {

// Restores committed pre-step plate identity and milestone metadata before post-crust zero-dt re-synchronization
// while preserving Step 5's evolved edge fault damage on edges that remain solid.
inline void restoreCommittedPlateIdentityBeforePostCrustResynchronization(
    const tectonicPlates::TectonicPlatePlanetState& committedState,
    tectonicPlates::TectonicPlatePlanetState& candidateState) {
    candidateState.activePlateCount = committedState.activePlateCount;
    candidateState.nextPlateIdentifier = committedState.nextPlateIdentifier;
    candidateState.plateTectonicsOnsetAgeYears = committedState.plateTectonicsOnsetAgeYears;
    candidateState.plates = committedState.plates;
    const std::size_t cellCount = std::min(committedState.cells.size(), candidateState.cells.size());
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        candidateState.cells[cellIndex].plateIdentifier = committedState.cells[cellIndex].plateIdentifier;
    }
}

// Advances tectonic plate segmentation and solves coupled plate-crust Euler motion via a warm-started Picard loop
// (up to 4 fixed-point passes until boundary roles, polarities, slab pull, and resistance stabilize, with a final
// boundary re-classification pass if a near-zero edge oscillates) with exact Airy-compensated potentials.
[[nodiscard]] inline bool advanceCoupledPlatesAndCrustForcings(const sphere::VoronoiSphereGrid& grid,
                                                               double preCrustMeanTemperature,
                                                               double surfaceGravityMetersPerSecondSquared,
                                                               bool enableTectonicPlates, bool enableCrustEvolution,
                                                               double stepDeltaSeconds, double nextElapsedYears,
                                                               SecularThermalSubstepWorkspace& scratch) {
    const bool coupleCrustForcings = enableCrustEvolution;
    if (coupleCrustForcings) {
        crustEvolution::fillPlateCrustGravitationalPotentials(grid, scratch.candidateCells, scratch.candidateCrust,
                                                              surfaceGravityMetersPerSecondSquared, true,
                                                              scratch.cellCrustGravitationalPotentials);
        if (scratch.candidateTectonicPlates.activePlateCount >= 2U) {
            crustEvolution::fillPlateEdgeCrustForcings(grid, scratch.candidateTectonicPlates, scratch.candidateCrust,
                                                       true, scratch.edgeCrustForcings);
        } else {
            scratch.edgeCrustForcings.clear();
        }
    } else {
        scratch.edgeCrustForcings.clear();
        scratch.cellCrustGravitationalPotentials.clear();
    }

    if (!tectonicPlates::advanceTectonicPlatePlanetState(
            grid, scratch.candidateCells, preCrustMeanTemperature, surfaceGravityMetersPerSecondSquared,
            enableTectonicPlates, stepDeltaSeconds, nextElapsedYears, scratch.candidateTectonicPlates,
            scratch.edgeCrustForcings, scratch.cellCrustGravitationalPotentials)) {
        return false;
    }

    if (!coupleCrustForcings || scratch.candidateTectonicPlates.activePlateCount < 2U) {
        return true;
    }

    const std::size_t edgeCount = grid.edges.size();
    std::vector<crustEvolution::CrustBoundaryRole> previousRoles(edgeCount,
                                                                 crustEvolution::CrustBoundaryRole::Interior);
    std::vector<std::int8_t> previousSides(edgeCount, 0);
    std::vector<double> previousSlabPull(edgeCount, 0.0);
    std::vector<double> previousResistance(edgeCount, 1.0);
    bool warmForcingsMatchedSegmentation =
        !scratch.edgeCrustForcings.empty() && scratch.edgeCrustForcings.size() == edgeCount;
    if (warmForcingsMatchedSegmentation) {
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            previousRoles[edgeIndex] = scratch.candidateCrust.edges[edgeIndex].boundaryRole;
            previousSides[edgeIndex] = scratch.candidateCrust.edges[edgeIndex].subductingSide;
            const auto& gridEdge = grid.edges[edgeIndex];
            const auto& forcing = scratch.edgeCrustForcings[edgeIndex];
            previousSlabPull[edgeIndex] = forcing.slabPullForcePerMeterNewtons;
            previousResistance[edgeIndex] = forcing.marginResistanceMultiplier;
            if (forcing.expectedFirstPlateIdentifier !=
                    scratch.candidateTectonicPlates.cells[gridEdge.firstCellIndex].plateIdentifier ||
                forcing.expectedSecondPlateIdentifier !=
                    scratch.candidateTectonicPlates.cells[gridEdge.secondCellIndex].plateIdentifier) {
                warmForcingsMatchedSegmentation = false;
                break;
            }
        }
    }
    bool forcingsConverged = false;
    for (int picardPass = 0; picardPass < 4; ++picardPass) {
        crustEvolution::evaluateCrustBoundaryRolesAndSlabPull(
            grid, scratch.candidateCells, scratch.candidateTectonicPlates, surfaceGravityMetersPerSecondSquared, true,
            scratch.candidateCrust);
        crustEvolution::fillPlateEdgeCrustForcings(grid, scratch.candidateTectonicPlates, scratch.candidateCrust, true,
                                                   scratch.edgeCrustForcings);
        const bool canAcceptCurrentPass = (picardPass > 0) || warmForcingsMatchedSegmentation;
        if (canAcceptCurrentPass && scratch.edgeCrustForcings.size() == edgeCount) {
            forcingsConverged = true;
            for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
                const auto& edgeState = scratch.candidateCrust.edges[edgeIndex];
                const auto& forcing = scratch.edgeCrustForcings[edgeIndex];
                const double pullScale = std::max(
                    {1.0e9, std::abs(forcing.slabPullForcePerMeterNewtons), std::abs(previousSlabPull[edgeIndex])});
                if (edgeState.boundaryRole != previousRoles[edgeIndex] ||
                    edgeState.subductingSide != previousSides[edgeIndex] ||
                    std::abs(forcing.slabPullForcePerMeterNewtons - previousSlabPull[edgeIndex]) > 1.0e-3 * pullScale ||
                    std::abs(forcing.marginResistanceMultiplier - previousResistance[edgeIndex]) > 1.0e-3) {
                    forcingsConverged = false;
                    break;
                }
            }
            if (forcingsConverged) {
                break;
            }
        }
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            previousRoles[edgeIndex] = scratch.candidateCrust.edges[edgeIndex].boundaryRole;
            previousSides[edgeIndex] = scratch.candidateCrust.edges[edgeIndex].subductingSide;
            previousSlabPull[edgeIndex] = scratch.edgeCrustForcings[edgeIndex].slabPullForcePerMeterNewtons;
            previousResistance[edgeIndex] = scratch.edgeCrustForcings[edgeIndex].marginResistanceMultiplier;
        }
        if (!tectonicPlates::solvePlateEulerMotionAndBoundaries(
                grid, scratch.candidateCells, surfaceGravityMetersPerSecondSquared, scratch.candidateTectonicPlates,
                scratch.edgeCrustForcings, scratch.cellCrustGravitationalPotentials)) {
            return false;
        }
    }
    // Always re-classify crustal boundary roles and forcings against the final Euler poles if a discrete near-zero
    // convergence edge oscillated across the Picard pass cap, so crust transport matches the final plate kinematics.
    if (!forcingsConverged) {
        crustEvolution::evaluateCrustBoundaryRolesAndSlabPull(
            grid, scratch.candidateCells, scratch.candidateTectonicPlates, surfaceGravityMetersPerSecondSquared, true,
            scratch.candidateCrust);
        crustEvolution::fillPlateEdgeCrustForcings(grid, scratch.candidateTectonicPlates, scratch.candidateCrust, true,
                                                   scratch.edgeCrustForcings);
    }
    return true;
}

} // namespace derivean::simulation::secularThermal
