#pragma once

#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow-patch/fn/TransferSurfaceFlowCellMassAndEnthalpy.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

inline constexpr double maximumEjectaSplashEdgeSpeedMetersPerSecond = 12.0;

// Computes mechanical kinetic energy [J] stored in one active wet edge discharge of a LocalSurfaceFlowPatch.
[[nodiscard]] inline double computeSurfaceFlowEdgeKineticEnergyJoules(const LocalSurfaceFlowPatch& patch,
                                                                      std::size_t edgeIndex) noexcept {
    if (!patch.sharedGraph || edgeIndex >= patch.sharedGraph->edges.size() ||
        edgeIndex >= patch.state.edgeUnitDischargesSquareMetersPerSecond.size()) {
        return 0.0;
    }
    const auto& edge = patch.sharedGraph->edges[edgeIndex];
    const auto& firstCell = patch.state.cells[edge.firstCellIndex];
    const auto& secondCell = patch.state.cells[edge.secondCellIndex];
    if (!(firstCell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters) ||
        !(secondCell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters)) {
        return 0.0;
    }
    const double meanDepthMeters = 0.5 * (firstCell.mobileDepthMeters + secondCell.mobileDepthMeters);
    const double meanDensityKilogramsPerCubicMeter = 0.5 * (std::max(firstCell.densityKilogramsPerCubicMeter, 500.0) +
                                                            std::max(secondCell.densityKilogramsPerCubicMeter, 500.0));
    const double meanCellAreaSquareMeters =
        0.5 * (std::max(patch.sharedGraph->cellAreasSquareMeters[edge.firstCellIndex], 1.0e-6) +
               std::max(patch.sharedGraph->cellAreasSquareMeters[edge.secondCellIndex], 1.0e-6));
    const double participatingEdgeMassKilograms =
        std::max(meanDensityKilogramsPerCubicMeter * meanDepthMeters * meanCellAreaSquareMeters, 1.0);
    const double velocityMetersPerSecond =
        patch.state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex] / meanDepthMeters;
    return 0.5 * participatingEdgeMassKilograms * velocityMetersPerSecond * velocityMetersPerSecond;
}

// Sums mechanical kinetic energy [J] across all active wet edges of a LocalSurfaceFlowPatch.
[[nodiscard]] inline double computeSurfaceFlowPatchEdgeKineticEnergyJoules(
    const LocalSurfaceFlowPatch& patch) noexcept {
    if (!patch.sharedGraph ||
        patch.state.edgeUnitDischargesSquareMetersPerSecond.size() != patch.sharedGraph->edges.size()) {
        return 0.0;
    }
    double totalKineticEnergyJoules = 0.0;
    for (std::size_t edgeIndex = 0U; edgeIndex < patch.sharedGraph->edges.size(); ++edgeIndex) {
        totalKineticEnergyJoules += computeSurfaceFlowEdgeKineticEnergyJoules(patch, edgeIndex);
    }
    return totalKineticEnergyJoules;
}

// Exact mass, volume, thermal enthalpy, and full kinetic energy (actual mechanical edge kinetic energy change +
// conserved thermalized remainder) accounting for one ballistic ejecta voxel absorbed into a wet flow cell.
struct LandedEjectaAbsorptionAccounting {
    double addedVolumeCubicMeters = 0.0;
    double addedMassKilograms = 0.0;
    double totalIncomingKineticEnergyJoules = 0.0;
    double thermalizedKineticEnergyJoules = 0.0;
    double committedMechanicalKineticEnergyChangeJoules = 0.0;
    double incomingThermalEnthalpyJoules = 0.0;
    double netCellEnthalpyChangeJoules = 0.0;
};

// Conserves mass, volume, thermal enthalpy, and full kinetic energy (actual post-minus-pre mechanical edge kinetic
// energy change + exact thermalized remainder summing identically to 0.5 * m * v^2) on wet ejecta landing.
[[nodiscard]] inline bool absorbLandedEjectaIntoSurfaceFlowPatch(
    LocalSurfaceFlowPatch& patch, const surfaceBolides::LandedLiquidEjectaPacket& packet,
    LandedEjectaAbsorptionAccounting* accountingOut = nullptr) noexcept {
    if (accountingOut != nullptr) {
        *accountingOut = {};
    }
    if (!isValidActiveSurfaceFlowPatch(&patch) || patch.fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water ||
        !(packet.volumeCubicMeters > 0.0) || !(packet.massKilograms > 0.0)) {
        return false;
    }
    const glm::dvec3 landingDirection = glm::normalize(packet.landingDirectionUnit);
    double bestDot = -2.0;
    std::size_t bestCellIndex = patch.state.cells.size();
    for (std::size_t cellIndex = 0U; cellIndex < patch.cellDirectionsUnit.size(); ++cellIndex) {
        const double dotProduct = glm::dot(patch.cellDirectionsUnit[cellIndex], landingDirection);
        if (dotProduct > bestDot) {
            bestDot = dotProduct;
            bestCellIndex = cellIndex;
        }
    }
    const double maximumCellRadiusMeters = 1.5 * patch.cellSpacingMeters;
    const double angularLimit = maximumCellRadiusMeters / std::max(patch.planetRadiusMeters, 10'000.0);
    if (bestCellIndex >= patch.state.cells.size() || std::acos(std::clamp(bestDot, -1.0, 1.0)) > angularLimit) {
        return false;
    }
    auto& cell = patch.state.cells[bestCellIndex];
    if (!(cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters)) {
        return false;
    }

    const double preAbsorptionEnthalpy = computeSurfaceFlowCellEnthalpyJoules(patch, bestCellIndex);
    const double safeSpeedMetersPerSecond = std::max(packet.impactSpeedMetersPerSecond, 0.0);
    const double totalIncomingKineticEnergyJoules =
        0.5 * packet.massKilograms * safeSpeedMetersPerSecond * safeSpeedMetersPerSecond;

    // Predict exact post-deposition depth & density of bestCellIndex so edge kinetic energy before/after matches
    // patch state identically after depositConservedFluidMassAndEnthalpyIntoCell commits.
    const double bestCellAreaSquareMeters = std::max(patch.sharedGraph->cellAreasSquareMeters[bestCellIndex], 1.0e-9);
    const double previousBestVolumeCubicMeters = std::max(cell.mobileDepthMeters, 0.0) * bestCellAreaSquareMeters;
    const double previousBestDensityKilogramsPerCubicMeter = std::max(cell.densityKilogramsPerCubicMeter, 500.0);
    const double previousBestMassKilograms = previousBestVolumeCubicMeters * previousBestDensityKilogramsPerCubicMeter;
    const double updatedBestVolumeCubicMeters = previousBestVolumeCubicMeters + packet.volumeCubicMeters;
    const double updatedBestMassKilograms = previousBestMassKilograms + packet.massKilograms;
    const double updatedBestDepthMeters = updatedBestVolumeCubicMeters / bestCellAreaSquareMeters;
    const double updatedBestDensityKilogramsPerCubicMeter = updatedBestMassKilograms / updatedBestVolumeCubicMeters;

    struct IncidentWetEdge {
        std::size_t edgeIndex = 0U;
        std::size_t neighborCellIndex = 0U;
        double outwardSign = 1.0;
    };

    std::vector<IncidentWetEdge> incidentWetEdges;
    if (patch.state.edgeUnitDischargesSquareMetersPerSecond.size() == patch.sharedGraph->edges.size()) {
        for (std::size_t edgeIndex = 0U; edgeIndex < patch.sharedGraph->edges.size(); ++edgeIndex) {
            const auto& edge = patch.sharedGraph->edges[edgeIndex];
            if (edge.firstCellIndex != bestCellIndex && edge.secondCellIndex != bestCellIndex) {
                continue;
            }
            const std::size_t neighborCellIndex =
                edge.firstCellIndex == bestCellIndex ? edge.secondCellIndex : edge.firstCellIndex;
            if (!(patch.state.cells[neighborCellIndex].mobileDepthMeters >
                  simulation::surfaceFlow::defaultWettingThresholdMeters)) {
                continue;
            }
            const double outwardSign = edge.firstCellIndex == bestCellIndex ? 1.0 : -1.0;
            incidentWetEdges.push_back(IncidentWetEdge{
                .edgeIndex = edgeIndex,
                .neighborCellIndex = neighborCellIndex,
                .outwardSign = outwardSign,
            });
        }
    }

    double actualMechanicalKineticEnergyChangeJoules = 0.0;
    if (!incidentWetEdges.empty()) {
        const double perEdgeEnergyBudgetJoules =
            (0.25 * totalIncomingKineticEnergyJoules) / static_cast<double>(incidentWetEdges.size());
        for (const auto& incidentEdge : incidentWetEdges) {
            const auto& neighborCell = patch.state.cells[incidentEdge.neighborCellIndex];
            const double kineticEnergyBeforeJoules =
                computeSurfaceFlowEdgeKineticEnergyJoules(patch, incidentEdge.edgeIndex);
            const double meanDepthBeforeMeters = 0.5 * (cell.mobileDepthMeters + neighborCell.mobileDepthMeters);
            const double velocityBeforeMetersPerSecond =
                patch.state.edgeUnitDischargesSquareMetersPerSecond[incidentEdge.edgeIndex] / meanDepthBeforeMeters;

            const double meanDepthAfterMeters = 0.5 * (updatedBestDepthMeters + neighborCell.mobileDepthMeters);
            const double meanDensityAfterKilogramsPerCubicMeter =
                0.5 * (std::max(updatedBestDensityKilogramsPerCubicMeter, 500.0) +
                       std::max(neighborCell.densityKilogramsPerCubicMeter, 500.0));
            const double meanCellAreaSquareMeters =
                0.5 * (std::max(patch.sharedGraph->cellAreasSquareMeters[bestCellIndex], 1.0e-6) +
                       std::max(patch.sharedGraph->cellAreasSquareMeters[incidentEdge.neighborCellIndex], 1.0e-6));
            const double participatingEdgeMassAfterKilograms =
                std::max(meanDensityAfterKilogramsPerCubicMeter * meanDepthAfterMeters * meanCellAreaSquareMeters, 1.0);

            const double proposedDeltaSpeedMetersPerSecond =
                perEdgeEnergyBudgetJoules > 0.0
                    ? std::sqrt((2.0 * perEdgeEnergyBudgetJoules) / participatingEdgeMassAfterKilograms)
                    : 0.0;
            double velocityAfterMetersPerSecond =
                std::clamp(velocityBeforeMetersPerSecond + incidentEdge.outwardSign * proposedDeltaSpeedMetersPerSecond,
                           -maximumEjectaSplashEdgeSpeedMetersPerSecond, maximumEjectaSplashEdgeSpeedMetersPerSecond);
            double kineticEnergyAfterJoules =
                0.5 * participatingEdgeMassAfterKilograms * velocityAfterMetersPerSecond * velocityAfterMetersPerSecond;
            double edgeKineticEnergyDeltaJoules = kineticEnergyAfterJoules - kineticEnergyBeforeJoules;

            if (edgeKineticEnergyDeltaJoules > perEdgeEnergyBudgetJoules) {
                const double maximumSpeedMagnitudeMetersPerSecond =
                    std::min(maximumEjectaSplashEdgeSpeedMetersPerSecond,
                             std::sqrt(std::max(0.0, (2.0 * (kineticEnergyBeforeJoules + perEdgeEnergyBudgetJoules)) /
                                                         participatingEdgeMassAfterKilograms)));
                velocityAfterMetersPerSecond =
                    std::copysign(maximumSpeedMagnitudeMetersPerSecond, velocityAfterMetersPerSecond);
                kineticEnergyAfterJoules = 0.5 * participatingEdgeMassAfterKilograms * velocityAfterMetersPerSecond *
                                           velocityAfterMetersPerSecond;
                edgeKineticEnergyDeltaJoules = kineticEnergyAfterJoules - kineticEnergyBeforeJoules;
            }

            patch.state.edgeUnitDischargesSquareMetersPerSecond[incidentEdge.edgeIndex] =
                meanDepthAfterMeters * velocityAfterMetersPerSecond;
            actualMechanicalKineticEnergyChangeJoules += edgeKineticEnergyDeltaJoules;
        }
    }

    const double thermalizedKineticEnergyJoules =
        std::max(0.0, totalIncomingKineticEnergyJoules - actualMechanicalKineticEnergyChangeJoules);
    const double ejectaSpecificHeat = std::max(packet.specificHeatJoulesPerKilogramKelvin, 100.0);
    const double incomingThermalEnthalpyJoules =
        packet.massKilograms * ejectaSpecificHeat * std::max(packet.temperatureKelvin, 0.0);
    const double totalDepositedEnthalpyJoules = incomingThermalEnthalpyJoules + thermalizedKineticEnergyJoules;

    depositConservedFluidMassAndEnthalpyIntoCell(patch, bestCellIndex, packet.volumeCubicMeters, packet.massKilograms,
                                                 totalDepositedEnthalpyJoules);

    if (accountingOut != nullptr) {
        const double postAbsorptionEnthalpy = computeSurfaceFlowCellEnthalpyJoules(patch, bestCellIndex);
        accountingOut->addedVolumeCubicMeters = packet.volumeCubicMeters;
        accountingOut->addedMassKilograms = packet.massKilograms;
        accountingOut->totalIncomingKineticEnergyJoules = totalIncomingKineticEnergyJoules;
        accountingOut->thermalizedKineticEnergyJoules = thermalizedKineticEnergyJoules;
        accountingOut->committedMechanicalKineticEnergyChangeJoules = actualMechanicalKineticEnergyChangeJoules;
        accountingOut->incomingThermalEnthalpyJoules = incomingThermalEnthalpyJoules;
        accountingOut->netCellEnthalpyChangeJoules = postAbsorptionEnthalpy - preAbsorptionEnthalpy;
    }

    patch.hasExternalPhysicalInput = true;
    markCommittedTileStateDigest(patch);
    return true;
}

} // namespace derivean::engine::surfaceFlowPatch
