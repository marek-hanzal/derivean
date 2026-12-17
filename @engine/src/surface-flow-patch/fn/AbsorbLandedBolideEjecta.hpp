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

// Exact mass, volume, thermal enthalpy, and full kinetic energy (thermalized + mechanical wave momentum budget)
// accounting for one ballistic ejecta voxel absorbed into a wet LocalSurfaceFlowPatch cell.
struct LandedEjectaAbsorptionAccounting {
    double addedVolumeCubicMeters = 0.0;
    double addedMassKilograms = 0.0;
    double totalIncomingKineticEnergyJoules = 0.0;
    double thermalizedKineticEnergyJoules = 0.0;
    double waveMomentumEnergyBudgetJoules = 0.0;
    double incomingThermalEnthalpyJoules = 0.0;
    double netCellEnthalpyChangeJoules = 0.0;
};

// Conserves mass, volume, thermal enthalpy, and full kinetic energy (thermalized + radial splash wave momentum
// impulse budget summing identically to 0.5 * m * v^2) when a ballistic ejecta voxel lands in active liquid fluid.
[[nodiscard]] inline bool absorbLandedEjectaIntoSurfaceFlowPatch(
    LocalSurfaceFlowPatch& patch, const surfaceBolides::LandedLiquidEjectaPacket& packet,
    LandedEjectaAbsorptionAccounting* accountingOut = nullptr) noexcept {
    if (accountingOut != nullptr) {
        *accountingOut = {};
    }
    if (!isValidActiveSurfaceFlowPatch(&patch) || !(packet.volumeCubicMeters > 0.0) || !(packet.massKilograms > 0.0)) {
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

    // Partition kinetic energy cleanly into outward wave-momentum impulse (up to 25% across incident wet edges)
    // and thermalized heating (exact complement so thermalized + waveBudget == 0.5 * m * v^2 identically).
    std::vector<std::pair<std::size_t, double>> incidentWetEdges;
    if (totalIncomingKineticEnergyJoules > 0.0 &&
        patch.state.edgeUnitDischargesSquareMetersPerSecond.size() == patch.sharedGraph->edges.size()) {
        for (std::size_t edgeIndex = 0U; edgeIndex < patch.sharedGraph->edges.size(); ++edgeIndex) {
            const auto& edge = patch.sharedGraph->edges[edgeIndex];
            if (edge.firstCellIndex != bestCellIndex && edge.secondCellIndex != bestCellIndex) {
                continue;
            }
            const std::size_t neighborIndex =
                edge.firstCellIndex == bestCellIndex ? edge.secondCellIndex : edge.firstCellIndex;
            if (!(patch.state.cells[neighborIndex].mobileDepthMeters >
                  simulation::surfaceFlow::defaultWettingThresholdMeters)) {
                continue;
            }
            const double outwardSign = edge.firstCellIndex == bestCellIndex ? 1.0 : -1.0;
            incidentWetEdges.emplace_back(edgeIndex, outwardSign);
        }
    }

    double waveMomentumEnergyBudgetJoules = 0.0;
    if (!incidentWetEdges.empty() && totalIncomingKineticEnergyJoules > 0.0) {
        waveMomentumEnergyBudgetJoules = 0.25 * totalIncomingKineticEnergyJoules;
        const double perEdgeEnergyJoules =
            waveMomentumEnergyBudgetJoules / static_cast<double>(incidentWetEdges.size());
        const double fluidDensity = std::max(cell.densityKilogramsPerCubicMeter, 500.0);
        const double cellArea = std::max(patch.sharedGraph->cellAreasSquareMeters[bestCellIndex], 1.0e-6);
        for (const auto& [edgeIndex, outwardSign] : incidentWetEdges) {
            const auto& edge = patch.sharedGraph->edges[edgeIndex];
            const double meanDepth = 0.5 * (patch.state.cells[edge.firstCellIndex].mobileDepthMeters +
                                            patch.state.cells[edge.secondCellIndex].mobileDepthMeters);
            const double participatingEdgeMass = std::max(fluidDensity * meanDepth * cellArea, 1.0);
            const double outwardSpeedMetersPerSecond =
                std::min(std::sqrt((2.0 * perEdgeEnergyJoules) / participatingEdgeMass), 12.0);
            patch.state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex] +=
                outwardSign * meanDepth * outwardSpeedMetersPerSecond;
        }
    }

    const double thermalizedKineticEnergyJoules = totalIncomingKineticEnergyJoules - waveMomentumEnergyBudgetJoules;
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
        accountingOut->waveMomentumEnergyBudgetJoules = waveMomentumEnergyBudgetJoules;
        accountingOut->incomingThermalEnthalpyJoules = incomingThermalEnthalpyJoules;
        accountingOut->netCellEnthalpyChangeJoules = postAbsorptionEnthalpy - preAbsorptionEnthalpy;
    }

    patch.hasExternalPhysicalInput = true;
    markCommittedTileStateDigest(patch);
    return true;
}

} // namespace derivean::engine::surfaceFlowPatch
