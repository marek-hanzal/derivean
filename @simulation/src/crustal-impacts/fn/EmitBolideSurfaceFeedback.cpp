// Cohesive bolide physical surface feedback emitter (~270 lines): distributes conserved projectile mass accretion,
// Pierazzo-Melosh impact melt volume, double-precision shock thermal energy for 3D MaterialFields closure (CEB-26),
// residual shock radiative flux, and O'Neill through-lithosphere fracture damage across the geodesic crater footprint.
#include "crustal-impacts/fn/EmitBolideSurfaceFeedback.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <vector>

namespace derivean::simulation::crustalImpacts {
namespace {

[[nodiscard]] double computeGeodesicDistanceMeters(const core::Vector3Double& firstUnit,
                                                   const core::Vector3Double& secondUnit,
                                                   double planetRadiusMeters) noexcept {
    const double deltaX = firstUnit.coordinateX - secondUnit.coordinateX;
    const double deltaY = firstUnit.coordinateY - secondUnit.coordinateY;
    const double deltaZ = firstUnit.coordinateZ - secondUnit.coordinateZ;
    const double chordLength = std::sqrt(deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ);
    return chordLength < 0.05 ? (planetRadiusMeters * chordLength)
                              : (2.0 * planetRadiusMeters * std::asin(std::min(0.5 * chordLength, 1.0)));
}

void collectBolideFootprintCells(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                 const core::Vector3Double& centerDirection, std::uint32_t hostCellIndex,
                                 double searchRadiusMeters, double planetRadiusMeters,
                                 std::vector<std::uint32_t>& cellsOut) {
    cellsOut.clear();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (cellCount == 0U || hostCellIndex >= cellCount) {
        return;
    }
    const double searchArcRadians = std::min(searchRadiusMeters / std::max(planetRadiusMeters, 1.0), std::numbers::pi);
    const double minimumCosine = std::cos(searchArcRadians);

    std::vector<std::uint8_t> visited(cellCount, 0U);
    visited[hostCellIndex] = 1U;
    cellsOut.push_back(hostCellIndex);
    for (std::size_t cursor = 0U; cursor < cellsOut.size(); ++cursor) {
        const std::uint32_t cellIndex = cellsOut[cursor];
        const std::uint8_t neighborCount = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[cellIndex], 6U);
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighbor = surfaceGrid.cellNeighborIndices[cellIndex][slot];
            if (neighbor >= cellCount || visited[neighbor] != 0U) {
                continue;
            }
            if (core::computeDotProduct(surfaceGrid.cellDirections[neighbor], centerDirection) >= minimumCosine) {
                visited[neighbor] = 1U;
                cellsOut.push_back(neighbor);
            }
        }
    }
    std::ranges::sort(cellsOut);
}

void accumulateFractureDamageBoost(std::vector<float>& cellPlasticDamageBoost, std::uint32_t cellIndex,
                                   double boost) noexcept {
    if (cellIndex >= cellPlasticDamageBoost.size() || !(boost > 0.0)) {
        return;
    }
    const double prior = std::clamp(static_cast<double>(cellPlasticDamageBoost[cellIndex]), 0.0, 0.98);
    const double clampedBoost = std::clamp(boost, 0.0, 0.98);
    const double combined = 1.0 - (1.0 - prior) * (1.0 - clampedBoost);
    cellPlasticDamageBoost[cellIndex] = static_cast<float>(std::clamp(combined, 0.0, 0.98));
}

} // namespace

void emitBolidePhysicalSurfaceFeedback(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                       double planetRadiusMeters, double stepDurationSeconds,
                                       std::uint32_t hostCellIndex, const PhysicalBolideImpactEvent& bolide,
                                       const BolideImpactSurfaceResponse& response, double targetYieldStressPascals,
                                       std::uint64_t impactFractureSeed,
                                       CrustalImpactSurfaceFeedback& surfaceFeedbackOut) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (cellCount == 0U || hostCellIndex >= cellCount || !(planetRadiusMeters > 0.0)) {
        return;
    }

    const double radiusSquared = planetRadiusMeters * planetRadiusMeters;
    const double characteristicCellSpacingMeters =
        planetRadiusMeters * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(cellCount));
    const double rimRadiusMeters = 0.5 * response.finalRimDiameterMeters;
    const double fractureRimRadiusMeters =
        0.5 * std::max(response.rawFinalRimDiameterMeters, response.finalRimDiameterMeters);
    const double maximumReachMeters = std::max({
        response.dispersalRadiusMeters,
        response.triggersLithosphericPlateCracking ? (giantImpactFractureOuterRadiusMultiple * fractureRimRadiusMeters)
                                                   : 0.0,
        1.25 * characteristicCellSpacingMeters,
    });

    // Account 100% of external bolide mass & kinetic-energy partition into CrustalImpactSurfaceFeedback ready for
    // 3D MaterialFields ingress (zero silently dropped kinetic energy or projectile mass).
    surfaceFeedbackOut.deliveredImpactorMassKilograms += response.accretedMassKilograms;
    surfaceFeedbackOut.escapedImpactorMassKilograms += response.escapedMassKilograms;
    surfaceFeedbackOut.deliveredKineticEnergyJoules += response.deliveredKineticEnergyJoules;
    surfaceFeedbackOut.deliveredShockThermalEnergyJoules += response.shockThermalEnergyJoules;
    surfaceFeedbackOut.deliveredImpactMeltEnthalpyJoules += response.impactMeltEnthalpyJoules;
    surfaceFeedbackOut.deliveredResidualShockHeatEnergyJoules += response.residualShockHeatEnergyJoules;
    surfaceFeedbackOut.deliveredSeismicRadiatedEnergyJoules += response.seismicRadiatedEnergyJoules;
    surfaceFeedbackOut.deliveredEjectaAndExcavationEnergyJoules += response.ejectaAndExcavationEnergyJoules;
    surfaceFeedbackOut.escapedEjectaKineticEnergyJoules += response.escapedEjectaKineticEnergyJoules;

    std::vector<std::uint32_t> footprintCells;
    collectBolideFootprintCells(surfaceGrid, bolide.impactDirectionUnit, hostCellIndex,
                                maximumReachMeters + characteristicCellSpacingMeters, planetRadiusMeters,
                                footprintCells);
    if (footprintCells.empty()) {
        return;
    }

    const core::Vector3Double& impactUnit = bolide.impactDirectionUnit;
    const core::Vector3Double poleReference = std::abs(impactUnit.coordinateY) < 0.9
                                                  ? core::Vector3Double{0.0, 1.0, 0.0}
                                                  : core::Vector3Double{1.0, 0.0, 0.0};
    const core::Vector3Double tangentEast = core::normalizeVector(core::computeCrossProduct(poleReference, impactUnit));
    const core::Vector3Double tangentNorth = core::computeCrossProduct(impactUnit, tangentEast);

    const double accretionScaleMeters = std::max(response.dispersalRadiusMeters, 0.5 * characteristicCellSpacingMeters);
    const double meltScaleMeters = std::max(0.70 * rimRadiusMeters, 0.5 * characteristicCellSpacingMeters);
    const double thermalScaleMeters =
        std::max(0.85 * response.dispersalRadiusMeters, 0.5 * characteristicCellSpacingMeters);

    std::vector<double> accretionWeights(footprintCells.size(), 0.0);
    std::vector<double> meltWeights(footprintCells.size(), 0.0);
    std::vector<double> thermalWeights(footprintCells.size(), 0.0);
    double accretionWeightAreaSum = 0.0;
    double meltWeightAreaSum = 0.0;
    double thermalWeightAreaSum = 0.0;

    for (std::size_t slot = 0U; slot < footprintCells.size(); ++slot) {
        const std::uint32_t cellIndex = footprintCells[slot];
        const auto& cellDirection = surfaceGrid.cellDirections[cellIndex];
        const double radialDistanceMeters =
            computeGeodesicDistanceMeters(impactUnit, cellDirection, planetRadiusMeters);
        const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];

        const double accretionRatio = radialDistanceMeters / accretionScaleMeters;
        if (accretionRatio < 2.0 || cellIndex == hostCellIndex) {
            const double weight = std::exp(-0.5 * accretionRatio * accretionRatio);
            accretionWeights[slot] = weight;
            accretionWeightAreaSum += weight * cellArea;
        }
        const double thermalRatio = radialDistanceMeters / thermalScaleMeters;
        if (thermalRatio < 2.0 || cellIndex == hostCellIndex) {
            const double weight = std::exp(-0.5 * thermalRatio * thermalRatio);
            thermalWeights[slot] = weight;
            thermalWeightAreaSum += weight * cellArea;
        }
        if (response.hitSolidCrust && response.impactMeltVolumeCubicMeters > 0.0) {
            const double meltRatio = radialDistanceMeters / meltScaleMeters;
            if (meltRatio < 1.5 || cellIndex == hostCellIndex) {
                const double weight = std::exp(-meltRatio * meltRatio);
                meltWeights[slot] = weight;
                meltWeightAreaSum += weight * cellArea;
            }
        }
        if (response.hitSolidCrust && response.triggersLithosphericPlateCracking) {
            const core::Vector3Double offset = core::subtractVectors(cellDirection, impactUnit);
            const double azimuthRadians =
                std::atan2(core::computeDotProduct(offset, tangentNorth), core::computeDotProduct(offset, tangentEast));
            const double crackDamage = evaluateGiantImpactCookieCrackDamage(
                radialDistanceMeters, azimuthRadians, fractureRimRadiusMeters, response.projectileDiameterMeters,
                response.peakShockPressurePascals, targetYieldStressPascals, impactFractureSeed,
                response.lithosphericPenetrationRatio, response.solidCrustCompetenceFactor);
            if (crackDamage > 0.0) {
                accumulateFractureDamageBoost(surfaceFeedbackOut.cellPlasticDamageBoost, cellIndex, crackDamage);
                surfaceFeedbackOut.hasAnyDamageChange = true;
            }
        }
    }

    // 1. Conservative bolide mass & EOS species accretion (solid crust AND molten magma ocean).
    if (response.accretedVolumeCubicMeters > 0.0 && bolide.projectileSpeciesKey != 0U && accretionWeightAreaSum > 0.0) {
        BolideAccretionDeposit deposit{};
        deposit.projectileSpeciesKey = bolide.projectileSpeciesKey;
        deposit.accretedMassKilograms = response.accretedMassKilograms;
        deposit.accretedVolumeCubicMeters = response.accretedVolumeCubicMeters;
        deposit.cells.reserve(footprintCells.size());
        for (std::size_t slot = 0U; slot < footprintCells.size(); ++slot) {
            if (!(accretionWeights[slot] > 0.0)) {
                continue;
            }
            const double thicknessMeters =
                (response.accretedVolumeCubicMeters * accretionWeights[slot]) / accretionWeightAreaSum;
            if (thicknessMeters > 0.0) {
                deposit.cells.push_back(BolideAccretionCellDeposit{
                    .cellIndex = footprintCells[slot],
                    .thicknessMeters = thicknessMeters,
                });
            }
        }
        if (!deposit.cells.empty()) {
            surfaceFeedbackOut.bolideAccretionDeposits.push_back(std::move(deposit));
            surfaceFeedbackOut.hasAnyStratigraphyOrReliefChange = true;
        }
    }

    // 2. Impact melt sheet emplacement on solid crust (conserved volume distributed across inner crater floor).
    if (response.hitSolidCrust && response.impactMeltVolumeCubicMeters > 0.0 && meltWeightAreaSum > 0.0) {
        for (std::size_t slot = 0U; slot < footprintCells.size(); ++slot) {
            if (!(meltWeights[slot] > 0.0)) {
                continue;
            }
            const double meltThicknessMeters =
                (response.impactMeltVolumeCubicMeters * meltWeights[slot]) / meltWeightAreaSum;
            if (meltThicknessMeters > 0.0) {
                surfaceFeedbackOut.cellImpactMeltThicknessMeters[footprintCells[slot]] +=
                    static_cast<float>(meltThicknessMeters);
                surfaceFeedbackOut.hasAnyThermalOrMeltChange = true;
            }
        }
    }

    // 3. Strictly partitioned residual shock waste-heat radiative flux delivery (solid crust AND molten magma ocean):
    //    excludes impactMeltEnthalpyJoules already booked into impact melt volume (zero 165% double-counting).
    if (stepDurationSeconds > 0.0) {
        surfaceFeedbackOut.stepDurationSeconds = std::max(surfaceFeedbackOut.stepDurationSeconds, stepDurationSeconds);
    }
    // Emit exact double-precision total shock thermal energy (impactMeltEnthalpy + residualShockHeat) into flat
    // per-cell storage for O(cellCount) 3D K-1 MaterialFields closure (CEB-26).
    if (response.shockThermalEnergyJoules > 0.0) {
        if (surfaceFeedbackOut.cellShockThermalEnergyJoules.size() != cellCount) {
            surfaceFeedbackOut.cellShockThermalEnergyJoules.assign(cellCount, 0.0);
        }
        if (thermalWeightAreaSum > 0.0) {
            for (std::size_t slot = 0U; slot < footprintCells.size(); ++slot) {
                if (!(thermalWeights[slot] > 0.0)) {
                    continue;
                }
                const std::uint32_t cellIndex = footprintCells[slot];
                const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
                const double cellEnergyJoules =
                    (response.shockThermalEnergyJoules * thermalWeights[slot] * cellArea) / thermalWeightAreaSum;
                if (cellEnergyJoules > 0.0) {
                    surfaceFeedbackOut.cellShockThermalEnergyJoules[cellIndex] += cellEnergyJoules;
                }
            }
        } else {
            surfaceFeedbackOut.cellShockThermalEnergyJoules[hostCellIndex] += response.shockThermalEnergyJoules;
        }
    }
    const double residualHeatEnergyJoules = response.residualShockHeatEnergyJoules;
    if (residualHeatEnergyJoules > 0.0 && thermalWeightAreaSum > 0.0 && stepDurationSeconds > 0.0) {
        const double effectiveDurationSeconds = std::max(stepDurationSeconds, 1.0);
        for (std::size_t slot = 0U; slot < footprintCells.size(); ++slot) {
            if (!(thermalWeights[slot] > 0.0)) {
                continue;
            }
            const double heatFluxWattsPerSquareMeter =
                (residualHeatEnergyJoules * thermalWeights[slot]) / (thermalWeightAreaSum * effectiveDurationSeconds);
            if (heatFluxWattsPerSquareMeter > 0.0) {
                surfaceFeedbackOut.cellShockHeatFluxWattsPerSquareMeter[footprintCells[slot]] +=
                    static_cast<float>(heatFluxWattsPerSquareMeter);
                surfaceFeedbackOut.hasAnyThermalOrMeltChange = true;
            }
        }
    }
}

} // namespace derivean::simulation::crustalImpacts
