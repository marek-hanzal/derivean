#include "column-impacts/fn/ApplyColumnImpactBasin.hpp"

#include "crustal-impacts/fn/CollectImpactFootprintCells.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnImpacts {

std::uint64_t computeDeterministicImpactFractureSeed(std::uint64_t bombardmentSeed,
                                                     const crustalImpacts::PhysicalBolideImpactEvent& bolide) noexcept {
    std::uint64_t hash = crustalImpacts::advanceDeterministicImpactHash(
        bombardmentSeed ^ std::bit_cast<std::uint64_t>(bolide.impactTimeSeconds));
    hash = crustalImpacts::advanceDeterministicImpactHash(
        hash ^ std::bit_cast<std::uint64_t>(bolide.impactDirectionUnit.coordinateX));
    hash = crustalImpacts::advanceDeterministicImpactHash(
        hash ^ std::bit_cast<std::uint64_t>(bolide.impactDirectionUnit.coordinateY));
    return crustalImpacts::advanceDeterministicImpactHash(hash ^
                                                          std::bit_cast<std::uint64_t>(bolide.projectileMassKilograms));
}

// Closes incoming, escaping-rock + escaping-atmosphere, and planetary recoil linear/angular momentum consistently with
// kinetic energy:
//   p_incoming = m_projectile * v_incoming,
//   p_escaped = r_hat * ((1/sqrt(2)) * sqrt(2 * m_rock * E_rock) + p_atm_radial),
//   p_planet = p_incoming - p_escaped,   L_planet = r x p_incoming - r x p_escaped (r x r_hat == 0 for radial plume).
void accumulateBolideImpactMomentum(const crustalImpacts::PhysicalBolideImpactEvent& bolide,
                                    double escapedRockMassKilograms, double escapedRockKineticEnergyJoules,
                                    double escapedAtmosphereMassKilograms, double escapedAtmosphereKineticEnergyJoules,
                                    double escapedAtmosphereMomentumMagnitudeKilogramMetersPerSecond,
                                    double planetRadiusMeters, ColumnImpactStepSummary& summaryInOut) noexcept {
    core::Vector3Double downrangeAxis{};
    core::Vector3Double crossrangeAxis{};
    crustalImpacts::computeImpactDownrangeAxes(bolide.impactDirectionUnit, bolide.impactAzimuthRadians, downrangeAxis,
                                               crossrangeAxis);
    const double cosineAngle = std::cos(bolide.impactAngleRadians);
    const double sineAngle = std::sin(bolide.impactAngleRadians);
    const core::Vector3Double velocityDirection = core::subtractVectors(
        core::scaleVector(downrangeAxis, cosineAngle), core::scaleVector(bolide.impactDirectionUnit, sineAngle));

    const core::Vector3Double incomingImpulse =
        core::scaleVector(velocityDirection, bolide.projectileMassKilograms * bolide.impactSpeedMetersPerSecond);
    const double escapedRockMomentumBound =
        std::sqrt(std::max(0.0, 2.0 * escapedRockMassKilograms * escapedRockKineticEnergyJoules));
    const double escapedAtmosphereMomentumBound =
        std::sqrt(std::max(0.0, 2.0 * escapedAtmosphereMassKilograms * escapedAtmosphereKineticEnergyJoules));
    const double escapedMomentumBound = escapedRockMomentumBound + escapedAtmosphereMomentumBound;
    const double totalRadialEscapedImpulse =
        escapingEjectaConeMomentumFactor * escapedRockMomentumBound +
        std::min(escapedAtmosphereMomentumMagnitudeKilogramMetersPerSecond, escapedAtmosphereMomentumBound);
    const core::Vector3Double escapedImpulse = core::scaleVector(bolide.impactDirectionUnit, totalRadialEscapedImpulse);
    const core::Vector3Double deliveredImpulse = core::subtractVectors(incomingImpulse, escapedImpulse);

    const core::Vector3Double impactPosition = core::scaleVector(bolide.impactDirectionUnit, planetRadiusMeters);
    const core::Vector3Double incomingSpin = core::computeCrossProduct(impactPosition, incomingImpulse);
    const core::Vector3Double escapedSpin = core::computeCrossProduct(impactPosition, escapedImpulse);
    const core::Vector3Double deliveredSpin = core::subtractVectors(incomingSpin, escapedSpin);

    summaryInOut.incomingLinearMomentumKilogramMetersPerSecond =
        core::addVectors(summaryInOut.incomingLinearMomentumKilogramMetersPerSecond, incomingImpulse);
    summaryInOut.escapedLinearMomentumKilogramMetersPerSecond =
        core::addVectors(summaryInOut.escapedLinearMomentumKilogramMetersPerSecond, escapedImpulse);
    summaryInOut.deliveredLinearMomentumKilogramMetersPerSecond =
        core::addVectors(summaryInOut.deliveredLinearMomentumKilogramMetersPerSecond, deliveredImpulse);
    summaryInOut.escapedLinearMomentumBoundKilogramMetersPerSecond += escapedMomentumBound;

    summaryInOut.incomingAngularMomentumKilogramMetersSquaredPerSecond =
        core::addVectors(summaryInOut.incomingAngularMomentumKilogramMetersSquaredPerSecond, incomingSpin);
    summaryInOut.escapedAngularMomentumKilogramMetersSquaredPerSecond =
        core::addVectors(summaryInOut.escapedAngularMomentumKilogramMetersSquaredPerSecond, escapedSpin);
    summaryInOut.deliveredAngularMomentumKilogramMetersSquaredPerSecond =
        core::addVectors(summaryInOut.deliveredAngularMomentumKilogramMetersSquaredPerSecond, deliveredSpin);
}

// Through-lithosphere spherical shock-wave plate cracking (Melosh 1989; O'Neill et al. 2017, 2020): gated strictly on
// uncapped basin diameter, full lithosphere penetration, and peak shock pressure. Updates incident edgeDamage with the
// geometric pair mean sqrt(D_i * D_j), stamps bolide.impactTimeSeconds at >= 0.50, and counts first-time fractures.
void applyGiantImpactPlateCracking(planetColumns::PlanetColumns& columns, std::uint32_t hostCell,
                                   const crustalImpacts::PhysicalBolideImpactEvent& bolide,
                                   const crustalImpacts::BolideImpactSurfaceResponse& response,
                                   double characteristicCellSpacingMeters, ColumnImpactApplicationWorkspace& workspace,
                                   ColumnImpactStepSummary& summaryInOut) {
    if (!response.triggersLithosphericPlateCracking || !(response.rawFinalRimDiameterMeters > 0.0)) {
        return;
    }
    const auto& grid = *columns.grid;
    const double planetRadiusMeters = columns.parameters.referenceRadiusMeters;
    const double rawRimRadiusMeters = 0.5 * response.rawFinalRimDiameterMeters;
    const double fractureSearchRadiusMeters =
        crustalImpacts::giantImpactFractureOuterRadiusMultiple * rawRimRadiusMeters + characteristicCellSpacingMeters;
    crustalImpacts::collectImpactFootprintCells(grid, bolide.impactDirectionUnit, hostCell, fractureSearchRadiusMeters,
                                                planetRadiusMeters, workspace.footprintScratch,
                                                workspace.fractureCells);
    const std::uint64_t fractureSeed =
        computeDeterministicImpactFractureSeed(columns.impactCraters.bombardmentSeed, bolide);
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    bool appliedAnyPlateCrack = false;

    for (const std::uint32_t cellIndex : workspace.fractureCells) {
        const double dotProduct =
            std::clamp(core::computeDotProduct(grid.cellDirections[cellIndex], bolide.impactDirectionUnit), -1.0, 1.0);
        const double radialDistanceMeters = planetRadiusMeters * std::acos(dotProduct);
        const double rockDensity =
            planetColumns::computeColumnCrustBulkProperties(columns, cellIndex).bulkDensityKilogramsPerCubicMeter;
        const double depthAveragedByerleeYieldPascals = std::clamp(
            0.5 * rockDensity * gravity * columns.lithosphereThicknessMeters[cellIndex] * byerleeFrictionCoefficient,
            minimumLithosphericShockYieldStressPascals, maximumLithosphericShockYieldStressPascals);
        const double shockDamage = crustalImpacts::evaluateGiantImpactCookieCrackDamage(
            radialDistanceMeters, 0.0, rawRimRadiusMeters, response.projectileDiameterMeters,
            response.peakShockPressurePascals, depthAveragedByerleeYieldPascals, fractureSeed,
            response.lithosphericPenetrationRatio, response.solidCrustCompetenceFactor);
        if (shockDamage > 0.0) {
            const double clampedDamage = std::min(planetColumns::maximumBrittleDamageValue,
                                                  std::max(columns.brittleDamage[cellIndex], shockDamage));
            if (clampedDamage > columns.brittleDamage[cellIndex]) {
                columns.brittleDamage[cellIndex] = clampedDamage;
                appliedAnyPlateCrack = true;
            }
        }
    }

    if (!appliedAnyPlateCrack) {
        return;
    }
    ++summaryInOut.plateCrackingImpactCount;
    for (const std::uint32_t cellIndex : workspace.fractureCells) {
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        const auto& incidentEdges = grid.cellIncidentEdgeIndices[cellIndex];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = incidentEdges[slot];
            const auto& edge = grid.edges[edgeIndex];
            const double geometricPairDamage =
                std::clamp(std::sqrt(std::max(0.0, columns.brittleDamage[edge.firstCellIndex] *
                                                       columns.brittleDamage[edge.secondCellIndex])),
                           0.0, planetColumns::maximumBrittleDamageValue);
            if (geometricPairDamage > columns.edgeDamage[edgeIndex]) {
                columns.edgeDamage[edgeIndex] = geometricPairDamage;
                if (columns.edgeFractureTimeSeconds[edgeIndex] < 0.0 && geometricPairDamage >= 0.50) {
                    columns.edgeFractureTimeSeconds[edgeIndex] = bolide.impactTimeSeconds;
                    ++summaryInOut.newlyFracturedEdgeCount;
                }
            }
        }
    }
}

} // namespace derivean::simulation::columnImpacts
