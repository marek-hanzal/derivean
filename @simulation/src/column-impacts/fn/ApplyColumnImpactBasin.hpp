// Cohesive single-bolide column impact applicator (548 lines): resolves Collins/Chyba atmospheric entry airbursts &
// drag heating, Holsapple/Melosh crater scaling, full non-escaping kinetic-energy thermalization (shock + seismic +
// ejecta fallback minus atmospheric escape work), enthalpy-datum-consistent volatile delivery and Shuvalov blowoff,
// exact linear/angular momentum closure, uncapped resolved-basin excavation with prior-crater overprinting, and
// physical d_tc / H_lith plate cracking.
#pragma once

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/EvolveColumnAtmosphere.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-impacts/constant/ColumnImpactConstants.hpp"
#include "column-impacts/fn/ColumnImpactExcavation.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "column-impacts/schema/ColumnImpactApplicationWorkspace.hpp"
#include "column-impacts/schema/ColumnImpactStepSummary.hpp"
#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/BolideImpactPhysics.hpp"
#include "crustal-impacts/fn/CollectImpactFootprintCells.hpp"
#include "crustal-impacts/fn/EvaluateAftermathHarmonics.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <expected>
#include <string>
#include <vector>

namespace derivean::simulation::columnImpacts {

[[nodiscard]] inline std::uint64_t computeDeterministicImpactFractureSeed(
    std::uint64_t bombardmentSeed, const crustalImpacts::PhysicalBolideImpactEvent& bolide) noexcept {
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
inline void accumulateBolideImpactMomentum(const crustalImpacts::PhysicalBolideImpactEvent& bolide,
                                           double escapedRockMassKilograms, double escapedRockKineticEnergyJoules,
                                           double escapedAtmosphereMassKilograms,
                                           double escapedAtmosphereKineticEnergyJoules,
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
inline void applyGiantImpactPlateCracking(planetColumns::PlanetColumns& columns, std::uint32_t hostCell,
                                          const crustalImpacts::PhysicalBolideImpactEvent& bolide,
                                          const crustalImpacts::BolideImpactSurfaceResponse& response,
                                          double characteristicCellSpacingMeters,
                                          ColumnImpactApplicationWorkspace& workspace,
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

[[nodiscard]] inline std::expected<void, std::string> applyBolideImpactToColumns(
    planetColumns::PlanetColumns& columns, const crustalImpacts::PhysicalBolideImpactEvent& bolide,
    const crustalImpacts::BolideSpeciesCatalog& speciesCatalog, double escapeVelocityMetersPerSecond,
    double characteristicCellSpacingMeters, ColumnImpactApplicationWorkspace& workspace,
    ColumnImpactStepSummary& summaryInOut, std::vector<double>* newMacroCraterArrivalTimesOut = nullptr,
    double globalMeanSurfaceTemperatureKelvin = -1.0, bool deferAtmosphereRadiativeRefresh = false,
    bool* atmosphereMutatedOut = nullptr) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = grid.totalCellCount;
    if (cellCount == 0U || !(bolide.projectileMassKilograms > 0.0)) {
        return {};
    }
    const std::uint32_t hostCell = world::voronoiSphere::locateVoronoiCell(grid, bolide.impactDirectionUnit);
    if (hostCell >= cellCount) {
        return {};
    }

    const auto target = sampleColumnImpactTargetProperties(columns, hostCell, escapeVelocityMetersPerSecond);
    const auto response = crustalImpacts::computeBolideImpactResponse(bolide, target);
    if (!(response.deliveredKineticEnergyJoules > 0.0) && !(response.accretedMassKilograms > 0.0)) {
        return {};
    }

    const double planetRadiusMeters = columns.parameters.referenceRadiusMeters;
    const ProjectileMaterialComposition projectileMaterial =
        resolveProjectileMaterialComposition(speciesCatalog, bolide.projectileSpeciesKey);
    const double accretedIronMass = response.accretedMassKilograms * projectileMaterial.ironMassFraction;
    const double rawSilicatePortionMass = response.accretedMassKilograms - accretedIronMass;
    // Carbonaceous/chondritic silicate bolides deliver conserved H2O, CO2, and N2 volatiles when atmosphere is active
    // (Alexander et al. 2012; Marty 2012); metallic iron bolides and airless vacuum controls carry 0% volatiles.
    const double accretedWaterMass =
        columns.parameters.enableAtmosphere
            ? (rawSilicatePortionMass * columnAtmosphere::chondriticBolideWaterMassFraction)
            : 0.0;
    const double accretedCarbonDioxideMass =
        columns.parameters.enableAtmosphere
            ? (rawSilicatePortionMass * columnAtmosphere::chondriticBolideCarbonDioxideMassFraction)
            : 0.0;
    const double accretedNitrogenMass =
        columns.parameters.enableAtmosphere
            ? (rawSilicatePortionMass * columnAtmosphere::chondriticBolideNitrogenMassFraction)
            : 0.0;
    const double accretedVolatileMass = accretedWaterMass + accretedCarbonDioxideMass + accretedNitrogenMass;
    const double accretedSilicateMass = std::max(0.0, rawSilicatePortionMass - accretedVolatileMass);
    const double solidAccretedMass = accretedIronMass + accretedSilicateMass;
    // Compute incoming volatile enthalpy on PlanetAtmosphereState's exact enthalpy datum (condensed H2O at 255 K via
    // computeCondensedWaterSpecificEnthalpyJoulesPerKilogram, CO2 & N2 gas heat capacities) so volatile accretion
    // never injects artificial negative-datum refrigeration into the planetary atmosphere.
    const double solidIncomingEnthalpyJoules = solidAccretedMass *
                                               projectileMaterial.specificHeatCapacityJoulesPerKilogramKelvin *
                                               incomingBolideEquilibriumTemperatureKelvin;
    const double accretedWaterEnthalpyJoules =
        accretedWaterMass * columnAtmosphere::computeCondensedWaterSpecificEnthalpyJoulesPerKilogram(
                                incomingBolideEquilibriumTemperatureKelvin);
    const double accretedCarbonDioxideEnthalpyJoules =
        accretedCarbonDioxideMass * columnAtmosphere::carbonDioxideGasSpecificHeatJoulesPerKilogramKelvin *
        incomingBolideEquilibriumTemperatureKelvin;
    const double accretedNitrogenEnthalpyJoules = accretedNitrogenMass *
                                                  columnAtmosphere::nitrogenGasSpecificHeatJoulesPerKilogramKelvin *
                                                  incomingBolideEquilibriumTemperatureKelvin;
    const double volatileIncomingEnthalpyJoules =
        accretedWaterEnthalpyJoules + accretedCarbonDioxideEnthalpyJoules + accretedNitrogenEnthalpyJoules;
    const double incomingEnthalpyJoules = solidIncomingEnthalpyJoules + volatileIncomingEnthalpyJoules;
    const ProjectileMaterialComposition solidProjectileMaterial{
        .ironMassFraction = solidAccretedMass > 0.0 ? std::clamp(accretedIronMass / solidAccretedMass, 0.0, 1.0) : 0.0,
        .silicateMassFraction =
            solidAccretedMass > 0.0 ? std::clamp(accretedSilicateMass / solidAccretedMass, 0.0, 1.0) : 1.0,
        .specificHeatCapacityJoulesPerKilogramKelvin = projectileMaterial.specificHeatCapacityJoulesPerKilogramKelvin,
    };

    // Total non-escaping ground-side kinetic energy that thermalizes on planetary timescales: shock heating + seismic
    // dissipation + non-escaping ejecta fallback (before deducting mechanical atmospheric escape work).
    const double grossGroundThermalizableEnergyJoules = response.shockThermalEnergyJoules +
                                                        response.seismicRadiatedEnergyJoules +
                                                        response.ejectaAndExcavationEnergyJoules;

    struct GroundThermalizedPartition {
        double totalGroundThermalizedJoules = 0.0;
        double netShockThermalEnergyJoules = 0.0;
        double netSeismicRadiatedEnergyJoules = 0.0;
        double netEjectaAndExcavationEnergyJoules = 0.0;
    };

    // Deducts atmospheric escape mechanical work proportionally across (shockThermal, seismic, ejectaWork) so every
    // component stays strictly non-negative, their sum equals totalGroundThermalizedJoules to machine precision, and
    // both the 6-term KE partition and internal-energy conservation ledger close identically without
    // double-subtraction.
    const auto computeGroundThermalizedPartition =
        [&](const columnAtmosphere::ImpactAtmosphericErosionResult& erosion) noexcept -> GroundThermalizedPartition {
        const double totalGroundThermalizedJoules =
            std::max(0.0, grossGroundThermalizableEnergyJoules - erosion.mechanicalEscapeWorkJoules);
        if (!(totalGroundThermalizedJoules > 0.0) || !(grossGroundThermalizableEnergyJoules > 0.0)) {
            return {};
        }
        const double retentionFraction =
            std::clamp(totalGroundThermalizedJoules / grossGroundThermalizableEnergyJoules, 0.0, 1.0);
        const double netShockThermal =
            std::min(totalGroundThermalizedJoules, response.shockThermalEnergyJoules * retentionFraction);
        const double remainingAfterShock = std::max(0.0, totalGroundThermalizedJoules - netShockThermal);
        const double netSeismic =
            std::min(remainingAfterShock, response.seismicRadiatedEnergyJoules * retentionFraction);
        const double netEjectaWork = std::max(0.0, remainingAfterShock - netSeismic);
        return GroundThermalizedPartition{
            .totalGroundThermalizedJoules = totalGroundThermalizedJoules,
            .netShockThermalEnergyJoules = netShockThermal,
            .netSeismicRadiatedEnergyJoules = netSeismic,
            .netEjectaAndExcavationEnergyJoules = netEjectaWork,
        };
    };

    const auto depositBolideVolatilesAndErodeAtmosphere =
        [&]() noexcept -> columnAtmosphere::ImpactAtmosphericErosionResult {
        const double effectiveTemperature =
            std::clamp(globalMeanSurfaceTemperatureKelvin > 0.0 ? globalMeanSurfaceTemperatureKelvin
                                                                : columns.surfaceTemperatureKelvin[hostCell],
                       50.0, 6000.0);
        const double projectileRadiusMeters = 0.5 * std::max(response.projectileDiameterMeters, 0.0);
        // Erode pre-impact ambient atmosphere FIRST so the impact blowoff plume removes existing air rather than the
        // bolide's own newly delivered volatiles (Shuvalov 2009 / Schlichting et al. 2015), passing the true projectile
        // mass for exact Shuvalov density scaling and capping mechanical escape work against the total non-escaping
        // ground thermalizable budget (shock + seismic + ejecta fallback) so totalGroundThermalizedJoules >= 0.
        columnAtmosphere::ImpactAtmosphericErosionResult erosion{};
        if (!response.airburstOccurred && response.surfaceImpactSpeedMetersPerSecond > 0.0 &&
            grossGroundThermalizableEnergyJoules > 0.0) {
            const double availableAtmosphericEscapeKineticEnergyJoules =
                std::max(grossGroundThermalizableEnergyJoules, 0.0);
            erosion = columnAtmosphere::applyImpactAtmosphericErosion(
                columns, projectileRadiusMeters, response.surfaceImpactSpeedMetersPerSecond,
                escapeVelocityMetersPerSecond, availableAtmosphericEscapeKineticEnergyJoules, effectiveTemperature,
                deferAtmosphereRadiativeRefresh, bolide.projectileMassKilograms);
        }
        const bool volatilesDelivered = accretedVolatileMass > 0.0 || volatileIncomingEnthalpyJoules > 0.0;
        const bool atmosphericDragHeated = response.atmosphericHeatingEnergyJoules > 0.0;
        if (volatilesDelivered) {
            columns.atmosphere.atmosphericWaterVaporMassKilograms += accretedWaterMass;
            columns.atmosphere.atmosphericCarbonDioxideMassKilograms += accretedCarbonDioxideMass;
            columns.atmosphere.atmosphericNitrogenMassKilograms += accretedNitrogenMass;
            columns.atmosphere.cumulativeBolideDeliveredWaterMassKilograms += accretedWaterMass;
            columns.atmosphere.cumulativeBolideDeliveredCarbonDioxideMassKilograms += accretedCarbonDioxideMass;
            columns.atmosphere.cumulativeBolideDeliveredNitrogenMassKilograms += accretedNitrogenMass;
            columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules += volatileIncomingEnthalpyJoules;
        }
        if (atmosphericDragHeated) {
            columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules += response.atmosphericHeatingEnergyJoules;
        }
        const bool atmosphereChanged = erosion.erodedMassKilograms > 0.0 || volatilesDelivered || atmosphericDragHeated;
        if (columns.parameters.enableAtmosphere && atmosphereChanged) {
            if (atmosphereMutatedOut != nullptr) {
                *atmosphereMutatedOut = true;
            }
            if (volatilesDelivered) {
                const double surfaceGravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
                const double surfaceArea = 4.0 * std::numbers::pi * planetRadiusMeters * planetRadiusMeters;
                if (deferAtmosphereRadiativeRefresh) {
                    columnAtmosphere::refreshHydrostaticAtmosphereState(columns.atmosphere, surfaceGravity, surfaceArea,
                                                                        effectiveTemperature);
                } else {
                    columnAtmosphere::refreshDerivedAtmosphereState(columns.atmosphere, surfaceGravity, surfaceArea,
                                                                    effectiveTemperature);
                }
            }
        }
        return erosion;
    };

    const auto recordBolideLedgerSummary = [&](const columnAtmosphere::ImpactAtmosphericErosionResult& erosion,
                                               const GroundThermalizedPartition& groundPartition) noexcept {
        ++summaryInOut.incomingBolideCount;
        summaryInOut.incomingMassKilograms += bolide.projectileMassKilograms;
        summaryInOut.escapedMassKilograms += response.escapedMassKilograms;
        summaryInOut.atmosphericEscapeMassKilograms += erosion.erodedMassKilograms;
        summaryInOut.deliveredKineticEnergyJoules += response.deliveredKineticEnergyJoules;
        summaryInOut.atmosphericHeatingEnergyJoules += response.atmosphericHeatingEnergyJoules;
        summaryInOut.shockThermalEnergyJoules += groundPartition.netShockThermalEnergyJoules;
        const double shockThermalRetentionFraction =
            response.shockThermalEnergyJoules > 0.0
                ? std::clamp(groundPartition.netShockThermalEnergyJoules / response.shockThermalEnergyJoules, 0.0, 1.0)
                : 1.0;
        summaryInOut.impactMeltVolumeCubicMeters +=
            response.impactMeltVolumeCubicMeters * shockThermalRetentionFraction;
        summaryInOut.seismicRadiatedEnergyJoules += groundPartition.netSeismicRadiatedEnergyJoules;
        summaryInOut.ejectaAndExcavationEnergyJoules += groundPartition.netEjectaAndExcavationEnergyJoules;
        summaryInOut.escapedEjectaKineticEnergyJoules += response.escapedEjectaKineticEnergyJoules;
        summaryInOut.atmosphericEscapeKineticEnergyJoules += erosion.mechanicalEscapeWorkJoules;
        summaryInOut.incomingEnthalpyJoules += incomingEnthalpyJoules;
        summaryInOut.accretedIronMassKilograms += accretedIronMass;
        summaryInOut.accretedSilicateMassKilograms += accretedSilicateMass;
        summaryInOut.accretedVolatileMassKilograms += accretedVolatileMass;
        accumulateBolideImpactMomentum(bolide, response.escapedMassKilograms, response.escapedEjectaKineticEnergyJoules,
                                       erosion.erodedMassKilograms, erosion.mechanicalEscapeWorkJoules,
                                       erosion.escapedLinearMomentumMagnitudeKilogramMetersPerSecond,
                                       planetRadiusMeters, summaryInOut);
    };

    const auto depositRefractoryIntoMoltenColumn = [&]() noexcept {
        const double ironEnthalpyJoules = solidIncomingEnthalpyJoules * solidProjectileMaterial.ironMassFraction;
        const double silicateEnthalpyJoules = solidIncomingEnthalpyJoules - ironEnthalpyJoules;
        if (accretedIronMass > 0.0) {
            columns.core.massKilograms += accretedIronMass;
            columns.core.internalEnergyJoules += ironEnthalpyJoules;
            const double coreHeatCapacity =
                columns.core.massKilograms * columns.core.specificHeatCapacityJoulesPerKilogramKelvin;
            columns.core.temperatureKelvin = columns.core.internalEnergyJoules / std::max(coreHeatCapacity, 1.0);
            summaryInOut.accretedCoreMassKilograms += accretedIronMass;
        }
        if (accretedSilicateMass > 0.0 || silicateEnthalpyJoules > 0.0) {
            const ProjectileMaterialComposition silicateOnly{
                .ironMassFraction = 0.0,
                .silicateMassFraction = 1.0,
                .specificHeatCapacityJoulesPerKilogramKelvin =
                    projectileMaterial.specificHeatCapacityJoulesPerKilogramKelvin,
            };
            depositAccretedProjectileMassOnCell(columns, hostCell, silicateOnly, accretedSilicateMass,
                                                silicateEnthalpyJoules);
        }
    };

    // 0. Atmospheric airburst (Chyba, Thomas & Zahnle 1993; Collins, Melosh & Marcus 2005): 100% of kinetic energy and
    // volatile constituents enter the atmospheric reservoir with zero ground crater or brittle plate cracking, while
    // pulverized refractory dust settles conservatively onto the underlying column (or iron to core if molten).
    if (response.airburstOccurred) {
        const auto erosion = depositBolideVolatilesAndErodeAtmosphere();
        recordBolideLedgerSummary(erosion, GroundThermalizedPartition{});
        ++summaryInOut.airburstBolideCount;
        if (!(response.solidCrustCompetenceFactor > 0.0)) {
            depositRefractoryIntoMoltenColumn();
        } else {
            depositAccretedProjectileMassOnCell(columns, hostCell, solidProjectileMaterial, solidAccretedMass,
                                                solidIncomingEnthalpyJoules);
        }
        return {};
    }

    // 1. Molten target splash: zero solid topography; metallic iron constituent rains diapirically into the core
    // (Rubie et al. 2003), silicate constituent accretes into molten basalt crust, and all non-escaping surface kinetic
    // energy thermalizes conservatively into the column.
    if (!response.hitSolidCrust) {
        const auto erosion = depositBolideVolatilesAndErodeAtmosphere();
        const auto groundPartition = computeGroundThermalizedPartition(erosion);
        recordBolideLedgerSummary(erosion, groundPartition);
        ++summaryInOut.moltenTargetImpactCount;
        depositRefractoryIntoMoltenColumn();
        depositShockHeatConservativelyOnCell(columns, hostCell, groundPartition.totalGroundThermalizedJoules,
                                             response.projectileDiameterMeters * 4.0);
        return {};
    }

    // 1b. Atmospherically braked sub-hypervelocity meteorite fall onto solid crust: settles conservatively onto the
    // solid host column without hypervelocity crater excavation or molten core iron segregation.
    if (!(response.finalRimDiameterMeters > 0.0)) {
        const auto erosion = depositBolideVolatilesAndErodeAtmosphere();
        const auto groundPartition = computeGroundThermalizedPartition(erosion);
        recordBolideLedgerSummary(erosion, groundPartition);
        ++summaryInOut.solidCrustImpactCount;
        depositAccretedProjectileMassOnCell(columns, hostCell, solidProjectileMaterial, solidAccretedMass,
                                            solidIncomingEnthalpyJoules);
        depositShockHeatConservativelyOnCell(columns, hostCell, groundPartition.totalGroundThermalizedJoules,
                                             response.projectileDiameterMeters * 4.0);
        return {};
    }

    const auto makeCraterRecordForDiameter =
        [&](double rimDiameterMeters, crustalImpacts::VolumeConservingCraterDimensions& dimensionsOut) noexcept
        -> crustalImpacts::ImpactCraterRecord {
        dimensionsOut = crustalImpacts::computeVolumeConservingCraterDimensions(
            rimDiameterMeters, target.surfaceGravityMetersPerSecondSquared);
        return crustalImpacts::ImpactCraterRecord{
            .centerDirectionX = static_cast<float>(bolide.impactDirectionUnit.coordinateX),
            .centerDirectionY = static_cast<float>(bolide.impactDirectionUnit.coordinateY),
            .centerDirectionZ = static_cast<float>(bolide.impactDirectionUnit.coordinateZ),
            .rimRadiusMeters = static_cast<float>(dimensionsOut.rimRadiusMeters),
            .excavationDepthMeters = static_cast<float>(dimensionsOut.excavationDepthMeters),
            .rimHeightMeters = static_cast<float>(dimensionsOut.rimHeightMeters),
            .centralUpliftHeightMeters = static_cast<float>(dimensionsOut.centralUpliftHeightMeters),
            .burialFillMeters = 0.0F,
            .degradationFraction = 0.0F,
            .complexityBlend = static_cast<float>(dimensionsOut.complexityBlend),
            .impactAngleRadians = static_cast<float>(bolide.impactAngleRadians),
            .impactAzimuthRadians = static_cast<float>(bolide.impactAzimuthRadians),
            .hostCellIndex = hostCell,
            .morphologySeed = crustalImpacts::computeImmutableBirthMorphologySeed(
                bolide.impactDirectionUnit, dimensionsOut.rimRadiusMeters, bolide.impactAngleRadians,
                bolide.impactAzimuthRadians),
        };
    };

    // Use uncapped physical rawFinalRimDiameterMeters (bounded only by planetary 0.45 * R_planet geometry) for
    // resolved basin excavation so giant L5/L6 basins (D >= 2*h) excavate directly on PlanetColumns.
    const double resolvedBasinDiameterMeters =
        std::clamp(response.rawFinalRimDiameterMeters, 0.0,
                   crustalImpacts::maximumPlanetaryBasinDiameterRadiusFraction * planetRadiusMeters);
    const bool isResolvedOnGrid =
        resolvedBasinDiameterMeters >= resolvedBasinGridSpacingMultiple * characteristicCellSpacingMeters;
    bool excavatedOnGrid = false;
    double resolvedMeltWeightSum = 0.0;
    double resolvedAccretionWeightSum = 0.0;
    crustalImpacts::VolumeConservingCraterDimensions resolvedDimensions{};
    crustalImpacts::ImpactCraterRecord resolvedBasinCrater{};
    if (isResolvedOnGrid) {
        resolvedBasinCrater = makeCraterRecordForDiameter(resolvedBasinDiameterMeters, resolvedDimensions);
        excavatedOnGrid = excavateResolvedColumnImpactBasin(
            columns, hostCell, resolvedBasinCrater, response, solidProjectileMaterial, solidAccretedMass,
            solidIncomingEnthalpyJoules, target.surfaceGravityMetersPerSecondSquared, characteristicCellSpacingMeters,
            workspace, summaryInOut, resolvedMeltWeightSum, resolvedAccretionWeightSum);
    }

    if (excavatedOnGrid) {
        overprintPriorCratersUnderResolvedBasin(columns, resolvedBasinCrater,
                                                target.surfaceGravityMetersPerSecondSquared, workspace,
                                                newMacroCraterArrivalTimesOut == nullptr);
        const auto erosion = depositBolideVolatilesAndErodeAtmosphere();
        const auto groundPartition = computeGroundThermalizedPartition(erosion);
        recordBolideLedgerSummary(erosion, groundPartition);
        depositResolvedBasinShockHeat(columns, hostCell, response, groundPartition.netShockThermalEnergyJoules,
                                      workspace, resolvedMeltWeightSum);
        depositResolvedBasinFallbackHeat(columns, hostCell, response,
                                         groundPartition.netSeismicRadiatedEnergyJoules +
                                             groundPartition.netEjectaAndExcavationEnergyJoules,
                                         workspace, resolvedAccretionWeightSum);
        ++summaryInOut.solidCrustImpactCount;
        ++summaryInOut.resolvedBasinCount;
        summaryInOut.maximumCraterDiameterMeters =
            std::max(summaryInOut.maximumCraterDiameterMeters, resolvedBasinDiameterMeters);
        summaryInOut.maximumCraterExcavationDepthMeters =
            std::max(summaryInOut.maximumCraterExcavationDepthMeters, resolvedDimensions.excavationDepthMeters);
    } else {
        // Bound sub-resolution macro-crater catalog diameters cleanly at physical/grid bounds so a single
        // sub-resolution record on a coarse grid never swallows the globe.
        const double maximumSubResolutionCatalogDiameterMeters =
            std::min(resolvedBasinGridSpacingMultiple * characteristicCellSpacingMeters,
                     crustalImpacts::maximumSubResolutionMacroCraterDiameterRadiusFraction * planetRadiusMeters);
        const double catalogCraterDiameterMeters =
            std::min(response.finalRimDiameterMeters, std::max(maximumSubResolutionCatalogDiameterMeters, 1.0));
        crustalImpacts::VolumeConservingCraterDimensions catalogDimensions{};
        const crustalImpacts::ImpactCraterRecord freshCrater =
            makeCraterRecordForDiameter(catalogCraterDiameterMeters, catalogDimensions);

        // Attempt fallible macro-crater insertion BEFORE mutating column mass, heat, or ledgers so direct mutator calls
        // remain strictly atomic on catalog capacity failure.
        const double freshReliefMeters =
            static_cast<double>(freshCrater.excavationDepthMeters) + static_cast<double>(freshCrater.rimHeightMeters);
        if (freshReliefMeters >= crustalImpacts::minimumSurvivingCraterReliefMeters) {
            if (auto appended = columns.impactCraters.macroCraters.append(freshCrater); !appended) {
                return std::unexpected("Column impacts macro crater catalog insertion failed: " + appended.error());
            }
            if (newMacroCraterArrivalTimesOut != nullptr) {
                newMacroCraterArrivalTimesOut->push_back(bolide.impactTimeSeconds);
            }
        }
        const auto erosion = depositBolideVolatilesAndErodeAtmosphere();
        const auto groundPartition = computeGroundThermalizedPartition(erosion);
        recordBolideLedgerSummary(erosion, groundPartition);
        ++summaryInOut.solidCrustImpactCount;
        ++summaryInOut.subResolutionCraterCount;
        summaryInOut.maximumCraterDiameterMeters =
            std::max(summaryInOut.maximumCraterDiameterMeters, catalogCraterDiameterMeters);
        summaryInOut.maximumCraterExcavationDepthMeters =
            std::max(summaryInOut.maximumCraterExcavationDepthMeters, catalogDimensions.excavationDepthMeters);
        depositAccretedProjectileMassOnCell(columns, hostCell, solidProjectileMaterial, solidAccretedMass,
                                            solidIncomingEnthalpyJoules);
        depositShockHeatConservativelyOnCell(columns, hostCell, groundPartition.totalGroundThermalizedJoules,
                                             response.transientCraterDiameterMeters);
    }

    applyGiantImpactPlateCracking(columns, hostCell, bolide, response, characteristicCellSpacingMeters, workspace,
                                  summaryInOut);
    return {};
}

} // namespace derivean::simulation::columnImpacts
