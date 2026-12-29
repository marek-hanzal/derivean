#pragma once

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/schema/EdgeSubductionSinkPacket.hpp"
#include "column-tectonics/schema/PreparedAdvectionEdge.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEdgeDamage.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "rheology/fn/MeltMobility.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

// Evaluates genuine one-sided convergent edge subduction (Cloos 1993; Stern 2002) for canonical edge (first, second):
//   - Only negatively buoyant oceanic columns (felsic < 2.5 km) on active damaged/yielding convergent boundaries
//     subduct; buoyant continental crust and intact plate interiors never subduct.
//   - Decomposes the face velocity v_face = 0.5*(u_S - u_O) and convergence v_conv = u_S + u_O using
//       v_blocked = min(max(0, v_face_S->O), 0.5 * v_conv),
//       v_face_eff = v_face_S->O - f_sub * v_blocked,
//       v_sink     = f_sub * (0.5 * v_conv + v_blocked),
//     guaranteeing exact steady-state oceanic plate thickness (zero 18 km trench pileup), zero basalt climbing onto
//     stationary continents, exact rollback advection when overriding plates retreat, and exact Killing invariance.
[[nodiscard]] inline EdgeSubductionSinkPacket evaluateEdgeOneSidedSubductionSink(
    const planetColumns::PlanetColumns& columns, std::size_t edgeIndex, const PreparedAdvectionEdge& prepared,
    double substepDuration) noexcept {
    EdgeSubductionSinkPacket packet{
        .effectiveLateralSweptAreaSquareMeters = prepared.sweptAreaSquareMeters,
    };
    const double convergenceVelocity = prepared.convergenceVelocityMetersPerSecond;
    if (!(convergenceVelocity > 0.0) || !(prepared.edgeLengthMeters > 0.0) || !(substepDuration > 0.0)) {
        return packet;
    }

    const std::uint32_t first = prepared.firstCellIndex;
    const std::uint32_t second = prepared.secondCellIndex;
    const double loadFirst = columns.slabPullLoadKilogramsPerSquareMeter[first];
    const double loadSecond = columns.slabPullLoadKilogramsPerSquareMeter[second];
    if (!(loadFirst > 1.0) && !(loadSecond > 1.0)) {
        return packet;
    }

    const double pairEdgeDamage =
        planetColumns::evaluatePairEdgeDamage(columns.brittleDamage[first], columns.brittleDamage[second]);
    const double boundaryActivity = std::max(pairEdgeDamage, prepared.yieldFraction);
    const double boundaryGate = math::evaluateSmoothStep(subductionSinkDamageOnsetThreshold,
                                                         subductionSinkDamageFullThreshold, boundaryActivity);
    if (!(boundaryGate > 0.0)) {
        return packet;
    }

    const auto& grid = *columns.grid;
    const auto& edge = grid.edges[edgeIndex];
    const core::Vector3Double mantleVelocityFirst = core::addVectors(
        core::scaleVector(grid.cellEastTangents[first], columns.mantleVelocityEastMetersPerSecond[first]),
        core::scaleVector(grid.cellNorthTangents[first], columns.mantleVelocityNorthMetersPerSecond[first]));
    const core::Vector3Double mantleVelocitySecond = core::addVectors(
        core::scaleVector(grid.cellEastTangents[second], columns.mantleVelocityEastMetersPerSecond[second]),
        core::scaleVector(grid.cellNorthTangents[second], columns.mantleVelocityNorthMetersPerSecond[second]));
    const double polarity = computeSignedFaceSubductionPolarity(
        loadFirst, loadSecond, columns.elevationMeters[first], columns.elevationMeters[second], mantleVelocityFirst,
        mantleVelocitySecond, edge.outwardTangentFromFirst, edge.outwardTangentFromSecond);
    const double polarityMagnitude = std::abs(polarity);
    if (!(polarityMagnitude > 0.0)) {
        return packet;
    }

    const bool firstSubducts = (polarity > 0.0);
    const std::uint32_t subductingCell = firstSubducts ? first : second;
    const std::uint32_t overridingCell = firstSubducts ? second : first;
    const double subductingFelsicMeters = columns.felsicThicknessMeters[subductingCell];
    const double pelagicSubductionGuard =
        1.0 - math::evaluateSmoothStep(subductableOceanicVeneerThicknessLimitMeters -
                                           subductableOceanicVeneerTransitionWidthMeters,
                                       subductableOceanicVeneerThicknessLimitMeters, subductingFelsicMeters);
    const double terraneSubductabilityGuard =
        1.0 - math::evaluateSmoothStep(accretableStretchedCrustThicknessOnsetMeters,
                                       accretableStretchedCrustThicknessLimitMeters, subductingFelsicMeters);
    if (!(terraneSubductabilityGuard > 0.0)) {
        return packet;
    }

    const double solidFraction =
        1.0 - rheology::smoothMeltMobilityFactor(columns.surfaceLiquidFraction[subductingCell]);
    const double solidGate = math::evaluateSmoothStep(0.05, 0.25, solidFraction);
    const double subductionEfficiency =
        std::clamp(polarityMagnitude * boundaryGate * terraneSubductabilityGuard * solidGate, 0.0, 1.0);
    if (!(subductionEfficiency > 0.0)) {
        return packet;
    }

    const double faceVelocitySubductingToOverriding =
        firstSubducts ? prepared.rawNormalVelocityMetersPerSecond : -prepared.rawNormalVelocityMetersPerSecond;
    const double blockedLateralVelocity =
        std::min(std::max(0.0, faceVelocitySubductingToOverriding), 0.5 * convergenceVelocity);
    const double effectiveLateralVelocity =
        faceVelocitySubductingToOverriding - subductionEfficiency * blockedLateralVelocity;
    const double sinkVelocity = subductionEfficiency * (0.5 * convergenceVelocity + blockedLateralVelocity);

    const double subductedArea = sinkVelocity * prepared.edgeLengthMeters * substepDuration;
    const double effectiveLateralSweptArea =
        std::abs(effectiveLateralVelocity) * prepared.edgeLengthMeters * substepDuration;
    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;

    packet.rawSubductedBasaltMassKilograms =
        subductedArea * columns.basaltThicknessMeters[subductingCell] * basaltDensity;
    // Partition incoming buoyant felsic trench crust between deep subduction-channel burial (strictly pelagic veneer
    // < 2.5 km; Hilde 1983; von Huene & Scholl 1991; Clift & Vannucchi 2004) and conservative mechanical offscraping
    // onto the overriding plate (including stretched 2.5-12 km transitional margin/arc terranes and imbricated
    // depleted harzburgite keel; Cloos 1993; Cawood et al. 2009; Helmstaedt & Schulze 1989).
    const double totalSweptFelsicMass = subductedArea * subductingFelsicMeters * felsicDensity;
    const double baseSubductableVeneerFelsicMass = totalSweptFelsicMass * pelagicSubductionGuard;
    const double buoyantTerraneFelsicMass = totalSweptFelsicMass * (1.0 - pelagicSubductionGuard);
    const double overridingFelsicMeters = columns.felsicThicknessMeters[overridingCell];
    const double overridingStratifiedNonMaficMeters =
        overridingCell < columns.crustalTotalThicknessMeters.size()
            ? std::max(0.0, columns.crustalTotalThicknessMeters[overridingCell] -
                                columns.basaltThicknessMeters[overridingCell])
            : overridingFelsicMeters;
    const double overridingBackstopThicknessMeters =
        std::max(overridingFelsicMeters, overridingStratifiedNonMaficMeters);
    const double overridingBackstopWeight = math::evaluateSmoothStep(
        subductableOceanicVeneerThicknessLimitMeters, fullContinentalBackstopOffscrapeFelsicThicknessMeters,
        overridingBackstopThicknessMeters);
    const double channelSubductionShare = subductingFelsicMeters > 0.0
                                              ? (subductionChannelSedimentCapacityMeters /
                                                 (subductingFelsicMeters + subductionChannelSedimentCapacityMeters))
                                              : 1.0;
    const double offscrapeFraction = overridingBackstopWeight * (1.0 - channelSubductionShare);
    const double terraneAccretionWeight = overridingBackstopWeight;
    packet.rawSubductedVeneerFelsicMassKilograms = baseSubductableVeneerFelsicMass * (1.0 - offscrapeFraction);
    packet.rawOffscrapedVeneerFelsicMassKilograms =
        baseSubductableVeneerFelsicMass * offscrapeFraction + buoyantTerraneFelsicMass * terraneAccretionWeight;
    const double totalSweptKeelVolume = subductedArea * columns.cratonicKeelThicknessMeters[subductingCell];
    packet.rawOffscrapedKeelVolumeCubicMeters = totalSweptKeelVolume * terraneAccretionWeight;
    packet.rawSubductedKeelVolumeCubicMeters = totalSweptKeelVolume * (1.0 - terraneAccretionWeight);
    const double subductingCellArea = std::max(grid.cellAreasSquareMeters[subductingCell], 1.0);
    packet.rawSubductedSurfaceIronMassKilograms =
        columns.surfaceIronMassKilograms[subductingCell] > 0.0
            ? (subductedArea / subductingCellArea) * columns.surfaceIronMassKilograms[subductingCell]
            : 0.0;
    packet.subductedAreaSquareMeters = subductedArea;
    packet.effectiveLateralSweptAreaSquareMeters = effectiveLateralSweptArea;
    packet.subductingEndSign = firstSubducts ? std::int8_t{1} : std::int8_t{-1};
    return packet;
}

} // namespace derivean::simulation::columnTectonics::detail
