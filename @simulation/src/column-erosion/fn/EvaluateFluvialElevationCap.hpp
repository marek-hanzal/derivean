#pragma once

#include "column-erosion/constant/ColumnErosionConstants.hpp"
#include "column-erosion/fn/ColumnErosionRoutingHelpers.hpp"
#include "column-erosion/fn/ColumnErosionThermodynamics.hpp"
#include "column-erosion/schema/ColumnErosionWorkspace.hpp"
#include "column-erosion/schema/FluvialSedimentPacket.hpp"
#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnErosion::detail {

// Exact local Airy isostatic elevation change [m] caused by removing dense rock or depositing porous fresh sediment
// (deltaBasalt, deltaFelsic, deltaCoarse, deltaFine, deltaCarbonate) onto a column of area cellAreaSquareMeters,
// matching HorizonPhysicalProperties.hpp + ColumnIsostasy.cpp (subaqueous pore-water withdrawal cancels exactly in
// net bedrock Airy balance: -m_w/rho_m in crust + m_w/rho_m from reduced ocean column load == 0).
[[nodiscard]] inline double computeSilicateAiryElevationChangeMeters(
    double deltaBasaltKilograms, double deltaFelsicKilograms, double cellAreaSquareMeters,
    double deltaCoarseKilograms = 0.0, double deltaFineKilograms = 0.0, double deltaCarbonateKilograms = 0.0) noexcept {
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double carbonateDensity = columnStratigraphy::carbonateGrainDensityKilogramsPerCubicMeter;
    constexpr double basaltBuoyancyOverDensity = ((mantleDensity - basaltDensity) / mantleDensity) / basaltDensity;
    constexpr double felsicBuoyancyOverDensity = ((mantleDensity - felsicDensity) / mantleDensity) / felsicDensity;
    const double clampedArea = std::max(cellAreaSquareMeters, 1.0);

    double elevationDeltaMeters = 0.0;
    const double addedBasalt = std::max(0.0, deltaBasaltKilograms);
    const double addedFelsic = std::max(0.0, deltaFelsicKilograms);
    const double addedCarbonate = std::max(0.0, deltaCarbonateKilograms);
    if (addedBasalt > 0.0 || addedFelsic > 0.0 || addedCarbonate > 0.0) {
        const double carbonateRock =
            addedCarbonate * columnStratigraphy::stoichiometricCarbonateMassPerCarbonDioxideMass;
        const double solidVolume =
            addedBasalt / basaltDensity + addedFelsic / felsicDensity + carbonateRock / carbonateDensity;
        const double solidThicknessMeters = solidVolume / clampedArea;
        const double porosity = static_cast<double>(computeFreshSedimentInitialPorosityFraction(
            std::max(0.0, deltaCoarseKilograms), std::max(0.0, deltaFineKilograms), addedCarbonate,
            solidThicknessMeters));
        const double bulkVolume = solidVolume / std::max(1.0 - porosity, 0.05);
        const double solidMass = addedBasalt + addedFelsic + carbonateRock;
        elevationDeltaMeters += (bulkVolume - solidMass / mantleDensity) / clampedArea;
    }
    const double removedBasalt = std::max(0.0, -deltaBasaltKilograms);
    const double removedFelsic = std::max(0.0, -deltaFelsicKilograms);
    if (removedBasalt > 0.0 || removedFelsic > 0.0) {
        elevationDeltaMeters -=
            (removedBasalt * basaltBuoyancyOverDensity + removedFelsic * felsicBuoyancyOverDensity) / clampedArea;
    }
    return elevationDeltaMeters;
}

[[nodiscard]] inline double computeColumnCurrentProjectedElevationMeters(const planetColumns::PlanetColumns& columns,
                                                                         const ColumnErosionWorkspace& workspace,
                                                                         std::uint32_t cellIndex,
                                                                         double cellAreaSquareMeters) noexcept {
    return columns.elevationMeters[cellIndex] +
           computeSilicateAiryElevationChangeMeters(
               workspace.deltaBasaltKilograms[cellIndex], workspace.deltaFelsicKilograms[cellIndex],
               cellAreaSquareMeters, workspace.deltaCoarseKilograms[cellIndex], workspace.deltaFineKilograms[cellIndex],
               workspace.deltaCarbonateKilograms[cellIndex]);
}

// Returns the uniform scaling factor in [0, 1] ensuring depositing (proposedBasalt, proposedFelsic, proposedCoarse,
// proposedFine, proposedCarbonate) on cellIndex never raises cellIndex above ceilingElevationMeters -
// minimumFluvialRoutingElevationDropMeters.
[[nodiscard]] inline double computeReceiverElevationCappedDepositionScale(
    const planetColumns::PlanetColumns& columns, const ColumnErosionWorkspace& workspace, std::uint32_t cellIndex,
    double cellAreaSquareMeters, double proposedBasaltKilograms, double proposedFelsicKilograms,
    double ceilingElevationMeters, double proposedCoarseKilograms = 0.0, double proposedFineKilograms = 0.0,
    double proposedCarbonateKilograms = 0.0) noexcept {
    if (!std::isfinite(ceilingElevationMeters)) {
        return 1.0;
    }
    const auto riseAtScale = [&](double scale) noexcept {
        return computeSilicateAiryElevationChangeMeters(
            proposedBasaltKilograms * scale, proposedFelsicKilograms * scale, cellAreaSquareMeters,
            proposedCoarseKilograms * scale, proposedFineKilograms * scale, proposedCarbonateKilograms * scale);
    };
    const double fullRiseMeters = riseAtScale(1.0);
    if (!(fullRiseMeters > 0.0)) {
        return 1.0;
    }
    const double currentProjectedElevationMeters =
        computeColumnCurrentProjectedElevationMeters(columns, workspace, cellIndex, cellAreaSquareMeters);
    const double allowedRiseMeters = std::max(0.0, (ceilingElevationMeters - currentProjectedElevationMeters) -
                                                       minimumFluvialRoutingElevationDropMeters);
    if (!(allowedRiseMeters > 0.0)) {
        return 0.0;
    }
    if (fullRiseMeters <= allowedRiseMeters) {
        return 1.0;
    }
    double lowScale = 0.0;
    double highScale = 1.0;
    for (int iteration = 0; iteration < 24; ++iteration) {
        const double midScale = 0.5 * (lowScale + highScale);
        if (riseAtScale(midScale) > allowedRiseMeters) {
            highScale = midScale;
        } else {
            lowScale = midScale;
        }
    }
    return lowScale;
}

inline void depositScaledFractionOfPacketToCell(ColumnErosionWorkspace& workspace, std::uint32_t cellIndex,
                                                double fraction, FluvialSedimentPacket& remainingInOut) noexcept {
    const double clampedFraction = std::clamp(fraction, 0.0, 1.0);
    if (!(clampedFraction > 0.0)) {
        return;
    }
    const bool takeAll = clampedFraction >= 1.0;
    const double depositedBasalt =
        takeAll ? remainingInOut.basaltKilograms : (remainingInOut.basaltKilograms * clampedFraction);
    const double depositedFelsic =
        takeAll ? remainingInOut.felsicKilograms : (remainingInOut.felsicKilograms * clampedFraction);
    const double depositedEnergy =
        takeAll ? remainingInOut.energyJoules : (remainingInOut.energyJoules * clampedFraction);
    const double depositedCoarse =
        takeAll ? remainingInOut.coarseKilograms : (remainingInOut.coarseKilograms * clampedFraction);
    const double depositedFine =
        takeAll ? remainingInOut.fineKilograms : (remainingInOut.fineKilograms * clampedFraction);
    const double depositedSoil =
        takeAll ? remainingInOut.soilKilograms : (remainingInOut.soilKilograms * clampedFraction);
    const double depositedCarbonate =
        takeAll ? remainingInOut.carbonateKilograms : (remainingInOut.carbonateKilograms * clampedFraction);

    addDepositedSedimentLoadToCell(workspace, cellIndex, depositedBasalt, depositedFelsic, depositedEnergy,
                                   depositedCoarse, depositedFine, depositedCarbonate, depositedSoil);
    remainingInOut.basaltKilograms = takeAll ? 0.0 : std::max(0.0, remainingInOut.basaltKilograms - depositedBasalt);
    remainingInOut.felsicKilograms = takeAll ? 0.0 : std::max(0.0, remainingInOut.felsicKilograms - depositedFelsic);
    remainingInOut.energyJoules = takeAll ? 0.0 : std::max(0.0, remainingInOut.energyJoules - depositedEnergy);
    remainingInOut.coarseKilograms = takeAll ? 0.0 : std::max(0.0, remainingInOut.coarseKilograms - depositedCoarse);
    remainingInOut.fineKilograms = takeAll ? 0.0 : std::max(0.0, remainingInOut.fineKilograms - depositedFine);
    remainingInOut.soilKilograms = takeAll ? 0.0 : std::max(0.0, remainingInOut.soilKilograms - depositedSoil);
    remainingInOut.carbonateKilograms =
        takeAll ? 0.0 : std::max(0.0, remainingInOut.carbonateKilograms - depositedCarbonate);
}

} // namespace derivean::simulation::columnErosion::detail
