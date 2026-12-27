#pragma once

#include "column-erosion/constant/ColumnErosionConstants.hpp"
#include "column-erosion/fn/ColumnErosionRoutingHelpers.hpp"
#include "column-erosion/schema/ColumnErosionWorkspace.hpp"
#include "column-erosion/schema/FluvialSedimentPacket.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnErosion::detail {

// Exact local Airy isostatic elevation change [m] caused by adding (deltaBasaltKilograms, deltaFelsicKilograms) onto a
// column of area cellAreaSquareMeters (matching ColumnIsostasy.cpp).
[[nodiscard]] inline double computeSilicateAiryElevationChangeMeters(double deltaBasaltKilograms,
                                                                     double deltaFelsicKilograms,
                                                                     double cellAreaSquareMeters) noexcept {
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double basaltBuoyancyOverDensity =
        ((mantleDensity - planetColumns::referenceBasaltDensityKilogramsPerCubicMeter) / mantleDensity) /
        planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double felsicBuoyancyOverDensity =
        ((mantleDensity - planetColumns::referenceFelsicDensityKilogramsPerCubicMeter) / mantleDensity) /
        planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    return (deltaBasaltKilograms * basaltBuoyancyOverDensity + deltaFelsicKilograms * felsicBuoyancyOverDensity) /
           std::max(cellAreaSquareMeters, 1.0);
}

[[nodiscard]] inline double computeColumnCurrentProjectedElevationMeters(const planetColumns::PlanetColumns& columns,
                                                                         const ColumnErosionWorkspace& workspace,
                                                                         std::uint32_t cellIndex,
                                                                         double cellAreaSquareMeters) noexcept {
    return columns.elevationMeters[cellIndex] +
           computeSilicateAiryElevationChangeMeters(workspace.deltaBasaltKilograms[cellIndex],
                                                    workspace.deltaFelsicKilograms[cellIndex], cellAreaSquareMeters);
}

// Returns the uniform scaling factor in [0, 1] ensuring depositing (proposedBasalt, proposedFelsic) on cellIndex never
// raises cellIndex above ceilingElevationMeters - minimumFluvialRoutingElevationDropMeters.
[[nodiscard]] inline double computeReceiverElevationCappedDepositionScale(
    const planetColumns::PlanetColumns& columns, const ColumnErosionWorkspace& workspace, std::uint32_t cellIndex,
    double cellAreaSquareMeters, double proposedBasaltKilograms, double proposedFelsicKilograms,
    double ceilingElevationMeters) noexcept {
    if (!std::isfinite(ceilingElevationMeters)) {
        return 1.0;
    }
    const double proposedRiseMeters = computeSilicateAiryElevationChangeMeters(
        proposedBasaltKilograms, proposedFelsicKilograms, cellAreaSquareMeters);
    if (!(proposedRiseMeters > 0.0)) {
        return 1.0;
    }
    const double currentProjectedElevationMeters =
        computeColumnCurrentProjectedElevationMeters(columns, workspace, cellIndex, cellAreaSquareMeters);
    const double allowedRiseMeters = std::max(0.0, (ceilingElevationMeters - currentProjectedElevationMeters) -
                                                       minimumFluvialRoutingElevationDropMeters);
    if (!(allowedRiseMeters > 0.0)) {
        return 0.0;
    }
    return proposedRiseMeters > allowedRiseMeters ? std::clamp(allowedRiseMeters / proposedRiseMeters, 0.0, 1.0) : 1.0;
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
