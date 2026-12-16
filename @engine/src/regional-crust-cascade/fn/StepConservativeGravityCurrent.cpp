#include "regional-crust-cascade/fn/StepConservativeGravityCurrent.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::regionalCrustCascade {
namespace {

template <typename Body>
void runGravityCurrentRowBands(std::uint32_t rowCount, core::WorkQueue* workQueue, Body&& body) {
    constexpr std::uint32_t rowsPerBatch = 16U;
    const std::size_t batchCount = (static_cast<std::size_t>(rowCount) + rowsPerBatch - 1U) / rowsPerBatch;
    if (workQueue != nullptr && batchCount > 1U) {
        workQueue->runBatch(batchCount, [&](std::size_t batchIndex) noexcept {
            const std::uint32_t beginRow = static_cast<std::uint32_t>(batchIndex * rowsPerBatch);
            const std::uint32_t endRow = std::min(beginRow + rowsPerBatch, rowCount);
            body(beginRow, endRow);
        });
    } else {
        body(0U, rowCount);
    }
}

[[nodiscard]] inline double computeCoolingMarginLockedViscosity(double baseViscosityPascalSeconds,
                                                                double donorThicknessMeters,
                                                                double faceSpacingMeters) noexcept {
    // Griffiths & Fink (1992) / Huppert (1982) chilled-margin solidification lockup: thin advancing flow fronts lose
    // heat rapidly (t_cool ~ h^2 / kappa), increasing effective viscosity steeply at thin toes to arrest spreading
    // into overlapping solidified flow lobes with steep chilled margins while thick cores continue flowing downhill.
    const double chillThicknessMeters = std::clamp(0.08 * faceSpacingMeters, 1.2, 22.0);
    const double coolingRatio = chillThicknessMeters / (donorThicknessMeters + 0.22 * chillThicknessMeters);
    const double lockupExponent = std::min(5.2 * coolingRatio, 14.0);
    return std::max(baseViscosityPascalSeconds, 1.0e-6) * std::exp(lockupExponent);
}

[[nodiscard]] inline double computeGravityCurrentFaceDischarge(double fluidDensityKilogramsPerCubicMeter,
                                                               double effectiveViscosityPascalSeconds,
                                                               double gravityMetersPerSecondSquared,
                                                               double donorThicknessMeters, double headDropMeters,
                                                               double faceSpacingMeters,
                                                               double faceLengthMeters) noexcept {
    // Huppert (1982) viscous gravity current q_v = (rho * g * h^3 / (3 * eta)) * (dh / ds) * L, capped by
    // shallow-water inertial discharge q_i = h * sqrt(g * max(h, dh)) * L.
    const double lockedViscosity =
        computeCoolingMarginLockedViscosity(effectiveViscosityPascalSeconds, donorThicknessMeters, faceSpacingMeters);
    const double viscousMobility = (fluidDensityKilogramsPerCubicMeter * gravityMetersPerSecondSquared *
                                    donorThicknessMeters * donorThicknessMeters * donorThicknessMeters) /
                                   (3.0 * lockedViscosity);
    const double viscousDischarge = viscousMobility * (headDropMeters / faceSpacingMeters) * faceLengthMeters;
    const double inertialDischarge =
        donorThicknessMeters *
        std::sqrt(gravityMetersPerSecondSquared * std::max(donorThicknessMeters, headDropMeters)) * faceLengthMeters;
    return std::min(viscousDischarge, inertialDischarge);
}

} // namespace

void stepConservativeSurfaceFluidGravityCurrent(std::uint32_t sideCells, double gravityMetersPerSecondSquared,
                                                double stepDurationSeconds, std::span<const float> cellSpacingMetersU,
                                                std::span<const float> cellSpacingMetersV,
                                                std::span<const float> cellAreaSquareMeters,
                                                std::span<const float> fluidDensityKilogramsPerCubicMeter,
                                                std::span<const float> effectiveViscosityPascalSeconds,
                                                std::vector<float>& elevationMetersInOut,
                                                std::vector<float>& emplacedFluidThicknessMetersInOut,
                                                ConservativeHillslopeScratch& scratch, core::WorkQueue* workQueue) {
    const std::size_t totalCells = static_cast<std::size_t>(sideCells) * sideCells;
    if (sideCells < 3U || elevationMetersInOut.size() != totalCells ||
        emplacedFluidThicknessMetersInOut.size() != totalCells ||
        fluidDensityKilogramsPerCubicMeter.size() != totalCells ||
        effectiveViscosityPascalSeconds.size() != totalCells || !(gravityMetersPerSecondSquared > 0.0) ||
        !(stepDurationSeconds > 0.0)) {
        return;
    }

    scratch.faceFluxEastCubicMeters.assign(totalCells, 0.0f);
    scratch.faceFluxSouthCubicMeters.assign(totalCells, 0.0f);
    scratch.nextElevationMeters.resize(totalCells);
    scratch.nextFluidThicknessMeters.resize(totalCells);

    runGravityCurrentRowBands(sideCells, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            const bool computeSouth = (row + 1U) < sideCells;
            for (std::uint32_t column = 0U; column < sideCells; ++column) {
                const std::size_t center = rowOffset + column;
                const double centerSurface = static_cast<double>(elevationMetersInOut[center]);
                const double centerFluid = static_cast<double>(emplacedFluidThicknessMetersInOut[center]);

                const auto computeFaceVolume = [&](std::size_t neighbor, double faceSpacing,
                                                   double faceLength) noexcept -> float {
                    const double neighborFluid = static_cast<double>(emplacedFluidThicknessMetersInOut[neighbor]);
                    if (!(centerFluid > 1.0e-3) && !(neighborFluid > 1.0e-3)) {
                        return 0.0f;
                    }
                    const double deltaSurface = static_cast<double>(elevationMetersInOut[neighbor]) - centerSurface;
                    if (deltaSurface == 0.0) {
                        return 0.0f;
                    }
                    const bool flowsFromCenter = deltaSurface < 0.0;
                    const std::size_t donor = flowsFromCenter ? center : neighbor;
                    const double donorThickness = flowsFromCenter ? centerFluid : neighborFluid;
                    if (!(donorThickness > 1.0e-3)) {
                        return 0.0f;
                    }
                    const double headDrop = std::abs(deltaSurface);
                    const double density =
                        std::max(static_cast<double>(fluidDensityKilogramsPerCubicMeter[donor]), 1.0);
                    const double viscosity =
                        std::max(static_cast<double>(effectiveViscosityPascalSeconds[donor]), 1.0e-6);
                    const double dischargeRate =
                        computeGravityCurrentFaceDischarge(density, viscosity, gravityMetersPerSecondSquared,
                                                           donorThickness, headDrop, faceSpacing, faceLength);
                    const double donorArea = static_cast<double>(cellAreaSquareMeters[donor]);
                    const double maximumPositiveVolume =
                        std::min(0.18 * donorArea * headDrop, 0.20 * donorArea * donorThickness);
                    const double volumeMagnitude = std::min(dischargeRate * stepDurationSeconds, maximumPositiveVolume);
                    return static_cast<float>(flowsFromCenter ? volumeMagnitude : -volumeMagnitude);
                };

                if (column + 1U < sideCells) {
                    const std::size_t east = center + 1U;
                    scratch.faceFluxEastCubicMeters[center] = computeFaceVolume(
                        east, 0.5 * (static_cast<double>(cellSpacingMetersU[center]) + cellSpacingMetersU[east]),
                        0.5 * (static_cast<double>(cellSpacingMetersV[center]) + cellSpacingMetersV[east]));
                }
                if (computeSouth) {
                    const std::size_t south = center + sideCells;
                    scratch.faceFluxSouthCubicMeters[center] = computeFaceVolume(
                        south, 0.5 * (static_cast<double>(cellSpacingMetersV[center]) + cellSpacingMetersV[south]),
                        0.5 * (static_cast<double>(cellSpacingMetersU[center]) + cellSpacingMetersU[south]));
                }
            }
        }
    });

    runGravityCurrentRowBands(sideCells, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            for (std::uint32_t column = 0U; column < sideCells; ++column) {
                const std::size_t center = rowOffset + column;
                if (row == 0U || row + 1U == sideCells || column == 0U || column + 1U == sideCells) {
                    scratch.nextElevationMeters[center] = elevationMetersInOut[center];
                    scratch.nextFluidThicknessMeters[center] = emplacedFluidThicknessMetersInOut[center];
                    continue;
                }
                const float netVolume =
                    (scratch.faceFluxEastCubicMeters[center - 1U] - scratch.faceFluxEastCubicMeters[center]) +
                    (scratch.faceFluxSouthCubicMeters[center - sideCells] - scratch.faceFluxSouthCubicMeters[center]);
                const float deltaMeters = netVolume / std::max(cellAreaSquareMeters[center], 1.0f);
                scratch.nextElevationMeters[center] = elevationMetersInOut[center] + deltaMeters;
                scratch.nextFluidThicknessMeters[center] =
                    std::max(0.0f, emplacedFluidThicknessMetersInOut[center] + deltaMeters);
            }
        }
    });

    elevationMetersInOut.swap(scratch.nextElevationMeters);
    emplacedFluidThicknessMetersInOut.swap(scratch.nextFluidThicknessMeters);
}

} // namespace derivean::engine::regionalCrustCascade
