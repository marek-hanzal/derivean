#pragma once

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/SampleRegionalCrustTile.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTile.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

// Returns true when face coordinates (u, v) fall strictly inside a parent Stage A tile's reliable interior margin.
[[nodiscard]] inline bool isCoordinateInsideParentStageASafeInterior(const RegionalCrustTile* parentStageATile,
                                                                     double coordinateU, double coordinateV) noexcept {
    if (parentStageATile == nullptr || parentStageATile->faceGridResolution == 0U ||
        parentStageATile->elevationMeters.size() != regionalTileTotalCellCount) {
        return false;
    }
    const double coreDouble = static_cast<double>(parentStageATile->coreSideCells);
    const double haloDouble = static_cast<double>(parentStageATile->haloCells);
    const double scaledU = 0.5 * (coordinateU + 1.0) * static_cast<double>(parentStageATile->faceGridResolution);
    const double scaledV = 0.5 * (coordinateV + 1.0) * static_cast<double>(parentStageATile->faceGridResolution);
    const double localGridX =
        (scaledU - static_cast<double>(parentStageATile->key.tileX)) * coreDouble + haloDouble - 0.5;
    const double localGridY =
        (scaledV - static_cast<double>(parentStageATile->key.tileY)) * coreDouble + haloDouble - 0.5;
    const double maximumSafeCoordinate = static_cast<double>(regionalTileTotalSideCells) - 4.0;
    return localGridX >= 3.0 && localGridX <= maximumSafeCoordinate && localGridY >= 3.0 &&
           localGridY <= maximumSafeCoordinate;
}

// Samples parent Stage A solved valley depression & brittle rock damage at exact face coordinates (u, v) so child
// Stage B tiles share a 100% seam-continuous (< 0.5 mm parent agreement) macro fracture/valley guide.
[[nodiscard]] inline double sampleParentStageAValleyAndDamageAffinity(const RegionalCrustTile* parentStageATile,
                                                                      double coordinateU, double coordinateV) noexcept {
    if (!isCoordinateInsideParentStageASafeInterior(parentStageATile, coordinateU, coordinateV)) {
        return 0.0;
    }

    const double coreDouble = static_cast<double>(parentStageATile->coreSideCells);
    const double stageACellStep = 2.0 / (static_cast<double>(parentStageATile->faceGridResolution) * coreDouble);
    const auto centerSample = sampleRegionalCrustTile(*parentStageATile, coordinateU, coordinateV);
    if (!centerSample.valid) {
        return 0.0;
    }
    const double eastElevation =
        sampleRegionalCrustTile(*parentStageATile, coordinateU + stageACellStep, coordinateV).elevationMeters;
    const double westElevation =
        sampleRegionalCrustTile(*parentStageATile, coordinateU - stageACellStep, coordinateV).elevationMeters;
    const double northElevation =
        sampleRegionalCrustTile(*parentStageATile, coordinateU, coordinateV - stageACellStep).elevationMeters;
    const double southElevation =
        sampleRegionalCrustTile(*parentStageATile, coordinateU, coordinateV + stageACellStep).elevationMeters;
    const double meanSurroundingElevation = 0.25 * (eastElevation + westElevation + northElevation + southElevation);
    const double valleyDepressionMeters = meanSurroundingElevation - centerSample.elevationMeters;
    const double valleyAffinity = valleyDepressionMeters > 0.0 ? std::tanh(valleyDepressionMeters / 18.0) : 0.0;
    const double damageAffinity = std::clamp(static_cast<double>(centerSample.rockDamage), 0.0, 1.0);
    return 1.0 - (1.0 - 0.85 * valleyAffinity) * (1.0 - 0.70 * damageAffinity);
}

// Two-pass strictly antisymmetric power-conserving micro-channel focusing (stencil radius 2 cells <= 6 uncontaminated
// Stage B overlap cells -> < 0.1 K tile seams and exact < 1e-12 discrete power conservation). Pulls active radiant
// power downhill into local 16 m / 256 m topographic troughs and high-damage conjugate fracture chutes; exact no-op on
// flat uniform terrain.
inline void focusThermalPowerIntoLocalValleysAndFractures(std::span<const float> cellSpacingMetersU,
                                                          std::span<const float> cellSpacingMetersV,
                                                          const RegionalCrustTile& tile,
                                                          std::vector<double>& fourthPowerExcessKelvinInOut,
                                                          std::vector<double>& weightedAmbientFourthKelvinInOut) {
    constexpr std::uint32_t sideCells = regionalTileTotalSideCells;
    constexpr std::size_t totalCells = regionalTileTotalCellCount;
    if (tile.elevationMeters.size() != totalCells || cellSpacingMetersU.size() != totalCells ||
        cellSpacingMetersV.size() != totalCells || fourthPowerExcessKelvinInOut.size() != totalCells ||
        weightedAmbientFourthKelvinInOut.size() != totalCells) {
        return;
    }

    const bool hasDamage = tile.rockDamage.size() == totalCells;
    const bool hasCompetence = tile.caprockCompetence.size() == totalCells;
    const bool hasFluidMask = tile.hasMobileFluid && tile.emplacedFluidThicknessMeters.size() == totalCells;
    float minimumElevation = tile.elevationMeters.front();
    float maximumElevation = tile.elevationMeters.front();
    float minimumDamage = hasDamage ? tile.rockDamage.front() : 0.0f;
    float maximumDamage = minimumDamage;
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        minimumElevation = std::min(minimumElevation, tile.elevationMeters[cellIndex]);
        maximumElevation = std::max(maximumElevation, tile.elevationMeters[cellIndex]);
        if (hasDamage) {
            minimumDamage = std::min(minimumDamage, tile.rockDamage[cellIndex]);
            maximumDamage = std::max(maximumDamage, tile.rockDamage[cellIndex]);
        }
    }
    if ((maximumElevation - minimumElevation) < 1.0e-3f && (maximumDamage - minimumDamage) < 1.0e-4f) {
        return;
    }

    std::vector<double> channelPotential(totalCells, 0.0);
    std::vector<double> cellPowerExcess(totalCells, 0.0);
    std::vector<double> cellPowerAmbientWeighted(totalCells, 0.0);
    std::vector<double> cellAreas(totalCells, 1.0);
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        const double spacingU = static_cast<double>(cellSpacingMetersU[cellIndex]);
        const double spacingV = static_cast<double>(cellSpacingMetersV[cellIndex]);
        const double area = std::max(spacingU * spacingV, 1.0);
        const double reliefScaleMeters = std::max(0.25 * 0.5 * (spacingU + spacingV), 4.0);
        const double damage = hasDamage ? std::clamp(static_cast<double>(tile.rockDamage[cellIndex]), 0.0, 1.0) : 0.0;
        const double weakness =
            hasCompetence ? (1.0 - std::clamp(static_cast<double>(tile.caprockCompetence[cellIndex]), 0.1, 1.0)) : 0.0;
        channelPotential[cellIndex] =
            -static_cast<double>(tile.elevationMeters[cellIndex]) / reliefScaleMeters + 1.8 * damage + 0.6 * weakness;
        cellAreas[cellIndex] = area;
        cellPowerExcess[cellIndex] = fourthPowerExcessKelvinInOut[cellIndex] * area;
        cellPowerAmbientWeighted[cellIndex] = weightedAmbientFourthKelvinInOut[cellIndex] * area;
    }

    std::vector<double> nextPowerExcess(totalCells, 0.0);
    std::vector<double> nextPowerAmbientWeighted(totalCells, 0.0);
    for (int passIndex = 0; passIndex < 2; ++passIndex) {
        nextPowerExcess = cellPowerExcess;
        nextPowerAmbientWeighted = cellPowerAmbientWeighted;
        for (std::uint32_t row = 0U; row < sideCells; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            for (std::uint32_t column = 0U; column < sideCells; ++column) {
                const std::size_t center = rowOffset + column;
                const auto applyFaceTransfer = [&](std::size_t neighbor) noexcept {
                    const double centerPower = cellPowerExcess[center];
                    const double neighborPower = cellPowerExcess[neighbor];
                    if (!(centerPower > 1.0e-6) && !(neighborPower > 1.0e-6)) {
                        return;
                    }
                    const double deltaPotential = channelPotential[neighbor] - channelPotential[center];
                    if (deltaPotential == 0.0) {
                        return;
                    }
                    const bool flowsToNeighbor = deltaPotential > 0.0;
                    const std::size_t donor = flowsToNeighbor ? center : neighbor;
                    const std::size_t receiver = flowsToNeighbor ? neighbor : center;
                    const double donorPower = cellPowerExcess[donor];
                    if (!(donorPower > 1.0e-6)) {
                        return;
                    }
                    if (hasFluidMask && !(tile.emplacedFluidThicknessMeters[receiver] > 1.0e-3f)) {
                        return;
                    }
                    const double transferFraction = 0.18 * std::tanh(std::abs(deltaPotential) / 1.4);
                    const double deltaPower = transferFraction * donorPower;
                    const double deltaAmbient = transferFraction * cellPowerAmbientWeighted[donor];
                    nextPowerExcess[donor] -= deltaPower;
                    nextPowerExcess[receiver] += deltaPower;
                    nextPowerAmbientWeighted[donor] -= deltaAmbient;
                    nextPowerAmbientWeighted[receiver] += deltaAmbient;
                };
                if (column + 1U < sideCells) {
                    applyFaceTransfer(center + 1U);
                }
                if (row + 1U < sideCells) {
                    applyFaceTransfer(center + sideCells);
                }
            }
        }
        cellPowerExcess.swap(nextPowerExcess);
        cellPowerAmbientWeighted.swap(nextPowerAmbientWeighted);
    }

    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        const double inverseArea = 1.0 / cellAreas[cellIndex];
        fourthPowerExcessKelvinInOut[cellIndex] = std::max(0.0, cellPowerExcess[cellIndex] * inverseArea);
        weightedAmbientFourthKelvinInOut[cellIndex] = std::max(0.0, cellPowerAmbientWeighted[cellIndex] * inverseArea);
    }
}

} // namespace derivean::engine::regionalCrustCascade
