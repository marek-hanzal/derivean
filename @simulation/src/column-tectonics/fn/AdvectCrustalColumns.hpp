#pragma once

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/DifferentiateCrustalColumns.hpp"
#include "column-tectonics/fn/MusclCrustalReconstruction.hpp"
#include "column-tectonics/fn/SpreadLowerCrust.hpp"
#include "column-tectonics/schema/ColumnTectonicsResult.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnTectonics {

// Strictly conservative CFL-substepped second-order unstructured TVD MUSCL (Darwish & Moukalled 2003; van Leer 1977
// MC limiter) finite-volume crustal transport, Moho-temperature Arrhenius Bird (1991) lower-crustal felsic spreading,
// and per-substep ridge/subduction crustal differentiation.
inline void advectAndDifferentiateCrustalColumns(planetColumns::PlanetColumns& columns,
                                                 std::span<const double> edgeNormalVelocityMetersPerSecond,
                                                 double durationSeconds, std::uint32_t substepCount,
                                                 ColumnTectonicsStepSummary& summary) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    const double substepDuration = durationSeconds / static_cast<double>(substepCount);
    const double ridgeRateFactor = 1.0 - std::exp(-substepDuration / ridgeDecompressionEmplacementTimescaleSeconds);
    const double subductionRateFactor = 1.0 - std::exp(-substepDuration / subductionRecyclingTimescaleSeconds);

    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;

    CrustalScalarGradients scalarGradients{};
    CrustalDifferentiationWorkspace differentiationWorkspace{};

    std::vector<double> edgeRawBasaltMass(edgeCount, 0.0);
    std::vector<double> edgeRawFelsicMass(edgeCount, 0.0);
    std::vector<double> edgeRawKeelVolume(edgeCount, 0.0);
    std::vector<double> cellOutgoingBasaltMass(cellCount, 0.0);
    std::vector<double> cellOutgoingFelsicMass(cellCount, 0.0);
    std::vector<double> cellOutgoingKeelVolume(cellCount, 0.0);
    std::vector<double> cellIncomingCrustMass(cellCount, 0.0);
    std::vector<double> edgeRawSpreadMass(edgeCount, 0.0);
    std::vector<double> cellOutgoingSpreadMass(cellCount, 0.0);
    std::vector<double> cellIncomingSpreadMass(cellCount, 0.0);
    std::vector<double> basaltDelta(cellCount, 0.0);
    std::vector<double> felsicDelta(cellCount, 0.0);
    std::vector<double> mantleDelta(cellCount, 0.0);
    std::vector<double> crustEnergyDelta(cellCount, 0.0);
    std::vector<double> mantleEnergyDelta(cellCount, 0.0);
    std::vector<double> keelVolumeDelta(cellCount, 0.0);
    std::vector<double> lithSquaredAreaDelta(cellCount, 0.0);
    std::vector<double> crustAgeMassDelta(cellCount, 0.0);

    for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
        scalarGradients.computeFused(grid, columns.basaltThicknessMeters, columns.felsicThicknessMeters,
                                     columns.cratonicKeelThicknessMeters);

        std::fill(edgeRawBasaltMass.begin(), edgeRawBasaltMass.end(), 0.0);
        std::fill(edgeRawFelsicMass.begin(), edgeRawFelsicMass.end(), 0.0);
        std::fill(edgeRawKeelVolume.begin(), edgeRawKeelVolume.end(), 0.0);
        std::fill(cellOutgoingBasaltMass.begin(), cellOutgoingBasaltMass.end(), 0.0);
        std::fill(cellOutgoingFelsicMass.begin(), cellOutgoingFelsicMass.end(), 0.0);
        std::fill(cellOutgoingKeelVolume.begin(), cellOutgoingKeelVolume.end(), 0.0);
        std::fill(cellIncomingCrustMass.begin(), cellIncomingCrustMass.end(), 0.0);

        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const auto& edge = grid.edges[edgeIndex];
            const double normalVelocity = edgeNormalVelocityMetersPerSecond[edgeIndex];
            if (!(std::abs(normalVelocity) > 0.0)) {
                continue;
            }
            const std::uint32_t upwind = normalVelocity >= 0.0 ? edge.firstCellIndex : edge.secondCellIndex;
            const std::uint32_t downwind = normalVelocity >= 0.0 ? edge.secondCellIndex : edge.firstCellIndex;
            const double sweptArea = std::abs(normalVelocity) * edge.edgeLengthMeters * substepDuration;

            const double faceBasalt = CrustalScalarGradients::evaluateUnstructuredTvdFaceValue(
                edge, upwind, columns.basaltThicknessMeters[upwind], columns.basaltThicknessMeters[downwind],
                scalarGradients.basaltGradientPerMeter[upwind], false);
            const double faceFelsic = CrustalScalarGradients::evaluateUnstructuredTvdFaceValue(
                edge, upwind, columns.felsicThicknessMeters[upwind], columns.felsicThicknessMeters[downwind],
                scalarGradients.felsicGradientPerMeter[upwind], true);
            const double faceKeel = CrustalScalarGradients::evaluateUnstructuredTvdFaceValue(
                edge, upwind, columns.cratonicKeelThicknessMeters[upwind],
                columns.cratonicKeelThicknessMeters[downwind], scalarGradients.keelGradientPerMeter[upwind], true);

            const double rawBasalt = sweptArea * faceBasalt * basaltDensity;
            const double rawFelsic = sweptArea * faceFelsic * felsicDensity;
            const double rawKeel = sweptArea * faceKeel;
            edgeRawBasaltMass[edgeIndex] = rawBasalt;
            edgeRawFelsicMass[edgeIndex] = rawFelsic;
            edgeRawKeelVolume[edgeIndex] = rawKeel;

            cellOutgoingBasaltMass[upwind] += rawBasalt;
            cellOutgoingFelsicMass[upwind] += rawFelsic;
            cellOutgoingKeelVolume[upwind] += rawKeel;
            cellIncomingCrustMass[downwind] += rawBasalt + rawFelsic;
        }

        std::fill(basaltDelta.begin(), basaltDelta.end(), 0.0);
        std::fill(felsicDelta.begin(), felsicDelta.end(), 0.0);
        std::fill(mantleDelta.begin(), mantleDelta.end(), 0.0);
        std::fill(crustEnergyDelta.begin(), crustEnergyDelta.end(), 0.0);
        std::fill(mantleEnergyDelta.begin(), mantleEnergyDelta.end(), 0.0);
        std::fill(keelVolumeDelta.begin(), keelVolumeDelta.end(), 0.0);
        std::fill(lithSquaredAreaDelta.begin(), lithSquaredAreaDelta.end(), 0.0);
        std::fill(crustAgeMassDelta.begin(), crustAgeMassDelta.end(), 0.0);

        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const auto& edge = grid.edges[edgeIndex];
            const double normalVelocity = edgeNormalVelocityMetersPerSecond[edgeIndex];
            if (!(std::abs(normalVelocity) > 0.0)) {
                continue;
            }
            const std::uint32_t upwind = normalVelocity >= 0.0 ? edge.firstCellIndex : edge.secondCellIndex;
            const std::uint32_t downwind = normalVelocity >= 0.0 ? edge.secondCellIndex : edge.firstCellIndex;
            const double upwindArea = std::max(grid.cellAreasSquareMeters[upwind], 1.0);
            const double maxOutBasalt = 0.45 * columns.basaltMassKilograms[upwind];
            const double maxOutFelsic = 0.45 * columns.felsicMassKilograms[upwind];
            const double maxOutKeel = 0.45 * columns.cratonicKeelThicknessMeters[upwind] * upwindArea;
            const double maxReturnMantle = 0.20 * columns.mantleMassKilograms[downwind];

            const double inLimiter = cellIncomingCrustMass[downwind] > maxReturnMantle
                                         ? (maxReturnMantle / cellIncomingCrustMass[downwind])
                                         : 1.0;
            const double basaltOutLimiter =
                cellOutgoingBasaltMass[upwind] > maxOutBasalt ? (maxOutBasalt / cellOutgoingBasaltMass[upwind]) : 1.0;
            const double felsicOutLimiter =
                cellOutgoingFelsicMass[upwind] > maxOutFelsic ? (maxOutFelsic / cellOutgoingFelsicMass[upwind]) : 1.0;
            const double keelOutLimiter =
                cellOutgoingKeelVolume[upwind] > maxOutKeel ? (maxOutKeel / cellOutgoingKeelVolume[upwind]) : 1.0;

            const double movedBasalt = edgeRawBasaltMass[edgeIndex] * std::min(basaltOutLimiter, inLimiter);
            const double movedFelsic = edgeRawFelsicMass[edgeIndex] * std::min(felsicOutLimiter, inLimiter);
            const double movedCrustMass = movedBasalt + movedFelsic;
            const double upwindCrustMass = columns.basaltMassKilograms[upwind] + columns.felsicMassKilograms[upwind];
            const double movedCrustEnergy =
                upwindCrustMass > 0.0 ? (movedCrustMass * (columns.crustInternalEnergyJoules[upwind] / upwindCrustMass))
                                      : 0.0;
            const double downwindMantleMass = std::max(columns.mantleMassKilograms[downwind], 1.0);
            const double returnMantleEnergy =
                movedCrustMass * (columns.mantleInternalEnergyJoules[downwind] / downwindMantleMass);

            basaltDelta[upwind] -= movedBasalt;
            basaltDelta[downwind] += movedBasalt;
            felsicDelta[upwind] -= movedFelsic;
            felsicDelta[downwind] += movedFelsic;
            mantleDelta[downwind] -= movedCrustMass;
            mantleDelta[upwind] += movedCrustMass;
            crustEnergyDelta[upwind] -= movedCrustEnergy;
            crustEnergyDelta[downwind] += movedCrustEnergy;
            mantleEnergyDelta[downwind] -= returnMantleEnergy;
            mantleEnergyDelta[upwind] += returnMantleEnergy;

            const double movedKeelVolume = edgeRawKeelVolume[edgeIndex] * std::min(keelOutLimiter, inLimiter);
            keelVolumeDelta[upwind] -= movedKeelVolume;
            keelVolumeDelta[downwind] += movedKeelVolume;

            const double lithFraction =
                std::min(0.45, (std::abs(normalVelocity) * edge.edgeLengthMeters * substepDuration) / upwindArea);
            const double upwindLith = columns.lithosphereThicknessMeters[upwind];
            const double downwindLith = columns.lithosphereThicknessMeters[downwind];
            lithSquaredAreaDelta[downwind] +=
                lithFraction * upwindArea * (upwindLith * upwindLith - downwindLith * downwindLith);

            const double movedAgeMass = movedCrustMass * columns.crustAgeSeconds[upwind];
            crustAgeMassDelta[upwind] -= movedAgeMass;
            crustAgeMassDelta[downwind] += movedAgeMass;
        }

        accumulateLowerCrustalSpreadingFluxes(columns, substepDuration, edgeRawSpreadMass, cellOutgoingSpreadMass,
                                              cellIncomingSpreadMass, felsicDelta, mantleDelta, crustEnergyDelta,
                                              mantleEnergyDelta);

        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
            const double oldCrustMass = columns.basaltMassKilograms[cellIndex] + columns.felsicMassKilograms[cellIndex];
            const double oldAgeMass = oldCrustMass * columns.crustAgeSeconds[cellIndex];

            columns.basaltMassKilograms[cellIndex] =
                std::max(0.0, columns.basaltMassKilograms[cellIndex] + basaltDelta[cellIndex]);
            columns.felsicMassKilograms[cellIndex] =
                std::max(0.0, columns.felsicMassKilograms[cellIndex] + felsicDelta[cellIndex]);
            columns.mantleMassKilograms[cellIndex] =
                std::max(1.0, columns.mantleMassKilograms[cellIndex] + mantleDelta[cellIndex]);
            columns.crustInternalEnergyJoules[cellIndex] =
                std::max(0.0, columns.crustInternalEnergyJoules[cellIndex] + crustEnergyDelta[cellIndex]);
            columns.mantleInternalEnergyJoules[cellIndex] =
                std::max(1.0, columns.mantleInternalEnergyJoules[cellIndex] + mantleEnergyDelta[cellIndex]);

            columns.cratonicKeelThicknessMeters[cellIndex] =
                std::clamp((columns.cratonicKeelThicknessMeters[cellIndex] * area + keelVolumeDelta[cellIndex]) / area,
                           0.0, maximumCratonicKeelThicknessMeters);

            const double currentLith = columns.lithosphereThicknessMeters[cellIndex];
            const double minLith = planetColumns::minimumLithosphereThicknessMeters;
            columns.lithosphereThicknessMeters[cellIndex] =
                std::clamp(std::sqrt(std::max(currentLith * currentLith + lithSquaredAreaDelta[cellIndex] / area,
                                              minLith * minLith)),
                           minLith, planetColumns::maximumLithosphereThicknessMeters);

            const double newCrustMass = columns.basaltMassKilograms[cellIndex] + columns.felsicMassKilograms[cellIndex];
            if (newCrustMass > 0.0) {
                columns.crustAgeSeconds[cellIndex] =
                    std::max(0.0, (oldAgeMass + crustAgeMassDelta[cellIndex]) / newCrustMass);
            }
            recomputeColumnCrustAndMantleTemperatures(columns, cellIndex);
        }
        differentiateCrustalColumnsSubstep(columns, ridgeRateFactor, subductionRateFactor, differentiationWorkspace,
                                           summary);
    }
}

} // namespace derivean::simulation::columnTectonics
