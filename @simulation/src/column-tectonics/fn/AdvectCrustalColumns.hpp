#pragma once

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/DifferentiateCrustalColumns.hpp"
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

// Strictly conservative CFL-substepped finite-volume upwind crustal transport, Moho-temperature Arrhenius Bird (1991) /
// McKenzie et al. (2000) lower-crustal felsic spreading, and per-substep ridge/subduction crustal differentiation.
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

    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    const double felsicBuoyancyDensity = (mantleDensity - felsicDensity) * (felsicDensity / mantleDensity);

    std::vector<double> cellOutflowFraction(cellCount, 0.0);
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
        std::fill(cellOutflowFraction.begin(), cellOutflowFraction.end(), 0.0);
        std::fill(cellIncomingCrustMass.begin(), cellIncomingCrustMass.end(), 0.0);
        std::fill(edgeRawSpreadMass.begin(), edgeRawSpreadMass.end(), 0.0);
        std::fill(cellOutgoingSpreadMass.begin(), cellOutgoingSpreadMass.end(), 0.0);
        std::fill(cellIncomingSpreadMass.begin(), cellIncomingSpreadMass.end(), 0.0);

        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const auto& edge = grid.edges[edgeIndex];
            const double normalVelocity = edgeNormalVelocityMetersPerSecond[edgeIndex];
            if (std::abs(normalVelocity) > 0.0) {
                const std::uint32_t upwind = normalVelocity >= 0.0 ? edge.firstCellIndex : edge.secondCellIndex;
                const std::uint32_t downwind = normalVelocity >= 0.0 ? edge.secondCellIndex : edge.firstCellIndex;
                const double fluxFraction = (std::abs(normalVelocity) * edge.edgeLengthMeters * substepDuration) /
                                            std::max(grid.cellAreasSquareMeters[upwind], 1.0);
                cellOutflowFraction[upwind] += fluxFraction;
                cellIncomingCrustMass[downwind] +=
                    fluxFraction * (columns.basaltMassKilograms[upwind] + columns.felsicMassKilograms[upwind]);
            }

            // Symmetric raw lower-crustal felsic Poiseuille spreading flux using Moho Arrhenius viscosity.
            const std::uint32_t first = edge.firstCellIndex;
            const std::uint32_t second = edge.secondCellIndex;
            const double firstFelsic = columns.felsicThicknessMeters[first];
            const double secondFelsic = columns.felsicThicknessMeters[second];
            const double meanFelsic = 0.5 * (firstFelsic + secondFelsic);
            const double felsicDifference = firstFelsic - secondFelsic;
            if (meanFelsic > 100.0 && std::abs(felsicDifference) > 1.0) {
                const std::uint32_t donor = felsicDifference > 0.0 ? first : second;
                const std::uint32_t receiver = felsicDifference > 0.0 ? second : first;
                const double donorLith = std::max(columns.lithosphereThicknessMeters[donor], 1000.0);
                const double mohoFraction = std::clamp(columns.felsicThicknessMeters[donor] / donorLith, 0.0, 1.0);
                const double mohoTemperature =
                    columns.surfaceTemperatureKelvin[donor] +
                    mohoFraction *
                        std::max(0.0, columns.mantleTemperatureKelvin[donor] - columns.surfaceTemperatureKelvin[donor]);
                const double lowerCrustViscosity = computeLowerCrustFelsicViscosityPascalSeconds(mohoTemperature);
                const double diffusivity = (felsicBuoyancyDensity * gravity * meanFelsic * meanFelsic * meanFelsic) /
                                           (12.0 * lowerCrustViscosity);
                const double rawSpreadMass = diffusivity *
                                             (std::abs(felsicDifference) / std::max(edge.centerDistanceMeters, 1.0)) *
                                             edge.edgeLengthMeters * substepDuration * felsicDensity;
                edgeRawSpreadMass[edgeIndex] = rawSpreadMass;
                cellOutgoingSpreadMass[donor] += rawSpreadMass;
                cellIncomingSpreadMass[receiver] += rawSpreadMass;
            }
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
            if (std::abs(normalVelocity) > 0.0) {
                const std::uint32_t upwind = normalVelocity >= 0.0 ? edge.firstCellIndex : edge.secondCellIndex;
                const std::uint32_t downwind = normalVelocity >= 0.0 ? edge.secondCellIndex : edge.firstCellIndex;
                const double upwindArea = std::max(grid.cellAreasSquareMeters[upwind], 1.0);
                const double rawFraction =
                    (std::abs(normalVelocity) * edge.edgeLengthMeters * substepDuration) / upwindArea;
                const double outLimiter =
                    cellOutflowFraction[upwind] > 0.45 ? (0.45 / cellOutflowFraction[upwind]) : 1.0;
                const double maxReturnMantle = 0.20 * columns.mantleMassKilograms[downwind];
                const double inLimiter = cellIncomingCrustMass[downwind] > maxReturnMantle
                                             ? (maxReturnMantle / cellIncomingCrustMass[downwind])
                                             : 1.0;
                const double fraction = rawFraction * std::min(outLimiter, inLimiter);

                const double movedBasalt = fraction * columns.basaltMassKilograms[upwind];
                const double movedFelsic = fraction * columns.felsicMassKilograms[upwind];
                const double movedCrustMass = movedBasalt + movedFelsic;
                const double movedCrustEnergy = fraction * columns.crustInternalEnergyJoules[upwind];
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

                const double movedKeelVolume = fraction * columns.cratonicKeelThicknessMeters[upwind] * upwindArea;
                keelVolumeDelta[upwind] -= movedKeelVolume;
                keelVolumeDelta[downwind] += movedKeelVolume;

                const double upwindLith = columns.lithosphereThicknessMeters[upwind];
                const double downwindLith = columns.lithosphereThicknessMeters[downwind];
                lithSquaredAreaDelta[downwind] +=
                    fraction * upwindArea * (upwindLith * upwindLith - downwindLith * downwindLith);

                const double movedAgeMass = movedCrustMass * columns.crustAgeSeconds[upwind];
                crustAgeMassDelta[upwind] -= movedAgeMass;
                crustAgeMassDelta[downwind] += movedAgeMass;
            }

            if (edgeRawSpreadMass[edgeIndex] > 0.0) {
                const std::uint32_t first = edge.firstCellIndex;
                const std::uint32_t second = edge.secondCellIndex;
                const bool firstIsDonor = columns.felsicThicknessMeters[first] > columns.felsicThicknessMeters[second];
                const std::uint32_t donor = firstIsDonor ? first : second;
                const std::uint32_t receiver = firstIsDonor ? second : first;

                const double maxDonorFelsic = 0.25 * columns.felsicMassKilograms[donor];
                const double donorLimiter = cellOutgoingSpreadMass[donor] > maxDonorFelsic
                                                ? (maxDonorFelsic / cellOutgoingSpreadMass[donor])
                                                : 1.0;
                const double maxReceiverMantle = 0.15 * columns.mantleMassKilograms[receiver];
                const double receiverLimiter = cellIncomingSpreadMass[receiver] > maxReceiverMantle
                                                   ? (maxReceiverMantle / cellIncomingSpreadMass[receiver])
                                                   : 1.0;
                const double spreadMass = edgeRawSpreadMass[edgeIndex] * std::min(donorLimiter, receiverLimiter);
                if (spreadMass > 0.0) {
                    const double donorCrustMass =
                        std::max(columns.basaltMassKilograms[donor] + columns.felsicMassKilograms[donor], 1.0);
                    const double spreadCrustEnergy =
                        spreadMass * (columns.crustInternalEnergyJoules[donor] / donorCrustMass);
                    const double receiverMantleMass = std::max(columns.mantleMassKilograms[receiver], 1.0);
                    const double spreadMantleEnergy =
                        spreadMass * (columns.mantleInternalEnergyJoules[receiver] / receiverMantleMass);

                    felsicDelta[donor] -= spreadMass;
                    felsicDelta[receiver] += spreadMass;
                    mantleDelta[receiver] -= spreadMass;
                    mantleDelta[donor] += spreadMass;
                    crustEnergyDelta[donor] -= spreadCrustEnergy;
                    crustEnergyDelta[receiver] += spreadCrustEnergy;
                    mantleEnergyDelta[receiver] -= spreadMantleEnergy;
                    mantleEnergyDelta[donor] += spreadMantleEnergy;
                }
            }
        }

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
            differentiateCrustalColumnSubstep(columns, cellIndex, ridgeRateFactor, subductionRateFactor, summary);
        }
    }
}

} // namespace derivean::simulation::columnTectonics
