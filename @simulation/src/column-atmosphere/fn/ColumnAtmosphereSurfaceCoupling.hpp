#pragma once

#include "column-atmosphere/schema/GlobalColumnSurfaceSummary.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnAtmosphere {

[[nodiscard]] inline double smoothStep(double edgeZero, double edgeOne, double value) noexcept {
    if (edgeOne <= edgeZero) {
        return value >= edgeOne ? 1.0 : 0.0;
    }
    const double normalized = std::clamp((value - edgeZero) / (edgeOne - edgeZero), 0.0, 1.0);
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

[[nodiscard]] inline GlobalColumnSurfaceSummary summarizeGlobalSurfaceColumns(
    const planetColumns::PlanetColumns& columns, core::WorkQueue* workQueue) {
    const std::uint32_t count = columns.columnCount();
    const auto& grid = *columns.grid;
    const std::size_t chunkCount =
        planetColumns::computeDeterministicChunkCount(count, planetColumns::deterministicColumnChunkSize);

    std::vector<double> chunkSolidAngle(chunkCount, 0.0);
    std::vector<double> chunkArea(chunkCount, 0.0);
    std::vector<double> chunkMantleMass(chunkCount, 0.0);
    std::vector<double> chunkBasaltMass(chunkCount, 0.0);
    std::vector<double> chunkCrustEnergy(chunkCount, 0.0);
    std::vector<double> chunkWeightedSurfaceTemperature(chunkCount, 0.0);
    std::vector<double> chunkWeightedMantleTemperature(chunkCount, 0.0);
    std::vector<double> chunkWeightedLiquidFraction(chunkCount, 0.0);
    std::vector<double> chunkWeightedAlbedo(chunkCount, 0.0);
    std::vector<double> chunkWeightedEmissivity(chunkCount, 0.0);
    std::vector<double> chunkContinentalSolidAngle(chunkCount, 0.0);

    planetColumns::dispatchDeterministicChunks(
        count, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum solidAngleSum{};
            world::CompensatedSum areaSum{};
            world::CompensatedSum mantleMassSum{};
            world::CompensatedSum basaltMassSum{};
            world::CompensatedSum crustEnergySum{};
            world::CompensatedSum surfaceTemperatureSum{};
            world::CompensatedSum mantleTemperatureSum{};
            world::CompensatedSum liquidFractionSum{};
            world::CompensatedSum albedoSum{};
            world::CompensatedSum emissivitySum{};
            world::CompensatedSum continentalSolidAngleSum{};

            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double solidAngle = grid.cellSolidAnglesSteradians[index];
                const double basaltMass = columns.basaltMassKilograms[index];
                const double felsicMass = columns.felsicMassKilograms[index];
                const double silicateCrust = basaltMass + felsicMass;
                const double felsicShare = silicateCrust > 0.0 ? std::clamp(felsicMass / silicateCrust, 0.0, 1.0) : 0.0;
                const double bareAlbedo =
                    (1.0 - felsicShare) * thermodynamics::basaltEquationOfState.surfaceBondAlbedo +
                    felsicShare * thermodynamics::felsicEquationOfState.surfaceBondAlbedo;
                const double emissivity =
                    (1.0 - felsicShare) * thermodynamics::basaltEquationOfState.surfaceThermalEmissivity +
                    felsicShare * thermodynamics::felsicEquationOfState.surfaceThermalEmissivity;

                world::accumulate(solidAngleSum, solidAngle);
                world::accumulate(areaSum, grid.cellAreasSquareMeters[index]);
                world::accumulate(mantleMassSum, columns.mantleMassKilograms[index]);
                world::accumulate(basaltMassSum, basaltMass);
                world::accumulate(crustEnergySum, columns.crustInternalEnergyJoules[index]);
                world::accumulate(surfaceTemperatureSum, solidAngle * columns.surfaceTemperatureKelvin[index]);
                world::accumulate(mantleTemperatureSum, solidAngle * columns.mantleTemperatureKelvin[index]);
                world::accumulate(liquidFractionSum, solidAngle * columns.surfaceLiquidFraction[index]);
                world::accumulate(albedoSum, solidAngle * bareAlbedo);
                world::accumulate(emissivitySum, solidAngle * emissivity);
                // Continental silicate weathering scales with emerged felsic crust fraction (>= 3..12 km felsic).
                const double landWeight = smoothStep(3000.0, 12000.0, columns.felsicThicknessMeters[index]);
                world::accumulate(continentalSolidAngleSum, solidAngle * landWeight);
            }

            chunkSolidAngle[chunkIndex] = world::combined(solidAngleSum);
            chunkArea[chunkIndex] = world::combined(areaSum);
            chunkMantleMass[chunkIndex] = world::combined(mantleMassSum);
            chunkBasaltMass[chunkIndex] = world::combined(basaltMassSum);
            chunkCrustEnergy[chunkIndex] = world::combined(crustEnergySum);
            chunkWeightedSurfaceTemperature[chunkIndex] = world::combined(surfaceTemperatureSum);
            chunkWeightedMantleTemperature[chunkIndex] = world::combined(mantleTemperatureSum);
            chunkWeightedLiquidFraction[chunkIndex] = world::combined(liquidFractionSum);
            chunkWeightedAlbedo[chunkIndex] = world::combined(albedoSum);
            chunkWeightedEmissivity[chunkIndex] = world::combined(emissivitySum);
            chunkContinentalSolidAngle[chunkIndex] = world::combined(continentalSolidAngleSum);
        });

    GlobalColumnSurfaceSummary summary{};
    summary.totalSolidAngle = std::max(planetColumns::sumDeterministicChunkTotals(chunkSolidAngle), 1.0e-12);
    summary.totalSurfaceAreaSquareMeters = std::max(planetColumns::sumDeterministicChunkTotals(chunkArea), 1.0);
    summary.totalMantleMassKilograms = planetColumns::sumDeterministicChunkTotals(chunkMantleMass);
    summary.totalBasaltMassKilograms = planetColumns::sumDeterministicChunkTotals(chunkBasaltMass);
    summary.totalCrustEnergyJoules = planetColumns::sumDeterministicChunkTotals(chunkCrustEnergy);
    summary.meanSurfaceTemperatureKelvin =
        planetColumns::sumDeterministicChunkTotals(chunkWeightedSurfaceTemperature) / summary.totalSolidAngle;
    summary.meanMantleTemperatureKelvin =
        planetColumns::sumDeterministicChunkTotals(chunkWeightedMantleTemperature) / summary.totalSolidAngle;
    summary.meanSurfaceLiquidFraction = std::clamp(
        planetColumns::sumDeterministicChunkTotals(chunkWeightedLiquidFraction) / summary.totalSolidAngle, 0.0, 1.0);
    summary.meanBareBondAlbedo =
        std::clamp(planetColumns::sumDeterministicChunkTotals(chunkWeightedAlbedo) / summary.totalSolidAngle, 0.0, 0.9);
    summary.meanSurfaceThermalEmissivity = std::clamp(
        planetColumns::sumDeterministicChunkTotals(chunkWeightedEmissivity) / summary.totalSolidAngle, 0.1, 1.0);
    summary.continentalAreaFraction = std::clamp(
        planetColumns::sumDeterministicChunkTotals(chunkContinentalSolidAngle) / summary.totalSolidAngle, 0.0, 1.0);
    return summary;
}

// Conservatively deposits or withdraws global basalt mass [kg] (positive = silicate rain onto crust; negative =
// silicate vaporization from crust) and returns the exact signed mass actually applied across all columns.
inline double transferGlobalCrustBasaltMass(planetColumns::PlanetColumns& columns,
                                            double signedBasaltMassDeltaKilograms, double totalSolidAngle,
                                            double totalBasaltMassKilograms, core::WorkQueue* workQueue) {
    if (std::abs(signedBasaltMassDeltaKilograms) <= 0.0) {
        return 0.0;
    }
    const std::uint32_t count = columns.columnCount();
    const auto& grid = *columns.grid;
    const std::size_t chunkCount =
        planetColumns::computeDeterministicChunkCount(count, planetColumns::deterministicColumnChunkSize);
    std::vector<double> chunkAppliedMass(chunkCount, 0.0);

    if (signedBasaltMassDeltaKilograms > 0.0) {
        planetColumns::dispatchDeterministicChunks(
            count, planetColumns::deterministicColumnChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum applied{};
                for (std::size_t index = beginIndex; index < endIndex; ++index) {
                    const double share = grid.cellSolidAnglesSteradians[index] / totalSolidAngle;
                    const double deposit = signedBasaltMassDeltaKilograms * share;
                    columns.basaltMassKilograms[index] += deposit;
                    world::accumulate(applied, deposit);
                }
                chunkAppliedMass[chunkIndex] = world::combined(applied);
            });
        return planetColumns::sumDeterministicChunkTotals(chunkAppliedMass);
    }

    const double requestedRemoval = -signedBasaltMassDeltaKilograms;
    if (!(totalBasaltMassKilograms > 0.0)) {
        return 0.0;
    }
    const double removalFraction = std::clamp(requestedRemoval / totalBasaltMassKilograms, 0.0, 0.50);
    planetColumns::dispatchDeterministicChunks(
        count, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum removed{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double take = columns.basaltMassKilograms[index] * removalFraction;
                columns.basaltMassKilograms[index] -= take;
                world::accumulate(removed, take);
            }
            chunkAppliedMass[chunkIndex] = world::combined(removed);
        });
    return -planetColumns::sumDeterministicChunkTotals(chunkAppliedMass);
}

inline void refreshColumnCrustTemperatureAfterEnergyTransfer(planetColumns::PlanetColumns& columns, std::size_t index,
                                                             double previousCrustTemperature) noexcept {
    const double crustMass = columns.basaltMassKilograms[index] + columns.felsicMassKilograms[index] +
                             columns.surfaceIronMassKilograms[index];
    if (!(crustMass > 0.0)) {
        return;
    }
    const double felsicFraction = std::clamp(columns.felsicMassKilograms[index] / crustMass, 0.0, 1.0);
    const double ironFraction = std::clamp(columns.surfaceIronMassKilograms[index] / crustMass, 0.0, 1.0);
    const auto inverted = planetColumns::invertCrustSpecificEnthalpy(
        columns.crustInternalEnergyJoules[index] / crustMass, felsicFraction, ironFraction);
    columns.crustTemperatureKelvin[index] = inverted.temperatureKelvin;
    columns.surfaceLiquidFraction[index] = inverted.liquidFraction;
    const double deltaTemperature = inverted.temperatureKelvin - previousCrustTemperature;
    const double meltMobility = columnThermal::smoothMeltMobilityFactor(inverted.liquidFraction);
    if (meltMobility > 0.0) {
        columns.surfaceTemperatureKelvin[index] =
            std::max(2.72548, columns.surfaceTemperatureKelvin[index] + meltMobility * deltaTemperature);
    }
}

// Conservatively transfers signed thermal/latent energy [J] from volatile/atmosphere reservoir into crustal columns
// (positive = heat deposited into crust; negative = heat drawn from crust) and re-inverts crust state consistently.
inline double transferGlobalCrustThermalEnergy(planetColumns::PlanetColumns& columns,
                                               double signedEnergyIntoCrustJoules, double totalSolidAngle,
                                               double totalCrustEnergyJoules, core::WorkQueue* workQueue) {
    if (std::abs(signedEnergyIntoCrustJoules) <= 0.0) {
        return 0.0;
    }
    const std::uint32_t count = columns.columnCount();
    const auto& grid = *columns.grid;
    const std::size_t chunkCount =
        planetColumns::computeDeterministicChunkCount(count, planetColumns::deterministicColumnChunkSize);
    std::vector<double> chunkTransferred(chunkCount, 0.0);

    if (signedEnergyIntoCrustJoules > 0.0) {
        planetColumns::dispatchDeterministicChunks(
            count, planetColumns::deterministicColumnChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum transferred{};
                for (std::size_t index = beginIndex; index < endIndex; ++index) {
                    const double share = grid.cellSolidAnglesSteradians[index] / totalSolidAngle;
                    const double increment = signedEnergyIntoCrustJoules * share;
                    const double previousCrustTemperature = columns.crustTemperatureKelvin[index];
                    columns.crustInternalEnergyJoules[index] += increment;
                    refreshColumnCrustTemperatureAfterEnergyTransfer(columns, index, previousCrustTemperature);
                    world::accumulate(transferred, increment);
                }
                chunkTransferred[chunkIndex] = world::combined(transferred);
            });
        return planetColumns::sumDeterministicChunkTotals(chunkTransferred);
    }

    const double requestedWithdrawal = -signedEnergyIntoCrustJoules;
    if (!(totalCrustEnergyJoules > 0.0)) {
        return 0.0;
    }
    const double withdrawalFraction = std::clamp(requestedWithdrawal / totalCrustEnergyJoules, 0.0, 0.50);
    planetColumns::dispatchDeterministicChunks(
        count, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum transferred{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double take = std::max(0.0, columns.crustInternalEnergyJoules[index] * withdrawalFraction);
                const double previousCrustTemperature = columns.crustTemperatureKelvin[index];
                columns.crustInternalEnergyJoules[index] -= take;
                refreshColumnCrustTemperatureAfterEnergyTransfer(columns, index, previousCrustTemperature);
                world::accumulate(transferred, take);
            }
            chunkTransferred[chunkIndex] = world::combined(transferred);
        });
    return -planetColumns::sumDeterministicChunkTotals(chunkTransferred);
}

} // namespace derivean::simulation::columnAtmosphere
