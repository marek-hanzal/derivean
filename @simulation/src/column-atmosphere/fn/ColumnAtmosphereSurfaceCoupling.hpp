// Cohesive atmosphere-to-column surface coupling owner (~300 lines): computes deterministic parallel global surface
// summaries (temperature, melt, land/seafloor fraction) and applies exact mass/energy-conserving silicate vapor
// condensation/vaporization and uniform atmospheric thermal exchange across Voronoi columns.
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
#include <array>
#include <cmath>
#include <cstdint>
#include <span>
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
    struct ChunkSurfaceTotals {
        double solidAngle = 0.0;
        double area = 0.0;
        double mantleMass = 0.0;
        double basaltMass = 0.0;
        double crustEnergy = 0.0;
        double weightedSurfaceTemperature = 0.0;
        double weightedMantleTemperature = 0.0;
        double weightedLiquidFraction = 0.0;
        double weightedAlbedo = 0.0;
        double weightedEmissivity = 0.0;
        double continentalSolidAngle = 0.0;
    };

    const std::uint32_t count = columns.columnCount();
    const auto& grid = *columns.grid;
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(count);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(count, chunkSize);

    std::array<ChunkSurfaceTotals, planetColumns::deterministicStackChunkCapacity> stackChunks{};
    std::vector<ChunkSurfaceTotals> heapChunks;
    ChunkSurfaceTotals* chunkTotals = stackChunks.data();
    if (chunkCount > planetColumns::deterministicStackChunkCapacity) {
        heapChunks.resize(chunkCount);
        chunkTotals = heapChunks.data();
    }

    planetColumns::dispatchDeterministicChunks(
        count, chunkSize, workQueue,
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

            chunkTotals[chunkIndex] = ChunkSurfaceTotals{
                .solidAngle = world::combined(solidAngleSum),
                .area = world::combined(areaSum),
                .mantleMass = world::combined(mantleMassSum),
                .basaltMass = world::combined(basaltMassSum),
                .crustEnergy = world::combined(crustEnergySum),
                .weightedSurfaceTemperature = world::combined(surfaceTemperatureSum),
                .weightedMantleTemperature = world::combined(mantleTemperatureSum),
                .weightedLiquidFraction = world::combined(liquidFractionSum),
                .weightedAlbedo = world::combined(albedoSum),
                .weightedEmissivity = world::combined(emissivitySum),
                .continentalSolidAngle = world::combined(continentalSolidAngleSum),
            };
        });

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
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        const auto& chunk = chunkTotals[chunkIndex];
        world::accumulate(solidAngleSum, chunk.solidAngle);
        world::accumulate(areaSum, chunk.area);
        world::accumulate(mantleMassSum, chunk.mantleMass);
        world::accumulate(basaltMassSum, chunk.basaltMass);
        world::accumulate(crustEnergySum, chunk.crustEnergy);
        world::accumulate(surfaceTemperatureSum, chunk.weightedSurfaceTemperature);
        world::accumulate(mantleTemperatureSum, chunk.weightedMantleTemperature);
        world::accumulate(liquidFractionSum, chunk.weightedLiquidFraction);
        world::accumulate(albedoSum, chunk.weightedAlbedo);
        world::accumulate(emissivitySum, chunk.weightedEmissivity);
        world::accumulate(continentalSolidAngleSum, chunk.continentalSolidAngle);
    }

    GlobalColumnSurfaceSummary summary{};
    summary.totalSolidAngle = std::max(world::combined(solidAngleSum), 1.0e-12);
    summary.totalSurfaceAreaSquareMeters = std::max(world::combined(areaSum), 1.0);
    summary.totalMantleMassKilograms = world::combined(mantleMassSum);
    summary.totalBasaltMassKilograms = world::combined(basaltMassSum);
    summary.totalCrustEnergyJoules = world::combined(crustEnergySum);
    summary.meanSurfaceTemperatureKelvin = world::combined(surfaceTemperatureSum) / summary.totalSolidAngle;
    summary.meanMantleTemperatureKelvin = world::combined(mantleTemperatureSum) / summary.totalSolidAngle;
    summary.meanSurfaceLiquidFraction =
        std::clamp(world::combined(liquidFractionSum) / summary.totalSolidAngle, 0.0, 1.0);
    summary.meanBareBondAlbedo = std::clamp(world::combined(albedoSum) / summary.totalSolidAngle, 0.0, 0.9);
    summary.meanSurfaceThermalEmissivity =
        std::clamp(world::combined(emissivitySum) / summary.totalSolidAngle, 0.1, 1.0);
    summary.continentalAreaFraction =
        std::clamp(world::combined(continentalSolidAngleSum) / summary.totalSolidAngle, 0.0, 1.0);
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
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(count);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(count, chunkSize);
    std::array<double, planetColumns::deterministicStackChunkCapacity> stackAppliedMass{};
    std::vector<double> heapAppliedMass;
    double* chunkAppliedMass = stackAppliedMass.data();
    if (chunkCount > planetColumns::deterministicStackChunkCapacity) {
        heapAppliedMass.assign(chunkCount, 0.0);
        chunkAppliedMass = heapAppliedMass.data();
    }

    if (signedBasaltMassDeltaKilograms > 0.0) {
        planetColumns::dispatchDeterministicChunks(
            count, chunkSize, workQueue,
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
        return planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkAppliedMass, chunkCount));
    }

    const double requestedRemoval = -signedBasaltMassDeltaKilograms;
    if (!(totalBasaltMassKilograms > 0.0)) {
        return 0.0;
    }
    const double removalFraction = std::clamp(requestedRemoval / totalBasaltMassKilograms, 0.0, 0.50);
    planetColumns::dispatchDeterministicChunks(
        count, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum removed{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double take = columns.basaltMassKilograms[index] * removalFraction;
                columns.basaltMassKilograms[index] -= take;
                world::accumulate(removed, take);
            }
            chunkAppliedMass[chunkIndex] = world::combined(removed);
        });
    return -planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkAppliedMass, chunkCount));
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
    const auto phase = planetColumns::computeCrustPhaseProperties(felsicFraction, ironFraction);
    const auto inverted = planetColumns::invertCrustSpecificEnthalpyWithProperties(
        columns.crustInternalEnergyJoules[index] / crustMass, phase);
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
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(count);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(count, chunkSize);
    std::array<double, planetColumns::deterministicStackChunkCapacity> stackTransferred{};
    std::vector<double> heapTransferred;
    double* chunkTransferred = stackTransferred.data();
    if (chunkCount > planetColumns::deterministicStackChunkCapacity) {
        heapTransferred.assign(chunkCount, 0.0);
        chunkTransferred = heapTransferred.data();
    }

    if (signedEnergyIntoCrustJoules > 0.0) {
        planetColumns::dispatchDeterministicChunks(
            count, chunkSize, workQueue,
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
        return planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkTransferred, chunkCount));
    }

    const double requestedWithdrawal = -signedEnergyIntoCrustJoules;
    if (!(totalCrustEnergyJoules > 0.0)) {
        return 0.0;
    }
    const double withdrawalFraction = std::clamp(requestedWithdrawal / totalCrustEnergyJoules, 0.0, 0.50);
    planetColumns::dispatchDeterministicChunks(
        count, chunkSize, workQueue,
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
    return -planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkTransferred, chunkCount));
}

} // namespace derivean::simulation::columnAtmosphere
