// Cohesive atmosphere-to-column surface coupling owner (595 lines): computes deterministic parallel global surface
// summaries (temperature, crust capacity, melt, land/seafloor fraction, basal heat flux) and applies exact mass/energy-
// conserving silicate vapor condensation/vaporization and atmospheric/mantle thermal exchange across Voronoi columns.
#pragma once

#include "column-atmosphere/schema/GlobalColumnSurfaceSummary.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

namespace derivean::simulation::columnAtmosphere {

struct ColumnCrustThermalCapacity {
    double heatCapacityJoulesPerKelvin = 0.0;
    double minimumRetainedEnergyJoules = 0.0;
};

[[nodiscard]] inline ColumnCrustThermalCapacity computeColumnCrustThermalCapacity(
    const planetColumns::PlanetColumns& columns, std::size_t index) noexcept {
    const double basaltMass = columns.basaltMassKilograms[index];
    const double felsicMass = columns.felsicMassKilograms[index];
    const double surfaceIronMass = columns.surfaceIronMassKilograms[index];
    const double crustMass = basaltMass + felsicMass + surfaceIronMass;
    if (!(crustMass > 0.0)) {
        return {};
    }
    const double felsicFraction = std::clamp(felsicMass / crustMass, 0.0, 1.0);
    const double ironFraction = std::clamp(surfaceIronMass / crustMass, 0.0, 1.0);
    const auto phase = planetColumns::computeCrustPhaseProperties(felsicFraction, ironFraction);
    const double crustTemperature = columns.crustTemperatureKelvin[index];
    const double meltingSpan = std::max(phase.liquidusTemperatureKelvin - phase.solidusTemperatureKelvin, 1.0);
    const double effectiveSpecificHeat =
        (crustTemperature > phase.solidusTemperatureKelvin && crustTemperature < phase.liquidusTemperatureKelvin)
            ? (phase.specificHeatJoulesPerKilogramKelvin + phase.latentHeatJoulesPerKilogram / meltingSpan)
            : phase.specificHeatJoulesPerKilogramKelvin;
    return ColumnCrustThermalCapacity{
        .heatCapacityJoulesPerKelvin = crustMass * effectiveSpecificHeat,
        .minimumRetainedEnergyJoules = crustMass * phase.specificHeatJoulesPerKilogramKelvin *
                                       columnThermal::cosmicMicrowaveBackgroundTemperatureKelvin,
    };
}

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
        double mantleEnergy = 0.0;
        double basaltMass = 0.0;
        double crustEnergy = 0.0;
        double crustHeatCapacity = 0.0;
        double weightedSurfaceTemperature = 0.0;
        double weightedCrustTemperature = 0.0;
        double weightedMantleTemperature = 0.0;
        double weightedLiquidFraction = 0.0;
        double weightedAlbedo = 0.0;
        double weightedEmissivity = 0.0;
        double weightedBasalHeatFlux = 0.0;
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
            world::CompensatedSum mantleEnergySum{};
            world::CompensatedSum basaltMassSum{};
            world::CompensatedSum crustEnergySum{};
            world::CompensatedSum crustHeatCapacitySum{};
            world::CompensatedSum surfaceTemperatureSum{};
            world::CompensatedSum crustTemperatureSum{};
            world::CompensatedSum mantleTemperatureSum{};
            world::CompensatedSum liquidFractionSum{};
            world::CompensatedSum albedoSum{};
            world::CompensatedSum emissivitySum{};
            world::CompensatedSum basalHeatFluxSum{};
            world::CompensatedSum continentalSolidAngleSum{};

            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double solidAngle = grid.cellSolidAnglesSteradians[index];
                const double basaltMass = columns.basaltMassKilograms[index];
                const double felsicMass = columns.felsicMassKilograms[index];
                const double surfaceIronMass = columns.surfaceIronMassKilograms[index];
                const double crustMass = basaltMass + felsicMass + surfaceIronMass;
                const double felsicFraction = crustMass > 0.0 ? std::clamp(felsicMass / crustMass, 0.0, 1.0) : 0.0;
                const double ironFraction = crustMass > 0.0 ? std::clamp(surfaceIronMass / crustMass, 0.0, 1.0) : 0.0;
                const double basaltFraction = std::max(0.0, 1.0 - felsicFraction - ironFraction);
                const double bareAlbedo = basaltFraction * thermodynamics::basaltEquationOfState.surfaceBondAlbedo +
                                          felsicFraction * thermodynamics::felsicEquationOfState.surfaceBondAlbedo +
                                          ironFraction * thermodynamics::ironEquationOfState.surfaceBondAlbedo;
                const double emissivity =
                    basaltFraction * thermodynamics::basaltEquationOfState.surfaceThermalEmissivity +
                    felsicFraction * thermodynamics::felsicEquationOfState.surfaceThermalEmissivity +
                    ironFraction * thermodynamics::ironEquationOfState.surfaceThermalEmissivity;
                const auto phase = planetColumns::computeCrustPhaseProperties(felsicFraction, ironFraction);
                const double crustTemperature = columns.crustTemperatureKelvin[index];
                const double meltingSpan =
                    std::max(phase.liquidusTemperatureKelvin - phase.solidusTemperatureKelvin, 1.0);
                const double effectiveSpecificHeat =
                    (crustTemperature > phase.solidusTemperatureKelvin &&
                     crustTemperature < phase.liquidusTemperatureKelvin)
                        ? (phase.specificHeatJoulesPerKilogramKelvin + phase.latentHeatJoulesPerKilogram / meltingSpan)
                        : phase.specificHeatJoulesPerKilogramKelvin;

                world::accumulate(solidAngleSum, solidAngle);
                world::accumulate(areaSum, grid.cellAreasSquareMeters[index]);
                world::accumulate(mantleMassSum, columns.mantleMassKilograms[index]);
                world::accumulate(mantleEnergySum, columns.mantleInternalEnergyJoules[index]);
                world::accumulate(basaltMassSum, basaltMass);
                world::accumulate(crustEnergySum, columns.crustInternalEnergyJoules[index]);
                world::accumulate(crustHeatCapacitySum, crustMass * effectiveSpecificHeat);
                world::accumulate(surfaceTemperatureSum, solidAngle * columns.surfaceTemperatureKelvin[index]);
                world::accumulate(crustTemperatureSum, solidAngle * crustTemperature);
                world::accumulate(mantleTemperatureSum, solidAngle * columns.mantleTemperatureKelvin[index]);
                world::accumulate(liquidFractionSum, solidAngle * columns.surfaceLiquidFraction[index]);
                world::accumulate(albedoSum, solidAngle * bareAlbedo);
                world::accumulate(emissivitySum, solidAngle * emissivity);
                world::accumulate(basalHeatFluxSum, solidAngle * columns.basalHeatFluxWattsPerSquareMeter[index]);
                // Continental silicate weathering scales with emerged felsic crust fraction (>= 3..12 km felsic).
                const double landWeight = smoothStep(3000.0, 12000.0, columns.felsicThicknessMeters[index]);
                world::accumulate(continentalSolidAngleSum, solidAngle * landWeight);
            }

            chunkTotals[chunkIndex] = ChunkSurfaceTotals{
                .solidAngle = world::combined(solidAngleSum),
                .area = world::combined(areaSum),
                .mantleMass = world::combined(mantleMassSum),
                .mantleEnergy = world::combined(mantleEnergySum),
                .basaltMass = world::combined(basaltMassSum),
                .crustEnergy = world::combined(crustEnergySum),
                .crustHeatCapacity = world::combined(crustHeatCapacitySum),
                .weightedSurfaceTemperature = world::combined(surfaceTemperatureSum),
                .weightedCrustTemperature = world::combined(crustTemperatureSum),
                .weightedMantleTemperature = world::combined(mantleTemperatureSum),
                .weightedLiquidFraction = world::combined(liquidFractionSum),
                .weightedAlbedo = world::combined(albedoSum),
                .weightedEmissivity = world::combined(emissivitySum),
                .weightedBasalHeatFlux = world::combined(basalHeatFluxSum),
                .continentalSolidAngle = world::combined(continentalSolidAngleSum),
            };
        });

    world::CompensatedSum solidAngleSum{};
    world::CompensatedSum areaSum{};
    world::CompensatedSum mantleMassSum{};
    world::CompensatedSum mantleEnergySum{};
    world::CompensatedSum basaltMassSum{};
    world::CompensatedSum crustEnergySum{};
    world::CompensatedSum crustHeatCapacitySum{};
    world::CompensatedSum surfaceTemperatureSum{};
    world::CompensatedSum crustTemperatureSum{};
    world::CompensatedSum mantleTemperatureSum{};
    world::CompensatedSum liquidFractionSum{};
    world::CompensatedSum albedoSum{};
    world::CompensatedSum emissivitySum{};
    world::CompensatedSum basalHeatFluxSum{};
    world::CompensatedSum continentalSolidAngleSum{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        const auto& chunk = chunkTotals[chunkIndex];
        world::accumulate(solidAngleSum, chunk.solidAngle);
        world::accumulate(areaSum, chunk.area);
        world::accumulate(mantleMassSum, chunk.mantleMass);
        world::accumulate(mantleEnergySum, chunk.mantleEnergy);
        world::accumulate(basaltMassSum, chunk.basaltMass);
        world::accumulate(crustEnergySum, chunk.crustEnergy);
        world::accumulate(crustHeatCapacitySum, chunk.crustHeatCapacity);
        world::accumulate(surfaceTemperatureSum, chunk.weightedSurfaceTemperature);
        world::accumulate(crustTemperatureSum, chunk.weightedCrustTemperature);
        world::accumulate(mantleTemperatureSum, chunk.weightedMantleTemperature);
        world::accumulate(liquidFractionSum, chunk.weightedLiquidFraction);
        world::accumulate(albedoSum, chunk.weightedAlbedo);
        world::accumulate(emissivitySum, chunk.weightedEmissivity);
        world::accumulate(basalHeatFluxSum, chunk.weightedBasalHeatFlux);
        world::accumulate(continentalSolidAngleSum, chunk.continentalSolidAngle);
    }

    GlobalColumnSurfaceSummary summary{};
    summary.totalSolidAngle = std::max(world::combined(solidAngleSum), 1.0e-12);
    summary.totalSurfaceAreaSquareMeters = std::max(world::combined(areaSum), 1.0);
    summary.totalMantleMassKilograms = world::combined(mantleMassSum);
    summary.totalMantleEnergyJoules = world::combined(mantleEnergySum);
    summary.totalBasaltMassKilograms = world::combined(basaltMassSum);
    summary.totalCrustEnergyJoules = world::combined(crustEnergySum);
    summary.totalCrustHeatCapacityJoulesPerKelvin = world::combined(crustHeatCapacitySum);
    summary.meanSurfaceTemperatureKelvin = world::combined(surfaceTemperatureSum) / summary.totalSolidAngle;
    summary.meanCrustTemperatureKelvin = world::combined(crustTemperatureSum) / summary.totalSolidAngle;
    summary.meanMantleTemperatureKelvin = world::combined(mantleTemperatureSum) / summary.totalSolidAngle;
    summary.meanSurfaceLiquidFraction =
        std::clamp(world::combined(liquidFractionSum) / summary.totalSolidAngle, 0.0, 1.0);
    summary.meanBareBondAlbedo = std::clamp(world::combined(albedoSum) / summary.totalSolidAngle, 0.0, 0.9);
    summary.meanSurfaceThermalEmissivity =
        std::clamp(world::combined(emissivitySum) / summary.totalSolidAngle, 0.1, 1.0);
    summary.meanBasalHeatFluxWattsPerSquareMeter = world::combined(basalHeatFluxSum) / summary.totalSolidAngle;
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
    // Couple surface skin temperature directly to surface atmospheric phase/sensible enthalpy exchange even on solid
    // crust (phi == 0) so condensing steam and silicate rain genuinely buffer surfaceTemperatureKelvin along their
    // Clausius-Clapeyron saturation curves instead of dumping latent heat silently into deep solid crust.
    const double deltaTemperature = inverted.temperatureKelvin - previousCrustTemperature;
    columns.surfaceTemperatureKelvin[index] = std::max(columnThermal::cosmicMicrowaveBackgroundTemperatureKelvin,
                                                       columns.surfaceTemperatureKelvin[index] + deltaTemperature);
}

[[nodiscard]] inline double computeAvailableColumnCrustWithdrawalJoules(
    const planetColumns::PlanetColumns& columns, std::size_t index,
    const ColumnCrustThermalCapacity& columnCapacity) noexcept {
    if (!(columnCapacity.heatCapacityJoulesPerKelvin > 0.0)) {
        return 0.0;
    }
    return std::max(0.0, columns.crustInternalEnergyJoules[index] - columnCapacity.minimumRetainedEnergyJoules);
}

template <typename EvaluateColumnValue>
[[nodiscard]] inline double sumDeterministicColumnValues(std::uint32_t count, std::size_t chunkSize,
                                                         double* chunkScratch, std::size_t chunkCount,
                                                         core::WorkQueue* workQueue,
                                                         EvaluateColumnValue&& evaluateValue) {
    planetColumns::dispatchDeterministicChunks(
        count, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum chunkSum{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                world::accumulate(chunkSum, evaluateValue(index));
            }
            chunkScratch[chunkIndex] = world::combined(chunkSum);
        });
    return planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkScratch, chunkCount));
}

template <typename EvaluateSignedColumnDelta>
inline double applyGlobalCrustEnergyDeltas(planetColumns::PlanetColumns& columns, std::size_t chunkSize,
                                           double* chunkScratch, std::size_t chunkCount, core::WorkQueue* workQueue,
                                           EvaluateSignedColumnDelta&& evaluateSignedDelta) {
    const std::uint32_t count = columns.columnCount();
    planetColumns::dispatchDeterministicChunks(
        count, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum transferred{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double signedDelta = evaluateSignedDelta(index);
                if (signedDelta != 0.0) {
                    const double previousCrustTemperature = columns.crustTemperatureKelvin[index];
                    columns.crustInternalEnergyJoules[index] += signedDelta;
                    refreshColumnCrustTemperatureAfterEnergyTransfer(columns, index, previousCrustTemperature);
                    world::accumulate(transferred, signedDelta);
                }
            }
            chunkScratch[chunkIndex] = world::combined(transferred);
        });
    return planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkScratch, chunkCount));
}

// Conservatively transfers signed thermal/latent energy [J] from volatile/atmosphere reservoir into crustal columns
// (positive = heat deposited into crust; negative = heat drawn from crust) strictly proportional to each column's
// effective crust heat capacity (uniform Delta T = Delta E / C_total across heterogeneous continents, oceans, and thin
// excavated basins, preventing Second-Law local overheating and continent-to-rift thermal ratcheting). Negative
// withdrawals clamp safely to each column's available internal energy above the cosmic microwave background floor with
// exact deterministic remainder redistribution and bitwise 1T == NT parity.
inline double transferGlobalCrustThermalEnergy(planetColumns::PlanetColumns& columns,
                                               double signedEnergyIntoCrustJoules,
                                               core::WorkQueue* workQueue = nullptr) {
    if (!std::isfinite(signedEnergyIntoCrustJoules) || std::abs(signedEnergyIntoCrustJoules) <= 0.0) {
        return 0.0;
    }
    const std::uint32_t count = columns.columnCount();
    if (count == 0U) {
        return 0.0;
    }
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(count);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(count, chunkSize);
    std::array<double, planetColumns::deterministicStackChunkCapacity> stackChunkScratch{};
    std::vector<double> heapChunkScratch;
    double* chunkScratch = stackChunkScratch.data();
    if (chunkCount > planetColumns::deterministicStackChunkCapacity) {
        heapChunkScratch.assign(chunkCount, 0.0);
        chunkScratch = heapChunkScratch.data();
    }

    if (signedEnergyIntoCrustJoules > 0.0) {
        const double totalHeatCapacity = sumDeterministicColumnValues(
            count, chunkSize, chunkScratch, chunkCount, workQueue, [&](std::size_t index) noexcept {
                return computeColumnCrustThermalCapacity(columns, index).heatCapacityJoulesPerKelvin;
            });
        if (!(totalHeatCapacity > 0.0)) {
            return 0.0;
        }
        return applyGlobalCrustEnergyDeltas(
            columns, chunkSize, chunkScratch, chunkCount, workQueue, [&](std::size_t index) noexcept {
                const double columnHeatCapacity =
                    computeColumnCrustThermalCapacity(columns, index).heatCapacityJoulesPerKelvin;
                return columnHeatCapacity > 0.0
                           ? (signedEnergyIntoCrustJoules * (columnHeatCapacity / totalHeatCapacity))
                           : 0.0;
            });
    }

    const double requestedWithdrawal = -signedEnergyIntoCrustJoules;

    struct WithdrawalChunkSummary {
        double activeHeatCapacity = 0.0;
        double availableEnergy = 0.0;
        double minimumAvailablePerCapacity = std::numeric_limits<double>::infinity();
    };

    std::array<WithdrawalChunkSummary, planetColumns::deterministicStackChunkCapacity> stackSummary{};
    std::vector<WithdrawalChunkSummary> heapSummary;
    WithdrawalChunkSummary* chunkSummary = stackSummary.data();
    if (chunkCount > planetColumns::deterministicStackChunkCapacity) {
        heapSummary.resize(chunkCount);
        chunkSummary = heapSummary.data();
    }

    planetColumns::dispatchDeterministicChunks(
        count, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum activeCapacitySum{};
            world::CompensatedSum availableEnergySum{};
            double minimumRatio = std::numeric_limits<double>::infinity();
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const ColumnCrustThermalCapacity columnCapacity = computeColumnCrustThermalCapacity(columns, index);
                const double availableEnergy =
                    computeAvailableColumnCrustWithdrawalJoules(columns, index, columnCapacity);
                world::accumulate(availableEnergySum, availableEnergy);
                if (availableEnergy > 0.0) {
                    world::accumulate(activeCapacitySum, columnCapacity.heatCapacityJoulesPerKelvin);
                    minimumRatio = std::min(minimumRatio, availableEnergy / columnCapacity.heatCapacityJoulesPerKelvin);
                }
            }
            chunkSummary[chunkIndex] = WithdrawalChunkSummary{
                .activeHeatCapacity = world::combined(activeCapacitySum),
                .availableEnergy = world::combined(availableEnergySum),
                .minimumAvailablePerCapacity = minimumRatio,
            };
        });

    world::CompensatedSum totalActiveCapacitySum{};
    world::CompensatedSum totalAvailableEnergySum{};
    double globalMinimumRatio = std::numeric_limits<double>::infinity();
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(totalActiveCapacitySum, chunkSummary[chunkIndex].activeHeatCapacity);
        world::accumulate(totalAvailableEnergySum, chunkSummary[chunkIndex].availableEnergy);
        globalMinimumRatio = std::min(globalMinimumRatio, chunkSummary[chunkIndex].minimumAvailablePerCapacity);
    }
    const double totalActiveCapacity = world::combined(totalActiveCapacitySum);
    const double totalAvailableEnergy = world::combined(totalAvailableEnergySum);
    if (!(totalActiveCapacity > 0.0) || !(totalAvailableEnergy > 0.0)) {
        return 0.0;
    }

    if (requestedWithdrawal >= totalAvailableEnergy) {
        return applyGlobalCrustEnergyDeltas(
            columns, chunkSize, chunkScratch, chunkCount, workQueue, [&](std::size_t index) noexcept {
                const ColumnCrustThermalCapacity columnCapacity = computeColumnCrustThermalCapacity(columns, index);
                return -computeAvailableColumnCrustWithdrawalJoules(columns, index, columnCapacity);
            });
    }

    if ((requestedWithdrawal / totalActiveCapacity) <= globalMinimumRatio * (1.0 - 1.0e-12)) {
        return applyGlobalCrustEnergyDeltas(
            columns, chunkSize, chunkScratch, chunkCount, workQueue, [&](std::size_t index) noexcept {
                const ColumnCrustThermalCapacity columnCapacity = computeColumnCrustThermalCapacity(columns, index);
                const double availableEnergy =
                    computeAvailableColumnCrustWithdrawalJoules(columns, index, columnCapacity);
                if (!(availableEnergy > 0.0)) {
                    return 0.0;
                }
                const double share = columnCapacity.heatCapacityJoulesPerKelvin / totalActiveCapacity;
                return -std::clamp(requestedWithdrawal * share, 0.0, availableEnergy);
            });
    }

    // Water-filling remainder redistribution when one or more cold columns clamp at their CMB internal energy floor.
    std::vector<double> columnWithdrawnEnergy(count, 0.0);
    double remainingWithdrawal = requestedWithdrawal;
    for (int redistributionPass = 0; redistributionPass < 32; ++redistributionPass) {
        if (!(remainingWithdrawal > 1.0e-15 * requestedWithdrawal)) {
            break;
        }
        const double passActiveCapacity = sumDeterministicColumnValues(
            count, chunkSize, chunkScratch, chunkCount, workQueue, [&](std::size_t index) noexcept {
                const ColumnCrustThermalCapacity columnCapacity = computeColumnCrustThermalCapacity(columns, index);
                const double availableEnergy =
                    computeAvailableColumnCrustWithdrawalJoules(columns, index, columnCapacity);
                return (availableEnergy - columnWithdrawnEnergy[index] > 1.0e-15 * std::max(availableEnergy, 1.0))
                           ? columnCapacity.heatCapacityJoulesPerKelvin
                           : 0.0;
            });
        if (!(passActiveCapacity > 0.0)) {
            break;
        }
        const double totalPassTaken = sumDeterministicColumnValues(
            count, chunkSize, chunkScratch, chunkCount, workQueue, [&](std::size_t index) noexcept {
                const ColumnCrustThermalCapacity columnCapacity = computeColumnCrustThermalCapacity(columns, index);
                const double availableEnergy =
                    computeAvailableColumnCrustWithdrawalJoules(columns, index, columnCapacity);
                const double remainingAvailable = std::max(0.0, availableEnergy - columnWithdrawnEnergy[index]);
                if (!(remainingAvailable > 1.0e-15 * std::max(availableEnergy, 1.0))) {
                    return 0.0;
                }
                const double desiredTake =
                    remainingWithdrawal * (columnCapacity.heatCapacityJoulesPerKelvin / passActiveCapacity);
                const double actualTake = std::min(desiredTake, remainingAvailable);
                columnWithdrawnEnergy[index] += actualTake;
                return actualTake;
            });
        if (!(totalPassTaken > 0.0)) {
            break;
        }
        remainingWithdrawal = std::max(0.0, remainingWithdrawal - totalPassTaken);
    }

    return applyGlobalCrustEnergyDeltas(columns, chunkSize, chunkScratch, chunkCount, workQueue,
                                        [&](std::size_t index) noexcept {
                                            return -columnWithdrawnEnergy[index];
                                        });
}

// Conservatively transfers signed thermal/exsolution energy [J] from mantle-dissolved volatile reservoirs into mantle
// columns (positive = heat deposited into mantle; negative = heat drawn from mantle) and re-inverts mantle temperature
// with 3 GPa fusion latent heat.
inline double transferGlobalMantleThermalEnergy(planetColumns::PlanetColumns& columns,
                                                double signedEnergyIntoMantleJoules, double totalSolidAngle,
                                                double totalMantleEnergyJoules, core::WorkQueue* workQueue) {
    if (std::abs(signedEnergyIntoMantleJoules) <= 0.0) {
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

    if (signedEnergyIntoMantleJoules > 0.0) {
        planetColumns::dispatchDeterministicChunks(
            count, chunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum transferred{};
                for (std::size_t index = beginIndex; index < endIndex; ++index) {
                    const double share = grid.cellSolidAnglesSteradians[index] / totalSolidAngle;
                    const double increment = signedEnergyIntoMantleJoules * share;
                    columns.mantleInternalEnergyJoules[index] += increment;
                    const double mantleMass = columns.mantleMassKilograms[index];
                    if (mantleMass > 0.0) {
                        columns.mantleTemperatureKelvin[index] =
                            std::max(1.0, planetColumns::invertMantleSpecificEnthalpy(
                                              columns.mantleInternalEnergyJoules[index] / mantleMass)
                                              .temperatureKelvin);
                    }
                    world::accumulate(transferred, increment);
                }
                chunkTransferred[chunkIndex] = world::combined(transferred);
            });
        return planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkTransferred, chunkCount));
    }

    const double requestedWithdrawal = -signedEnergyIntoMantleJoules;
    if (!(totalMantleEnergyJoules > 0.0)) {
        return 0.0;
    }
    const double withdrawalFraction = std::clamp(requestedWithdrawal / totalMantleEnergyJoules, 0.0, 0.50);
    planetColumns::dispatchDeterministicChunks(
        count, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum transferred{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double take = std::max(0.0, columns.mantleInternalEnergyJoules[index] * withdrawalFraction);
                columns.mantleInternalEnergyJoules[index] -= take;
                const double mantleMass = columns.mantleMassKilograms[index];
                if (mantleMass > 0.0) {
                    columns.mantleTemperatureKelvin[index] =
                        std::max(1.0, planetColumns::invertMantleSpecificEnthalpy(
                                          columns.mantleInternalEnergyJoules[index] / mantleMass)
                                          .temperatureKelvin);
                }
                world::accumulate(transferred, take);
            }
            chunkTransferred[chunkIndex] = world::combined(transferred);
        });
    return -planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkTransferred, chunkCount));
}

} // namespace derivean::simulation::columnAtmosphere
