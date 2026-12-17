#include "thermal-evolution/fn/EvaluateSurfaceLidBalance.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "thermal-evolution/fn/ComputeCellThermalProperties.hpp"
#include "thermal-evolution/fn/ComputeSurfaceInsolation.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::simulation::thermalEvolution {
namespace {
struct SurfaceLidChunkTotals {
    double solidAngle = 0.0;
    double weightedSkin = 0.0;
    double equatorSolidAngle = 0.0;
    double equatorSkin = 0.0;
    double poleSolidAngle = 0.0;
    double poleSkin = 0.0;
    double surfaceArea = 0.0;
    double conductivePower = 0.0;
};
} // namespace

SurfaceLidObservableSummary summarizeSurfaceLidObservables(const world::MaterialFields& fields,
                                                           std::span<const thermodynamics::ThermodynamicState> states,
                                                           const SurfaceLidModel& model,
                                                           std::span<const double> solarPowersWatts,
                                                           double spaceTemperatureFourth,
                                                           core::WorkQueue* workQueue) noexcept {
    if (!fields.grid || fields.radialLayerCount == 0U) {
        return {};
    }
    const auto& grid = *fields.grid;
    const std::size_t columnCount = grid.totalCellCount;
    constexpr std::size_t columnChunkSize = 512U;
    const std::size_t chunkCount = (columnCount + columnChunkSize - 1U) / columnChunkSize;
    constexpr std::size_t inlineChunkCapacity = 64U;
    std::array<SurfaceLidChunkTotals, inlineChunkCapacity> inlineTotals{};
    std::vector<SurfaceLidChunkTotals> overflowTotals;
    if (chunkCount > inlineChunkCapacity) {
        overflowTotals.resize(chunkCount);
    }
    const std::span<SurfaceLidChunkTotals> chunkTotals =
        chunkCount <= inlineChunkCapacity ? std::span{inlineTotals.data(), chunkCount} : std::span{overflowTotals};

    const auto summarizeChunk = [&](std::size_t chunkIndex) noexcept {
        const std::size_t beginColumn = chunkIndex * columnChunkSize;
        const std::size_t endColumn = std::min(beginColumn + columnChunkSize, columnCount);
        world::CompensatedSum solidAngleSum{};
        world::CompensatedSum weightedSkinSum{};
        world::CompensatedSum equatorSolidAngleSum{};
        world::CompensatedSum equatorSkinSum{};
        world::CompensatedSum poleSolidAngleSum{};
        world::CompensatedSum poleSkinSum{};
        world::CompensatedSum surfaceAreaSum{};
        world::CompensatedSum conductivePowerSum{};

        for (std::size_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            const std::uint32_t surfaceCell =
                world::surfaceCellIndex(static_cast<std::uint32_t>(columnIndex), fields.radialLayerCount);
            const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
            const double surfaceArea =
                world::radialFaceAreaSquareMeters(solidAngle, fields.outerRadiusMeters[surfaceCell]);
            const auto& state = states[surfaceCell];
            double totalMass = 0.0;
            double liquidMass = 0.0;
            for (const auto& phase : state.components) {
                totalMass += phase.solidMassKilograms + phase.liquidMassKilograms;
                liquidMass += phase.liquidMassKilograms;
            }
            const double liquidFraction = totalMass > 0.0 ? std::clamp(liquidMass / totalMass, 0.0, 1.0) : 0.0;
            const auto balance = evaluateSurfaceLidBalance(model, surfaceCell, state.temperatureKelvin, liquidFraction,
                                                           0.0, solarPowersWatts[surfaceCell], spaceTemperatureFourth);
            const double latitude = std::asin(std::clamp(grid.cellDirections[columnIndex].coordinateY, -1.0, 1.0));
            world::accumulate(solidAngleSum, solidAngle);
            world::accumulate(weightedSkinSum, solidAngle * balance.skinTemperatureKelvin);
            if (std::abs(latitude) < 0.25) {
                world::accumulate(equatorSolidAngleSum, solidAngle);
                world::accumulate(equatorSkinSum, solidAngle * balance.skinTemperatureKelvin);
            } else if (std::abs(latitude) > 1.2) {
                world::accumulate(poleSolidAngleSum, solidAngle);
                world::accumulate(poleSkinSum, solidAngle * balance.skinTemperatureKelvin);
            }
            world::accumulate(surfaceAreaSum, surfaceArea);
            world::accumulate(conductivePowerSum, balance.effectiveLidConductanceWattsPerKelvin *
                                                      (state.temperatureKelvin - balance.skinTemperatureKelvin));
        }

        chunkTotals[chunkIndex] = SurfaceLidChunkTotals{
            .solidAngle = world::combined(solidAngleSum),
            .weightedSkin = world::combined(weightedSkinSum),
            .equatorSolidAngle = world::combined(equatorSolidAngleSum),
            .equatorSkin = world::combined(equatorSkinSum),
            .poleSolidAngle = world::combined(poleSolidAngleSum),
            .poleSkin = world::combined(poleSkinSum),
            .surfaceArea = world::combined(surfaceAreaSum),
            .conductivePower = world::combined(conductivePowerSum),
        };
    };

    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, summarizeChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            summarizeChunk(chunkIndex);
        }
    }

    world::CompensatedSum solidAngleSum{};
    world::CompensatedSum weightedSkinSum{};
    world::CompensatedSum equatorSolidAngleSum{};
    world::CompensatedSum equatorSkinSum{};
    world::CompensatedSum poleSolidAngleSum{};
    world::CompensatedSum poleSkinSum{};
    world::CompensatedSum surfaceAreaSum{};
    world::CompensatedSum conductivePowerSum{};
    for (const auto& chunk : chunkTotals) {
        world::accumulate(solidAngleSum, chunk.solidAngle);
        world::accumulate(weightedSkinSum, chunk.weightedSkin);
        world::accumulate(equatorSolidAngleSum, chunk.equatorSolidAngle);
        world::accumulate(equatorSkinSum, chunk.equatorSkin);
        world::accumulate(poleSolidAngleSum, chunk.poleSolidAngle);
        world::accumulate(poleSkinSum, chunk.poleSkin);
        world::accumulate(surfaceAreaSum, chunk.surfaceArea);
        world::accumulate(conductivePowerSum, chunk.conductivePower);
    }

    const double totalSolidAngle = world::combined(solidAngleSum);
    const double equatorSolidAngle = world::combined(equatorSolidAngleSum);
    const double poleSolidAngle = world::combined(poleSolidAngleSum);
    const double totalArea = world::combined(surfaceAreaSum);
    return SurfaceLidObservableSummary{
        .meanSkinTemperatureKelvin = totalSolidAngle > 0.0 ? (world::combined(weightedSkinSum) / totalSolidAngle) : 0.0,
        .equatorSkinTemperatureKelvin =
            equatorSolidAngle > 0.0 ? (world::combined(equatorSkinSum) / equatorSolidAngle) : 0.0,
        .poleSkinTemperatureKelvin = poleSolidAngle > 0.0 ? (world::combined(poleSkinSum) / poleSolidAngle) : 0.0,
        .meanConductiveHeatFluxWattsPerSquareMeter =
            totalArea > 0.0 ? (world::combined(conductivePowerSum) / totalArea) : 0.0,
    };
}

std::vector<double> computeColumnRadiatingSurfaceTemperaturesKelvin(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws, const time::PhysicalInterval& sampleInterval,
    const ThermalStepConfiguration& configuration, core::WorkQueue* workQueue) {
    if (!fields.grid || fields.radialLayerCount == 0U || states.size() != world::cellCount(fields)) {
        return {};
    }
    const std::uint32_t columnCount = fields.grid->totalCellCount;
    std::vector<double> temperatures(columnCount, 0.0);

    auto cellProperties = computeCellThermalProperties(fields, laws, workQueue);
    if (!cellProperties) {
        for (std::uint32_t column = 0U; column < columnCount; ++column) {
            temperatures[column] = states[world::surfaceCellIndex(column, fields.radialLayerCount)].temperatureKelvin;
        }
        return temperatures;
    }

    const SurfaceLidModel lidModel =
        buildSurfaceLidModel(fields, states, laws, *cellProperties, configuration, workQueue);
    std::vector<double> solarPowers(world::cellCount(fields), 0.0);
    if (configuration.enableSolarInsolation) {
        if (auto computed = computeSurfaceAbsorbedSolarPowersWatts(fields, *cellProperties, sampleInterval,
                                                                   configuration.orbitConfiguration);
            computed) {
            solarPowers = std::move(*computed);
        }
    }

    const double spaceTemperatureFourth = fourthPower(configuration.spaceTemperatureKelvin);
    constexpr std::uint32_t columnChunkSize = 512U;
    const std::size_t chunkCount =
        std::max<std::size_t>(1U, (static_cast<std::size_t>(columnCount) + columnChunkSize - 1U) / columnChunkSize);
    const auto computeChunk = [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginColumn = static_cast<std::uint32_t>(chunkIndex * columnChunkSize);
        const std::uint32_t endColumn = static_cast<std::uint32_t>(
            std::min<std::size_t>(static_cast<std::size_t>(beginColumn) + columnChunkSize, columnCount));
        for (std::uint32_t column = beginColumn; column < endColumn; ++column) {
            const std::uint32_t surfaceCell = world::surfaceCellIndex(column, fields.radialLayerCount);
            const auto& state = states[surfaceCell];
            double totalMass = 0.0;
            double liquidMass = 0.0;
            for (const auto& phase : state.components) {
                totalMass += phase.solidMassKilograms + phase.liquidMassKilograms;
                liquidMass += phase.liquidMassKilograms;
            }
            const double liquidFraction = totalMass > 0.0 ? std::clamp(liquidMass / totalMass, 0.0, 1.0) : 0.0;
            const auto balance =
                evaluateSurfaceLidBalance(lidModel, surfaceCell, state.temperatureKelvin, liquidFraction, 0.0,
                                          solarPowers[surfaceCell], spaceTemperatureFourth);
            temperatures[column] = balance.skinTemperatureKelvin;
        }
    };
    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, computeChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            computeChunk(chunkIndex);
        }
    }
    return temperatures;
}

std::vector<double> computeColumnRadiatingSurfaceTemperaturesKelvin(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws, time::ExactSeconds elapsedSeconds,
    const ThermalStepConfiguration& configuration, core::WorkQueue* workQueue) {
    const time::PhysicalInterval annualSampleInterval{
        elapsedSeconds,
        time::ExactSeconds{static_cast<std::int64_t>(chronology::secondsPerJulianYear)},
    };
    return computeColumnRadiatingSurfaceTemperaturesKelvin(fields, states, laws, annualSampleInterval, configuration,
                                                           workQueue);
}

} // namespace derivean::simulation::thermalEvolution
