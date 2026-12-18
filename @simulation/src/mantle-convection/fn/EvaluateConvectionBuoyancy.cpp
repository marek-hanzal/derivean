// Cohesive mantle convection buoyancy and two-phase rheology evaluator (~255 lines): computes enclosed-mass
// gravity, shell-mean density/pressure/temperature profiles, Anelastic Liquid Approximation (ALA) isobaric
// buoyancy forces, and Karato & Wu (1993) / Costa et al. (2009) cell creeping viscosities.
#include "mantle-convection/fn/EvaluateConvectionBuoyancy.hpp"

#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "mantle-convection/fn/EvaluateStratificationDamping.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <limits>
#include <vector>

namespace derivean::simulation::mantleConvection {

std::expected<void, std::string> populateCellBuoyancyAndRheology(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws, const MantleConvectionConfiguration& configuration,
    ConvectionNetwork& network, core::WorkQueue* workQueue) {
    const std::size_t totalCells = world::cellCount(fields);
    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;

    network.cellGravityMetersPerSecondSquared.assign(totalCells, 0.0);
    network.cellRadialBuoyancyNewtonsPerCubicMeter.assign(totalCells, 0.0);
    network.cellCreepingViscositiesPascalSeconds.assign(totalCells,
                                                        configuration.maximumCreepingViscosityPascalSeconds);
    network.shellMeanDensitiesKilogramsPerCubicMeter.assign(radialLayerCount, 0.0);
    network.shellMeanPressuresPascals.assign(radialLayerCount, 0.0);
    network.shellMeanTemperaturesKelvin.assign(radialLayerCount, 0.0);

    // 1. Enclosed radial shell masses and self-gravity magnitude at every cell centroid.
    std::vector<double> shellMassesKilograms;
    std::vector<double> enclosedMassBelowLayer;
    computeEnclosedRadialShellMasses(fields, shellMassesKilograms, enclosedMassBelowLayer);

    constexpr double gravitationalConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    std::vector<double> shellIsobaricDensities(columnCount, 0.0);
    for (std::uint32_t layerIndex = 0U; layerIndex < radialLayerCount; ++layerIndex) {
        const double midpointEnclosedMass = enclosedMassBelowLayer[layerIndex] + 0.5 * shellMassesKilograms[layerIndex];
        world::CompensatedSum weightedDensitySum{};
        world::CompensatedSum weightedPressureSum{};
        world::CompensatedSum weightedTemperatureSum{};
        world::CompensatedSum shellVolumeSum{};

        for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            const std::uint32_t cellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
            const double midpointRadius =
                0.5 * (fields.innerRadiusMeters[cellIndex] + fields.outerRadiusMeters[cellIndex]);
            network.cellGravityMetersPerSecondSquared[cellIndex] =
                midpointRadius > 0.0
                    ? (gravitationalConstant * midpointEnclosedMass / (midpointRadius * midpointRadius))
                    : 0.0;
            const double cellVolume = fields.volumeCubicMeters[cellIndex];
            world::accumulate(weightedDensitySum, cellVolume * states[cellIndex].densityKilogramsPerCubicMeter);
            world::accumulate(weightedPressureSum, cellVolume * states[cellIndex].pressurePascals);
            world::accumulate(weightedTemperatureSum, cellVolume * states[cellIndex].temperatureKelvin);
            world::accumulate(shellVolumeSum, cellVolume);
        }

        const double totalShellVolume = world::combined(shellVolumeSum);
        const double meanDensity =
            totalShellVolume > 0.0 ? (world::combined(weightedDensitySum) / totalShellVolume) : 0.0;
        const double meanPressure =
            totalShellVolume > 0.0 ? (world::combined(weightedPressureSum) / totalShellVolume) : 0.0;
        network.shellMeanDensitiesKilogramsPerCubicMeter[layerIndex] = meanDensity;
        network.shellMeanPressuresPascals[layerIndex] = meanPressure;
        network.shellMeanTemperaturesKelvin[layerIndex] =
            totalShellVolume > 0.0 ? (world::combined(weightedTemperatureSum) / totalShellVolume) : 0.0;

        // Anelastic Liquid Approximation: evaluate thermal-compositional density at shell-mean pressure so
        // elastic hydrostatic compression under mountains never produces spurious convective buoyancy.
        world::CompensatedSum weightedIsobaricSum{};
        double minimumIsobaricDensity = std::numeric_limits<double>::infinity();
        double maximumIsobaricDensity = 0.0;
        const double pressureUniformTolerance =
            64.0 * std::numeric_limits<double>::epsilon() * std::max(meanPressure, 1.0);
        const auto computeIsobaricRange = [&](std::uint32_t beginCol, std::uint32_t endCol) noexcept {
            for (std::uint32_t columnIndex = beginCol; columnIndex < endCol; ++columnIndex) {
                const std::uint32_t cellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
                const auto& state = states[cellIndex];
                shellIsobaricDensities[columnIndex] =
                    (std::abs(state.pressurePascals - meanPressure) <= pressureUniformTolerance)
                        ? state.densityKilogramsPerCubicMeter
                        : evaluateIsothermalIsobaricDensity(fields, laws, cellIndex, meanPressure,
                                                            state.temperatureKelvin)
                              .densityKilogramsPerCubicMeter;
            }
        };
        constexpr std::uint32_t isobaricChunkSize = 512U;
        if (workQueue != nullptr && columnCount >= 2U * isobaricChunkSize) {
            const std::size_t chunkCount =
                (static_cast<std::size_t>(columnCount) + isobaricChunkSize - 1U) / isobaricChunkSize;
            workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
                const std::uint32_t begin = static_cast<std::uint32_t>(chunkIndex * isobaricChunkSize);
                const std::uint32_t end =
                    static_cast<std::uint32_t>(std::min<std::size_t>(begin + isobaricChunkSize, columnCount));
                computeIsobaricRange(begin, end);
            });
        } else {
            computeIsobaricRange(0U, columnCount);
        }
        for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            const std::uint32_t cellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
            const double isobaricDensity = shellIsobaricDensities[columnIndex];
            world::accumulate(weightedIsobaricSum, fields.volumeCubicMeters[cellIndex] * isobaricDensity);
            minimumIsobaricDensity = std::min(minimumIsobaricDensity, isobaricDensity);
            maximumIsobaricDensity = std::max(maximumIsobaricDensity, isobaricDensity);
        }
        const double meanIsobaricDensity =
            totalShellVolume > 0.0 ? (world::combined(weightedIsobaricSum) / totalShellVolume) : 0.0;
        const double densitySpread = maximumIsobaricDensity - minimumIsobaricDensity;
        if (densitySpread > 64.0 * std::numeric_limits<double>::epsilon() * maximumIsobaricDensity) {
            for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
                const std::uint32_t cellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
                const double densityAnomaly = shellIsobaricDensities[columnIndex] - meanIsobaricDensity;
                network.cellRadialBuoyancyNewtonsPerCubicMeter[cellIndex] =
                    -densityAnomaly * network.cellGravityMetersPerSecondSquared[cellIndex];
            }
        }
    }

    // 2. Data-driven two-phase mixture rheology: Karato & Wu (1993) pressure-temperature solid matrix creep viscosity
    // smoothly coupled via Costa et al. (2009) crystal-suspension mobility across the cell's total liquid volume
    // fraction to the liquid-phase viscosity. 100%-liquid cells receive pure liquid viscosity (zero solid creep),
    // while solid silicate matrices with trace isolated melt pockets preserve load-bearing solid framework creep.
    const double minimumViscosity = configuration.minimumCreepingViscosityPascalSeconds;
    const double maximumViscosity = configuration.maximumCreepingViscosityPascalSeconds;
    std::vector<std::uint8_t> viscosityClampBucket(totalCells, 1U);
    std::atomic<std::size_t> firstMissingCell{totalCells};
    std::atomic<std::uint32_t> firstMissingComponent{0U};

    const auto evaluateViscosityRange = [&](std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            if (cellIndex >= firstMissingCell.load(std::memory_order_relaxed)) {
                return;
            }
            const auto& state = states[cellIndex];
            double solidVolumeSum = 0.0;
            double solidLogViscositySum = 0.0;
            double liquidVolumeSum = 0.0;
            double liquidLogViscositySum = 0.0;
            double totalVolumeSum = 0.0;
            double weightedPercolationSum = 0.0;
            for (const auto& phase : state.components) {
                const auto* equation = thermodynamics::findMaterialEquationOfState(laws, phase.component);
                if (equation == nullptr) {
                    std::size_t expected = firstMissingCell.load(std::memory_order_relaxed);
                    while (cellIndex < expected &&
                           !firstMissingCell.compare_exchange_weak(expected, cellIndex, std::memory_order_relaxed)) {
                    }
                    if (cellIndex == firstMissingCell.load(std::memory_order_relaxed)) {
                        firstMissingComponent.store(phase.component, std::memory_order_relaxed);
                    }
                    return;
                }
                const double solidVolume = std::max(phase.solidVolumeCubicMeters, 0.0);
                const double liquidVolume = std::max(phase.liquidVolumeCubicMeters, 0.0);
                const double speciesVolume = solidVolume + liquidVolume;
                if (!(speciesVolume > 0.0)) {
                    continue;
                }
                totalVolumeSum += speciesVolume;
                weightedPercolationSum += speciesVolume * equation->meltPercolationThreshold;
                if (solidVolume > 0.0) {
                    const double solidViscosity = rheology::computeSolidCreepViscosityFromEquationOfState(
                        *equation, state.pressurePascals, state.temperatureKelvin);
                    if (solidViscosity > 0.0 && std::isfinite(solidViscosity)) {
                        solidVolumeSum += solidVolume;
                        solidLogViscositySum += solidVolume * std::log(solidViscosity);
                    }
                }
                if (liquidVolume > 0.0) {
                    const double liquidViscosity = rheology::computeEffectiveShearViscosityFromEquationOfState(
                        *equation, state.pressurePascals, state.temperatureKelvin, 1.0);
                    if (liquidViscosity > 0.0 && std::isfinite(liquidViscosity)) {
                        liquidVolumeSum += liquidVolume;
                        liquidLogViscositySum += liquidVolume * std::log(liquidViscosity);
                    }
                }
            }
            double rawCellViscosity = maximumViscosity;
            if (totalVolumeSum > 0.0) {
                if (solidVolumeSum > 0.0 && liquidVolumeSum > 0.0) {
                    const double logLiquidViscosity = liquidLogViscositySum / liquidVolumeSum;
                    const double logSolidViscosity =
                        std::max(logLiquidViscosity, solidLogViscositySum / solidVolumeSum);
                    const double totalLiquidFraction = std::clamp(liquidVolumeSum / totalVolumeSum, 0.0, 1.0);
                    const double meanPercolation = std::clamp(weightedPercolationSum / totalVolumeSum, 0.0, 1.0);
                    const double fluidMobility =
                        rheology::computeSmoothFluidMobilityFactor(totalLiquidFraction, meanPercolation);
                    rawCellViscosity =
                        std::exp((1.0 - fluidMobility) * logSolidViscosity + fluidMobility * logLiquidViscosity);
                } else if (solidVolumeSum > 0.0) {
                    rawCellViscosity = std::exp(solidLogViscositySum / solidVolumeSum);
                } else if (liquidVolumeSum > 0.0) {
                    rawCellViscosity = std::exp(liquidLogViscositySum / liquidVolumeSum);
                }
            }
            if (rawCellViscosity < minimumViscosity) {
                viscosityClampBucket[cellIndex] = 0U;
                network.cellCreepingViscositiesPascalSeconds[cellIndex] = minimumViscosity;
            } else if (rawCellViscosity > maximumViscosity) {
                viscosityClampBucket[cellIndex] = 2U;
                network.cellCreepingViscositiesPascalSeconds[cellIndex] = maximumViscosity;
            } else {
                viscosityClampBucket[cellIndex] = 1U;
                network.cellCreepingViscositiesPascalSeconds[cellIndex] = rawCellViscosity;
            }
        }
    };

    constexpr std::size_t viscosityChunkSize = 1024U;
    if (workQueue != nullptr && totalCells >= 2U * viscosityChunkSize) {
        const std::size_t chunkCount = (totalCells + viscosityChunkSize - 1U) / viscosityChunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t begin = chunkIndex * viscosityChunkSize;
            const std::size_t end = std::min(begin + viscosityChunkSize, totalCells);
            evaluateViscosityRange(begin, end);
        });
    } else {
        evaluateViscosityRange(0U, totalCells);
    }
    if (const std::size_t missing = firstMissingCell.load(std::memory_order_relaxed); missing < totalCells) {
        return std::unexpected(
            std::format("Mantle convection missing material equation of state for component {} at cell {}",
                        firstMissingComponent.load(std::memory_order_relaxed), missing));
    }

    network.viscosityBelowFloorCellCount = 0U;
    network.viscosityInteriorCellCount = 0U;
    network.viscosityAboveCeilingCellCount = 0U;
    for (std::uint8_t bucket : viscosityClampBucket) {
        if (bucket == 0U) {
            ++network.viscosityBelowFloorCellCount;
        } else if (bucket == 2U) {
            ++network.viscosityAboveCeilingCellCount;
        } else {
            ++network.viscosityInteriorCellCount;
        }
    }

    return {};
}

} // namespace derivean::simulation::mantleConvection
