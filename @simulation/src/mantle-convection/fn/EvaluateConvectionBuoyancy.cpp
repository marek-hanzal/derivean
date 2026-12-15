#include "mantle-convection/fn/EvaluateConvectionBuoyancy.hpp"

#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "mantle-convection/fn/EvaluateStratificationDamping.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <vector>

namespace derivean::simulation::mantleConvection {

std::expected<void, std::string> populateCellBuoyancyAndRheology(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws, const MantleConvectionConfiguration& configuration,
    ConvectionNetwork& network) {
    const std::size_t totalCells = world::cellCount(fields);
    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;

    network.cellGravityMetersPerSecondSquared.assign(totalCells, 0.0);
    network.cellRadialBuoyancyNewtonsPerCubicMeter.assign(totalCells, 0.0);
    network.cellCreepingViscositiesPascalSeconds.assign(totalCells,
                                                        configuration.maximumCreepingViscosityPascalSeconds);
    network.shellMeanDensitiesKilogramsPerCubicMeter.assign(radialLayerCount, 0.0);
    network.shellMeanTemperaturesKelvin.assign(radialLayerCount, 0.0);

    // 1. Enclosed radial shell masses and self-gravity magnitude at every cell centroid.
    std::vector<double> shellMassesKilograms(radialLayerCount, 0.0);
    std::vector<double> enclosedMassBelowLayer(static_cast<std::size_t>(radialLayerCount) + 1U, 0.0);
    world::CompensatedSum runningEnclosedMass{};
    for (const auto& entry : world::componentsAt(fields, 0U)) {
        world::accumulate(runningEnclosedMass, entry.kilograms);
    }
    enclosedMassBelowLayer[0] = world::combined(runningEnclosedMass);
    for (std::uint32_t layerIndex = 0U; layerIndex < radialLayerCount; ++layerIndex) {
        world::CompensatedSum layerMassSum{};
        for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            const std::uint32_t cellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
            const double cellMass = world::componentMassKilograms(world::componentsAt(fields, cellIndex));
            world::accumulate(layerMassSum, cellMass);
            world::accumulate(runningEnclosedMass, cellMass);
        }
        shellMassesKilograms[layerIndex] = world::combined(layerMassSum);
        enclosedMassBelowLayer[static_cast<std::size_t>(layerIndex) + 1U] = world::combined(runningEnclosedMass);
    }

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
        network.shellMeanTemperaturesKelvin[layerIndex] =
            totalShellVolume > 0.0 ? (world::combined(weightedTemperatureSum) / totalShellVolume) : 0.0;

        // Anelastic Liquid Approximation: evaluate thermal-compositional density at shell-mean pressure so
        // elastic hydrostatic compression under mountains never produces spurious convective buoyancy.
        world::CompensatedSum weightedIsobaricSum{};
        double minimumIsobaricDensity = std::numeric_limits<double>::infinity();
        double maximumIsobaricDensity = 0.0;
        const double pressureUniformTolerance =
            64.0 * std::numeric_limits<double>::epsilon() * std::max(meanPressure, 1.0);
        for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            const std::uint32_t cellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
            const auto& state = states[cellIndex];
            const double isobaricDensity =
                (std::abs(state.pressurePascals - meanPressure) <= pressureUniformTolerance)
                    ? state.densityKilogramsPerCubicMeter
                    : evaluateIsothermalIsobaricDensity(fields, laws, cellIndex, meanPressure, state.temperatureKelvin)
                          .densityKilogramsPerCubicMeter;
            shellIsobaricDensities[columnIndex] = isobaricDensity;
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

    // 2. Data-driven creeping viscosity via @simulation/src/rheology/ clamped into quasi-static creeping bounds.
    const double minimumViscosity = configuration.minimumCreepingViscosityPascalSeconds;
    const double maximumViscosity = configuration.maximumCreepingViscosityPascalSeconds;
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        const auto& state = states[cellIndex];
        double viscosityVolumeSum = 0.0;
        double weightedLogViscositySum = 0.0;
        for (const auto& phase : state.components) {
            const auto* equation = thermodynamics::findMaterialEquationOfState(laws, phase.component);
            if (equation == nullptr) {
                return std::unexpected(
                    std::format("Mantle convection missing material equation of state for component {} at cell {}",
                                phase.component, cellIndex));
            }
            const double speciesVolume = phase.solidVolumeCubicMeters + phase.liquidVolumeCubicMeters;
            if (!(speciesVolume > 0.0)) {
                continue;
            }
            const double liquidFraction = std::clamp(phase.liquidVolumeCubicMeters / speciesVolume, 0.0, 1.0);
            const double rawViscosity = rheology::computeEffectiveShearViscosityFromEquationOfState(
                *equation, state.pressurePascals, state.temperatureKelvin, liquidFraction);
            if (rawViscosity > 0.0 && std::isfinite(rawViscosity)) {
                viscosityVolumeSum += speciesVolume;
                weightedLogViscositySum += speciesVolume * std::log(rawViscosity);
            }
        }
        const double rawCellViscosity =
            viscosityVolumeSum > 0.0 ? std::exp(weightedLogViscositySum / viscosityVolumeSum) : maximumViscosity;
        network.cellCreepingViscositiesPascalSeconds[cellIndex] =
            std::clamp(rawCellViscosity, minimumViscosity, maximumViscosity);
    }

    return {};
}

} // namespace derivean::simulation::mantleConvection
