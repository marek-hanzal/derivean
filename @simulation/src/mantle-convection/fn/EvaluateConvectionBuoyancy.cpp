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

    // 2. Data-driven Karato & Wu (1993) pressure-temperature solid creep viscosity with explicit bound accounting.
    const double minimumViscosity = configuration.minimumCreepingViscosityPascalSeconds;
    const double maximumViscosity = configuration.maximumCreepingViscosityPascalSeconds;
    network.viscosityBelowFloorCellCount = 0U;
    network.viscosityInteriorCellCount = 0U;
    network.viscosityAboveCeilingCellCount = 0U;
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
            const double rawViscosity = rheology::computeSolidCreepViscosityFromEquationOfState(
                *equation, state.pressurePascals, state.temperatureKelvin);
            if (rawViscosity > 0.0 && std::isfinite(rawViscosity)) {
                viscosityVolumeSum += speciesVolume;
                weightedLogViscositySum += speciesVolume * std::log(rawViscosity);
            }
        }
        const double rawCellViscosity =
            viscosityVolumeSum > 0.0 ? std::exp(weightedLogViscositySum / viscosityVolumeSum) : maximumViscosity;
        if (rawCellViscosity < minimumViscosity) {
            ++network.viscosityBelowFloorCellCount;
            network.cellCreepingViscositiesPascalSeconds[cellIndex] = minimumViscosity;
        } else if (rawCellViscosity > maximumViscosity) {
            ++network.viscosityAboveCeilingCellCount;
            network.cellCreepingViscositiesPascalSeconds[cellIndex] = maximumViscosity;
        } else {
            ++network.viscosityInteriorCellCount;
            network.cellCreepingViscositiesPascalSeconds[cellIndex] = rawCellViscosity;
        }
    }

    return {};
}

CellThermalTransportProfiles computeCellThermalTransportProfiles(
    std::span<const thermodynamics::ThermodynamicState> states, std::span<const thermodynamics::ComponentLaw> laws) {
    const std::size_t totalCells = states.size();
    CellThermalTransportProfiles profiles{
        .thermalExpansionsPerKelvin = std::vector<double>(totalCells, 3.0e-5),
        .thermalDiffusivitiesSquareMetersPerSecond = std::vector<double>(totalCells, 1.0e-6),
    };
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        double volumeSum = 0.0;
        double expansionSum = 0.0;
        double conductivitySum = 0.0;
        double volumetricHeatCapacitySum = 0.0;
        for (const auto& phase : states[cellIndex].components) {
            const auto* equation = thermodynamics::findMaterialEquationOfState(laws, phase.component);
            const double speciesVolume = phase.solidVolumeCubicMeters + phase.liquidVolumeCubicMeters;
            if (equation == nullptr || !(speciesVolume > 0.0)) {
                continue;
            }
            const double speciesMass = phase.solidMassKilograms + phase.liquidMassKilograms;
            volumeSum += speciesVolume;
            expansionSum += speciesVolume * equation->thermalExpansionCoefficientPerKelvin;
            conductivitySum += speciesVolume * equation->thermalConductivityWattsPerMeterKelvin;
            volumetricHeatCapacitySum += speciesMass * equation->specificHeatCapacityJoulesPerKilogramKelvin;
        }
        if (volumeSum > 0.0) {
            if (expansionSum > 0.0) {
                profiles.thermalExpansionsPerKelvin[cellIndex] = expansionSum / volumeSum;
            }
            if (conductivitySum > 0.0 && volumetricHeatCapacitySum > 0.0) {
                profiles.thermalDiffusivitiesSquareMetersPerSecond[cellIndex] =
                    conductivitySum / volumetricHeatCapacitySum;
            }
        }
    }
    return profiles;
}

double computeFacePermeabilityScaleSquareMeters(double maximumPlumeDiameterMeters, double radialSpanMeters,
                                                double referenceDensity, double localGravity,
                                                double thermalExpansionPerKelvin,
                                                double thermalDiffusivitySquareMetersPerSecond,
                                                double faceViscosityPascalSeconds,
                                                double stokesDragCoefficient) noexcept {
    double plumeDiameter = maximumPlumeDiameterMeters;
    if (referenceDensity > 0.0 && localGravity > 0.0 && thermalExpansionPerKelvin > 0.0 &&
        thermalDiffusivitySquareMetersPerSecond > 0.0 && faceViscosityPascalSeconds > 0.0 && radialSpanMeters > 0.0) {
        const double localRayleighNumber = (referenceDensity * localGravity * thermalExpansionPerKelvin *
                                            defaultBoundaryLayerReferenceTemperatureContrastKelvin * radialSpanMeters *
                                            radialSpanMeters * radialSpanMeters) /
                                           (thermalDiffusivitySquareMetersPerSecond * faceViscosityPascalSeconds);
        if (localRayleighNumber > criticalRayleighNumberRigidBoundaries) {
            const double boundaryLayerDiameter =
                2.0 * radialSpanMeters * std::cbrt(criticalRayleighNumberRigidBoundaries / localRayleighNumber);
            plumeDiameter = std::min(maximumPlumeDiameterMeters, boundaryLayerDiameter);
        }
    }
    return (plumeDiameter * plumeDiameter) / stokesDragCoefficient;
}

} // namespace derivean::simulation::mantleConvection
