#include "crustal-tectonics/fn/ApplyVolcanicAscent.hpp"

#include "crustal-tectonics/fn/ProbeUpperMantleMelt.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::simulation::crustalTectonics {

std::expected<VolcanicAscentSummary, std::string> applyVolcanicAscent(
    world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws,
    std::span<const double> upperMantleRadialVelocitiesMetersPerSecond, LithosphericStressField& stressField,
    double durationSeconds, const CrustalTectonicsConfiguration& configuration, std::stop_token cancellation) {
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    if (radialLayerCount < 2U || !(durationSeconds > 0.0) || !std::isfinite(durationSeconds)) {
        return VolcanicAscentSummary{};
    }

    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t upperMantleLayer = radialLayerCount - 2U;
    const double totalPlanetMass = world::componentMassKilograms(fields.components);
    constexpr double gravitationalConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;

    world::CompensatedSum temperatureSum{};
    world::CompensatedSum volumeSum{};
    world::CompensatedSum surfaceVolumeSum{};
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const std::uint32_t mantleCell = world::columnCellIndex(column, upperMantleLayer, radialLayerCount);
        const double cellVolume = fields.volumeCubicMeters[mantleCell];
        world::accumulate(temperatureSum, cellVolume * states[mantleCell].temperatureKelvin);
        world::accumulate(volumeSum, cellVolume);
        world::accumulate(surfaceVolumeSum,
                          fields.volumeCubicMeters[world::surfaceCellIndex(column, radialLayerCount)]);
    }
    const double meanSurfaceVolume =
        columnCount > 0U ? (world::combined(surfaceVolumeSum) / static_cast<double>(columnCount)) : 0.0;
    const double totalUpperMantleVolume = world::combined(volumeSum);
    const double meanUpperMantleVolume =
        columnCount > 0U ? (totalUpperMantleVolume / static_cast<double>(columnCount)) : 0.0;
    const double meanUpperMantleTemperature =
        totalUpperMantleVolume > 0.0 ? (world::combined(temperatureSum) / totalUpperMantleVolume) : 0.0;
    world::CompensatedSum varianceSum{};
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const std::uint32_t mantleCell = world::columnCellIndex(column, upperMantleLayer, radialLayerCount);
        const double difference = states[mantleCell].temperatureKelvin - meanUpperMantleTemperature;
        world::accumulate(varianceSum, fields.volumeCubicMeters[mantleCell] * difference * difference);
    }
    const double standardDeviationTemperature =
        totalUpperMantleVolume > 0.0 ? std::sqrt(std::max(0.0, world::combined(varianceSum) / totalUpperMantleVolume))
                                     : 0.0;

    world::CompensatedSum totalEruptedMassSum{};
    world::CompensatedSum energyResidualSum{};
    std::uint32_t activeVolcanicColumns = 0U;
    bool anyMassTransferred = false;

    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Volcanic magma ascent cancelled");
        }
        const std::uint32_t surfaceCell = world::surfaceCellIndex(column, radialLayerCount);
        // Level of neutral buoyancy and isostatic edifice bounds prevent runaway volcanic towers or source depletion.
        if (stressField.surfaceFluidMobilityFactors[column] >= 0.5 ||
            fields.volumeCubicMeters[surfaceCell] < 0.45 * meanSurfaceVolume ||
            fields.volumeCubicMeters[surfaceCell] > 1.35 * meanSurfaceVolume) {
            continue;
        }
        const std::uint32_t primarySourceCell = world::columnCellIndex(column, upperMantleLayer, radialLayerCount);
        const auto& columnDiagnostics = stressField.columns[column];
        const double cohesionPascals = std::max(stressField.surfaceCohesionPascals[column], 1.0e5);
        const double radialUpwellingSpeed = upperMantleRadialVelocitiesMetersPerSecond[column];
        const double upperTemperature = states[primarySourceCell].temperatureKelvin;

        const bool isExtensionalRift =
            columnDiagnostics.faultRegime == FaultRegime::normal && radialUpwellingSpeed >= 0.0 &&
            (standardDeviationTemperature <= 10.0 ||
             upperTemperature > meanUpperMantleTemperature + 0.5 * standardDeviationTemperature);
        const bool isHotMantlePlume =
            radialUpwellingSpeed > 0.0 && standardDeviationTemperature > 10.0 &&
            upperTemperature > meanUpperMantleTemperature + 2.0 * standardDeviationTemperature;
        const bool isConvergentArc = columnDiagnostics.faultRegime == FaultRegime::thrust &&
                                     standardDeviationTemperature > 10.0 &&
                                     upperTemperature > meanUpperMantleTemperature + 1.5 * standardDeviationTemperature;

        if (!isExtensionalRift && !isHotMantlePlume && !isConvergentArc) {
            continue;
        }

        UpperMantleMeltProbe meltProbe =
            probeUpperMantlePartialMelt(fields, laws, primarySourceCell, states[primarySourceCell].pressurePascals);
        if (!(meltProbe.liquidMassFraction > meltProbe.percolationThreshold) && radialLayerCount >= 3U) {
            const std::uint32_t deeperSourceCell =
                world::columnCellIndex(column, radialLayerCount - 3U, radialLayerCount);
            meltProbe =
                probeUpperMantlePartialMelt(fields, laws, deeperSourceCell, states[deeperSourceCell].pressurePascals);
        }
        if (!(meltProbe.liquidMassFraction > meltProbe.percolationThreshold) ||
            !(meltProbe.liquidMassKilograms > 0.0) || !(meltProbe.liquidVolumeCubicMeters > 0.0) ||
            !(meltProbe.meltDensityContrastKilogramsPerCubicMeter > 0.0)) {
            continue;
        }

        const std::uint32_t sourceCell = meltProbe.sourceCellIndex;
        if (fields.volumeCubicMeters[sourceCell] < 0.60 * meanUpperMantleVolume) {
            continue;
        }
        const double excessMeltFraction = meltProbe.liquidMassFraction - meltProbe.percolationThreshold;
        const double sourceMidpointRadius =
            0.5 * (fields.innerRadiusMeters[sourceCell] + fields.outerRadiusMeters[sourceCell]);
        const double sourceThickness = fields.outerRadiusMeters[sourceCell] - fields.innerRadiusMeters[sourceCell];
        const double sourceGravity =
            gravitationalConstant * totalPlanetMass / std::max(sourceMidpointRadius * sourceMidpointRadius, 1.0);
        const double magmaOverpressurePascals =
            meltProbe.meltDensityContrastKilogramsPerCubicMeter * sourceGravity * sourceThickness * excessMeltFraction;

        double conduitTransmittance = 0.0;
        if (isExtensionalRift && magmaOverpressurePascals > cohesionPascals) {
            conduitTransmittance = 1.0;
        } else if (isHotMantlePlume && magmaOverpressurePascals > 1.5 * cohesionPascals) {
            conduitTransmittance = 0.85;
        } else if (isConvergentArc && magmaOverpressurePascals > 2.0 * cohesionPascals) {
            conduitTransmittance = 0.55;
        }
        if (!(conduitTransmittance > 0.0)) {
            continue;
        }

        const double permeabilitySquareMeters =
            (meltProbe.meanDropletDiameterMeters * meltProbe.meanDropletDiameterMeters * excessMeltFraction *
             excessMeltFraction * excessMeltFraction) /
            std::max(configuration.kozenyCarmanPermeabilityDenominator, 1.0);
        const double effectiveDikeViscosity =
            std::max(meltProbe.meanLiquidViscosityPascalSeconds, 1.0) * configuration.lithosphericDikeResistanceFactor;
        const double darcyEruptionSpeedMetersPerSecond =
            conduitTransmittance *
            ((permeabilitySquareMeters * meltProbe.meltDensityContrastKilogramsPerCubicMeter * sourceGravity) /
             std::max(effectiveDikeViscosity, 1.0));
        if (!(darcyEruptionSpeedMetersPerSecond > 0.0) || !std::isfinite(darcyEruptionSpeedMetersPerSecond)) {
            continue;
        }

        const double surfaceArea = world::radialFaceAreaSquareMeters(grid.cellSolidAnglesSteradians[column],
                                                                     fields.surfaceRadiusMeters[column]);
        const double surfaceVolume = fields.volumeCubicMeters[surfaceCell];
        const double plannedEruptVolume = darcyEruptionSpeedMetersPerSecond * surfaceArea * durationSeconds;
        const double maximumBySurface = configuration.maximumVolcanicSurfaceExchangeFraction * surfaceVolume;
        const double maximumBySource =
            configuration.maximumVolcanicSourceMeltExtractionFraction * meltProbe.liquidVolumeCubicMeters;
        const double realizedEruptVolume = std::min({plannedEruptVolume, maximumBySurface, maximumBySource});
        if (!(realizedEruptVolume > 0.0)) {
            continue;
        }

        // Snapshot pre-eruption surface inventory before transferring melt so return flow carries only crust.
        const auto surfaceEntriesView = world::componentsAt(fields, surfaceCell);
        std::vector<world::ComponentMass> surfaceBeforeInventory(surfaceEntriesView.begin(), surfaceEntriesView.end());
        double preEruptionSurfaceMass = 0.0;
        for (const auto& entry : surfaceBeforeInventory) {
            preEruptionSurfaceMass += entry.kilograms;
        }
        const double surfaceBeforeEnergy = fields.internalEnergyJoules[surfaceCell];
        const double sourceBeforeEnergy = fields.internalEnergyJoules[sourceCell];

        const double meltExtractionFraction = realizedEruptVolume / meltProbe.liquidVolumeCubicMeters;
        double eruptedMass = 0.0;
        double eruptedEnergy = 0.0;
        for (std::size_t index = 0U; index < meltProbe.componentKeys.size(); ++index) {
            const double deltaMeltMass = meltExtractionFraction * meltProbe.speciesLiquidMassesKilograms[index];
            if (transferVolcanicComponentMass(fields, sourceCell, surfaceCell, meltProbe.componentKeys[index],
                                              deltaMeltMass)) {
                eruptedMass += deltaMeltMass;
                eruptedEnergy += deltaMeltMass * meltProbe.speciesLiquidSpecificEnergiesJoulesPerKilogram[index];
            }
        }
        if (!(eruptedMass > 0.0)) {
            continue;
        }

        const double returnVolumeTarget = (1.0 - configuration.volcanicShieldRetentionFraction) * realizedEruptVolume;
        const double returnFraction =
            std::clamp(returnVolumeTarget / surfaceVolume, 0.0, configuration.maximumVolcanicSurfaceExchangeFraction);
        double returnedMass = 0.0;
        if (returnFraction > 0.0 && preEruptionSurfaceMass > 0.0) {
            for (const auto& entry : surfaceBeforeInventory) {
                const double deltaReturn = returnFraction * entry.kilograms;
                if (transferVolcanicComponentMass(fields, surfaceCell, sourceCell, entry.component, deltaReturn)) {
                    returnedMass += deltaReturn;
                }
            }
        }

        const double returnedEnergy = (returnedMass > 0.0 && preEruptionSurfaceMass > 0.0)
                                          ? ((returnedMass / preEruptionSurfaceMass) * surfaceBeforeEnergy)
                                          : 0.0;
        const double clampedReturnedEnergy = std::min(returnedEnergy, 0.85 * surfaceBeforeEnergy);
        const double clampedEruptedEnergy = std::min(eruptedEnergy, 0.85 * sourceBeforeEnergy);

        fields.internalEnergyJoules[sourceCell] += clampedReturnedEnergy - clampedEruptedEnergy;
        fields.internalEnergyJoules[surfaceCell] += clampedEruptedEnergy - clampedReturnedEnergy;
        restackVolcanicColumnVolumes(fields, column, sourceCell, surfaceCell,
                                     realizedEruptVolume - returnFraction * surfaceVolume);

        world::accumulate(energyResidualSum, (fields.internalEnergyJoules[sourceCell] - sourceBeforeEnergy) +
                                                 (fields.internalEnergyJoules[surfaceCell] - surfaceBeforeEnergy));
        world::accumulate(totalEruptedMassSum, eruptedMass);
        stressField.columns[column].volcanicEruptionRateMetersPerSecond =
            surfaceArea > 0.0 ? (realizedEruptVolume / (surfaceArea * durationSeconds)) : 0.0;
        ++activeVolcanicColumns;
        anyMassTransferred = true;
    }

    return VolcanicAscentSummary{
        .eruptedVolcanicMassKilograms = world::combined(totalEruptedMassSum),
        .advectionEnergyResidualJoules = world::combined(energyResidualSum),
        .activeVolcanicColumnCount = activeVolcanicColumns,
        .massTransferred = anyMassTransferred,
    };
}

} // namespace derivean::simulation::crustalTectonics
