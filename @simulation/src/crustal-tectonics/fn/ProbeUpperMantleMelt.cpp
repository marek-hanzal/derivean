#include "crustal-tectonics/fn/ProbeUpperMantleMelt.hpp"

#include "matter/fn/ColumnGeometry.hpp"
#include "radial-mechanics/fn/SolveCellTemperature.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::crustalTectonics {

DenseCellTemperatureSnapshot solveDenseCellTemperatureSnapshot(const BuoyantMeltSpeciesCatalog& catalog,
                                                               std::span<const double> speciesMassesKilograms,
                                                               double pressurePascals, double internalEnergyJoules,
                                                               BuoyantMeltColumnScratch& scratch) {
    DenseCellTemperatureSnapshot snapshot{};
    scratch.snapshotMassesKilograms.clear();
    scratch.snapshotEquations.clear();
    const std::size_t speciesCount = catalog.entries.size();
    for (std::size_t slot = 0U; slot < speciesCount; ++slot) {
        const double massKilograms = speciesMassesKilograms[slot];
        if (!(massKilograms > 0.0)) {
            continue;
        }
        scratch.snapshotMassesKilograms.push_back(massKilograms);
        scratch.snapshotEquations.push_back(catalog.entries[slot].equation);
        snapshot.totalMassKilograms += massKilograms;
    }
    if (snapshot.totalMassKilograms > 0.0) {
        snapshot.temperatureKelvin = radialMechanics::solveCellTemperatureFromSpeciesEnergy(
            scratch.snapshotMassesKilograms, scratch.snapshotEquations, std::max(0.0, pressurePascals),
            internalEnergyJoules);
    }
    return snapshot;
}

UpperMantleMeltProbe probeDenseUpperMantlePartialMelt(const BuoyantMeltSpeciesCatalog& catalog,
                                                      std::span<const double> speciesMassesKilograms,
                                                      std::uint32_t cellIndex, double pressurePascals,
                                                      double internalEnergyJoules, BuoyantMeltColumnScratch& scratch) {
    UpperMantleMeltProbe probe{};
    probe.sourceCellIndex = cellIndex;
    scratch.probeSpeciesSlots.clear();
    scratch.probeLiquidMassesKilograms.clear();
    scratch.probeLiquidVolumesCubicMeters.clear();
    scratch.probeLiquidSpecificEnergiesJoulesPerKilogram.clear();

    const auto snapshot = solveDenseCellTemperatureSnapshot(catalog, speciesMassesKilograms, pressurePascals,
                                                            internalEnergyJoules, scratch);
    if (!(snapshot.totalMassKilograms > 0.0)) {
        return probe;
    }

    const double totalMass = snapshot.totalMassKilograms;
    const double clampedPressure = std::max(0.0, pressurePascals);
    probe.sourceTemperatureKelvin = snapshot.temperatureKelvin;

    double totalVolume = 0.0;
    double weightedPercolation = 0.0;
    double weightedLogLiquidViscosity = 0.0;
    double liquidViscosityVolume = 0.0;
    double fallbackLogLiquidViscosity = 0.0;
    double fallbackViscosityVolume = 0.0;
    double weightedDroplet = 0.0;
    double weightedMeltBuoyancyContrast = 0.0;
    double weightedMeltingBandWidth = 0.0;

    const std::size_t speciesCount = catalog.entries.size();
    for (std::size_t slot = 0U; slot < speciesCount; ++slot) {
        const double speciesMass = speciesMassesKilograms[slot];
        if (!(speciesMass > 0.0)) {
            continue;
        }
        const auto& catalogEntry = catalog.entries[slot];
        const auto* equation = catalogEntry.equation;
        if (equation == nullptr) {
            continue;
        }
        const auto phase =
            thermodynamics::evaluateMaterialProperties(*equation, clampedPressure, probe.sourceTemperatureKelvin);
        const double speciesLiquidMass = speciesMass * phase.liquidMassFraction;
        const double speciesSolidVolume = speciesMass * phase.solidVolumeCubicMetersPerKilogram;
        const double speciesLiquidVolume = speciesMass * phase.liquidVolumeCubicMetersPerKilogram;
        const double speciesVolume = speciesSolidVolume + speciesLiquidVolume;
        const auto [solidusKelvin, liquidusKelvin] =
            thermodynamics::solidusAndLiquidusTemperaturesKelvin(*equation, clampedPressure);

        const double speciesExtractionThreshold = equation->porousMeltExtractionThreshold > 0.0
                                                      ? equation->porousMeltExtractionThreshold
                                                      : equation->meltPercolationThreshold;
        totalVolume += speciesVolume;
        probe.liquidMassKilograms += speciesLiquidMass;
        probe.liquidVolumeCubicMeters += speciesLiquidVolume;
        weightedPercolation += speciesVolume * speciesExtractionThreshold;
        weightedDroplet += speciesVolume * equation->characteristicDropletDiameterMeters;
        weightedMeltingBandWidth +=
            speciesVolume * std::max(liquidusKelvin - solidusKelvin, equation->meltingBandKelvin);
        if (speciesLiquidVolume > 0.0) {
            // Compute each species' own continuous solid-to-liquid melting density contrast from its EOS
            // so heavy immiscible liquid phases never cancel lighter melt buoyancy at partial crystallization.
            const double speciesSolidDensity = thermodynamics::densityKilogramsPerCubicMeter(
                *equation, clampedPressure, probe.sourceTemperatureKelvin, 0.0);
            const double speciesLiquidDensity = thermodynamics::densityKilogramsPerCubicMeter(
                *equation, clampedPressure, probe.sourceTemperatureKelvin, 1.0);
            weightedMeltBuoyancyContrast +=
                speciesLiquidVolume * std::max(0.0, speciesSolidDensity - speciesLiquidDensity);
            if (equation->liquidViscosityPascalSeconds > 0.0) {
                liquidViscosityVolume += speciesLiquidVolume;
                weightedLogLiquidViscosity += speciesLiquidVolume * catalogEntry.rawLogLiquidViscosity;
            }
        }
        if (equation->liquidViscosityPascalSeconds > 0.0 && speciesVolume > 0.0) {
            fallbackViscosityVolume += speciesVolume;
            fallbackLogLiquidViscosity += speciesVolume * catalogEntry.rawLogLiquidViscosity;
        }

        scratch.probeSpeciesSlots.push_back(static_cast<std::uint32_t>(slot));
        scratch.probeLiquidMassesKilograms.push_back(speciesLiquidMass);
        scratch.probeLiquidVolumesCubicMeters.push_back(speciesLiquidVolume);
        scratch.probeLiquidSpecificEnergiesJoulesPerKilogram.push_back(
            equation->specificHeatCapacityJoulesPerKilogramKelvin * probe.sourceTemperatureKelvin +
            equation->latentHeatOfFusionJoulesPerKilogram);
    }

    probe.liquidMassFraction = std::clamp(probe.liquidMassKilograms / totalMass, 0.0, 1.0);
    if (totalVolume > 0.0) {
        probe.liquidVolumeFraction = std::clamp(probe.liquidVolumeCubicMeters / totalVolume, 0.0, 1.0);
        probe.percolationThreshold = std::clamp(weightedPercolation / totalVolume, 0.0, 1.0);
        probe.meanDropletDiameterMeters = std::max(weightedDroplet / totalVolume, 1.0e-4);
        probe.sourceBulkDensityKilogramsPerCubicMeter = totalMass / totalVolume;
        probe.meltingBandWidthKelvin = weightedMeltingBandWidth / totalVolume;
        if (probe.liquidVolumeCubicMeters > 0.0) {
            probe.meltDensityContrastKilogramsPerCubicMeter =
                weightedMeltBuoyancyContrast / probe.liquidVolumeCubicMeters;
        }
    }
    if (liquidViscosityVolume > 0.0) {
        probe.meanLiquidViscosityPascalSeconds = std::exp(weightedLogLiquidViscosity / liquidViscosityVolume);
    } else if (fallbackViscosityVolume > 0.0) {
        probe.meanLiquidViscosityPascalSeconds = std::exp(fallbackLogLiquidViscosity / fallbackViscosityVolume);
    }
    return probe;
}

void restackBuoyantMeltColumnVolumes(world::MaterialFields& fields, std::uint32_t columnIndex, std::uint32_t sourceCell,
                                     std::uint32_t surfaceCell, double netShieldVolumeCubicMeters) noexcept {
    if (netShieldVolumeCubicMeters == 0.0 || !(fields.volumeCubicMeters[sourceCell] > netShieldVolumeCubicMeters)) {
        return;
    }
    const auto& grid = *fields.grid;
    const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    const std::uint32_t sourceLayer = fields.layerIndexByCell[sourceCell];
    double runningRadius = fields.innerRadiusMeters[sourceCell];
    double runningCubed = runningRadius * runningRadius * runningRadius;
    for (std::uint32_t layer = sourceLayer; layer < radialLayerCount; ++layer) {
        const std::uint32_t cell = world::columnCellIndex(columnIndex, layer, radialLayerCount);
        double nextVolume = fields.volumeCubicMeters[cell];
        if (cell == sourceCell) {
            nextVolume -= netShieldVolumeCubicMeters;
        } else if (cell == surfaceCell) {
            nextVolume += netShieldVolumeCubicMeters;
        }
        runningCubed += (3.0 * nextVolume) / solidAngle;
        const double outerRadius = std::cbrt(runningCubed);
        fields.innerRadiusMeters[cell] = runningRadius;
        fields.outerRadiusMeters[cell] = outerRadius;
        fields.volumeCubicMeters[cell] = world::columnCellVolumeCubicMeters(solidAngle, runningRadius, outerRadius);
        fields.centroidMeters[cell] = core::scaleVector(
            grid.cellDirections[columnIndex], world::columnCellCentroidRadiusMeters(runningRadius, outerRadius));
        runningRadius = outerRadius;
    }
    fields.surfaceRadiusMeters[columnIndex] = runningRadius;
}

} // namespace derivean::simulation::crustalTectonics
