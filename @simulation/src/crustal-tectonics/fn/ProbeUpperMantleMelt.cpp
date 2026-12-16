#include "crustal-tectonics/fn/ProbeUpperMantleMelt.hpp"

#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "radial-mechanics/fn/SolveCellTemperature.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::simulation::crustalTectonics {

CellSpeciesSnapshot loadCellSpeciesSnapshot(const world::MaterialFields& fields,
                                            std::span<const thermodynamics::ComponentLaw> laws, std::uint32_t cellIndex,
                                            double pressurePascals) {
    CellSpeciesSnapshot snapshot{};
    const auto entries = world::componentsAt(fields, cellIndex);
    if (entries.empty()) {
        return snapshot;
    }
    snapshot.massesKilograms.resize(entries.size(), 0.0);
    snapshot.equations.resize(entries.size(), nullptr);
    for (std::size_t index = 0U; index < entries.size(); ++index) {
        snapshot.massesKilograms[index] = entries[index].kilograms;
        snapshot.totalMassKilograms += entries[index].kilograms;
        snapshot.equations[index] = thermodynamics::findMaterialEquationOfState(laws, entries[index].component);
    }
    if (snapshot.totalMassKilograms > 0.0) {
        snapshot.temperatureKelvin = radialMechanics::solveCellTemperatureFromSpeciesEnergy(
            snapshot.massesKilograms, snapshot.equations, std::max(0.0, pressurePascals),
            fields.internalEnergyJoules[cellIndex]);
    }
    return snapshot;
}

UpperMantleMeltProbe probeUpperMantlePartialMelt(const world::MaterialFields& fields,
                                                 std::span<const thermodynamics::ComponentLaw> laws,
                                                 std::uint32_t cellIndex, double pressurePascals) {
    UpperMantleMeltProbe probe{};
    probe.sourceCellIndex = cellIndex;
    const auto entries = world::componentsAt(fields, cellIndex);
    const auto snapshot = loadCellSpeciesSnapshot(fields, laws, cellIndex, pressurePascals);
    if (!(snapshot.totalMassKilograms > 0.0)) {
        return probe;
    }
    const auto& masses = snapshot.massesKilograms;
    const auto& equations = snapshot.equations;
    const double totalMass = snapshot.totalMassKilograms;
    const double clampedPressure = std::max(0.0, pressurePascals);
    probe.sourceTemperatureKelvin = snapshot.temperatureKelvin;

    double totalVolume = 0.0;
    double weightedPercolation = 0.0;
    double weightedLogLiquidViscosity = 0.0;
    double liquidViscosityVolume = 0.0;
    double weightedDroplet = 0.0;
    double weightedMeltBuoyancyContrast = 0.0;
    double weightedMeltingBandWidth = 0.0;

    probe.componentKeys.reserve(entries.size());
    probe.speciesLiquidMassesKilograms.reserve(entries.size());
    probe.speciesLiquidSpecificEnergiesJoulesPerKilogram.reserve(entries.size());

    for (std::size_t index = 0U; index < entries.size(); ++index) {
        const auto* equation = equations[index];
        if (equation == nullptr) {
            continue;
        }
        const auto phase =
            thermodynamics::evaluateMaterialProperties(*equation, clampedPressure, probe.sourceTemperatureKelvin);
        const double speciesMass = masses[index];
        const double speciesLiquidMass = speciesMass * phase.liquidMassFraction;
        const double speciesSolidVolume = speciesMass * phase.solidVolumeCubicMetersPerKilogram;
        const double speciesLiquidVolume = speciesMass * phase.liquidVolumeCubicMetersPerKilogram;
        const double speciesVolume = speciesSolidVolume + speciesLiquidVolume;
        const double solidusKelvin = thermodynamics::solidusTemperatureKelvin(*equation, clampedPressure);
        const double liquidusKelvin = thermodynamics::liquidusTemperatureKelvin(*equation, clampedPressure);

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
        }
        if (equation->liquidViscosityPascalSeconds > 0.0 && speciesVolume > 0.0) {
            liquidViscosityVolume += speciesVolume;
            weightedLogLiquidViscosity += speciesVolume * std::log(equation->liquidViscosityPascalSeconds);
        }

        probe.componentKeys.push_back(entries[index].component);
        probe.speciesLiquidMassesKilograms.push_back(speciesLiquidMass);
        probe.speciesLiquidSpecificEnergiesJoulesPerKilogram.push_back(
            equation->specificHeatCapacityJoulesPerKilogramKelvin * probe.sourceTemperatureKelvin +
            equation->latentHeatOfFusionJoulesPerKilogram);
    }

    probe.liquidMassFraction = std::clamp(probe.liquidMassKilograms / totalMass, 0.0, 1.0);
    if (totalVolume > 0.0) {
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
    }
    return probe;
}

void restackVolcanicColumnVolumes(world::MaterialFields& fields, std::uint32_t columnIndex, std::uint32_t sourceCell,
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

bool transferVolcanicComponentMass(world::MaterialFields& fields, std::uint32_t donorCell, std::uint32_t receiverCell,
                                   std::uint32_t componentKey, double massDelta) noexcept {
    const std::size_t donorBegin = fields.componentOffsets[donorCell];
    const std::size_t donorEnd = fields.componentOffsets[donorCell + 1U];
    const std::size_t receiverBegin = fields.componentOffsets[receiverCell];
    const std::size_t receiverEnd = fields.componentOffsets[receiverCell + 1U];
    std::size_t donorSlot = donorEnd;
    std::size_t receiverSlot = receiverEnd;
    for (std::size_t slot = donorBegin; slot < donorEnd; ++slot) {
        if (fields.components[slot].component == componentKey) {
            donorSlot = slot;
            break;
        }
    }
    for (std::size_t slot = receiverBegin; slot < receiverEnd; ++slot) {
        if (fields.components[slot].component == componentKey) {
            receiverSlot = slot;
            break;
        }
    }
    if (donorSlot == donorEnd || receiverSlot == receiverEnd || !(massDelta > 0.0) ||
        massDelta >= fields.components[donorSlot].kilograms) {
        return false;
    }
    fields.components[donorSlot].kilograms -= massDelta;
    fields.components[receiverSlot].kilograms += massDelta;
    return true;
}

} // namespace derivean::simulation::crustalTectonics
