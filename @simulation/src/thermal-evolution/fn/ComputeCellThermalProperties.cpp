#include "thermal-evolution/fn/ComputeCellThermalProperties.hpp"

#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <cmath>
#include <format>

namespace derivean::simulation::thermalEvolution {

std::expected<std::vector<CellThermalProperties>, std::string> computeCellThermalProperties(
    const world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws) {
    const std::size_t totalCells = world::cellCount(fields);
    if (totalCells == 0U || fields.componentOffsets.size() != totalCells + 1U) {
        return std::unexpected("Cell thermal properties require nonempty valid material fields");
    }
    for (const auto& law : laws) {
        if (!thermodynamics::isValidMaterialEquationOfState(law.equationOfState)) {
            return std::unexpected(
                std::format("Invalid material equation of state for component {}", law.equationOfState.component));
        }
    }

    std::vector<CellThermalProperties> properties;
    properties.reserve(totalCells);
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        const auto components = world::componentsAt(fields, cellIndex);
        world::CompensatedSum totalReferenceVolume{};
        world::CompensatedSum totalMass{};
        world::CompensatedSum weightedConductivity{};
        world::CompensatedSum weightedEmissivity{};
        world::CompensatedSum weightedBondAlbedo{};
        world::CompensatedSum weightedPercolationThreshold{};
        world::CompensatedSum weightedSpecificHeat{};
        world::CompensatedSum weightedLatentHeat{};

        for (const auto& entry : components) {
            if (!std::isfinite(entry.kilograms) || entry.kilograms < 0.0) {
                return std::unexpected(std::format("Invalid component mass in cell {}", cellIndex));
            }
            if (entry.kilograms == 0.0) {
                continue;
            }
            const auto* equation = thermodynamics::findMaterialEquationOfState(laws, entry.component);
            if (!equation) {
                return std::unexpected(std::format("Missing component law {} in cell {}", entry.component, cellIndex));
            }
            // Reference-density volume weighting keeps cell transport properties smooth, monotone,
            // bounded between pure-component values, and constant within a fixed-composition step.
            const double componentReferenceVolume = entry.kilograms / equation->referenceDensityKilogramsPerCubicMeter;
            world::accumulate(totalReferenceVolume, componentReferenceVolume);
            world::accumulate(totalMass, entry.kilograms);
            world::accumulate(weightedConductivity,
                              componentReferenceVolume * equation->thermalConductivityWattsPerMeterKelvin);
            world::accumulate(weightedEmissivity, componentReferenceVolume * equation->surfaceThermalEmissivity);
            world::accumulate(weightedBondAlbedo, componentReferenceVolume * equation->surfaceBondAlbedo);
            world::accumulate(weightedPercolationThreshold,
                              componentReferenceVolume * equation->meltPercolationThreshold);
            world::accumulate(weightedSpecificHeat,
                              entry.kilograms * equation->specificHeatCapacityJoulesPerKilogramKelvin);
            world::accumulate(weightedLatentHeat, entry.kilograms * equation->latentHeatOfFusionJoulesPerKilogram);
        }

        const double referenceVolume = world::combined(totalReferenceVolume);
        const double cellMass = world::combined(totalMass);
        if (!(referenceVolume > 0.0) || !std::isfinite(referenceVolume) || !(cellMass > 0.0)) {
            return std::unexpected(std::format("Cell {} has zero positive material volume", cellIndex));
        }
        properties.push_back(CellThermalProperties{
            .thermalConductivityWattsPerMeterKelvin = world::combined(weightedConductivity) / referenceVolume,
            .surfaceThermalEmissivity = world::combined(weightedEmissivity) / referenceVolume,
            .surfaceBondAlbedo = world::combined(weightedBondAlbedo) / referenceVolume,
            .meltPercolationThreshold = world::combined(weightedPercolationThreshold) / referenceVolume,
            .specificHeatCapacityJoulesPerKilogramKelvin = world::combined(weightedSpecificHeat) / cellMass,
            .latentHeatOfFusionJoulesPerKilogram = world::combined(weightedLatentHeat) / cellMass,
        });
    }
    return properties;
}

} // namespace derivean::simulation::thermalEvolution
