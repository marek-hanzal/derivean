#include "thermal-evolution/fn/ComputeCellThermalProperties.hpp"

#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermal-evolution/fn/ThermalCellDispatch.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <vector>

namespace derivean::simulation::thermalEvolution {
namespace {

struct StratifiedOpticalSpecies {
    double referenceDensityKilogramsPerCubicMeter = 0.0;
    double referenceVolumeCubicMeters = 0.0;
    double surfaceThermalEmissivity = 0.0;
    double surfaceBondAlbedo = 0.0;
    bool isVolatileCondensate = false;
};

// Characteristic geologic cover thickness [m] over which a gravitationally buoyant surface layer (crust, sediment,
// volatile condensate) optically screens underlying denser mantle basement from solar insolation and thermal radiation.
constexpr double opticalSurfaceCoverThicknessMeters = 100.0;

[[nodiscard]] std::pair<double, double> evaluateStratifiedSurfaceOpticalProperties(
    std::span<StratifiedOpticalSpecies> speciesEntries, double surfaceAreaSquareMeters) noexcept {
    std::ranges::sort(
        speciesEntries, [](const StratifiedOpticalSpecies& first, const StratifiedOpticalSpecies& second) noexcept {
            return first.referenceDensityKilogramsPerCubicMeter < second.referenceDensityKilogramsPerCubicMeter;
        });

    double remainingSkyFraction = 1.0;
    double totalWeight = 0.0;
    double weightedEmissivity = 0.0;
    double weightedBondAlbedo = 0.0;
    std::size_t index = 0U;
    while (index < speciesEntries.size() && remainingSkyFraction > 1.0e-15) {
        const double groupDensity = speciesEntries[index].referenceDensityKilogramsPerCubicMeter;
        const double densityTolerance = 1.0e-9 * std::max(groupDensity, 1.0);
        double groupVolume = 0.0;
        double groupEmissivityVolume = 0.0;
        double groupAlbedoVolume = 0.0;
        while (index < speciesEntries.size() && std::abs(speciesEntries[index].referenceDensityKilogramsPerCubicMeter -
                                                         groupDensity) <= densityTolerance) {
            const auto& entry = speciesEntries[index];
            groupVolume += entry.referenceVolumeCubicMeters;
            groupEmissivityVolume += entry.referenceVolumeCubicMeters * entry.surfaceThermalEmissivity;
            groupAlbedoVolume += entry.referenceVolumeCubicMeters * entry.surfaceBondAlbedo;
            ++index;
        }
        if (!(groupVolume > 0.0)) {
            continue;
        }
        const double groupEmissivity = groupEmissivityVolume / groupVolume;
        const double groupAlbedo = groupAlbedoVolume / groupVolume;
        const double layerThicknessMeters = groupVolume / surfaceAreaSquareMeters;
        const double opticalDepth = layerThicknessMeters / opticalSurfaceCoverThicknessMeters;
        const double coverFraction = opticalDepth >= 40.0 ? 1.0 : -std::expm1(-opticalDepth);
        const double contributionWeight = remainingSkyFraction * coverFraction;
        weightedEmissivity += contributionWeight * groupEmissivity;
        weightedBondAlbedo += contributionWeight * groupAlbedo;
        totalWeight += contributionWeight;
        remainingSkyFraction *= (1.0 - coverFraction);
    }
    if (totalWeight > 0.0) {
        return {weightedEmissivity / totalWeight, weightedBondAlbedo / totalWeight};
    }
    return {speciesEntries.front().surfaceThermalEmissivity, speciesEntries.front().surfaceBondAlbedo};
}

} // namespace

std::expected<std::vector<CellThermalProperties>, std::string> computeCellThermalProperties(
    const world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws,
    core::WorkQueue* workQueue) {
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

    const bool hasSurfaceGeometry =
        fields.grid != nullptr && fields.radialLayerCount > 0U && fields.outerRadiusMeters.size() == totalCells;
    const std::size_t radialLayerCount = static_cast<std::size_t>(fields.radialLayerCount);

    std::vector<CellThermalProperties> properties(totalCells);
    FirstCellErrorRecorder errorRecorder{totalCells};

    dispatchThermalCellRanges(totalCells, workQueue, [&](std::size_t beginCell, std::size_t endCell) {
        constexpr std::size_t inlineSpeciesCapacity = 16U;
        std::array<StratifiedOpticalSpecies, inlineSpeciesCapacity> inlineOpticalSpecies{};
        std::vector<StratifiedOpticalSpecies> overflowOpticalSpecies;

        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const auto components = world::componentsAt(fields, cellIndex);
            const bool isSurfaceCell = hasSurfaceGeometry && cellIndex > 0U &&
                                       ((cellIndex - 1U) % radialLayerCount) == (radialLayerCount - 1U);
            double surfaceAreaSquareMeters = 0.0;
            if (isSurfaceCell) {
                const std::uint32_t columnIndex = static_cast<std::uint32_t>((cellIndex - 1U) / radialLayerCount);
                if (columnIndex < fields.grid->cellSolidAnglesSteradians.size()) {
                    surfaceAreaSquareMeters = world::radialFaceAreaSquareMeters(
                        fields.grid->cellSolidAnglesSteradians[columnIndex], fields.outerRadiusMeters[cellIndex]);
                }
            }
            const bool evaluateStratifiedSurface = isSurfaceCell && surfaceAreaSquareMeters > 0.0;
            std::size_t opticalSpeciesCount = 0U;
            overflowOpticalSpecies.clear();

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
                    errorRecorder.record(cellIndex, std::format("Invalid component mass in cell {}", cellIndex));
                    return;
                }
                if (entry.kilograms == 0.0) {
                    continue;
                }
                const auto* equation = thermodynamics::findMaterialEquationOfState(laws, entry.component);
                if (!equation) {
                    errorRecorder.record(
                        cellIndex, std::format("Missing component law {} in cell {}", entry.component, cellIndex));
                    return;
                }
                const double componentReferenceVolume =
                    entry.kilograms / equation->referenceDensityKilogramsPerCubicMeter;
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
                if (evaluateStratifiedSurface) {
                    const StratifiedOpticalSpecies opticalEntry{
                        .referenceDensityKilogramsPerCubicMeter = equation->referenceDensityKilogramsPerCubicMeter,
                        .referenceVolumeCubicMeters = componentReferenceVolume,
                        .surfaceThermalEmissivity = equation->surfaceThermalEmissivity,
                        .surfaceBondAlbedo = equation->surfaceBondAlbedo,
                        .isVolatileCondensate = equation->volatileCondensationTemperatureKelvin > 0.0,
                    };
                    if (overflowOpticalSpecies.empty() && opticalSpeciesCount < inlineSpeciesCapacity) {
                        inlineOpticalSpecies[opticalSpeciesCount++] = opticalEntry;
                    } else {
                        if (overflowOpticalSpecies.empty()) {
                            overflowOpticalSpecies.assign(inlineOpticalSpecies.begin(),
                                                          inlineOpticalSpecies.begin() +
                                                              static_cast<std::ptrdiff_t>(opticalSpeciesCount));
                        }
                        overflowOpticalSpecies.push_back(opticalEntry);
                    }
                }
            }

            const double referenceVolume = world::combined(totalReferenceVolume);
            const double cellMass = world::combined(totalMass);
            if (!(referenceVolume > 0.0) || !std::isfinite(referenceVolume) || !(cellMass > 0.0)) {
                errorRecorder.record(cellIndex, std::format("Cell {} has zero positive material volume", cellIndex));
                return;
            }
            double effectiveSurfaceEmissivity = world::combined(weightedEmissivity) / referenceVolume;
            double effectiveSurfaceBondAlbedo = world::combined(weightedBondAlbedo) / referenceVolume;
            if (evaluateStratifiedSurface) {
                const std::span<StratifiedOpticalSpecies> allOpticalSpan =
                    !overflowOpticalSpecies.empty() ? std::span{overflowOpticalSpecies}
                                                    : std::span{inlineOpticalSpecies.data(), opticalSpeciesCount};
                // Trace volatiles (S, H2O) dissolved inside a rocky K-1 mantle/crust shell do not float out as a pure
                // surface coating; stratify refractory rock species whenever refractory rock dominates (>= 50% volume),
                // and include volatile species directly on genuinely volatile-dominated (ocean/ice) shells.
                double refractoryVolume = 0.0;
                for (const auto& entry : allOpticalSpan) {
                    if (!entry.isVolatileCondensate) {
                        refractoryVolume += entry.referenceVolumeCubicMeters;
                    }
                }
                std::span<StratifiedOpticalSpecies> opticalSpan = allOpticalSpan;
                if (refractoryVolume >= 0.50 * referenceVolume) {
                    const auto refractoryEnd =
                        std::ranges::partition(allOpticalSpan, [](const StratifiedOpticalSpecies& entry) noexcept {
                            return !entry.isVolatileCondensate;
                        });
                    opticalSpan = std::span{allOpticalSpan.begin(), refractoryEnd.begin()};
                }
                if (opticalSpan.size() == 1U) {
                    effectiveSurfaceEmissivity = opticalSpan.front().surfaceThermalEmissivity;
                    effectiveSurfaceBondAlbedo = opticalSpan.front().surfaceBondAlbedo;
                } else if (opticalSpan.size() > 1U) {
                    const auto [stratifiedEmissivity, stratifiedBondAlbedo] =
                        evaluateStratifiedSurfaceOpticalProperties(opticalSpan, surfaceAreaSquareMeters);
                    effectiveSurfaceEmissivity = stratifiedEmissivity;
                    effectiveSurfaceBondAlbedo = stratifiedBondAlbedo;
                }
            }
            properties[cellIndex] = CellThermalProperties{
                .thermalConductivityWattsPerMeterKelvin = world::combined(weightedConductivity) / referenceVolume,
                .surfaceThermalEmissivity = effectiveSurfaceEmissivity,
                .surfaceBondAlbedo = effectiveSurfaceBondAlbedo,
                .meltPercolationThreshold = world::combined(weightedPercolationThreshold) / referenceVolume,
                .specificHeatCapacityJoulesPerKilogramKelvin = world::combined(weightedSpecificHeat) / cellMass,
                .latentHeatOfFusionJoulesPerKilogram = world::combined(weightedLatentHeat) / cellMass,
            };
        }
    });

    if (errorRecorder.message) {
        return std::unexpected(std::move(*errorRecorder.message));
    }
    return properties;
}

} // namespace derivean::simulation::thermalEvolution
