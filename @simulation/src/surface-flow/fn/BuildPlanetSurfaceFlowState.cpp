#include "surface-flow/fn/BuildPlanetSurfaceFlowState.hpp"

#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow/fn/SurfaceFlowGraph.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <map>

namespace derivean::simulation::surfaceFlow {
namespace {

[[nodiscard]] std::expected<SurfaceFlowCellState, std::string> buildPlanetSurfaceCellState(
    const world::MaterialFields& fields, const thermodynamics::ThermodynamicState& state,
    std::span<const thermodynamics::ComponentLaw> laws, std::uint32_t columnIndex, double columnAreaSquareMeters,
    double totalPlanetaryMassKilograms, double tidalRadialCoefficientPerSecondSquared, double maximumTransferFraction) {
    const std::uint32_t cellIndex = world::surfaceCellIndex(columnIndex, fields.radialLayerCount);
    const double outerRadius = fields.outerRadiusMeters[cellIndex];
    const double cellVolume = fields.volumeCubicMeters[cellIndex];

    double totalMass = 0.0;
    double totalVolume = 0.0;
    double liquidVolume = 0.0;
    double weightedHeatCapacity = 0.0;
    double weightedLatentHeat = 0.0;
    double weightedSolidus = 0.0;
    double weightedLiquidus = 0.0;
    double weightedEmissivity = 0.0;
    double weightedAlbedo = 0.0;
    double weightedConductivity = 0.0;
    double viscosityVolume = 0.0;
    double weightedLogLiquidViscosity = 0.0;
    double weightedLogSolidViscosity = 0.0;
    double weightedPercolation = 0.0;

    for (const auto& phase : state.components) {
        const auto* equation = thermodynamics::findMaterialEquationOfState(laws, phase.component);
        if (equation == nullptr) {
            return std::unexpected(std::format("Missing equation of state for component {}", phase.component));
        }
        const double speciesMass = phase.solidMassKilograms + phase.liquidMassKilograms;
        const double speciesVolume = phase.solidVolumeCubicMeters + phase.liquidVolumeCubicMeters;
        totalMass += speciesMass;
        totalVolume += speciesVolume;
        liquidVolume += phase.liquidVolumeCubicMeters;
        weightedHeatCapacity += speciesMass * equation->specificHeatCapacityJoulesPerKilogramKelvin;
        weightedLatentHeat += speciesMass * equation->latentHeatOfFusionJoulesPerKilogram;
        weightedSolidus += speciesMass * thermodynamics::solidusTemperatureKelvin(*equation, state.pressurePascals);
        weightedLiquidus += speciesMass * thermodynamics::liquidusTemperatureKelvin(*equation, state.pressurePascals);
        weightedEmissivity += speciesVolume * equation->surfaceThermalEmissivity;
        weightedAlbedo += speciesVolume * equation->surfaceBondAlbedo;
        weightedConductivity += speciesVolume * equation->thermalConductivityWattsPerMeterKelvin;
        if (equation->liquidViscosityPascalSeconds > 0.0 && equation->solidReferenceViscosityPascalSeconds > 0.0 &&
            speciesVolume > 0.0) {
            viscosityVolume += speciesVolume;
            weightedLogLiquidViscosity += speciesVolume * std::log(equation->liquidViscosityPascalSeconds);
            weightedLogSolidViscosity += speciesVolume * std::log(equation->solidReferenceViscosityPascalSeconds);
            weightedPercolation += speciesVolume * equation->meltPercolationThreshold;
        }
    }

    const double liquidFraction = totalVolume > 0.0 ? std::clamp(liquidVolume / totalVolume, 0.0, 1.0) : 0.0;
    const double effectiveShellDepth = columnAreaSquareMeters > 0.0 ? (cellVolume / columnAreaSquareMeters) : 0.0;
    const double mobileDepth = std::min(liquidFraction * effectiveShellDepth,
                                        std::clamp(maximumTransferFraction, 0.05, 0.90) * effectiveShellDepth);
    const double surfaceGravity = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
                                  totalPlanetaryMassKilograms / std::max(outerRadius * outerRadius, 1.0);
    // Outward tidal acceleration a_r = alpha_tide * r corresponds to potential energy V_tide = -0.5 * alpha_tide * r^2.
    const double tidalPotential = -0.5 * tidalRadialCoefficientPerSecondSquared * outerRadius * outerRadius;

    return SurfaceFlowCellState{
        .bedElevationMeters = outerRadius - mobileDepth,
        .mobileDepthMeters = mobileDepth,
        .accretedBedThicknessMeters = 0.0,
        .temperatureKelvin = state.temperatureKelvin,
        .densityKilogramsPerCubicMeter = state.densityKilogramsPerCubicMeter,
        .liquidMassFraction = liquidFraction,
        .specificHeatCapacityJoulesPerKilogramKelvin = totalMass > 0.0 ? (weightedHeatCapacity / totalMass) : 1200.0,
        .latentHeatOfFusionJoulesPerKilogram = totalMass > 0.0 ? (weightedLatentHeat / totalMass) : 0.0,
        .solidusTemperatureKelvin = totalMass > 0.0 ? (weightedSolidus / totalMass) : 1400.0,
        .liquidusTemperatureKelvin = totalMass > 0.0 ? (weightedLiquidus / totalMass) : 2000.0,
        .liquidViscosityPascalSeconds =
            viscosityVolume > 0.0 ? std::exp(weightedLogLiquidViscosity / viscosityVolume) : 1.0,
        .solidReferenceViscosityPascalSeconds =
            viscosityVolume > 0.0 ? std::exp(weightedLogSolidViscosity / viscosityVolume) : 1.0e21,
        .meltPercolationThreshold = viscosityVolume > 0.0 ? (weightedPercolation / viscosityVolume) : 0.40,
        .thermalConductivityWattsPerMeterKelvin = totalVolume > 0.0 ? (weightedConductivity / totalVolume) : 4.0,
        .surfaceEmissivity = totalVolume > 0.0 ? (weightedEmissivity / totalVolume) : 0.9,
        .surfaceAlbedo = totalVolume > 0.0 ? (weightedAlbedo / totalVolume) : 0.12,
        .gravityMetersPerSecondSquared = surfaceGravity,
        .tidalPotentialJoulesPerKilogram = tidalPotential,
    };
}

} // namespace

std::expected<PlanetSurfaceFlowAssembly, std::string> buildPlanetSurfaceFlowAssembly(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    std::span<const double> tidalRadialCoefficientsPerSecondSquared, std::span<const thermodynamics::ComponentLaw> laws,
    const PlanetSurfaceFlowConfiguration& configuration) {
    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const double totalMassKilograms = world::componentMassKilograms(fields.components);

    PlanetSurfaceFlowAssembly assembly{};
    assembly.graph.cellAreasSquareMeters.resize(columnCount);
    assembly.state.cells.resize(columnCount);

    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const std::uint32_t surfaceCell = world::surfaceCellIndex(column, fields.radialLayerCount);
        const double area = world::radialFaceAreaSquareMeters(grid.cellSolidAnglesSteradians[column],
                                                              fields.outerRadiusMeters[surfaceCell]);
        assembly.graph.cellAreasSquareMeters[column] = area;
        auto builtCell = buildPlanetSurfaceCellState(
            fields, initialStates[surfaceCell], laws, column, area, totalMassKilograms,
            tidalRadialCoefficientsPerSecondSquared[column], configuration.maximumCellTransferFraction);
        if (!builtCell) {
            return std::unexpected(std::move(builtCell.error()));
        }
        if (builtCell->mobileDepthMeters > configuration.solverConfiguration.wettingThresholdMeters) {
            assembly.hasMobileSurface = true;
        }
        assembly.state.cells[column] = *builtCell;
    }

    if (!assembly.hasMobileSurface) {
        return assembly;
    }

    const double referenceGridRadius = std::max(grid.planetRadiusMeters, 1.0);
    assembly.graph.edges.reserve(grid.edges.size());
    for (const auto& edge : grid.edges) {
        const double radiusScale =
            0.5 * (fields.surfaceRadiusMeters[edge.firstCellIndex] + fields.surfaceRadiusMeters[edge.secondCellIndex]) /
            referenceGridRadius;
        assembly.graph.edges.push_back(SurfaceFlowEdge{
            .firstCellIndex = edge.firstCellIndex,
            .secondCellIndex = edge.secondCellIndex,
            .edgeLengthMeters = edge.edgeLengthMeters * radiusScale,
            .centerDistanceMeters = edge.centerDistanceMeters * radiusScale,
        });
    }
    if (auto adjacency = buildSurfaceFlowAdjacency(assembly.graph); !adjacency) {
        return std::unexpected(std::move(adjacency.error()));
    }
    assembly.state.edgeUnitDischargesSquareMetersPerSecond.assign(assembly.graph.edges.size(), 0.0);
    return assembly;
}

void transferSurfaceFlowSpeciesMassPair(world::MaterialFields& workingFields,
                                        const world::MaterialFields& initialFields, std::uint32_t donorCell,
                                        std::uint32_t receiverCell, double donorFraction) noexcept {
    const std::size_t donorBegin = initialFields.componentOffsets[donorCell];
    const std::size_t donorEnd = initialFields.componentOffsets[donorCell + 1U];
    const std::size_t receiverBegin = workingFields.componentOffsets[receiverCell];
    const std::size_t receiverEnd = workingFields.componentOffsets[receiverCell + 1U];
    for (std::size_t donorSlot = donorBegin; donorSlot < donorEnd; ++donorSlot) {
        const auto& sourceEntry = initialFields.components[donorSlot];
        const double deltaMass = donorFraction * sourceEntry.kilograms;
        if (!(deltaMass > 0.0)) {
            continue;
        }
        for (std::size_t receiverSlot = receiverBegin; receiverSlot < receiverEnd; ++receiverSlot) {
            if (workingFields.components[receiverSlot].component == sourceEntry.component) {
                workingFields.components[donorSlot].kilograms -= deltaMass;
                workingFields.components[receiverSlot].kilograms += deltaMass;
                break;
            }
        }
    }
}

std::expected<void, std::string> verifySurfaceFlowSpeciesConservation(const world::MaterialFields& initialFields,
                                                                      const world::MaterialFields& workingFields,
                                                                      double relativeTolerance) {
    std::map<std::uint32_t, world::CompensatedSum> speciesBefore;
    std::map<std::uint32_t, world::CompensatedSum> speciesAfter;
    for (std::size_t index = 0U; index < initialFields.components.size(); ++index) {
        world::accumulate(speciesBefore[initialFields.components[index].component],
                          initialFields.components[index].kilograms);
        world::accumulate(speciesAfter[workingFields.components[index].component],
                          workingFields.components[index].kilograms);
    }
    for (const auto& [componentKey, sumBefore] : speciesBefore) {
        const double beforeMass = world::combined(sumBefore);
        const double afterMass = world::combined(speciesAfter[componentKey]);
        const double error = std::abs(afterMass - beforeMass) / std::max({std::abs(beforeMass), 1.0});
        if (!std::isfinite(error) || error > relativeTolerance) {
            return std::unexpected(
                std::format("Planet surface flow violated mass conservation for species {}", componentKey));
        }
    }
    return {};
}

} // namespace derivean::simulation::surfaceFlow
