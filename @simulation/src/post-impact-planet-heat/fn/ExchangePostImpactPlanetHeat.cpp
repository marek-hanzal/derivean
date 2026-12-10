#include "post-impact-planet-heat/fn/ExchangePostImpactPlanetHeat.hpp"

#include "mixture-radial-cooling/fn/EquilibrateCoolingShell.hpp"
#include "post-impact-cooling/constant/PostImpactThermalProperties.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::simulation::postImpact {

PlanetHeatAdjacency buildPlanetHeatAdjacency(const sphere::VoronoiSphereGrid& grid,
                                             const PostImpactCoolingSetup& setup) {
    PlanetHeatAdjacency result{};
    for (const auto& edge : grid.edges) {
        const double ratio = edge.edgeLengthMeters / edge.centerDistanceMeters;
        result.neighbors[edge.firstCellIndex].push_back({edge.secondCellIndex, ratio});
        result.neighbors[edge.secondCellIndex].push_back({edge.firstCellIndex, ratio});
        result.ratioSums[edge.firstCellIndex] += ratio;
        result.ratioSums[edge.secondCellIndex] += ratio;
    }
    constexpr double mantleDepth = surfaceRadiusMeters - coreRadiusMeters;
    double outerDepth = 0.0;
    for (const auto& shell : setup.shells) {
        const double innerDepth = shell.inwardBoundaryDepthMeters;
        if (innerDepth > mantleDepth) {
            break;
        }
        result.mantleShellConductancePerRatio.push_back(mantleConductivityWattsPerMeterKelvin *
                                                        (innerDepth - outerDepth));
        outerDepth = innerDepth;
    }
    return result;
}

std::optional<double> gatherPostImpactPlanetHeat(const sphere::VoronoiSphereGrid& grid,
                                                 const PlanetHeatAdjacency& adjacency,
                                                 const mixtureCooling::MixtureEnthalpyTable& enthalpyTable,
                                                 std::span<const mixtureRadialCooling::MixtureCoolingShell> geometry,
                                                 const RegionalCoolingFrame& previous, RegionalCoolingColumn& trial,
                                                 std::span<const double> regionalEnthalpy, std::size_t region,
                                                 double stepSeconds) noexcept {
    const double inverseArea = grid.cellInverseAreasPerSquareMeter[region];
    const auto& sourceColumn = previous.columns[region];
    const auto& neighbors = adjacency.neighbors[region];
    // The grid has at most one edge to each other region. Resolve the adjacent
    // columns once against the read-only frame used for the entire step. See docs/credits.md, Magma Ocean Physics.
    std::array<const mixtureRadialCooling::CompactMixtureCoolingShell*, postImpactPlanetRegionCount> neighboringShells;
    for (std::size_t neighborIndex = 0; neighborIndex < neighbors.size(); ++neighborIndex) {
        neighboringShells[neighborIndex] = previous.columns[neighbors[neighborIndex].region].shells.data();
    }
    double transferredHeat = 0.0;
    const auto mantleShellCount = adjacency.mantleShellConductancePerRatio.size();
    // Populate the trial directly so a changed shell is written only once.
    for (std::size_t shellIndex = 0; shellIndex < mantleShellCount; ++shellIndex) {
        const double heatPerRatio = stepSeconds * adjacency.mantleShellConductancePerRatio[shellIndex];
        const auto& shell = sourceColumn.shells[shellIndex];
        double heatIntoShell = 0.0;
        for (std::size_t neighborIndex = 0; neighborIndex < neighbors.size(); ++neighborIndex) {
            const auto neighbor = neighbors[neighborIndex];
            const double difference = neighboringShells[neighborIndex][shellIndex].equilibrium.temperatureKelvin -
                                      shell.equilibrium.temperatureKelvin;
            // Each orientation uses the same conductance and an exactly opposite temperature difference.
            const double heat = heatPerRatio * neighbor.lengthToDistanceRatio * difference;
            heatIntoShell += heat;
            if (region < neighbor.region) {
                transferredHeat += std::abs(heat);
            }
        }
        if (heatIntoShell == 0.0) {
            trial.shells[shellIndex] = shell;
            continue;
        }
        const double weight =
            heatPerRatio * adjacency.ratioSums[region] * inverseArea * shell.equilibrium.temperatureSlopeKelvinPerJoule;
        if (weight > 1.0) {
            return std::nullopt;
        }
        const double change = shell.enthalpyChangeJoulesPerSquareMeter + heatIntoShell * inverseArea;
        const auto equilibrium = mixtureRadialCooling::equilibrateCoolingShell(
            enthalpyTable, geometry[shellIndex], regionalEnthalpy[shellIndex] + change,
            shell.equilibrium.upperEnthalpyKnotIndex);
        if (!equilibrium) {
            return std::nullopt;
        }
        trial.shells[shellIndex] = {change, *equilibrium, shell.inwardConvectiveConductanceWattsPerSquareMeterKelvin};
    }
    const auto coreShells = std::span{sourceColumn.shells}.subspan(mantleShellCount);
    std::ranges::copy(coreShells, trial.shells.data() + mantleShellCount);
    trial.surfaceTemperatureKelvin = sourceColumn.surfaceTemperatureKelvin;
    return transferredHeat;
}

} // namespace derivean::simulation::postImpact
