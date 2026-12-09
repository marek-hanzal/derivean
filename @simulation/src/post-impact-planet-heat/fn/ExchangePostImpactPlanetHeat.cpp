#include "post-impact-planet-heat/fn/ExchangePostImpactPlanetHeat.hpp"

#include "mixture-radial-cooling/fn/EquilibrateCoolingShell.hpp"
#include "post-impact-cooling/constant/PostImpactThermalProperties.hpp"

#include <cmath>

namespace derivean::simulation::postImpact {

PlanetHeatAdjacency buildPlanetHeatAdjacency(const sphere::VoronoiSphereGrid& grid, const PostImpactCoolingSetup& setup) {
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
        if (innerDepth > mantleDepth) break;
        result.mantleShellConductancePerRatio.push_back(mantleConductivityWattsPerMeterKelvin * (innerDepth - outerDepth));
        outerDepth = innerDepth;
    }
    return result;
}

std::optional<double> gatherPostImpactPlanetHeat(const sphere::VoronoiSphereGrid& grid,
    const PlanetHeatAdjacency& adjacency, const PostImpactCoolingSetup& setup, const RegionalCoolingFrame& previous,
    RegionalCoolingColumn& trial, std::span<const double> regionalEnthalpy, std::size_t region, double stepSeconds) noexcept {
    const double inverseArea = grid.cellInverseAreasPerSquareMeter[region];
    const auto& neighbors = adjacency.neighbors[region];
    double transferredHeat = 0.0;
    for (std::size_t shellIndex = 0; shellIndex < adjacency.mantleShellConductancePerRatio.size(); ++shellIndex) {
        const double heatPerRatio = stepSeconds * adjacency.mantleShellConductancePerRatio[shellIndex];
        auto& shell = trial.shells[shellIndex];
        double heatIntoShell = 0.0;
        for (const auto neighbor : neighbors) {
            const double difference = previous.columns[neighbor.region].shells[shellIndex].equilibrium.temperatureKelvin -
                shell.equilibrium.temperatureKelvin;
            // Each orientation uses the same conductance and an exactly opposite temperature difference.
            const double heat = heatPerRatio * neighbor.lengthToDistanceRatio * difference;
            heatIntoShell += heat;
            if (region < neighbor.region) transferredHeat += std::abs(heat);
        }
        if (heatIntoShell == 0.0) continue;
        const double weight = heatPerRatio * adjacency.ratioSums[region] * inverseArea * shell.equilibrium.temperatureSlopeKelvinPerJoule;
        if (weight > 1.0) return std::nullopt;
        const double change = shell.enthalpyChangeJoulesPerSquareMeter + heatIntoShell * inverseArea;
        const auto equilibrium = mixtureRadialCooling::equilibrateCoolingShell(setup.enthalpyTable, setup.shells[shellIndex],
            regionalEnthalpy[shellIndex] + change, shell.equilibrium.upperEnthalpyKnotIndex);
        if (!equilibrium) return std::nullopt;
        shell.enthalpyChangeJoulesPerSquareMeter = change;
        shell.equilibrium = *equilibrium;
    }
    return transferredHeat;
}

} // namespace derivean::simulation::postImpact
