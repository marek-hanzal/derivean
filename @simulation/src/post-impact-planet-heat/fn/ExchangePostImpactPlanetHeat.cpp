#include "post-impact-planet-heat/fn/ExchangePostImpactPlanetHeat.hpp"

#include "mixture-cooling/fn/EquilibrateMixtureEnthalpy.hpp"
#include "mixture-cooling/fn/MixtureConstituentMasses.hpp"
#include "post-impact-cooling/constant/PostImpactThermalProperties.hpp"

#include <cmath>

namespace derivean::simulation::postImpact {

std::optional<double> exchangePostImpactPlanetHeat(const sphere::VoronoiSphereGrid& grid,
    const mixtureCooling::MixtureEnthalpyTable& table, std::array<PostImpactPlanetColumn, postImpactPlanetRegionCount>& trial,
    double stepSeconds) noexcept {
    constexpr double mantleDepth = surfaceRadiusMeters - coreRadiusMeters;
    std::array<double, postImpactPlanetRegionCount> edgeRatioSum{};
    for (const auto& edge : grid.edges) {
        const double ratio = edge.edgeLengthMeters / edge.centerDistanceMeters;
        edgeRatioSum[edge.firstCellIndex] += ratio;
        edgeRatioSum[edge.secondCellIndex] += ratio;
    }
    double outerDepth = 0.0;
    double transferredHeat = 0.0;
    const auto& reference = trial.front().shells;
    for (std::size_t shellIndex = 0; shellIndex < reference.size(); ++shellIndex) {
        const double innerDepth = reference[shellIndex].inwardBoundaryDepthMeters;
        if (innerDepth > mantleDepth) break;
        const double conductancePerEdgeRatio = mantleConductivityWattsPerMeterKelvin * (innerDepth - outerDepth);
        outerDepth = innerDepth;
        std::array<double, postImpactPlanetRegionCount> energyChange{};
        for (const auto& edge : grid.edges) {
            const auto first = edge.firstCellIndex;
            const auto second = edge.secondCellIndex;
            const double conductance = conductancePerEdgeRatio * edge.edgeLengthMeters / edge.centerDistanceMeters;
            const double difference = trial[first].shells[shellIndex].equilibrium.temperatureKelvin -
                trial[second].shells[shellIndex].equilibrium.temperatureKelvin;
            const double heat = stepSeconds * conductance * difference;
            energyChange[first] -= heat;
            energyChange[second] += heat;
            transferredHeat += std::abs(heat);
        }
        for (std::size_t region = 0; region < trial.size(); ++region) {
            if (energyChange[region] == 0.0) continue;
            auto& shell = trial[region].shells[shellIndex];
            const double inverseArea = grid.cellInverseAreasPerSquareMeter[region];
            const double explicitWeight = stepSeconds * conductancePerEdgeRatio * edgeRatioSum[region] * inverseArea *
                shell.equilibrium.temperatureSlopeKelvinPerJoule;
            if (explicitWeight > 1.0) return std::nullopt;
            const double change = shell.enthalpyChangeJoulesPerSquareMeter + energyChange[region] * inverseArea;
            const auto equilibrium = mixtureCooling::equilibrateMixtureEnthalpy(table,
                mixtureCooling::mixtureConstituentMasses(shell.constituentsPerSquareMeter),
                shell.initialEnthalpyJoulesPerSquareMeter + change, shell.equilibrium.upperEnthalpyKnotIndex);
            if (!equilibrium) return std::nullopt;
            shell.enthalpyChangeJoulesPerSquareMeter = change;
            shell.equilibrium = *equilibrium;
        }
    }
    return transferredHeat;
}

} // namespace derivean::simulation::postImpact
