#include "post-impact-melt-connection/fn/MeasurePostImpactMeltConnection.hpp"

#include "material-enthalpy/fn/ComputeMaterialEnthalpy.hpp"
#include "post-impact-cooling/constant/PostImpactThermalProperties.hpp"
#include "post-impact-initial-state/fn/SamplePostImpactState.hpp"
#include "post-impact-melt-connection/fn/ComputePostImpactPressureLiquidEnthalpy.hpp"

#include <numeric>

namespace derivean::simulation::postImpact {
namespace {

struct LiquidInterval {
    std::optional<double> top;
    double bottom = 0.0;
    bool finished = false;
};

void extendLiquidInterval(LiquidInterval& interval, bool sharedLiquid, double shallowDepth, double deepDepth) noexcept {
    if (interval.finished) return;
    if (sharedLiquid) {
        if (!interval.top) interval.top = shallowDepth;
        interval.bottom = deepDepth;
    } else if (interval.top) {
        interval.finished = true;
    }
}

std::optional<PostImpactMeltPassage> describePassage(const LiquidInterval& interval,
    const sphere::VoronoiSphereEdge& edge, double radiusMeters) noexcept {
    if (!interval.top) return std::nullopt;
    // Integrate the linearly varying spherical face width over depth.
    const double radiusRatio = 1.0 - std::midpoint(*interval.top, interval.bottom) / radiusMeters;
    return PostImpactMeltPassage{*interval.top, interval.bottom,
        edge.edgeLengthMeters * radiusRatio * (interval.bottom - *interval.top), edge.centerDistanceMeters * radiusRatio};
}

} // namespace

PostImpactMeltConnection measurePostImpactMeltConnection(
    std::span<const mixtureRadialCooling::MixtureCoolingShell> geometry,
    std::array<std::span<const mixtureRadialCooling::CompactMixtureCoolingShell>, 2> columns,
    std::array<std::span<const double>, 2> initialEnthalpy,
    std::array<double, 2> solidSurfaceDepthsMeters, std::size_t edgeIndex,
    const sphere::VoronoiSphereEdge& edge, double radiusMeters) noexcept {
    PostImpactMeltConnection result{
        .edgeIndex = edgeIndex,
        .regions = {edge.firstCellIndex, edge.secondCellIndex},
        .solidSurfaceDepthsMeters = solidSurfaceDepthsMeters,
    };
    if (columns[0].size() != geometry.size() || columns[1].size() != geometry.size()) return result;
    result.pressureComparisonAvailable = initialEnthalpy[0].size() == geometry.size() && initialEnthalpy[1].size() == geometry.size();
    double shallowDepth = 0.0;
    LiquidInterval reference;
    LiquidInterval pressureComparison;
    for (std::size_t index = 0; index < geometry.size(); ++index) {
        const auto& shell = geometry[index];
        if (shell.constituentsPerSquareMeter[1].massKilograms > 0.0) break;
        std::array<bool, 2> liquid{};
        for (std::size_t side = 0; side < columns.size(); ++side) {
            const auto& phase = columns[side][index].equilibrium;
            liquid[side] = materialEnthalpy::equilibriumMeltFraction(coolingMaterials.front(),
                phase.temperatureKelvin, phase.isothermalMeltFraction) == 1.0;
            if (liquid[side] && !result.firstFullyLiquidDepthsMeters[side]) result.firstFullyLiquidDepthsMeters[side] = shallowDepth;
        }
        extendLiquidInterval(reference, liquid[0] && liquid[1], shallowDepth, shell.inwardBoundaryDepthMeters);
        if (result.pressureComparisonAvailable && !pressureComparison.finished) {
            const auto background = samplePostImpactState(shell.midpointDepthMeters);
            const auto specificThreshold = background ?
                computePostImpactPressureLiquidEnthalpyJoulesPerKilogram(background->pressurePascals) : std::nullopt;
            if (!specificThreshold) {
                result.pressureComparisonAvailable = false;
            } else {
                const double threshold = *specificThreshold * shell.constituentsPerSquareMeter[0].massKilograms;
                const bool sharedLiquid = columns[0][index].enthalpyChangeJoulesPerSquareMeter >= threshold - initialEnthalpy[0][index] &&
                    columns[1][index].enthalpyChangeJoulesPerSquareMeter >= threshold - initialEnthalpy[1][index];
                extendLiquidInterval(pressureComparison, sharedLiquid, shallowDepth, shell.inwardBoundaryDepthMeters);
            }
        }
        if (reference.finished && (pressureComparison.finished || !result.pressureComparisonAvailable)) break;
        shallowDepth = shell.inwardBoundaryDepthMeters;
    }
    result.passage = describePassage(reference, edge, radiusMeters);
    if (result.pressureComparisonAvailable) result.pressureComparisonPassage = describePassage(pressureComparison, edge, radiusMeters);
    return result;
}

} // namespace derivean::simulation::postImpact
