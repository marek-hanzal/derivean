#include "post-impact-melt-connection/fn/MeasurePostImpactMeltConnection.hpp"

#include "mixture-cooling/fn/ComputeMixtureEnthalpy.hpp"
#include "post-impact-cooling/constant/PostImpactThermalProperties.hpp"
#include "post-impact-initial-state/fn/SamplePostImpactState.hpp"
#include "post-impact-melt-connection/fn/ComputePostImpactMeltFaceArea.hpp"
#include "post-impact-melt-connection/fn/ComputePostImpactPressureLiquidEnthalpy.hpp"
#include "post-impact-pressure-phase/fn/ReadPostImpactSilicatePhase.hpp"

#include <numeric>

namespace derivean::simulation::postImpact {
namespace {

struct LiquidInterval {
    std::optional<double> top;
    double bottom = 0.0;
    bool finished = false;
};

void extendLiquidInterval(LiquidInterval& interval, bool sharedLiquid, double shallowDepth, double deepDepth) noexcept {
    if (interval.finished) {
        return;
    }
    if (sharedLiquid) {
        if (!interval.top) {
            interval.top = shallowDepth;
        }
        interval.bottom = deepDepth;
    } else if (interval.top) {
        interval.finished = true;
    }
}

std::optional<PostImpactMeltPassage> describePassage(const LiquidInterval& interval,
                                                     const sphere::VoronoiSphereEdge& edge,
                                                     double radiusMeters) noexcept {
    if (!interval.top) {
        return std::nullopt;
    }
    const double radiusRatio = 1.0 - std::midpoint(*interval.top, interval.bottom) / radiusMeters;
    return PostImpactMeltPassage{
        *interval.top, interval.bottom,
        computePostImpactMeltFaceAreaSquareMeters(edge.edgeLengthMeters, radiusMeters, *interval.top, interval.bottom),
        edge.centerDistanceMeters * radiusRatio};
}

std::optional<double> comparisonSpecificLiquidEnthalpy(bool pressureDependent, double depthMeters) noexcept {
    if (pressureDependent) {
        const auto& shallow = coolingMaterials.front();
        return mixtureCooling::computeConstituentSpecificEnthalpyJoulesPerKilogram(
            shallow, {shallow.fusion.liquidusKelvin, 1.0}, enthalpyReferenceTemperatureKelvin);
    }
    const auto background = samplePostImpactState(depthMeters);
    return background ? computePostImpactPressureLiquidEnthalpyJoulesPerKilogram(background->pressurePascals)
                      : std::nullopt;
}

} // namespace

PostImpactMeltConnection measurePostImpactMeltConnection(
    std::span<const mixtureRadialCooling::MixtureCoolingShell> geometry,
    std::array<std::span<const mixtureRadialCooling::CompactMixtureCoolingShell>, 2> columns,
    std::array<std::span<const double>, 2> initialEnthalpy, std::array<double, 2> solidSurfaceDepthsMeters,
    std::size_t edgeIndex, const sphere::VoronoiSphereEdge& edge, double radiusMeters,
    std::array<std::span<const mixtureRadialCooling::MixtureCoolingShell>, 2> regionalGeometry) noexcept {
    PostImpactMeltConnection result{
        .edgeIndex = edgeIndex,
        .regions = {edge.firstCellIndex, edge.secondCellIndex},
        .solidSurfaceDepthsMeters = solidSurfaceDepthsMeters,
    };
    if (geometry.empty() || columns[0].size() != geometry.size() || columns[1].size() != geometry.size()) {
        return result;
    }
    result.pressureDependentPhaseLaw = static_cast<bool>(geometry.front().localEnthalpyTable);
    for (auto& side : regionalGeometry) {
        if (side.empty()) {
            side = geometry;
        }
        if (side.size() != geometry.size()) {
            return result;
        }
    }
    result.comparisonAvailable =
        initialEnthalpy[0].size() == geometry.size() && initialEnthalpy[1].size() == geometry.size();
    double shallowDepth = 0.0;
    LiquidInterval actual;
    LiquidInterval comparison;
    for (std::size_t index = 0; index < geometry.size(); ++index) {
        const auto& shell = geometry[index];
        if (shell.constituentsPerSquareMeter[1].massKilograms > 0.0) {
            break;
        }
        std::array<bool, 2> liquid{};
        for (std::size_t side = 0; side < columns.size(); ++side) {
            const auto& phase = columns[side][index].equilibrium;
            liquid[side] = phase.temperatureKelvin >= readPostImpactSilicatePhase(shell).liquidusKelvin;
            if (liquid[side] && !result.firstFullyLiquidDepthsMeters[side]) {
                result.firstFullyLiquidDepthsMeters[side] = shallowDepth;
            }
        }
        extendLiquidInterval(actual, liquid[0] && liquid[1], shallowDepth, shell.inwardBoundaryDepthMeters);
        if (result.comparisonAvailable && !comparison.finished) {
            const auto specificThreshold =
                comparisonSpecificLiquidEnthalpy(result.pressureDependentPhaseLaw, shell.midpointDepthMeters);
            if (!specificThreshold) {
                result.comparisonAvailable = false;
            } else {
                const double firstThreshold =
                    *specificThreshold * regionalGeometry[0][index].constituentsPerSquareMeter[0].massKilograms;
                const double secondThreshold =
                    *specificThreshold * regionalGeometry[1][index].constituentsPerSquareMeter[0].massKilograms;
                const bool sharedLiquid =
                    columns[0][index].enthalpyChangeJoulesPerSquareMeter >=
                        firstThreshold - initialEnthalpy[0][index] &&
                    columns[1][index].enthalpyChangeJoulesPerSquareMeter >= secondThreshold - initialEnthalpy[1][index];
                extendLiquidInterval(comparison, sharedLiquid, shallowDepth, shell.inwardBoundaryDepthMeters);
            }
        }
        if (actual.finished && (comparison.finished || !result.comparisonAvailable)) {
            break;
        }
        shallowDepth = shell.inwardBoundaryDepthMeters;
    }
    result.passage = describePassage(actual, edge, radiusMeters);
    if (result.comparisonAvailable) {
        result.comparisonPassage = describePassage(comparison, edge, radiusMeters);
    }
    return result;
}

} // namespace derivean::simulation::postImpact
