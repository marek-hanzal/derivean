#include "surface-relief/fn/EvaluateMultiscaleLandformRelief.hpp"

#include "regional-landscape/service/RegionalLandscapeCache.hpp"
#include "surface-relief/fn/InternalMultiscaleStageQueries.hpp"

#include <cmath>
#include <glm/vec2.hpp>

namespace derivean::engine::surfaceExplorer {
namespace {

#if defined(__clang__) || defined(__GNUC__)
__attribute__((noinline))
#endif
MultiscaleLandformEvaluation evaluateActiveMultiscaleLandformRelief(const MultiscaleLandformReliefInputs& inputs,
                                                                    double& elevationMetersInOut,
                                                                    double liquidMassFraction, std::size_t cellCount,
                                                                    SurfaceProcessPointSample* resolvedProcessSampleOut,
                                                                    bool* resolvedProcessSampleValidOut) noexcept {
    const detail::ResolvedMultiscaleBaseContext base = detail::resolveMultiscaleBaseContext(
        inputs, cellCount, resolvedProcessSampleOut, resolvedProcessSampleValidOut);
    const SurfaceProcessPointSample& processSample = base.processSample;
    const double macroElevationMeters = elevationMetersInOut;
    const glm::dvec2 macroGradientEastNorth{processSample.topographicGradientEast,
                                            processSample.topographicGradientNorth};

    // Single Source of Truth on full planetary snapshots: query the deterministic Regional Physical Landscape Solver
    // (tectonics, volcanism, FastScape drainage/canyons, glacial troughs, alluvial flats, Roering hillslopes/talus)
    // and apply only physical Stage 3 coastal & aeolian surficial laws on top.
    if (inputs.processFields->regionalLandscapeCache && inputs.processFields->regionalLandscapeCache->isValid()) {
        const regionalLandscape::RegionalLandscapeSample regional =
            inputs.processFields->regionalLandscapeCache->sample(
                inputs.surfaceDirectionUnit, regionalLandscape::RegionalLandscapeQueryContext{
                                                 .processFields = inputs.processFields,
                                                 .hydrosphere = inputs.hydrosphere,
                                                 .cellPlasticDamages = inputs.cellPlasticDamages,
                                                 .cellLiquidMassFractions = inputs.cellLiquidMassFractions,
                                                 .hasAuthoritativeSurfaceWater = inputs.hasAuthoritativeSurfaceWater,
                                                 .filterWidthMeters = inputs.filterWidthMeters,
                                                 .mesoscaleFilterWidthMeters = inputs.mesoscaleFilterWidthMeters,
                                             });
        if (!regional.applied && inputs.filterWidthMeters >= 7'500.0) {
            return {};
        }
        return detail::evaluateRegionalAndSurficialLandformRelief(inputs, base, regional, macroElevationMeters,
                                                                  macroGradientEastNorth, liquidMassFraction,
                                                                  elevationMetersInOut);
    }

    if (inputs.filterWidthMeters >= 7'500.0) {
        return {};
    }
    return detail::evaluateNonRegionalVolcanicAndSurficialRelief(
        inputs, base, macroElevationMeters, macroGradientEastNorth, liquidMassFraction, elevationMetersInOut);
}

} // namespace

MultiscaleLandformEvaluation applyMultiscaleLandformRelief(const MultiscaleLandformReliefInputs& inputs,
                                                           double& elevationMetersInOut,
                                                           SurfaceProcessPointSample* resolvedProcessSampleOut,
                                                           bool* resolvedProcessSampleValidOut) noexcept {
    if (resolvedProcessSampleValidOut != nullptr) {
        *resolvedProcessSampleValidOut = false;
    }
    if (inputs.processFields == nullptr || !inputs.processFields->valid) {
        return {};
    }
    const std::size_t cellCount = inputs.processFields->columnCount();
    if (cellCount == 0U || inputs.vertexCellIndices[0U] >= cellCount || inputs.vertexCellIndices[1U] >= cellCount ||
        inputs.vertexCellIndices[2U] >= cellCount || !std::isfinite(elevationMetersInOut) ||
        !std::isfinite(inputs.surfaceTemperatureKelvin)) {
        return {};
    }
    if (inputs.surfaceTemperatureKelvin >= 1'100.0 ||
        isDeepSubmergedAbyssalHydrosphereBed(inputs.hydrosphere, inputs.hasAuthoritativeSurfaceWater,
                                             inputs.vertexCellIndices, inputs.barycentricWeights,
                                             elevationMetersInOut)) {
        return {};
    }
    double liquidMassFraction = 0.0;
    if (inputs.cellLiquidMassFractions.size() == cellCount) {
        liquidMassFraction = detail::interpolateClampedUnitTriangleField(
            inputs.cellLiquidMassFractions, inputs.vertexCellIndices, inputs.barycentricWeights);
        if (liquidMassFraction >= 0.05) {
            return {};
        }
    }
    return evaluateActiveMultiscaleLandformRelief(inputs, elevationMetersInOut, liquidMassFraction, cellCount,
                                                  resolvedProcessSampleOut, resolvedProcessSampleValidOut);
}

} // namespace derivean::engine::surfaceExplorer
