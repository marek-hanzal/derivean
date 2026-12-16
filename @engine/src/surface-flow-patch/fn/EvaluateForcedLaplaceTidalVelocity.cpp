#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"

#include "rheology/fn/ShearViscosity.hpp"
#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/EvaluateLocalSurfaceTides.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceFlowPatch {
namespace {

struct TidalBodyForcingTerms {
    glm::dvec3 positiveRotaryAcceleration{0.0, 0.0, 0.0};
    glm::dvec3 negativeRotaryAcceleration{0.0, 0.0, 0.0};
    double semidiurnalFrequencyRadiansPerSecond = 0.0;
};

[[nodiscard]] TidalBodyForcingTerms evaluateBodyRotaryAcceleration(double potentialScaleJoulesPerKilogram,
                                                                   double planetRadiusMeters,
                                                                   double semidiurnalFrequencyRadiansPerSecond,
                                                                   glm::dvec3 directionUnit, glm::dvec3 bodyUnit,
                                                                   glm::dvec3 bodyRatePerSecond) noexcept {
    if (!(potentialScaleJoulesPerKilogram > 0.0) || !(planetRadiusMeters > 0.0) ||
        !(semidiurnalFrequencyRadiansPerSecond > 1.0e-12)) {
        return {};
    }
    const double projection = std::clamp(glm::dot(directionUnit, bodyUnit), -1.0, 1.0);
    const double projectionRate = glm::dot(directionUnit, bodyRatePerSecond);
    const glm::dvec3 tangentBody = bodyUnit - projection * directionUnit;
    const glm::dvec3 tangentBodyRate = bodyRatePerSecond - projectionRate * directionUnit;
    const double scale = (3.0 * potentialScaleJoulesPerKilogram) / planetRadiusMeters;
    const glm::dvec3 acceleration = scale * projection * tangentBody;
    const glm::dvec3 accelerationRate = scale * (projectionRate * tangentBody + projection * tangentBodyRate);
    const glm::dvec3 rotatedRate = glm::cross(directionUnit, accelerationRate) / semidiurnalFrequencyRadiansPerSecond;
    return TidalBodyForcingTerms{
        .positiveRotaryAcceleration = 0.5 * (acceleration - rotatedRate),
        .negativeRotaryAcceleration = 0.5 * (acceleration + rotatedRate),
        .semidiurnalFrequencyRadiansPerSecond = semidiurnalFrequencyRadiansPerSecond,
    };
}

[[nodiscard]] glm::dvec3 solveRotaryVelocityForBody(const TidalBodyForcingTerms& terms, glm::dvec3 directionUnit,
                                                    double coriolisFrequencyRadiansPerSecond,
                                                    double linearDragRatePerSecond) noexcept {
    if (!(terms.semidiurnalFrequencyRadiansPerSecond > 1.0e-12)) {
        return {0.0, 0.0, 0.0};
    }
    const double positiveFrequency = terms.semidiurnalFrequencyRadiansPerSecond + coriolisFrequencyRadiansPerSecond;
    const double negativeFrequency = coriolisFrequencyRadiansPerSecond - terms.semidiurnalFrequencyRadiansPerSecond;
    const double positiveDenominator =
        linearDragRatePerSecond * linearDragRatePerSecond + positiveFrequency * positiveFrequency;
    const double negativeDenominator =
        linearDragRatePerSecond * linearDragRatePerSecond + negativeFrequency * negativeFrequency;

    glm::dvec3 velocity{0.0, 0.0, 0.0};
    if (positiveDenominator > 1.0e-24) {
        velocity += (linearDragRatePerSecond * terms.positiveRotaryAcceleration -
                     positiveFrequency * glm::cross(directionUnit, terms.positiveRotaryAcceleration)) /
                    positiveDenominator;
    }
    if (negativeDenominator > 1.0e-24) {
        velocity += (linearDragRatePerSecond * terms.negativeRotaryAcceleration -
                     negativeFrequency * glm::cross(directionUnit, terms.negativeRotaryAcceleration)) /
                    negativeDenominator;
    }
    return velocity;
}

} // namespace

double evaluateCellShearViscosityPascalSeconds(const simulation::surfaceFlow::SurfaceFlowCellState& cell) noexcept {
    return simulation::rheology::computeEffectiveShearViscosityPascalSeconds({
        .temperatureKelvin = cell.temperatureKelvin,
        .solidusTemperatureKelvin = cell.solidusTemperatureKelvin,
        .liquidusTemperatureKelvin = cell.liquidusTemperatureKelvin,
        .liquidFraction = cell.liquidMassFraction,
        .liquidViscosityPascalSeconds = cell.liquidViscosityPascalSeconds,
        .solidReferenceViscosityPascalSeconds = cell.solidReferenceViscosityPascalSeconds,
        .meltPercolationThreshold = cell.meltPercolationThreshold,
    });
}

glm::dvec3 evaluateForcedLaplaceTidalVelocityMetersPerSecond(const LocalAstronomicalTidalForcing& forcing,
                                                             double planetRadiusMeters, glm::dvec3 directionUnit,
                                                             double mobileDepthMeters,
                                                             double effectiveViscosityPascalSeconds,
                                                             double densityKilogramsPerCubicMeter,
                                                             double turbulentDragCoefficient) noexcept {
    if (!(mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters) || !(planetRadiusMeters > 0.0) ||
        !(densityKilogramsPerCubicMeter > 0.0) ||
        (!(forcing.lunarTidalPotentialScale > 0.0) && !(forcing.solarTidalPotentialScale > 0.0))) {
        return {0.0, 0.0, 0.0};
    }

    const TidalBodyForcingTerms lunarTerms = evaluateBodyRotaryAcceleration(
        forcing.lunarTidalPotentialScale, planetRadiusMeters, forcing.lunarSemidiurnalFrequencyRadiansPerSecond,
        directionUnit, forcing.moonDirectionUnit, forcing.moonDirectionRatePerSecond);
    const TidalBodyForcingTerms solarTerms = evaluateBodyRotaryAcceleration(
        forcing.solarTidalPotentialScale, planetRadiusMeters, forcing.solarSemidiurnalFrequencyRadiansPerSecond,
        directionUnit, forcing.sunDirectionUnit, forcing.sunDirectionRatePerSecond);

    const double coriolisFrequency = 2.0 * forcing.planetSpinAngularVelocityRadiansPerSecond * directionUnit.y;
    const double kinematicViscosity = std::max(0.0, effectiveViscosityPascalSeconds) / densityKilogramsPerCubicMeter;
    const double laminarDragRate = (3.0 * kinematicViscosity) / (mobileDepthMeters * mobileDepthMeters);
    if (!std::isfinite(laminarDragRate) || laminarDragRate > 1.0e12) {
        return {0.0, 0.0, 0.0};
    }

    const glm::dvec3 peakAcceleration = lunarTerms.positiveRotaryAcceleration + lunarTerms.negativeRotaryAcceleration +
                                        solarTerms.positiveRotaryAcceleration + solarTerms.negativeRotaryAcceleration;
    const double accelerationMagnitude = glm::length(peakAcceleration);
    if (!(accelerationMagnitude > 0.0)) {
        return {0.0, 0.0, 0.0};
    }

    const double safeDrag = std::max(turbulentDragCoefficient, 0.0);
    double speedEstimate = safeDrag > 0.0 ? std::sqrt((accelerationMagnitude * mobileDepthMeters) / safeDrag) : 0.0;
    glm::dvec3 velocity{0.0, 0.0, 0.0};
    for (int iteration = 0; iteration < 4; ++iteration) {
        const double totalDragRate = laminarDragRate + (safeDrag * speedEstimate) / mobileDepthMeters;
        velocity = solveRotaryVelocityForBody(lunarTerms, directionUnit, coriolisFrequency, totalDragRate) +
                   solveRotaryVelocityForBody(solarTerms, directionUnit, coriolisFrequency, totalDragRate);
        speedEstimate = glm::length(velocity);
    }
    return velocity;
}

double evaluatePairEdgeInitialDischargeSquareMetersPerSecond(
    const simulation::surfaceFlow::SurfaceFlowCellState& firstCell,
    const simulation::surfaceFlow::SurfaceFlowCellState& secondCell, glm::dvec3 midpointDirectionUnit,
    glm::dvec3 edgeTangentUnit, glm::dvec3 globalTangentVelocityMetersPerSecond,
    const LocalAstronomicalTidalForcing& forcing, double planetRadiusMeters, double turbulentDragCoefficient,
    bool enableAstronomicalForcing) noexcept {
    const double wetDepth = computePairCellsWetDepthMeters(firstCell, secondCell);
    if (!(wetDepth > 0.0)) {
        return 0.0;
    }
    glm::dvec3 velocity = globalTangentVelocityMetersPerSecond;
    if (enableAstronomicalForcing &&
        (forcing.lunarTidalPotentialScale > 0.0 || forcing.solarTidalPotentialScale > 0.0)) {
        const double edgeViscosity = 0.5 * (evaluateCellShearViscosityPascalSeconds(firstCell) +
                                            evaluateCellShearViscosityPascalSeconds(secondCell));
        const double edgeDensity =
            0.5 * (firstCell.densityKilogramsPerCubicMeter + secondCell.densityKilogramsPerCubicMeter);
        velocity += evaluateForcedLaplaceTidalVelocityMetersPerSecond(forcing, planetRadiusMeters,
                                                                      midpointDirectionUnit, wetDepth, edgeViscosity,
                                                                      edgeDensity, turbulentDragCoefficient);
    }
    const double edgeGravity =
        0.5 * (firstCell.gravityMetersPerSecondSquared + secondCell.gravityMetersPerSecondSquared);
    const double maximumSubcriticalSpeed =
        defaultLocalFlowFlatherMaximumFroudeNumber * std::sqrt(std::max(edgeGravity * wetDepth, 0.0));
    const double projectedSpeed =
        std::clamp(glm::dot(velocity, edgeTangentUnit), -maximumSubcriticalSpeed, maximumSubcriticalSpeed);
    return wetDepth * projectedSpeed;
}

void initializePatchPlanetaryEdgeDischarges(LocalSurfaceFlowPatch& patch,
                                            const simulation::time::SimulationClock& initialClock) {
    if (!patch.sharedGraph || patch.cellDirectionsUnit.size() != patch.state.cells.size()) {
        return;
    }
    const LocalAstronomicalTidalForcing forcing = evaluateLocalAstronomicalTidalForcing(patch, initialClock);
    const auto& edges = patch.sharedGraph->edges;
    auto& discharges = patch.state.edgeUnitDischargesSquareMetersPerSecond;
    discharges.assign(edges.size(), 0.0);

    const bool hasGlobalVelocity =
        patch.cellInitialGlobalTangentVelocitiesMetersPerSecond.size() == patch.state.cells.size();
    const bool hasAstronomicalForcing = patch.enableAstronomicalForcing && (forcing.lunarTidalPotentialScale > 0.0 ||
                                                                            forcing.solarTidalPotentialScale > 0.0);
    if (!hasAstronomicalForcing && !hasGlobalVelocity) {
        return;
    }

    for (std::size_t edgeIndex = 0U; edgeIndex < edges.size(); ++edgeIndex) {
        const auto& edge = edges[edgeIndex];
        const glm::dvec3 firstDirection = patch.cellDirectionsUnit[edge.firstCellIndex];
        const glm::dvec3 secondDirection = patch.cellDirectionsUnit[edge.secondCellIndex];
        const glm::dvec3 chordVector = secondDirection - firstDirection;
        const double chordLength = glm::length(chordVector);
        if (!(chordLength > 1.0e-15)) {
            continue;
        }
        const glm::dvec3 globalVelocity =
            hasGlobalVelocity ? (0.5 * (patch.cellInitialGlobalTangentVelocitiesMetersPerSecond[edge.firstCellIndex] +
                                        patch.cellInitialGlobalTangentVelocitiesMetersPerSecond[edge.secondCellIndex]))
                              : glm::dvec3{0.0, 0.0, 0.0};
        discharges[edgeIndex] = evaluatePairEdgeInitialDischargeSquareMetersPerSecond(
            patch.state.cells[edge.firstCellIndex], patch.state.cells[edge.secondCellIndex],
            glm::normalize(firstDirection + secondDirection), chordVector / chordLength, globalVelocity, forcing,
            patch.planetRadiusMeters, patch.solverConfiguration.turbulentDragCoefficient, hasAstronomicalForcing);
    }
}

} // namespace derivean::engine::surfaceFlowPatch
