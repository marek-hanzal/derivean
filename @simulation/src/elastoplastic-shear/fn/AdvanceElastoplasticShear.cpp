#include "elastoplastic-shear/fn/AdvanceElastoplasticShear.hpp"
#include "elastoplastic-shear/fn/MeasureElastoplasticShear.hpp"

#include "elastic-shear/fn/EvaluateSimpleShear.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::elastoplasticShear {

namespace {

struct ShearYieldLimit {
    double displacementMeters;
    double forceNewtons;
};

[[nodiscard]] std::optional<ShearYieldLimit> computeYieldLimit(ElastoplasticShearSample sample) noexcept {
    const double yieldForceNewtons = sample.shearYieldStressPascals * sample.loadedAreaSquareMeters;
    const auto atYield = elasticShear::evaluateSimpleShear({
        sample.planeSeparationMeters, sample.loadedAreaSquareMeters, sample.shearModulusPascals, yieldForceNewtons,
    });
    if (!atYield || !(atYield->lateralDisplacementMeters > 0.0) || !std::isfinite(atYield->lateralDisplacementMeters)) {
        return std::nullopt;
    }
    return ShearYieldLimit{atYield->lateralDisplacementMeters, yieldForceNewtons};
}

[[nodiscard]] bool isValidState(ElastoplasticShearState state, ShearYieldLimit limit) noexcept {
    return std::abs(state.elasticDisplacementMeters) <= limit.displacementMeters &&
        std::isfinite(state.plasticDisplacementMeters) && std::isfinite(state.accumulatedBoundaryWorkJoules) &&
        std::isfinite(state.accumulatedPlasticWorkJoules) && state.accumulatedPlasticWorkJoules >= 0.0;
}

[[nodiscard]] double computeElasticForce(ShearYieldLimit limit, double elasticDisplacementMeters) noexcept {
    return (elasticDisplacementMeters / limit.displacementMeters) * limit.forceNewtons;
}

} // namespace

std::optional<ElastoplasticShearState> advanceElastoplasticShear(
    ElastoplasticShearSample sample, ElastoplasticShearState state, double targetTotalDisplacementMeters) noexcept {
    const auto limit = computeYieldLimit(sample);
    if (!limit || !isValidState(state, *limit) || !std::isfinite(targetTotalDisplacementMeters)) {
        return std::nullopt;
    }
    const double trialElasticDisplacementMeters = targetTotalDisplacementMeters - state.plasticDisplacementMeters;
    if (!std::isfinite(trialElasticDisplacementMeters)) {
        return std::nullopt;
    }
    // Perfect plasticity caps elastic deformation. Any excess displacement stays in the material.
    const double nextElasticDisplacementMeters =
        std::clamp(trialElasticDisplacementMeters, -limit->displacementMeters, limit->displacementMeters);
    const double nextPlasticDisplacementMeters = nextElasticDisplacementMeters == trialElasticDisplacementMeters ?
        state.plasticDisplacementMeters : targetTotalDisplacementMeters - nextElasticDisplacementMeters;

    const double previousForceNewtons = computeElasticForce(*limit, state.elasticDisplacementMeters);
    const double nextForceNewtons = computeElasticForce(*limit, nextElasticDisplacementMeters);
    const double elasticTravelMeters = nextElasticDisplacementMeters - state.elasticDisplacementMeters;
    const double plasticTravelMeters = nextPlasticDisplacementMeters - state.plasticDisplacementMeters;
    // Integrate the linear part with the endpoint forces, then the plateau at constant force.
    const double boundaryWorkJoules =
        (0.5 * previousForceNewtons + 0.5 * nextForceNewtons) * elasticTravelMeters + nextForceNewtons * plasticTravelMeters;
    const double plasticWorkJoules = limit->forceNewtons * std::abs(plasticTravelMeters);
    const ElastoplasticShearState next{
        nextElasticDisplacementMeters, nextPlasticDisplacementMeters,
        state.accumulatedBoundaryWorkJoules + boundaryWorkJoules, state.accumulatedPlasticWorkJoules + plasticWorkJoules,
    };
    if (!isValidState(next, *limit) || !std::isfinite(next.elasticDisplacementMeters + next.plasticDisplacementMeters)) {
        return std::nullopt;
    }
    return next;
}

std::optional<ElastoplasticShearReadings> measureElastoplasticShear(
    ElastoplasticShearSample sample, ElastoplasticShearState state) noexcept {
    const auto limit = computeYieldLimit(sample);
    if (!limit || !isValidState(state, *limit)) {
        return std::nullopt;
    }
    const double forceNewtons = computeElasticForce(*limit, state.elasticDisplacementMeters);
    const double displacementMeters = state.elasticDisplacementMeters + state.plasticDisplacementMeters;
    const auto elasticResponse = elasticShear::evaluateSimpleShear({
        sample.planeSeparationMeters, sample.loadedAreaSquareMeters, sample.shearModulusPascals, forceNewtons,
    });
    if (!elasticResponse || !std::isfinite(displacementMeters)) {
        return std::nullopt;
    }
    return ElastoplasticShearReadings{
        displacementMeters, elasticResponse->shearStressPascals, forceNewtons,
        elasticResponse->elasticEnergyJoules, limit->displacementMeters,
    };
}

} // namespace derivean::simulation::elastoplasticShear
