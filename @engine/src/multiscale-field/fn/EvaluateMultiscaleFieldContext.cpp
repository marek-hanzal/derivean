#include "multiscale-field/fn/EvaluateMultiscaleFieldContext.hpp"

#include "multiscale-field/fn/EvaluateMesoField.hpp"
#include "multiscale-field/fn/EvaluateRegionalField.hpp"
#include "multiscale-field/fn/EvaluateSiteField.hpp"

namespace derivean::engine::multiscaleField {

MultiscaleFieldContext evaluateMultiscaleFieldContext(const PlanetaryTruthSample& planetaryTruthSample,
                                                      const core::Vector3Double& surfacePointMeters,
                                                      std::uint64_t planetSeed) noexcept {
    const RegionalFieldSample regional = evaluateRegionalField(planetaryTruthSample, surfacePointMeters, planetSeed);
    const MesoFieldSample meso = evaluateMesoField(planetaryTruthSample, regional, surfacePointMeters, planetSeed);
    const SiteFieldSample site =
        evaluateSiteField(planetaryTruthSample, regional, meso, surfacePointMeters, planetSeed);
    return MultiscaleFieldContext{
        .regional = regional,
        .meso = meso,
        .site = site,
    };
}

} // namespace derivean::engine::multiscaleField
