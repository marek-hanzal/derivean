#include "thermoelastic-strip/fn/EvaluateThermoelasticStrip.hpp"

#include <algorithm>
#include <numeric>

namespace derivean::simulation::thermoelasticStrip {

ThermoelasticStripResponse evaluateThermoelasticStrip(std::span<const ThermalStrainSample> samples,
                                                      double youngModulusPascals) noexcept {
    if (samples.size() < 2) {
        return {};
    }
    const double thicknessMeters = samples.back().depthMeters - samples.front().depthMeters;
    if (thicknessMeters <= 0.0) {
        return {};
    }
    const double middleDepth = std::midpoint(samples.front().depthMeters, samples.back().depthMeters);
    const auto sectionCoordinate = [&](double depth) {
        return (depth - middleDepth) / thicknessMeters;
    };

    double mean = 0.0;
    double firstMoment = 0.0;
    for (std::size_t sample = 1; sample < samples.size(); ++sample) {
        const auto& outer = samples[sample - 1];
        const auto& inner = samples[sample];
        const double segment = (inner.depthMeters - outer.depthMeters) / thicknessMeters;
        const double segmentMean = std::midpoint(outer.stressFreeStrain, inner.stressFreeStrain);
        const double segmentCenter = sectionCoordinate(std::midpoint(outer.depthMeters, inner.depthMeters));
        mean += segment * segmentMean;
        // Exact integral of position times strain over the linear segment.
        firstMoment += segment * (segmentCenter * segmentMean +
                                  segment * (inner.stressFreeStrain - outer.stressFreeStrain) / 12.0);
    }
    // Zero axial force and bending moment project the free strain onto 1 and
    // the normalized centered depth. The section second moment is 1/12.
    const double slope = 12.0 * firstMoment;
    const auto elasticStrain = [&](const ThermalStrainSample& sample) {
        return mean + slope * sectionCoordinate(sample.depthMeters) - sample.stressFreeStrain;
    };
    double peakStrain = 0.0;
    double strainSquaredIntegralMeters = 0.0;
    double outerStrain = elasticStrain(samples.front());
    for (std::size_t sample = 1; sample < samples.size(); ++sample) {
        const double innerStrain = elasticStrain(samples[sample]);
        peakStrain = std::max({peakStrain, outerStrain, innerStrain});
        const double segmentMeters = samples[sample].depthMeters - samples[sample - 1].depthMeters;
        const double meanStrain = std::midpoint(outerStrain, innerStrain);
        const double strainDifference = innerStrain - outerStrain;
        strainSquaredIntegralMeters +=
            segmentMeters * (meanStrain * meanStrain + strainDifference * strainDifference / 12.0);
        outerStrain = innerStrain;
    }
    const double freeEnergy = 0.5 * youngModulusPascals * strainSquaredIntegralMeters;
    const double restraintEnergy = 0.5 * youngModulusPascals * thicknessMeters * mean * mean;
    return {mean,       slope / thicknessMeters,     youngModulusPascals * peakStrain,
            freeEnergy, -youngModulusPascals * mean, freeEnergy + restraintEnergy};
}

} // namespace derivean::simulation::thermoelasticStrip
