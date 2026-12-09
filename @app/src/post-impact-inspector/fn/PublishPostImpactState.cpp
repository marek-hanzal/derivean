#include "ui/service/DiagnosticHud.hpp"

#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "post-impact-initial-state/fn/SamplePostImpactState.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"

#include <array>
#include <string>

namespace derivean::application::ui {

bool DiagnosticHud::publishPostImpactState() {
    using namespace simulation::postImpact;
    if (document_ == nullptr) {
        return false;
    }

    constexpr double mantleDepthMeters = surfaceRadiusMeters - coreRadiusMeters;
    constexpr std::array depthsMeters{0.0, 0.5 * mantleDepthMeters, mantleDepthMeters, surfaceRadiusMeters};
    constexpr std::array prefixes{"post-impact-surface", "post-impact-middle-mantle", "post-impact-core-boundary", "post-impact-center"};
    for (std::size_t sampleIndex = 0; sampleIndex < depthsMeters.size(); ++sampleIndex) {
        const double depth = depthsMeters[sampleIndex];
        const auto sample = samplePostImpactState(depth);
        if (!sample) {
            return false;
        }
        const std::string prefix = prefixes[sampleIndex];
        setDocumentElementNumber(*document_, (prefix + "-depth").c_str(), "%.1f km", depth / 1000.0);
        setDocumentElementNumber(*document_, (prefix + "-temperature").c_str(), "%.0f K", sample->temperatureKelvin);
        setDocumentElementNumber(*document_, (prefix + "-pressure").c_str(), "%.1f GPa", sample->pressurePascals / 1e9);
    }

    const auto mantle = samplePostImpactState(0.0);
    const auto core = samplePostImpactState(surfaceRadiusMeters);
    if (!mantle || !core) {
        return false;
    }
    setDocumentElementNumber(*document_, "post-impact-radius", "%.0f km", surfaceRadiusMeters / 1000.0);
    setDocumentElementNumber(*document_, "post-impact-total-mass", "%.4e kg", totalMassKilograms);
    setDocumentElementNumber(*document_, "post-impact-core-radius", "%.0f km", coreRadiusMeters / 1000.0);
    setDocumentElementNumber(*document_, "post-impact-core-mass", "%.4e kg", coreMassKilograms);
    setDocumentElementNumber(*document_, "post-impact-core-melt", "%.0f%%", 100.0 * core->liquidVolumeFraction);
    setDocumentElementNumber(*document_, "post-impact-mantle-mass", "%.4e kg", mantleMassKilograms);
    setDocumentElementNumber(*document_, "post-impact-mantle-melt", "%.0f%%", 100.0 * mantle->liquidVolumeFraction);
    setDocumentElementNumber(*document_, "post-impact-mantle-metal", "%.0f%%", 100.0 * mantle->metallicIronMassFraction);
    return true;
}

} // namespace derivean::application::ui
