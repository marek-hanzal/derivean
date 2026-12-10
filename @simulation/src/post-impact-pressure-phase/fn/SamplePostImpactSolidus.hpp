#pragma once

#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "post-impact-pressure-phase/fn/ReadPostImpactSilicatePhase.hpp"

#include <algorithm>
#include <cmath>
#include <span>

namespace derivean::simulation::postImpact {

[[nodiscard]] inline double samplePostImpactSolidusKelvin(
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells, double depthMeters) noexcept {
    if (shells.empty()) {
        return phaseChange::dryPeridotitePhaseChange.solidusKelvin;
    }
    const auto inner = std::ranges::lower_bound(shells, depthMeters, {},
                                                &mixtureRadialCooling::MixtureCoolingShell::midpointDepthMeters);
    if (inner == shells.begin()) {
        return readPostImpactSilicatePhase(*inner).solidusKelvin;
    }
    const auto& outer = *(inner - 1);
    const double outerSolidus = readPostImpactSilicatePhase(outer).solidusKelvin;
    if (inner == shells.end() || inner->midpointDepthMeters >= surfaceRadiusMeters - coreRadiusMeters) {
        return outerSolidus;
    }
    const double progress =
        (depthMeters - outer.midpointDepthMeters) / (inner->midpointDepthMeters - outer.midpointDepthMeters);
    return std::lerp(outerSolidus, readPostImpactSilicatePhase(*inner).solidusKelvin, progress);
}

} // namespace derivean::simulation::postImpact
