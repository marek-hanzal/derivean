#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"

#include "planet-surface-bond/constant/SurfaceLidBondGeometry.hpp"
#include "planet-surface-drop/constant/SurfaceDropFixture.hpp"
#include "post-impact-ledge/fn/EvaluatePostImpactLedge.hpp"
#include "post-impact-planet/fn/EvaluatePostImpactPlanetCooling.hpp"
#include "surface-strip-fixture/constant/SurfaceStripFixtureDimensions.hpp"

#include <algorithm>

namespace derivean::application {

std::optional<SurfaceCoolingReadings> evaluateSurfaceCooling(SurfaceCoolingRequest request) {
    using namespace simulation::postImpact;
    const auto patch = evaluatePostImpactPatch(request.seconds, request.centerConvection, coolingSamplesPerDoubling, surfaceLidBondGeometry);
    if (!patch) return std::nullopt;
    const auto& singleBond = patch->centerLidBond;
    const auto ledge = evaluatePostImpactLedge(singleBond.contact.has_value(), singleBond.fractureAgeSeconds, request.seconds,
        surfaceDropVoxelMassKilograms, surfaceDropClearanceMeters, surfaceGravityMetersPerSecondSquared);
    const auto& supports = patch->centerStripSupports;
    std::optional<double> releaseAge;
    if (supports && supports->failureAgeSeconds[0] && supports->failureAgeSeconds[1]) {
        releaseAge = std::max(*supports->failureAgeSeconds[0], *supports->failureAgeSeconds[1]);
    }
    constexpr double stripMass = engine::surfaceExplorer::surfaceStripLengthCells *
        engine::surfaceExplorer::surfaceStripWidthCells * surfaceDropVoxelMassKilograms;
    const auto strip = evaluatePostImpactLedge(supports.has_value(), releaseAge, request.seconds,
        stripMass, surfaceDropClearanceMeters, surfaceGravityMetersPerSecondSquared);
    if (!ledge || !strip) return std::nullopt;
    const auto& center = patch->columns[postImpactPatchCenterIndex];
    double referenceTemperature = center.surfaceTemperatureKelvin;
    double referenceVolumeChange = center.volumeChangeCubicMetersPerSquareMeter;
    if (request.centerConvection == MantleConvection::Disabled && request.seconds > 0.0) {
        const auto reference = evaluatePostImpactCooling(request.seconds);
        if (!reference) return std::nullopt;
        referenceTemperature = reference->surfaceTemperatureKelvin;
        referenceVolumeChange = reference->volumeChangeCubicMetersPerSquareMeter;
    }
    const auto planet = request.includePlanetCooling ? evaluatePostImpactPlanetCooling(request.seconds) : std::nullopt;
    if (request.includePlanetCooling && !planet) return std::nullopt;
    return SurfaceCoolingReadings{referenceTemperature, *patch, request.centerConvection, referenceVolumeChange, *ledge, *strip, planet};
}

} // namespace derivean::application
