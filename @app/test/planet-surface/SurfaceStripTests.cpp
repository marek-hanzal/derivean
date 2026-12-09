#include "GpuContractTests.hpp"

#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"
#include "planet-surface-drop/constant/SurfaceDropFixture.hpp"
#include "planet-surface-strip/fn/PlaceSurfaceStrip.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "surface-strip-mesh/fn/BuildSurfaceStripFaces.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::application::test {

bool verifySurfaceStrip() {
    using namespace simulation::postImpact;
    using namespace engine::surfaceExplorer;
    constexpr double daySeconds = 86400.0;
    const auto sample = [](double seconds) { return evaluateSurfaceCooling({{seconds}, MantleConvection::Disabled}); };
    constexpr double secondsPerMinute = 60.0;
    for (double minutes : {1005.0, 1020.0}) {
        const auto firstSolid = sample(minutes * secondsPerMinute);
        if (!firstSolid || !firstSolid->patch.centerLidBond.contact || !firstSolid->patch.centerStripSupports ||
            firstSolid->patch.centerStripSupports->failureAgeSeconds[0] ||
            firstSolid->patch.centerStripSupports->failureAgeSeconds[1] || !firstSolid->strip.solid) return false;
    }
    const auto intact = sample(13.0 * daySeconds);
    const auto oneSupport = sample(14.0 * daySeconds);
    const auto jumped = sample(24.0 * daySeconds);
    if (!intact || !oneSupport || !jumped || !intact->patch.centerStripSupports || !oneSupport->patch.centerStripSupports ||
        !jumped->patch.centerStripSupports || !jumped->strip.fall) return false;
    const auto& supports = *jumped->patch.centerStripSupports;
    if (!supports.failureAgeSeconds[0] || !supports.failureAgeSeconds[1]) return false;
    const double release = *supports.failureAgeSeconds[1];
    const auto justBefore = sample(release - 0.5);
    const auto justAfter = sample(release + 0.5);
    if (!justBefore || !justBefore->patch.centerStripSupports || !justAfter || !justAfter->patch.centerStripSupports || !justAfter->strip.fall) return false;
    const auto& later = *justAfter->patch.centerStripSupports;
    const auto& held = *oneSupport->patch.centerStripSupports;
    const bool stagedFracture = !intact->patch.centerStripSupports->failureAgeSeconds[0] &&
        held.failureAgeSeconds[0] && !held.failureAgeSeconds[1] && !oneSupport->strip.fall &&
        held.supportForceNewtons[0] == 0.0 && held.supportForceNewtons[1] > intact->patch.centerStripSupports->supportForceNewtons[1] &&
        !justBefore->patch.centerStripSupports->failureAgeSeconds[1] && !justBefore->strip.fall &&
        later.failureAgeSeconds[1] && std::abs(*later.failureAgeSeconds[1] - release) < 1e-7 && justAfter->strip.fall->landed;

    constexpr double radius = surfaceRadiusMeters;
    const auto flat = makeSurfaceVoxelColumn(0.0, radius);
    SurfaceRelief relief{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, snapSurfaceFootprintWidthCells(200.0), flat, {}};
    relief.columns.fill(flat);
    placeSurfaceStrip(oneSupport->strip, relief);
    if (!relief.stripPlacement) return false;
    const auto cells = relief.stripPlacement->firstStripCell;
    const auto [shortSupport, longSupport, heldBox] = buildSurfaceStripBoxes(*relief.stripPlacement, 0.0);
    const auto sampleElevation = [&](glm::ivec2 cell) {
        const auto center = readSurfaceVoxelCellCenterMeters(cell);
        return sampleSurfaceReliefElevationMeters(relief, {center.x / radius, 1.0, center.y / radius}, radius);
    };
    std::array<render::world::SurfaceVoxelFace, render::world::maximumSurfaceStripFaces> faces{};
    const bool staysRaised = heldBox.lowerElevationMeters == surfaceDropClearanceMeters &&
        sampleElevation(cells) == 2.0 * surfaceDropClearanceMeters &&
        render::world::buildSurfaceStripFaces(relief, faces) == 16;
    placeSurfaceStrip(jumped->strip, relief);
    const auto [shortAfter, longAfter, landedBox] = buildSurfaceStripBoxes(*relief.stripPlacement, 0.0);
    const bool landsAsOne = landedBox.minimumMeters == heldBox.minimumMeters && landedBox.maximumMeters == heldBox.maximumMeters &&
        landedBox.lowerElevationMeters == 0.0 && landedBox.upperElevationMeters == surfaceDropClearanceMeters &&
        sampleElevation(cells) == surfaceDropClearanceMeters && sampleElevation(cells + glm::ivec2{1, 1}) == surfaceDropClearanceMeters &&
        sampleElevation(cells - glm::ivec2{1, 0}) == shortSupport.upperElevationMeters &&
        shortAfter.upperElevationMeters == shortSupport.upperElevationMeters && longAfter.upperElevationMeters == longSupport.upperElevationMeters &&
        render::world::buildSurfaceStripFaces(relief, faces) == 15 && faces[10].elevationsAndMaterial.x == surfaceDropClearanceMeters;
    constexpr double expectedImpact = 4.0 * surfaceDropVoxelMassKilograms * surfaceGravityMetersPerSecondSquared * surfaceDropClearanceMeters;
    const bool energyCloses = std::abs(supports.fractureWorkJoules - 0.039375) < 1e-12 && supports.elasticEnergyJoules == 0.0 &&
        supports.releasedMechanicalEnergyJoules == 0.0 && jumped->strip.fall->landed &&
        jumped->strip.fall->impactHeatJoules == expectedImpact && justAfter->strip.fall->impactHeatJoules == expectedImpact;
    std::printf("[surface-strip] staged=%d held=%d landed=%d energy=%d | first %.6f d last %.6f d, impact %.6f J\n",
        stagedFracture, staysRaised, landsAsOne, energyCloses, *supports.failureAgeSeconds[0] / daySeconds, release / daySeconds, expectedImpact);
    return stagedFracture && staysRaised && landsAsOne && energyCloses;
}

} // namespace derivean::application::test
