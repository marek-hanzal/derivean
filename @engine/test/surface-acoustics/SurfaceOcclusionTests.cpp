#include "surface-acoustics/SurfaceAcousticsAndAudioTests.hpp"

#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-occlusion/fn/EvaluateSurfaceOcclusionProbe.hpp"
#include "surface-occlusion/fn/ResolvePrevailingChartWind.hpp"
#include "surface-occlusion/fn/TraceSignedDistanceRay.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <memory>

namespace derivean::engine::test {
namespace {

using namespace surfaceOcclusion;
using namespace surfaceExplorer;

[[nodiscard]] double evaluateFlatGroundSignedDistance(const void* /*context*/, glm::dvec3 pointMeters) noexcept {
    return pointMeters.y;
}

// Flat ground at y = 0 plus a tall solid windbreak wall spanning x in [-4.5, -2.5], y in [0, 14], z in [-14, +14].
[[nodiscard]] double evaluateWindbreakWallSignedDistance(const void* /*context*/, glm::dvec3 pointMeters) noexcept {
    const double groundDistance = pointMeters.y;
    const glm::dvec3 wallCenter{-3.5, 7.0, 0.0};
    const glm::dvec3 wallHalfExtents{1.0, 7.0, 14.0};
    const glm::dvec3 offset = glm::abs(pointMeters - wallCenter) - wallHalfExtents;
    const double outsideDistance = glm::length(glm::max(offset, glm::dvec3{0.0}));
    const double insideDistance = std::min(std::max({offset.x, offset.y, offset.z}), 0.0);
    return std::min(groundDistance, outsideDistance + insideDistance);
}

// Flat ground at y = 0 plus an overhanging roof slab at y in [3.2, 5.2], x in [-8, +8], z in [-8, +8].
[[nodiscard]] double evaluateOverhangRoofSignedDistance(const void* /*context*/, glm::dvec3 pointMeters) noexcept {
    const double groundDistance = pointMeters.y;
    const glm::dvec3 roofCenter{0.0, 4.2, 0.0};
    const glm::dvec3 roofHalfExtents{8.0, 1.0, 8.0};
    const glm::dvec3 offset = glm::abs(pointMeters - roofCenter) - roofHalfExtents;
    const double outsideDistance = glm::length(glm::max(offset, glm::dvec3{0.0}));
    const double insideDistance = std::min(std::max({offset.x, offset.y, offset.z}), 0.0);
    return std::min(groundDistance, outsideDistance + insideDistance);
}

// Enclosed spherical cavity of radius 8.0 m centered at (0, 4, 0) (positive air inside, negative solid outside).
[[nodiscard]] double evaluateEnclosedSphereCavitySignedDistance(const void* /*context*/,
                                                                glm::dvec3 pointMeters) noexcept {
    return 8.0 - glm::length(pointMeters - glm::dvec3{0.0, 4.0, 0.0});
}

[[nodiscard]] std::shared_ptr<LocalSignedDistanceCollisionField> buildBinary16OverhangBubbleField() {
    auto field = std::make_shared<LocalSignedDistanceCollisionField>();
    field->originChartMeters = {-12.0, -4.0, -12.0};
    field->chartUp = {0.0, 1.0, 0.0};
    field->chartEast = {1.0, 0.0, 0.0};
    field->planetRadiusMeters = 6'371'000.0;
    field->voxelSpacingMeters = localCollisionFieldVoxelSpacingMeters;
    field->samplesX = localCollisionFieldSamplesX;
    field->samplesY = localCollisionFieldSamplesY;
    field->samplesZ = localCollisionFieldSamplesZ;
    field->fieldRevision = 1U;
    field->signedDistanceHalfValues.resize(localCollisionFieldTotalSampleCount);

    for (std::uint32_t indexZ = 0U; indexZ < field->samplesZ; ++indexZ) {
        const double southMeters = field->originChartMeters.z + static_cast<double>(indexZ) * field->voxelSpacingMeters;
        for (std::uint32_t indexY = 0U; indexY < field->samplesY; ++indexY) {
            const double elevationMeters =
                field->originChartMeters.y + static_cast<double>(indexY) * field->voxelSpacingMeters;
            for (std::uint32_t indexX = 0U; indexX < field->samplesX; ++indexX) {
                const double eastMeters =
                    field->originChartMeters.x + static_cast<double>(indexX) * field->voxelSpacingMeters;
                const double signedDistance =
                    evaluateOverhangRoofSignedDistance(nullptr, {eastMeters, elevationMeters, southMeters});
                const std::size_t flatIndex =
                    (static_cast<std::size_t>(indexZ) * field->samplesY + indexY) * field->samplesX + indexX;
                field->signedDistanceHalfValues[flatIndex] = encodeFloatToBinary16(static_cast<float>(signedDistance));
            }
        }
    }
    field->valid = true;
    return field;
}

} // namespace

bool checkSurfaceOcclusion() {
    const glm::dvec3 windEastMetersPerSecond{14.0, 0.0, 0.0};
    const glm::dvec3 forwardNorthUnit{0.0, 0.0, -1.0};

    // 1. Open flat ridge: full wind exposure, open sky, zero enclosure.
    SignedDistanceFieldQuery openQuery{};
    openQuery.customSignedDistanceEvaluator = &evaluateFlatGroundSignedDistance;
    const SurfaceOcclusionProbeResult openResult =
        evaluateSurfaceOcclusionProbe(openQuery, {0.0, 1.65, 0.0}, forwardNorthUnit, windEastMetersPerSecond);
    if (openResult.upwindWindExposureFraction < 0.98 || openResult.overheadSkyExposureFraction < 0.98 ||
        openResult.precipitationExposureFraction < 0.98 || openResult.enclosureFraction > 0.02 ||
        std::abs(openResult.shelteredWindSpeedMetersPerSecond - 14.0) > 0.2) {
        std::fprintf(stderr,
                     "[FAIL] SurfaceOcclusion open ridge mismatch (windExp=%.3f skyExp=%.3f enc=%.3f speed=%.2f)\n",
                     openResult.upwindWindExposureFraction, openResult.overheadSkyExposureFraction,
                     openResult.enclosureFraction, openResult.shelteredWindSpeedMetersPerSecond);
        return false;
    }

    // 2. Leeward wind shadow behind solid wall at x = -2.5 m with wind blowing along +X: sheltered wind drops strongly.
    SignedDistanceFieldQuery wallQuery{};
    wallQuery.customSignedDistanceEvaluator = &evaluateWindbreakWallSignedDistance;
    const SurfaceOcclusionProbeResult leewardResult =
        evaluateSurfaceOcclusionProbe(wallQuery, {0.0, 1.65, 0.0}, forwardNorthUnit, windEastMetersPerSecond);
    const SurfaceOcclusionProbeResult windwardResult =
        evaluateSurfaceOcclusionProbe(wallQuery, {-8.0, 1.65, 0.0}, forwardNorthUnit, windEastMetersPerSecond);
    if (leewardResult.upwindWindExposureFraction > 0.35 ||
        leewardResult.shelteredWindSpeedMetersPerSecond >= 0.40 * windwardResult.shelteredWindSpeedMetersPerSecond ||
        windwardResult.upwindWindExposureFraction < 0.95) {
        std::fprintf(stderr,
                     "[FAIL] SurfaceOcclusion windbreak shadow mismatch (leeExp=%.3f leeSpeed=%.2f windwardExp=%.3f)\n",
                     leewardResult.upwindWindExposureFraction, leewardResult.shelteredWindSpeedMetersPerSecond,
                     windwardResult.upwindWindExposureFraction);
        return false;
    }

    // 3. Dry shelter beneath 3D overhang slab (y = 3.2 m roof) vs exposed exterior windward of slab (x = -10.5 m).
    SignedDistanceFieldQuery overhangQuery{};
    overhangQuery.customSignedDistanceEvaluator = &evaluateOverhangRoofSignedDistance;
    const SurfaceOcclusionProbeResult underOverhang =
        evaluateSurfaceOcclusionProbe(overhangQuery, {0.0, 1.65, 0.0}, forwardNorthUnit, windEastMetersPerSecond);
    const SurfaceOcclusionProbeResult outsideOverhang =
        evaluateSurfaceOcclusionProbe(overhangQuery, {-10.5, 1.65, 0.0}, forwardNorthUnit, windEastMetersPerSecond);
    if (underOverhang.overheadSkyExposureFraction > 0.22 || underOverhang.precipitationExposureFraction > 0.22 ||
        outsideOverhang.overheadSkyExposureFraction < 0.95 || outsideOverhang.precipitationExposureFraction < 0.95) {
        std::fprintf(stderr,
                     "[FAIL] SurfaceOcclusion overhang dry-shelter mismatch (underSky=%.3f underPrecip=%.3f "
                     "outSky=%.3f)\n",
                     underOverhang.overheadSkyExposureFraction, underOverhang.precipitationExposureFraction,
                     outsideOverhang.overheadSkyExposureFraction);
        return false;
    }

    // 4. Enclosed cavity: sky openness drops near zero and enclosure rises sharply.
    SignedDistanceFieldQuery enclosedQuery{};
    enclosedQuery.customSignedDistanceEvaluator = &evaluateEnclosedSphereCavitySignedDistance;
    const SurfaceOcclusionProbeResult enclosedResult =
        evaluateSurfaceOcclusionProbe(enclosedQuery, {0.0, 4.0, 0.0}, forwardNorthUnit, windEastMetersPerSecond);
    if (enclosedResult.enclosureFraction < 0.50 || enclosedResult.skyOpennessFraction > 0.50 ||
        enclosedResult.upwindWindExposureFraction > 0.55) {
        std::fprintf(stderr, "[FAIL] SurfaceOcclusion enclosed cavity mismatch (enc=%.3f sky=%.3f windExp=%.3f)\n",
                     enclosedResult.enclosureFraction, enclosedResult.skyOpennessFraction,
                     enclosedResult.upwindWindExposureFraction);
        return false;
    }

    // 5. Binary16 trilinear LocalSignedDistanceCollisionField parity under overhang roof.
    const auto binary16Field = buildBinary16OverhangBubbleField();
    SignedDistanceFieldQuery bubbleQuery{};
    bubbleQuery.localSignedDistanceField = binary16Field.get();
    bubbleQuery.referenceGroundElevationMeters = 0.0;
    bubbleQuery.hasReferenceGroundPlane = true;
    bubbleQuery.allowFarFieldReliefContinuation = false;
    const SurfaceOcclusionProbeResult bubbleUnder =
        evaluateSurfaceOcclusionProbe(bubbleQuery, {0.0, 1.65, 0.0}, forwardNorthUnit, windEastMetersPerSecond);
    const SurfaceOcclusionProbeResult bubbleOutside =
        evaluateSurfaceOcclusionProbe(bubbleQuery, {10.0, 1.65, 0.0}, forwardNorthUnit, windEastMetersPerSecond);
    if (bubbleUnder.overheadSkyExposureFraction > 0.25 || bubbleOutside.overheadSkyExposureFraction < 0.90) {
        std::fprintf(stderr, "[FAIL] SurfaceOcclusion binary16 bubble overhang mismatch (under=%.3f outside=%.3f)\n",
                     bubbleUnder.overheadSkyExposureFraction, bubbleOutside.overheadSkyExposureFraction);
        return false;
    }

    // 6. Airless body prevailing wind resolves strictly to zero, while 1 bar yields finite non-zero planetary wind.
    const SurfaceExplorer explorer = placeSurfaceExplorer({0.6, 0.5, 0.6244998});
    const glm::dvec3 vacuumWind = resolvePrevailingChartWindMetersPerSecond(explorer, nullptr, 6'371'000.0, 0.0, 42U);
    const glm::dvec3 atmosphereWind =
        resolvePrevailingChartWindMetersPerSecond(explorer, nullptr, 6'371'000.0, 1.0, 42U);
    if (glm::length(vacuumWind) > 1.0e-9 || !(glm::length(atmosphereWind) > 0.1)) {
        std::fprintf(stderr, "[FAIL] SurfaceOcclusion prevailing wind pressure gating (vacuum=%.4f atm=%.4f)\n",
                     glm::length(vacuumWind), glm::length(atmosphereWind));
        return false;
    }

    std::printf("[surface-occlusion] PASS openWind=%.2fm/s leeWind=%.2fm/s(exp=%.2f) underOverhangDry=%.2f "
                "enclosed=%.2f\n",
                openResult.shelteredWindSpeedMetersPerSecond, leewardResult.shelteredWindSpeedMetersPerSecond,
                leewardResult.upwindWindExposureFraction, underOverhang.precipitationExposureFraction,
                enclosedResult.enclosureFraction);
    return true;
}

} // namespace derivean::engine::test
