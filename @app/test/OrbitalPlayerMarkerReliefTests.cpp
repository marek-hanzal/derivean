#include "OrbitalPlayerMarkerReliefTests.hpp"

#include "OrbitalFrameCapture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "math/type/Vector3Double.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/service/WorldRenderer.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <optional>
#include <span>

namespace derivean::application::test {

bool verifyOrbitalPlayerMarkerOnRenderedRelief(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation::math;
    constexpr int resolution = 512;
    constexpr double cameraDistance = 26.0;
    constexpr double flatRadius = 10.0;
    constexpr double peakRadius = 10.30;
    constexpr double maximumReliefElevationMeters = 10000.0;
    auto world = engine::world::createInitialSimulationWorld(42ULL);
    world.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
    world.cameraState.orbitalUnlitEnabled = true;
    world.cameraState.orbitalDistanceUnits = static_cast<float>(cameraDistance);
    world.cameraState.orbitalAzimuthRadians = 0.0f;
    world.cameraState.orbitalElevationRadians = 0.0f;
    world.cameraState.surfaceYawRadians = 0.0f;
    const auto atLongitude = [](double longitudeDegrees) {
        return simulation::sphere::computeDirectionFromGeographicDegrees(0.0, longitudeDegrees);
    };
    const auto peakCell = simulation::sphere::locateVoronoiCell(world.planetGrid, atLongitude(72.0));
    const auto ridgeCell = simulation::sphere::locateVoronoiCell(world.planetGrid, atLongitude(-49.0));
    const auto narrowRidgeCell = simulation::sphere::locateVoronoiCell(world.planetGrid, atLongitude(49.0));
    const auto peakDirection = world.planetGrid.cellDirections[peakCell];
    const auto ridgeDirection = world.planetGrid.cellDirections[ridgeCell];

    // Seed a cold globe with an isolated summit at the limb and separate broad and narrow ridges.
    auto& planet = world.initialPlanetState;
    const double referenceDepthMeters = world.planetConfiguration.referenceFluidDepthMeters;
    for (std::size_t cellIndex = 0U; cellIndex < planet.temperatureKelvin.size(); ++cellIndex) {
        const bool atRidge = computeDotProduct(world.planetGrid.cellDirections[cellIndex], ridgeDirection) > 0.9994;
        planet.bedrockElevationMeters[cellIndex] =
            (cellIndex == peakCell || cellIndex == narrowRidgeCell || atRidge) ? maximumReliefElevationMeters : 0.0;
        planet.fluidDepthMeters[cellIndex] = referenceDepthMeters;
        planet.temperatureKelvin[cellIndex] = 300.0;
        planet.depthTemperatureProduct[cellIndex] = referenceDepthMeters * 300.0;
        planet.solidFraction[cellIndex] = 1.0;
        planet.cellMaterialIdentifiers[cellIndex] = simulation::material::MaterialIdentifier::Granite;
    }
    world.currentPlanetState = planet;
    render::simulation::GpuSimulationEngine simulation;
    render::world::WorldRenderer renderer;
    const OrbitalFrameCapture frame(graphicsDevice, resolution, resolution);
    if (!frame.isReady() || !simulation.initialize(graphicsDevice, world) || !renderer.initialize(graphicsDevice)) {
        std::fprintf(stderr, "[test-gpu] #287 globe setup failed: %s\n", SDL_GetError());
        return false;
    }

    const double focalLengthPixels = (resolution * 0.5) / std::tan(world.cameraState.verticalFieldOfViewRadians * 0.5);
    const double flatLimbPixels =
        focalLengthPixels * flatRadius / std::sqrt(cameraDistance * cameraDistance - flatRadius * flatRadius);
    const double peakEastPixels = -peakDirection.coordinateZ * peakRadius * focalLengthPixels /
        (cameraDistance - peakDirection.coordinateX * peakRadius);
    const double peakNorthPixels = peakDirection.coordinateY * peakRadius * focalLengthPixels /
        (cameraDistance - peakDirection.coordinateX * peakRadius);
    const double protrusionPixels = std::hypot(peakEastPixels, peakNorthPixels) - flatLimbPixels;
    const double smoothFacingUnits = cameraDistance * peakDirection.coordinateX;

    if (protrusionPixels < 3.0 || smoothFacingUnits >= flatRadius) {
        std::fprintf(stderr, "[test-gpu] #287 fixture did not put the peak beyond the smooth limb\n");
        return false;
    }

    // Continue the sight line through foreground relief to the reference sphere behind it.
    // The first sphere intersection would be visible without the raised terrain along that sight line.
    const Vector3Double eye{cameraDistance, 0.0, 0.0};
    const auto pointBehind = [&](const Vector3Double& foreground) -> std::optional<Vector3Double> {
        const auto sightLine = subtractVectors(foreground, eye);
        const double rayLengthSquared = computeDotProduct(sightLine, sightLine);
        const double projectedEye = computeDotProduct(eye, sightLine);
        const double discriminant = projectedEye * projectedEye -
            rayLengthSquared * (cameraDistance * cameraDistance - flatRadius * flatRadius);
        if (discriminant <= 0.0) {
            return std::nullopt;
        }
        const double sphereHit = (-projectedEye - std::sqrt(discriminant)) / rayLengthSquared;
        const auto hiddenDirection = normalizeVector(addVectors(eye, scaleVector(sightLine, sphereHit)));
        if (sphereHit <= 1.0 || cameraDistance * hiddenDirection.coordinateX <= flatRadius) {
            return std::nullopt;
        }
        return hiddenDirection;
    };
    const auto broadShadow = pointBehind(scaleVector(ridgeDirection, peakRadius));

    // This small front-facing face reproduced a leak even with the nearest covered texel.
    // Use a point strictly inside the face between the summit and the two half-height midpoints.
    constexpr std::size_t narrowRidgeTriangle = 74743U;
    constexpr double sideWeight = 0.28;
    constexpr double ridgeMidpointRadius = 10.16;
    const auto& grid = world.planetGrid;
    if (narrowRidgeTriangle >= grid.triangles.size()) {
        return false;
    }
    const auto& ridgeCorners = grid.triangles[narrowRidgeTriangle].vertexIndices;
    const auto narrowSummit = std::find(ridgeCorners.begin(), ridgeCorners.end(), narrowRidgeCell);
    if (narrowSummit == ridgeCorners.end()) {
        return false;
    }
    const auto summitCorner = static_cast<std::size_t>(narrowSummit - ridgeCorners.begin());
    const auto& narrowRidgeDirection = grid.cellDirections[narrowRidgeCell];
    const auto ridgeMidpoint = [&](std::size_t corner) {
        return scaleVector(
            normalizeVector(addVectors(narrowRidgeDirection, grid.cellDirections[ridgeCorners[corner]])),
            ridgeMidpointRadius
        );
    };
    const auto narrowRidgeFacePoint = addVectors(
        scaleVector(narrowRidgeDirection, peakRadius * (1.0 - 2.0 * sideWeight)),
        scaleVector(addVectors(ridgeMidpoint((summitCorner + 1U) % 3U), ridgeMidpoint((summitCorner + 2U) % 3U)), sideWeight)
    );
    const auto narrowShadow = pointBehind(narrowRidgeFacePoint);
    if (!broadShadow || !narrowShadow) {
        std::fprintf(stderr, "[test-gpu] #287 fixture did not place the low points behind the ridges\n");
        return false;
    }

    const auto captureAt = [&](const Vector3Double& direction, std::vector<std::uint8_t>& image, float displayPixelScale = 1.0f) {
        world.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(world.planetGrid, direction);
        return frame.capture(renderer, simulation, world, glm::vec3{1.0f, 0.0f, 0.0f}, displayPixelScale, image);
    };
    std::vector<std::uint8_t> reference;
    std::vector<std::uint8_t> image;
    if (!captureAt(atLongitude(155.0), reference) ||
        !captureAt(atLongitude(180.0), image)) {
        return false;
    }
    const bool farSideHidden = image == reference;
    if (!captureAt(*broadShadow, image)) {
        return false;
    }
    const bool ridgeOccludes = image == reference;
    if (!captureAt(*narrowShadow, image)) {
        return false;
    }
    const bool narrowRidgeOccludes = image == reference;
    if (!captureAt(peakDirection, image)) {
        return false;
    }
    const auto visibleMarkerPixels = [](std::span<const std::uint8_t> frame, std::span<const std::uint8_t> background) {
        unsigned changedPixels = 0U;
        for (std::size_t offset = 0; offset < frame.size(); offset += 4U) {
            if (std::abs(frame[offset] - background[offset]) + std::abs(frame[offset + 1U] - background[offset + 1U]) +
                std::abs(frame[offset + 2U] - background[offset + 2U]) >= 80) {
                ++changedPixels;
            }
        }
        return changedPixels;
    };
    const unsigned visiblePixels = visibleMarkerPixels(image, reference);
    const auto centerColumn = static_cast<int>(std::floor(resolution * 0.5 + peakEastPixels));
    const auto centerRow = static_cast<int>(std::floor(resolution * 0.5 - peakNorthPixels));
    const auto changeAt = [&](int row) {
        const auto offset = static_cast<std::size_t>(row * resolution + centerColumn) * 4U;
        return std::abs(image[offset] - reference[offset]) +
            std::abs(image[offset + 1U] - reference[offset + 1U]) +
            std::abs(image[offset + 2U] - reference[offset + 2U]);
    };
    const int northTip = changeAt(centerRow - 12);
    const int southNotch = changeAt(centerRow + 9);
    // A subpixel camera shift can move the same visible summit between raster sample centers.
    bool visibleAcrossPixelCenters = true;
    for (const float azimuthRadians : {-0.03f, -0.02f, -0.01f, 0.01f, 0.02f, 0.03f}) {
        world.cameraState.orbitalAzimuthRadians = azimuthRadians;
        if (!captureAt(atLongitude(155.0), reference) || !captureAt(peakDirection, image)) {
            return false;
        }
        const unsigned shiftedVisiblePixels = visibleMarkerPixels(image, reference);
        std::printf("[test-gpu] #287 azimuth %+.2f radians: visible=%u pixels\n", azimuthRadians, shiftedVisiblePixels);
        visibleAcrossPixelCenters &= shiftedVisiblePixels >= 210U;
    }
    const bool passed = farSideHidden && ridgeOccludes && narrowRidgeOccludes && visiblePixels >= 210U && northTip >= 80 && southNotch <= 12 &&
        visibleAcrossPixelCenters;
    std::printf(
        "[test-gpu] #287 peak %.2f px beyond smooth limb: visible=%u pixels, north=%d south=%d, "
        "broad ridge hides=%d, narrow ridge hides=%d, far side hidden=%d (%s)\n",
        protrusionPixels, visiblePixels, northTip, southNotch, ridgeOccludes, narrowRidgeOccludes, farSideHidden,
        passed ? "PASS" : "FAIL"
    );

    // At 15 globe units and a 62-degree field of view, the marker center moves
    // from about 1 pixel inside the viewport to 4 pixels above it. The tip faces the image.
    world.cameraState.orbitalAzimuthRadians = 0.0f;
    world.cameraState.orbitalDistanceUnits = 15.0f;
    world.cameraState.surfaceYawRadians = std::numbers::pi_v<float>;
    const auto atLatitude = [](double latitudeDegrees) {
        return simulation::sphere::computeDirectionFromGeographicDegrees(latitudeDegrees, 0.0);
    };
    if (!captureAt(atLongitude(180.0), reference)) {
        return false;
    }
    constexpr std::size_t topRowBytes = resolution * 4U;
    bool clipsAtViewport = true;
    for (const float displayPixelScale : {1.0f, 2.0f}) {
        if (!captureAt(atLatitude(19.5), image, displayPixelScale)) {
            return false;
        }
        const unsigned insidePixels = visibleMarkerPixels(image, reference);
        if (!captureAt(atLatitude(20.0), image, displayPixelScale)) {
            return false;
        }
        const unsigned clippedPixels = visibleMarkerPixels(image, reference);
        const unsigned topRowPixels = visibleMarkerPixels(
            std::span{image}.first(topRowBytes), std::span{reference}.first(topRowBytes)
        );
        if (!captureAt(atLatitude(26.0), image, displayPixelScale)) {
            return false;
        }
        const unsigned outsidePixels = visibleMarkerPixels(image, reference);
        const bool scaleClipsAtViewport =
            clippedPixels > 0U && clippedPixels < insidePixels && topRowPixels > 0U && outsidePixels == 0U;
        std::printf(
            "[test-gpu] #342 viewport at %.0fx: inside=%u clipped=%u top row=%u outside=%u pixels (%s)\n",
            displayPixelScale, insidePixels, clippedPixels, topRowPixels, outsidePixels, scaleClipsAtViewport ? "PASS" : "FAIL"
        );
        clipsAtViewport &= scaleClipsAtViewport;
    }
    return passed && clipsAtViewport;
}

} // namespace derivean::application::test
