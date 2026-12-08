#include "CrustAgeOverlayContractTests.hpp"

#include "OrbitalFrameCapture.hpp"
#include "globe/fn/RaycastPlanetGlobe.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/service/WorldRenderer.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::application::test {
namespace {

using PixelColor = std::array<int, 3>;

int maximumChannelDifference(const PixelColor& first, const PixelColor& second) {
    return std::max({
        std::abs(first[0] - second[0]), std::abs(first[1] - second[1]), std::abs(first[2] - second[2]),
    });
}

} // namespace

bool verifyCrustAgeOverlay(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr std::uint32_t imageWidth = 1280U;
    constexpr std::uint32_t imageHeight = 720U;
    constexpr double secondsPerJulianYear = 365.25 * 86400.0;
    constexpr double oldAgeSeconds = 1000.0 * secondsPerJulianYear;
    constexpr double centroidAgeSeconds = oldAgeSeconds / 3.0;

    auto world = engine::world::createInitialSimulationWorld(42ULL);
    world.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
    world.isSimulationPaused = true;
    world.latestPlanetDiagnostics.maximumCrustAgeSeconds = oldAgeSeconds;
    auto& camera = world.cameraState;
    camera.orbitalDiagnosticOverlayMode = engine::camera::OrbitalDiagnosticOverlayMode::CrustAge;
    camera.orbitalFlatZoom = 8.0f;
    camera.orbitalDistanceUnits = 12.0f;

    // Center on a triangle well inside a 30-degree map grid square, away from the player marker.
    const auto chartInterior = simulation::sphere::computeDirectionFromGeographicDegrees(15.0, 105.0);
    const auto location = simulation::sphere::locateDelaunayBarycentric(world.planetGrid, chartInterior);
    const auto& triangle = world.planetGrid.triangles[location.triangleIndex];
    const auto& centroid = triangle.centroidDirection;
    camera.orbitalAzimuthRadians = static_cast<float>(std::atan2(centroid.coordinateZ, centroid.coordinateX));
    camera.orbitalElevationRadians = static_cast<float>(std::asin(centroid.coordinateY));

    double longitudeSum = 0.0;
    double latitudeSum = 0.0;
    for (const auto cellIndex : triangle.vertexIndices) {
        const auto& direction = world.planetGrid.cellDirections[cellIndex];
        longitudeSum += std::atan2(-direction.coordinateZ, direction.coordinateX);
        latitudeSum += std::asin(direction.coordinateY);
    }
    const auto mapScale = engine::globe::computeOrbitalFlatMapScale(
        static_cast<float>(imageWidth) / imageHeight, camera.orbitalFlatZoom
    );
    // Aim the center pixel at the chart centroid, accounting for its half-pixel offset from the view center.
    camera.orbitalFlatCenterLonRadians = static_cast<float>(
        longitudeSum / 3.0 - std::numbers::pi / (imageWidth * mapScale.x)
    );
    camera.orbitalFlatCenterLatRadians = static_cast<float>(
        latitudeSum / 3.0 + std::numbers::pi / (2.0 * imageHeight * mapScale.y)
    );

    auto& initialPlanet = world.initialPlanetState;
    std::ranges::fill(initialPlanet.bedrockElevationMeters, 0.0);
    std::ranges::fill(initialPlanet.fluidDepthMeters, world.planetConfiguration.referenceFluidDepthMeters);

    const OrbitalFrameCapture frame(graphicsDevice, imageWidth, imageHeight);
    render::world::WorldRenderer renderer;
    if (!frame.isReady() || !renderer.initialize(graphicsDevice)) {
        std::fprintf(stderr, "[test-gpu] #327 renderer setup failed: %s\n", SDL_GetError());
        return false;
    }

    struct ProjectionSample {
        PixelColor center;
        PixelColor nearby;
    };
    const auto captureBothProjections = [&](std::array<ProjectionSample, 2>& samples) {
        render::simulation::GpuSimulationEngine simulation;
        if (!simulation.initialize(graphicsDevice, world)) {
            return false;
        }
        std::vector<std::uint8_t> image;
        for (std::size_t projection = 0; projection < samples.size(); ++projection) {
            camera.orbitalFlatMapEnabled = projection == 1;
            if (!frame.capture(renderer, simulation, world, glm::vec3{0.0f, 1.0f, 0.0f}, 1.0f, image)) {
                return false;
            }
            const auto readPixel = [&](std::uint32_t column) -> PixelColor {
                const auto offset = (static_cast<std::size_t>(imageHeight / 2) * imageWidth + column) * 4U;
                return {image[offset], image[offset + 1U], image[offset + 2U]};
            };
            samples[projection] = {readPixel(imageWidth / 2), readPixel(imageWidth / 2 + 5U)};
        }
        return true;
    };

    std::array<ProjectionSample, 2> uniformCentroidAge{}, youngCrust{}, mixedCrust{};
    auto& agesSeconds = initialPlanet.crustAgeSeconds;
    std::ranges::fill(agesSeconds, centroidAgeSeconds);
    const bool capturedUniform = captureBothProjections(uniformCentroidAge);
    std::ranges::fill(agesSeconds, 0.0);
    const bool capturedYoung = captureBothProjections(youngCrust);
    agesSeconds[triangle.vertexIndices.back()] = oldAgeSeconds;
    if (!capturedUniform || !capturedYoung || !captureBothProjections(mixedCrust)) {
        std::fprintf(stderr, "[test-gpu] #327 orbital capture failed: %s\n", SDL_GetError());
        return false;
    }

    // Allow four 8-bit codes for quantization and sampling the globe centroid at the nearest pixel.
    constexpr int channelTolerance = 4;
    bool passed = maximumChannelDifference(uniformCentroidAge[0].center, uniformCentroidAge[1].center) <= channelTolerance;
    for (std::size_t projection = 0; projection < mixedCrust.size(); ++projection) {
        const auto& uniform = uniformCentroidAge[projection];
        const int uniformDifference = maximumChannelDifference(uniform.center, uniform.nearby);
        const int youngDifference = maximumChannelDifference(uniform.center, youngCrust[projection].center);
        const int mixedDifference = maximumChannelDifference(uniform.center, mixedCrust[projection].center);
        std::printf(
            "[test-gpu] #327 %s max channel delta from uniform 333.3 y: nearby=%d, 0 y=%d, 0/0/1000 y centroid=%d\n",
            projection == 0 ? "globe" : "flat map", uniformDifference, youngDifference, mixedDifference
        );
        // A distinct zero-age swatch ensures the sampled pixel contains the overlay on both projections.
        passed &= uniformDifference <= channelTolerance &&
            youngDifference > 10 * channelTolerance && mixedDifference <= channelTolerance;
    }
    return passed;
}

} // namespace derivean::application::test
