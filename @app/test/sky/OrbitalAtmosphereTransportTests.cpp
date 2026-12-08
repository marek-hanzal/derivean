// Orbital atmosphere checks share one renderer and one camera fixture for finite-path extinction,
// limb continuity, display relief and synchronized frame timing (271 lines).
#include "OrbitalAtmosphereTransportTests.hpp"

#include "OrbitalFrameCapture.hpp"
#include "ReferenceDisplayRadiance.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "globe/constant/OrbitalGlobeRenderRadius.hpp"
#include "lighting/fn/AtmosphericOpticalDepth.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/service/WorldRenderer.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_timer.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>
#include <vector>

namespace derivean::application::test {
namespace {

constexpr std::uint32_t imageSide = 512U;
constexpr double oneAtmospherePascals = render::world::standardEarthSurfacePressurePascals;
constexpr double graniteTemperatureKelvin = 1450.0;

bool matchesNadirEmission(double elevationMeters, double vacuumRed, double atmosphereRed) {
    using namespace render::world;
    namespace material = simulation::material;
    // Integrate exp(-altitude / scale height) from the surface to the top of the atmosphere.
    // With no Sun, the only radiance is the granite's Planck emission times Beer-Lambert transmittance.
    const double columnFraction = std::exp(-elevationMeters / referenceAtmosphericScaleHeightMeters) - std::exp(-12.0);
    // The test integrates the one-bar zenith column analytically. See the rendering credits for the optical constants.
    constexpr std::array<double, 3> seaLevelRayleighScatteringPerMeter{5.8e-6, 1.35e-5, 3.31e-5};
    constexpr double baselineAerosolOpticalDepthAtOneBar = 0.024;
    constexpr std::array<double, 3> aerosolSpectralScaling{0.82, 1.0, 1.24};
    constexpr std::array<double, 3> ozoneChappuisOpticalDepthAtOneBar{0.022, 0.036, 0.002};
    glm::dvec3 transmittance{};
    for (glm::length_t channel = 0; channel < transmittance.length(); ++channel) {
        const double verticalOpticalDepth = seaLevelRayleighScatteringPerMeter[channel] * referenceAtmosphericScaleHeightMeters +
            baselineAerosolOpticalDepthAtOneBar * aerosolSpectralScaling[channel] + ozoneChappuisOpticalDepthAtOneBar[channel];
        transmittance[channel] = std::exp(-verticalOpticalDepth * columnFraction);
    }
    const auto blackbody = material::computeBlackbodyLinearRgb(graniteTemperatureKelvin);
    const double emissivity = material::getMaterialProperties(material::MaterialIdentifier::Granite).thermalEmissivity;
    const auto referenceBlackbody = material::computeBlackbodyLinearRgb(1800.0);
    const double referenceLuminance = 0.2126 * referenceBlackbody.redChannel +
        0.7152 * referenceBlackbody.greenChannel + 0.0722 * referenceBlackbody.blueChannel;
    // PhysicalBlackbodyCommon.slang calibrates 1800 K to luminance 0.54 before neutral exposure.
    constexpr double exposure = 0.94;
    const glm::dvec3 emission = glm::dvec3{blackbody.redChannel, blackbody.greenChannel, blackbody.blueChannel} *
        (emissivity * 0.54 / referenceLuminance);
    const double expectedRedDrop = applyReferenceAgxToneMapAndSrgb(emission, exposure).r -
        applyReferenceAgxToneMapAndSrgb(emission * transmittance, exposure).r;
    const double measuredRedDrop = vacuumRed - atmosphereRed;
    // Two rounded 8-bit readbacks allow one code value of error in the difference. Allow another
    // 0.1 for the tiny off-nadir footprint and midpoint integration of this column.
    const bool passed = std::abs(measuredRedDrop - expectedRedDrop) <= 1.1;
    std::printf(
        "[test-gpu] #295 %.0f m nadir red vacuum/1 bar %.2f/%.2f, drop %.2f vs analytic %.2f "
        "(linear transmittance %.4f) (%s)\n",
        elevationMeters, vacuumRed, atmosphereRed, measuredRedDrop, expectedRedDrop, transmittance.r, passed ? "PASS" : "FAIL"
    );
    return passed;
}

glm::dvec3 meanColor(
    const std::vector<std::uint8_t>& image,
    int centerColumn,
    bool blueGreenRedAlpha,
    int horizontalHalfWidth = 2
) {
    constexpr int halfBandWidth = 2;
    constexpr int centerRow = static_cast<int>(imageSide / 2U);
    glm::dvec3 color{0.0};
    for (int row = centerRow - halfBandWidth; row <= centerRow + halfBandWidth; ++row) {
        for (int column = centerColumn - horizontalHalfWidth; column <= centerColumn + horizontalHalfWidth; ++column) {
            const auto offset = static_cast<std::size_t>(row * imageSide + column) * 4U;
            color += glm::dvec3{
                image[offset + (blueGreenRedAlpha ? 2U : 0U)],
                image[offset + 1U],
                image[offset + (blueGreenRedAlpha ? 0U : 2U)]
            };
        }
    }
    const double sampleCount = (2 * halfBandWidth + 1) * (2 * horizontalHalfWidth + 1);
    return color / sampleCount;
}

double measureOrbitalFrameMedianMilliseconds(
    const OrbitalFrameCapture& capture,
    const render::world::WorldRenderer& renderer,
    const render::simulation::GpuSimulationEngine& simulation,
    const engine::world::SimulationWorldState& world,
    const glm::vec3& sunDirection
) {
    std::vector<std::uint8_t> image;
    if (!capture.capture(renderer, simulation, world, sunDirection, image)) {
        return -1.0;
    }
    std::array<double, 11> timesMilliseconds{};
    for (double& elapsedMilliseconds : timesMilliseconds) {
        const auto startNanoseconds = SDL_GetTicksNS();
        if (!capture.capture(renderer, simulation, world, sunDirection, image)) {
            return -1.0;
        }
        elapsedMilliseconds = static_cast<double>(SDL_GetTicksNS() - startNanoseconds) * 1.0e-6;
    }
    std::ranges::sort(timesMilliseconds);
    return timesMilliseconds[timesMilliseconds.size() / 2U];
}

} // namespace

bool verifyOrbitalAtmosphereTransport(const render::device::GraphicsDevice& graphicsDevice) {
    namespace material = simulation::material;
    auto world = engine::world::createInitialSimulationWorld(42ULL);
    auto& configuration = world.planetConfiguration;
    configuration.primaryFluidMaterial = material::MaterialIdentifier::Granite;
    configuration.initialMeanTemperatureKelvin = graniteTemperatureKelvin;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.referenceFluidDepthMeters = 1.0;
    configuration.astronomyConfiguration.enableSolarInsolation = false;
    auto& initial = world.initialPlanetState;
    initial = simulation::planet::initializePlanetState(world.planetGrid, configuration);
    std::ranges::fill(initial.cellMaterialIdentifiers, material::MaterialIdentifier::Granite);
    const auto setBedrockElevation = [&](double elevationMeters) {
        std::ranges::fill(initial.bedrockElevationMeters, elevationMeters);
        world.currentPlanetState = initial;
    };
    setBedrockElevation(0.0);
    auto& camera = world.cameraState;
    camera.orbitalFlatMapEnabled = false;
    camera.orbitalUnlitEnabled = false;
    camera.orbitalAzimuthRadians = 0.0f;
    camera.orbitalElevationRadians = 0.0f;
    camera.orbitalDistanceUnits = 24.0f;
    camera.verticalFieldOfViewRadians = std::numbers::pi_v<float> / 3.0f;
    constexpr int centerColumn = static_cast<int>(imageSide / 2U);
    const double angularRadius = std::asin(engine::globe::orbitalGlobeRenderRadius / camera.orbitalDistanceUnits);
    const double projectedRadiusPixels = centerColumn * std::tan(angularRadius) / std::tan(0.5 * camera.verticalFieldOfViewRadians);
    const int grazingColumn = centerColumn + static_cast<int>(0.91 * projectedRadiusPixels);
    // Locate the pixel centres immediately inside and outside the projected spherical silhouette.
    const int outerLimbColumn = static_cast<int>(std::ceil(centerColumn + projectedRadiusPixels - 0.5));
    const int innerLimbColumn = outerLimbColumn - 1;
    const auto format = graphicsDevice.swapchainFormat();
    const bool blueGreenRedAlpha = format == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM ||
        format == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM_SRGB;
    const glm::vec3 sunDirection = glm::normalize(glm::vec3{0.25f, 0.0f, -1.0f});

    render::simulation::GpuSimulationEngine simulation;
    render::world::WorldRenderer renderer;
    const OrbitalFrameCapture capture{graphicsDevice, imageSide, imageSide};
    if (!capture.isReady() || !simulation.initialize(graphicsDevice, world) || !renderer.initialize(graphicsDevice)) {
        return false;
    }

    auto drawAtPressure = [&](double pressurePascals, std::vector<std::uint8_t>& image) {
        world.currentPlanetState.surfaceAtmosphericPressurePascals = pressurePascals;
        return capture.capture(renderer, simulation, world, sunDirection, image);
    };
    std::vector<std::uint8_t> vacuum;
    std::vector<std::uint8_t> atmosphere;
    std::vector<std::uint8_t> unlitVacuum;
    std::vector<std::uint8_t> unlitAtmosphere;
    if (!drawAtPressure(0.0, vacuum) || !drawAtPressure(oneAtmospherePascals, atmosphere)) {
        return false;
    }
    camera.orbitalUnlitEnabled = true;
    if (!drawAtPressure(0.0, unlitVacuum) || !drawAtPressure(oneAtmospherePascals, unlitAtmosphere)) {
        return false;
    }
    const auto vacuumCenter = meanColor(vacuum, centerColumn, blueGreenRedAlpha);
    const auto atmosphereCenter = meanColor(atmosphere, centerColumn, blueGreenRedAlpha);
    const auto vacuumGrazing = meanColor(vacuum, grazingColumn, blueGreenRedAlpha);
    const auto atmosphereGrazing = meanColor(atmosphere, grazingColumn, blueGreenRedAlpha);
    const double zenithFraction = atmosphereCenter.r / std::max(vacuumCenter.r, 1.0);
    const double grazingFraction = atmosphereGrazing.r / std::max(vacuumGrazing.r, 1.0);
    const bool emissionPassed = vacuumCenter.r > 30.0 && vacuumGrazing.r > 30.0 &&
        zenithFraction > 0.75 && zenithFraction < 0.99 &&
        grazingFraction < zenithFraction - 0.03 &&
        unlitVacuum == unlitAtmosphere;

    camera.orbitalUnlitEnabled = false;
    configuration.astronomyConfiguration.enableSolarInsolation = true;
    std::vector<std::uint8_t> dayVacuum;
    std::vector<std::uint8_t> dayAtmosphere;
    if (!drawAtPressure(0.0, dayVacuum) || !drawAtPressure(oneAtmospherePascals, dayAtmosphere)) {
        return false;
    }
    const auto daylightInnerLimb = meanColor(dayAtmosphere, innerLimbColumn, blueGreenRedAlpha, 0);
    const auto daylightOuterLimb = meanColor(dayAtmosphere, outerLimbColumn, blueGreenRedAlpha, 0);
    const auto vacuumInnerLimb = meanColor(dayVacuum, innerLimbColumn, blueGreenRedAlpha, 0);
    const auto vacuumOuterLimb = meanColor(dayVacuum, outerLimbColumn, blueGreenRedAlpha, 0);
    // For this Sun angle the foreground adds blue radiance on both sides. Adjacent rays can still
    // differ because the ground blocks the far half of the sky ray and reflects its own light.
    const bool limbPassed = daylightInnerLimb.b > vacuumInnerLimb.b + 5.0 &&
        daylightOuterLimb.b > vacuumOuterLimb.b + 15.0 &&
        std::abs(daylightInnerLimb.b - daylightOuterLimb.b) < 30.0;
    std::printf(
        "[test-gpu] #295 emission vacuum/1 bar red zenith %.2f/%.2f oblique %.2f/%.2f "
        "fractions %.4f/%.4f unlit vacuum parity=%d (%s)\n",
        vacuumCenter.r, atmosphereCenter.r, vacuumGrazing.r, atmosphereGrazing.r,
        zenithFraction, grazingFraction, unlitVacuum == unlitAtmosphere, emissionPassed ? "PASS" : "FAIL"
    );
    std::printf(
        "[test-gpu] #295 daylight inner/outer limb blue vacuum %.2f/%.2f and 1 bar %.2f/%.2f (%s)\n",
        vacuumInnerLimb.b, vacuumOuterLimb.b, daylightInnerLimb.b, daylightOuterLimb.b, limbPassed ? "PASS" : "FAIL"
    );

    struct BenchmarkView {
        std::uint32_t width;
        std::uint32_t height;
        float orbitalDistanceUnits;
    };
    constexpr std::array benchmarks{
        BenchmarkView{1280U, 720U, 24.0f},
        BenchmarkView{1920U, 1080U, 12.0f},
    };
    for (const auto& view : benchmarks) {
        const OrbitalFrameCapture benchmark{graphicsDevice, view.width, view.height};
        if (!benchmark.isReady()) {
            return false;
        }
        camera.orbitalDistanceUnits = view.orbitalDistanceUnits;
        world.currentPlanetState.surfaceAtmosphericPressurePascals = 0.0;
        const double vacuumMilliseconds = measureOrbitalFrameMedianMilliseconds(benchmark, renderer, simulation, world, sunDirection);
        world.currentPlanetState.surfaceAtmosphericPressurePascals = oneAtmospherePascals;
        const double atmosphereMilliseconds = measureOrbitalFrameMedianMilliseconds(benchmark, renderer, simulation, world, sunDirection);
        std::printf(
            "[test-gpu] #295 %ux%u daylight frame median incl. readback: vacuum %.3f ms, 1 bar %.3f ms\n",
            view.width, view.height, vacuumMilliseconds, atmosphereMilliseconds
        );
        if (vacuumMilliseconds <= 0.0 || atmosphereMilliseconds <= 0.0) {
            return false;
        }
    }
    simulation.shutdown();
    constexpr double elevatedBedrockMeters = 6000.0;
    setBedrockElevation(elevatedBedrockMeters);
    camera.orbitalDistanceUnits = 24.0f;
    configuration.astronomyConfiguration.enableSolarInsolation = false;
    std::vector<std::uint8_t> elevatedVacuum;
    std::vector<std::uint8_t> elevatedAtmosphere;
    if (!simulation.initialize(graphicsDevice, world) || !drawAtPressure(0.0, elevatedVacuum) ||
        !drawAtPressure(oneAtmospherePascals, elevatedAtmosphere)) {
        return false;
    }
    const bool elevatedEmissionPassed = matchesNadirEmission(
        elevatedBedrockMeters, meanColor(elevatedVacuum, centerColumn, blueGreenRedAlpha).r,
        meanColor(elevatedAtmosphere, centerColumn, blueGreenRedAlpha).r
    );
    // This pixel lies just beyond the smooth globe and inside the exaggerated 6 km silhouette.
    const int reliefColumn = outerLimbColumn + 1;
    const double smoothVacuumRed = meanColor(vacuum, reliefColumn, blueGreenRedAlpha, 0).r;
    const double reliefVacuumRed = meanColor(elevatedVacuum, reliefColumn, blueGreenRedAlpha, 0).r;
    const bool reliefPreserved = smoothVacuumRed < 30.0 && reliefVacuumRed > 30.0;
    std::printf("[test-gpu] #295 display relief vacuum beyond smooth limb red %.2f/%.2f (%s)\n",
        smoothVacuumRed, reliefVacuumRed, reliefPreserved ? "PASS" : "FAIL");
    return emissionPassed && limbPassed && elevatedEmissionPassed && reliefPreserved;
}

} // namespace derivean::application::test
