// Cohesive wave spectrum, surface sampling and flow integration cases (509 lines).
#include "planet/fn/SurfaceContext.hpp"
#include "astronomy/fn/Sky.hpp"
#include "terrain/fn/Terrain.hpp"
#include "geometry/constant/Sphere.hpp"
#include "weather/constant/Weather.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "geometry/fn/TangentAnchor.hpp"
#include "water/fn/FreshwaterIce.hpp"
#include "water/fn/WaterFlow.hpp"
#include "water/fn/Waves.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <numbers>

using namespace derivean;
using namespace derivean::planet;

namespace {

void require(bool condition, const char* message) {
    if (condition) return;
    std::cerr << "FAIL [Waves]: " << message << '\n';
    std::exit(1);
}

void checkRetainedSeaCurrent() {
    planet::Planet planet;
    planet.grid = std::make_shared<const grid::IcoGrid>(grid::makeIcoGrid(1));
    const auto& grid = *planet.grid;
    const size_t cells = size_t(grid.cells);
    const auto [basin, other, dry] = grid.triangles.front().v;
    const geometry::Vec3 direction = normalized(0.72 * grid.centre[basin] + 0.18 * grid.centre[other] + 0.10 * grid.centre[dry]);
    const geometry::TangentAnchor anchor = geometry::anchorAt(direction);
    planet.ocean.surfaceWater = 100.0 * grid.area[basin];
    planet.ocean.seaLevel = ocean::DryWaterLevel;
    planet.topography.elevation.assign(cells, -40.0f);
    planet.crust.felsic.assign(cells, 0.0);
    planet.crust.basalt.assign(cells, 0.0);
    planet.crust.sediment.assign(cells, 0.0);
    planet.crust.magmaShare.assign(cells, 0.0f);
    planet.climate.temperature.assign(cells, 290.0f);
    planet.climate.precipitation.assign(cells, 0.0f);
    planet.crust.geotherm.assign(cells, 0.03f);
    planet.crust.digFloor.assign(cells, 1000.0f);
    planet.crust.basement.assign(cells, petrology::Basement::Oceanic);
    planet.ocean.oceanMask.assign(cells, 0.0f);
    planet.ocean.oceanWet.assign(cells, 0);
    planet.ocean.marinePoolLevel.assign(cells, ocean::DryWaterLevel);
    planet.ocean.oceanCurrent.assign(cells, {});
    constexpr double BasinHead = -8.0, OtherHead = -5.0;
    planet.ocean.marinePoolLevel[basin] = BasinHead;
    planet.ocean.marinePoolLevel[other] = OtherHead;
    const geometry::Vec3 tangent = anchor.east - grid.centre[basin] * dot(anchor.east, grid.centre[basin]);
    planet.ocean.oceanCurrent[basin] = 0.8 * tangent;
    planet.ocean.oceanCurrent[other] = -4.0 * anchor.east;
    planet.ocean.oceanCurrent[dry] = -8.0 * anchor.east;
    const geometry::Vec3 moon = anchor.up * 3.844e8;
    const auto calm = water::buildWaterFlowGrid(planet::planetTerrainContext(planet), moon, anchor, 0.0, 0.0, planet.ocean.seaLevel,
                                         0.0, 0.0, 0.0, 0.0, 0.0);
    const auto current = water::sampleWaterFlow(calm, 0.0, 0.0, water::WaterMedium::Fresh);
    require(current.medium == water::WaterMedium::Fresh && current.waterBody != 0 &&
                current.waterDepth == BasinHead + 40.0 &&
                std::abs(current.velX - dot(planet.ocean.oceanCurrent[basin], anchor.east)) < 1e-6 &&
                water::sampleWaterFlow(calm, 0.0, 0.0, water::WaterMedium::Marine).waterBody == 0,
            "a retained sea alone uses its own current with no wind, tide or current from nearby different heads");

    planet.ocean.seaLevel = 0.0;
    planet.ocean.oceanWet[dry] = 1;
    planet.ocean.oceanMask[dry] = 1.0f;
    water::WaterFlowTerrain terrain;
    const auto tidal = water::buildWaterFlowGrid(planet::planetTerrainContext(planet), moon, anchor, 0.0, 0.0, planet.ocean.seaLevel,
                                          2.0, 1.0, 0.0, 0.0, 0.0, &terrain);
    const auto inland = water::sampleWaterFlow(tidal, 0.0, 0.0, water::WaterMedium::Fresh);
    require(inland.valid && inland.velX == current.velX && inland.velZ == current.velZ &&
                tidal.waterDepth == calm.waterDepth,
            "the retained sea keeps its own fixed head and velocity when the primary ocean tides");

    const size_t n = size_t(tidal.size);
    for (size_t z = 0; z < n; ++z)
        for (size_t x = n / 2; x < n; ++x)
            terrain.centers[z * n + x].freshwaterLevel = OtherHead;
    const auto split = water::buildWaterFlowGrid(planet::planetTerrainContext(planet), moon, anchor, 0.0, 0.0, planet.ocean.seaLevel,
                                          0.0, 0.0, 0.0, 0.0, 0.0, &terrain);
    const size_t right = (n / 2) * n + n / 2;
    const size_t left = right - 1;
    require(split.waterBody[left] != 0 && split.waterBody[right] != 0 &&
                split.waterBody[left] != split.waterBody[right] &&
                split.velX[left] == 0.0f && split.velX[right] == 0.0f,
            "opposing currents cannot borrow transport across a separating marine head");

    for (size_t z = 0; z < n; ++z)
        for (size_t x = n / 2; x < n; ++x)
            terrain.centers[z * n + x].marinePool = false;
    const auto saltAndFresh = water::buildWaterFlowGrid(planet::planetTerrainContext(planet), moon, anchor, 0.0, 0.0, planet.ocean.seaLevel,
                                                 0.0, 0.0, 0.0, 0.0, 0.0, &terrain);
    const auto freshSide = water::sampleWaterFlow(saltAndFresh, 0.5, 0.0, water::WaterMedium::Fresh);
    require(saltAndFresh.waterBody[left] != 0 && saltAndFresh.waterBody[right] != 0 &&
                saltAndFresh.waterBody[left] != saltAndFresh.waterBody[right] &&
                saltAndFresh.velX[left - 1] > 0.5f && saltAndFresh.velX[left] == 0.0f &&
                freshSide.waterBody == saltAndFresh.waterBody[right] && freshSide.velX == 0.0 && freshSide.velZ == 0.0,
            "an adjacent freshwater lake at its own head does not receive a retained sea current");
}

} // namespace

void testWaves() {
    const geometry::Vec3 observer{geometry::PlanetRadius, 0.0, 0.0};

    // 1. Astronomical spring vs neap tide & wind energy scaling.
    astronomy::Sky springSky{};
    springSky.sun = {1.496e11, 0.0, 0.0};
    springSky.moon = {3.844e8, 0.0, 0.0}; // New Moon syzygy right overhead!

    astronomy::Sky neapSky = springSky;
    neapSky.moon = {0.0, 3.844e8, 0.0};   // First Quarter quadrature!

    const water::WaveField springCalm = water::computeWaveField(springSky, observer, 0.0, 1.0, 0.0, 10.0);
    const water::WaveField neapCalm = water::computeWaveField(neapSky, observer, 0.0, 1.0, 0.0, 10.0);
    require(springCalm.springNeap > 0.99, "aligned Moon & Sun produce spring-tide syzygy");
    require(neapCalm.springNeap < 0.01, "orthogonal Moon & Sun produce neap quadrature");
    require(springCalm.tideHeight > 0.5 && springCalm.tideHeight > neapCalm.tideHeight + 0.5,
            "spring high tide under overhead Moon exceeds neap tide significantly");

    const double stormAnomaly = water::waterSurfacePressureAnomaly(95000.0, 101325.0, 0.0);
    const water::WaveField storm = water::computeWaveField(springSky, observer, 0.0, 18.0, 6.0, 10.0, 1.0, stormAnomaly, 8.5);
    require(storm.significantHeight > springCalm.significantHeight * 3.0,
            "strong wind builds much higher significant wave height");
    require(storm.waveEnergy > springCalm.waveEnergy * 9.0,
            "wave energy scales quadratically with significant wave height");
    require(storm.barometricSurge > 0.55 && storm.barometricSurge < 0.72,
            "a 63.25 hPa pressure deficit raises the sea by about 0.63 m");
    constexpr double denseReferencePa = 202650.0;
    const double uniformAnomaly = water::waterSurfacePressureAnomaly(denseReferencePa, denseReferencePa, weather::WeatherScaleHeight);
    require(water::computeTideEstimate(springSky, observer, 1.0, uniformAnomaly).barometricSurge == 0.0,
            "a uniform atmosphere has no barometric tide even with higher mean pressure");
    const double denseStormPa = denseReferencePa + stormAnomaly;
    const double sameDeficit = water::waterSurfacePressureAnomaly(denseStormPa, denseReferencePa, 0.0);
    require(water::computeTideEstimate(springSky, observer, 1.0, sameDeficit).barometricSurge == storm.barometricSurge,
            "equal interface pressure anomalies drive equal water-level changes");
    const double raisedDeficit = water::waterSurfacePressureAnomaly(denseStormPa, denseReferencePa, weather::WeatherScaleHeight);
    require(std::abs(raisedDeficit - stormAnomaly / std::numbers::e) < 1e-8,
            "the pressure anomaly follows the atmosphere profile to the water interface");
    require(water::computeTideEstimate(springSky, observer, 1.0, 4000.0).barometricSurge < 0.0,
            "a positive pressure anomaly depresses the sea");
    require(storm.rainIntensity > 0.8 && springCalm.rainIntensity < 0.01,
            "rain intensity maps liquid precipitation cleanly to surface ripple drive");

    // 1b. Local water chemistry drives realistic Beer-Lambert absorption & scatter.
    const water::WaterChemistry tropicalClear{.temperatureC = 28.0, .sedimentTurbidity = 0.02, .carbonate = 0.3, .waterDepth = 40.0};
    const water::WaterChemistry muddyClay{.temperatureC = 10.0, .salinity = 8.0, .sedimentTurbidity = 0.85, .waterDepth = 2.0};
    const water::WaveField clearSea = water::computeWaveField(springSky, observer, 0.0, 3.0, 0.0, 10.0, 1.0, 0.0, 0.0, tropicalClear);
    const water::WaveField turbidSea = water::computeWaveField(springSky, observer, 0.0, 12.0, 0.0, 10.0, 1.0, 0.0, 0.0, muddyClay);
    require(clearSea.absorption[2] < 0.025 && turbidSea.absorption[2] > clearSea.absorption[2] * 4.0,
            "tropical clear sea has crystal blue penetration while muddy clay shelf increases absorption");
    require(clearSea.scatter[2] > clearSea.scatter[0] * 10.0 && turbidSea.scatter[0] > clearSea.scatter[0] * 4.0,
            "clear ocean scatters jewel blue while suspended clay shifts scatter warmer");
    water::WaterChemistry coldClear = tropicalClear;
    coldClear.temperatureC = 2.0;
    const water::WaterOptics abiotic = water::computeWaterOptics(coldClear, 3.0);
    require(abiotic.absorption == clearSea.absorption && abiotic.scatter == clearSea.scatter,
            "cold abiotic seawater has no chlorophyll contribution");
    water::WaterChemistry productive = coldClear;
    productive.marineBio = 1.0;
    require(water::computeWaterOptics(productive, 3.0).absorption[2] > abiotic.absorption[2],
            "marine productivity contributes to blue-light absorption");
    coldClear.mineralIron = 0.5;
    require(water::computeWaterOptics(coldClear, 3.0).scatter[1] > abiotic.scatter[1],
            "supplied mineral iron changes scattering in an abiotic sea");

    // 2. Shoaling & breaking near shore vs open water.
    const water::WaveSample shallow = water::sampleWaveField(storm, 12.0, 5.0, 0.25, true);
    const water::WaveSample deep = water::sampleWaveField(storm, 12.0, 5.0, 50.0, true);
    require(std::isfinite(shallow.height) && std::isfinite(deep.height), "wave samples are finite");
    require(std::abs(std::hypot(deep.normalX, deep.normalY, deep.normalZ) - 1.0) < 1e-6, "normal is unit length");

    // 3. Extensible radial impulses (volcano / earthquake / splash) propagate across BOTH oceans & lakes!
    water::WaveField lake = water::computeWaveField(springSky, observer, 120.0, 2.0, 0.0, 15.0);
    const water::WaveImpulse quake = water::makeWaveImpulse({0.0, 120.0, 0.0}, 10.0, 1e12, water::WaveImpulseKind::Earthquake);
    lake.impulses.push_back(quake);
    const double frontDist = quake.speed * 5.0; // after 5 seconds
    const water::WaveSample atFrontLake = water::sampleWaveField(lake, frontDist, 0.0, 12.0, false);
    const water::WaveSample farLake = water::sampleWaveField(lake, frontDist + 900.0, 0.0, 12.0, false);
    require(std::abs(atFrontLake.height) > std::abs(farLake.height) + 0.5,
            "earthquake wave impulse propagates radially across inland lake at its wave front");
    require(std::abs(farLake.height) < 0.35, "inland lake does not add ocean tide height");

    // 4. Pruning removes decayed impulses cleanly.
    std::vector<water::WaveImpulse> list{water::makeWaveImpulse({0, 0, 0}, 0.0, 500.0, water::WaveImpulseKind::Splash)};
    water::pruneWaveImpulses(list, 200.0);
    require(list.empty(), "expired splash impulses prune cleanly");

    // 5. JONSWAP fetch-limited wind-sea growth (Hasselmann et al. 1973; Kahma & Calkoen 1992).
    water::WaveForcing bayForcing{};
    bayForcing.fetchMeters = 350.0;
    bayForcing.swellHeight = 0.0;
    bayForcing.localBedDepth = 60.0;
    water::WaveForcing oceanForcing{};
    oceanForcing.fetchMeters = 380000.0;
    oceanForcing.swellHeight = 0.0;
    oceanForcing.localBedDepth = 60.0;
    const water::WaveField bayWaves = water::computeWaveField(
        springSky, observer, 0.0, 14.0, 0.0, 10.0, 1.0, 0.0, 0.0, water::WaterChemistry{}, 0.0, bayForcing);
    const water::WaveField oceanWaves = water::computeWaveField(
        springSky, observer, 0.0, 14.0, 0.0, 10.0, 1.0, 0.0, 0.0, water::WaterChemistry{}, 0.0, oceanForcing);
    require(oceanWaves.significantHeight > bayWaves.significantHeight * 2.5,
            "open-ocean fetch builds much larger JONSWAP waves than a sheltered 350 m bay at the same 14 m/s wind");
    require(oceanWaves.dominantPeriod > bayWaves.dominantPeriod * 1.5,
            "open-ocean JONSWAP peak period is significantly longer than short-fetch bay chop");

    water::WaveForcing shortFetch = bayForcing;
    shortFetch.fetchMeters = 40.0;
    const auto narrow = water::computeWaveField(springSky, observer, 0.0, 14.0, 0.0, 10.0, 1.0, 0.0, 0.0, {}, 0.0, shortFetch);
    require(narrow.fetchMeters == 40.0 && narrow.significantHeight > 0.0
                && std::abs(narrow.significantHeight / bayWaves.significantHeight - std::sqrt(40.0 / 350.0)) < 1e-8,
            "wind-sea growth uses the actual measured short fetch");
    shortFetch.fetchMeters = 0.0;
    const auto blockedFetch = water::computeWaveField(springSky, observer, 0.0, 14.0, 0.0, 10.0, 1.0, 0.0, 0.0, {}, 0.0, shortFetch);
    require(blockedFetch.fetchMeters == 0.0 && blockedFetch.significantHeight == 0.0 && blockedFetch.waveEnergy == 0.0,
            "zero fetch generates no wind sea even in strong winds");
    const auto neapWind = water::computeWaveField(neapSky, observer, 0.0, 14.0, 0.0, 10.0, 1.0, 0.0, 0.0, {}, 0.0, oceanForcing);
    require(neapWind.tideHeight != oceanWaves.tideHeight && neapWind.significantHeight == oceanWaves.significantHeight
                && neapWind.components[2].amplitude == oceanWaves.components[2].amplitude,
            "changing the Moon changes the tide without directly changing wind-wave energy or roughness");

    // 6. Propagating and blocked branches of finite-depth wave-current dispersion.
    water::WaveForcing opposingCur = oceanForcing;
    opposingCur.currentX = -0.65;
    water::WaveForcing followingCur = oceanForcing;
    followingCur.currentX = +0.65;
    const water::WaveField oppWaves = water::computeWaveField(
        springSky, observer, 0.0, 12.0, 0.0, 10.0, 1.0, 0.0, 0.0, water::WaterChemistry{}, 0.0, opposingCur);
    const water::WaveField folWaves = water::computeWaveField(
        springSky, observer, 0.0, 12.0, 0.0, 10.0, 1.0, 0.0, 0.0, water::WaterChemistry{}, 0.0, followingCur);
    // Components 2..5 are the wind-sea trains.
    require(oppWaves.components[2].amplitude / oppWaves.components[2].wavelength
                > folWaves.components[2].amplitude / folWaves.components[2].wavelength,
            "opposing ocean/tidal current steepens an unblocked wind wave");
    require(oppWaves.components[2].wavelength < folWaves.components[2].wavelength,
            "opposing current shortens wind-sea wavelength relative to following current");

    const auto verifyDispersion = [](const water::WaveComponent& wave, double depth, double current) {
        constexpr double gravity = 9.80665;
        const double k = 2.0 * std::numbers::pi / wave.wavelength;
        const double ku = k * current * wave.dirX;
        const double intrinsic = std::sqrt(gravity * k * std::tanh(k * depth));
        require(wave.amplitude > 0.0 && std::abs(wave.speed * k - ku - intrinsic) < 1e-8,
                "emitted k and phase speed satisfy finite-depth dispersion with current");
        const double kd = k * depth;
        const double t = std::tanh(kd);
        const double group = current * wave.dirX + gravity * (t + kd * (1.0 - t * t)) / (2.0 * intrinsic);
        require(group > 0.0, "incident energy selects the positive absolute group velocity branch");
        return wave.speed * k;
    };
    const double opposingOmega = verifyDispersion(oppWaves.components[2], 60.0, opposingCur.currentX);
    const double followingOmega = verifyDispersion(folWaves.components[2], 60.0, followingCur.currentX);
    require(std::abs(opposingOmega - followingOmega) < 1e-8, "steady current preserves the incident absolute frequency");

    water::WaveForcing shallowForcing = oceanForcing;
    shallowForcing.localBedDepth = 2.0;
    const water::WaveField shallowDisp = water::computeWaveField(
        springSky, observer, 0.0, 12.0, 0.0, 10.0, 1.0, 0.0, 0.0, water::WaterChemistry{}, 0.0, shallowForcing);
    require(shallowDisp.components[2].speed < oceanWaves.components[2].speed * 0.85,
            "finite-depth dispersion slows waves on a 2 m shallow shelf");

    verifyDispersion(shallowDisp.components[2], 2.0, 0.0);
    water::WaveForcing blockedForcing = oceanForcing;
    blockedForcing.currentX = -10.0;
    const water::WaveField blocked = water::computeWaveField(
        springSky, observer, 0.0, 12.0, 0.0, 10.0, 1.0, 0.0, 0.0, {}, 0.0, blockedForcing);
    require(blocked.significantHeight == 0.0 && blocked.waveEnergy == 0.0
                && std::all_of(blocked.components.begin(), blocked.components.end(),
                               [](const water::WaveComponent& wave) { return wave.amplitude == 0.0; }),
            "supercritical opposing flow blocks the incoming wind spectrum without ghost wave energy");

    // 6b. Closed-form random-sea energy and measured height variance in deep water.
    const double expectedEnergy = 1025.0 * 9.80665 * storm.significantHeight * storm.significantHeight / 16.0;
    require(std::abs(storm.waveEnergy - expectedEnergy) < 1e-9, "wave energy uses spectral Hs");
    double sum = 0.0, sumSquared = 0.0;
    constexpr int samplesPerAxis = 80;
    for (int z = 0; z < samplesPerAxis; ++z) {
        for (int x = 0; x < samplesPerAxis; ++x) {
            const double h = water::sampleWaveField(storm, x * 43.13, z * 57.67, 80.0).height - storm.tideHeight;
            sum += h;
            sumSquared += h * h;
        }
    }
    const double count = samplesPerAxis * samplesPerAxis;
    const double sampledHs = 4.0 * std::sqrt(sumSquared / count - (sum / count) * (sum / count));
    require(std::abs(sampledHs / storm.significantHeight - 1.0) < 0.15,
            "emitted amplitudes reproduce significant wave height over a representative deep-water patch");

    // 6c. Advance the previous spectrum to the new clock before changing its parameters.
    water::WaveForcing phaseForcing = bayForcing;
    phaseForcing.fetchMeters = 42000.0;
    const water::WaveField phaseBefore = water::computeWaveField(
        neapSky, observer, 0.0, 12.0, 0.0, 3600.0, 1.0, 0.0, 0.0, {}, 0.0, phaseForcing);
    phaseForcing.currentX = 0.02;
    water::WaveField phaseAfter = water::computeWaveField(
        neapSky, observer, 0.0, 12.01, 0.0, 3600.0, 1.0, 0.0, 0.0, {}, 0.0, phaseForcing);
    constexpr double anchorX = 85054.23, anchorZ = 20.31;
    water::rebaseWaveField(phaseAfter, phaseBefore, anchorX, anchorZ, 0.0, 0.0);
    const double hBefore = water::sampleWaveField(phaseBefore, anchorX, anchorZ, 40.0).height;
    const double hAfter = water::sampleWaveField(phaseAfter, 0.0, 0.0, 40.0).height;
    require(std::abs(hAfter - hBefore) < 0.025,
            "rebase keeps local carrier phase stable across wind, current and ENU origin changes");

    // 6d. Inland wave sampling and the shared depth budget.
    water::WaveForcing swellOnly = oceanForcing;
    swellOnly.swellHeight = 4.6;
    const auto oceanSwell = water::computeWaveField(neapSky, observer, 0.0, 0.0, 0.0, 7.0, 1.0, 0.0, 0.0, {}, 0.0, swellOnly);
    require(oceanSwell.components[0].amplitude > 0.0 && water::sampleWaveField(oceanSwell, 56.0, 21.0, 9.0, false).height == 0.0,
            "landlocked lake has no wind waves or ocean swell when local wind is zero");

    water::WaveField crowded = storm;
    crowded.impulses = {water::makeWaveImpulse({0.0, 0.0, 0.0}, crowded.time, 1e14, water::WaveImpulseKind::Earthquake),
                        water::makeWaveImpulse({0.0, 0.0, 0.0}, crowded.time, 1e14, water::WaveImpulseKind::Earthquake)};
    constexpr double shallowDepth = 0.24;
    double crest = 0.0, trough = 0.0;
    for (int x = 0; x < 180; ++x) {
        const auto sample = water::sampleWaveField(crowded, double(x), 0.0, shallowDepth);
        const double oscillation = sample.height - crowded.tideHeight;
        crest = std::max(crest, oscillation);
        trough = std::min(trough, oscillation);
        require(std::abs(oscillation) <= 0.44 * shallowDepth + 1e-9,
                "combined waves and impulses fit both sides of the available depth budget");
    }
    require(crest > 0.05 && trough < -0.05, "depth cap preserves both crests and troughs of the packet");

    // One isolated Airy carrier at kh = 0.5. Check both the analytic normal
    // and the finite-depth velocity passed to the swash boundary.
    water::WaveField airy{};
    constexpr double k = 0.1;
    const double periodDepth = 0.5 / k;
    const double sigma = std::sqrt(9.80665 * k * std::tanh(k * periodDepth));
    airy.components[0].amplitude = 0.4;
    airy.components[0].wavelength = 2.0 * std::numbers::pi / k;
    airy.components[0].speed = sigma / k;
    airy.components[0].intrinsicOmega = sigma;
    const double x = std::numbers::pi / (4.0 * k);
    const auto wave = water::sampleWaveField(airy, x, 0.0, periodDepth);
    constexpr double dx = 1e-4;
    const double slope = (water::sampleWaveField(airy, x + dx, 0.0, periodDepth).height
                        - water::sampleWaveField(airy, x - dx, 0.0, periodDepth).height) / (2.0 * dx);
    require(std::abs(-wave.normalX / wave.normalY - slope) < 1e-8,
            "Airy surface normal differentiates the height carrier");
    require(wave.height > 0.2 && std::abs(wave.vx - sigma * wave.height / std::tanh(k * periodDepth)) < 1e-8,
            "shallow-water orbital velocity includes the finite-depth Airy factor");

    water::WaveField inland = storm;
    require(water::sampleWaveField(inland, 0.0, 0.0, 1.0, false, 0.0).height == 0.0,
            "wind carriers leave a calm inland datum when the game uses material-only ripples");
    inland.impulses = {{.startTime = inland.time, .amplitude = 2.0}};
    const double inlandSplash = water::sampleWaveField(inland, 0.0, 0.0, 0.2, false, 0.0).height;
    require(inlandSplash > 0.05 && inlandSplash <= 0.44 * 0.2 + 1e-9,
            "inland impulses still move the waterline within the available depth budget");

    // 7. Vortex funnel depression, cyclostrophic swirl and wave integration.
    std::vector<water::WaterVortex> vortices;
    water::WaterVortex maelstrom{};
    maelstrom.x = 50.0;
    maelstrom.z = 20.0;
    maelstrom.coreRadius = 10.0;
    maelstrom.circulation = 95.0; // +CW viewed from above in ENU
    maelstrom.depression = 1.8;
    maelstrom.suction = 0.75;
    maelstrom.kind = water::WaterVortexKind::Maelstrom;
    vortices.push_back(maelstrom);

    double dropCenter = 0.0, vxC = 0.0, vzC = 0.0, pullC = 0.0;
    double dropWall = 0.0, vxW = 0.0, vzW = 0.0, pullW = 0.0;
    double dropFar = 0.0, vxF = 0.0, vzF = 0.0, pullF = 0.0;
    water::evalVorticesAt(vortices, 50.0, 20.0, dropCenter, vxC, vzC, pullC);
    water::evalVorticesAt(vortices, 59.33, 20.0, dropWall, vxW, vzW, pullW); // peak swirl at r = r_c / sqrt(1.15)
    water::evalVorticesAt(vortices, 130.0, 20.0, dropFar, vxF, vzF, pullF);
    require(dropCenter > 1.7 && dropCenter > dropWall && dropWall > dropFar,
            "Burgers-Rankine vortex depression peaks at center and decays monotonically outward");
    require(std::hypot(vxW, vzW) > std::hypot(vxC, vzC) + 0.5 && std::hypot(vxW, vzW) > std::hypot(vxF, vzF) * 3.0,
            "tangential swirl peaks near r = r_c / sqrt(1.15) and decays in core and far field");
    require(vxW < 0.0 && vzW > 0.0,
            "vortex radial suction pulls inward (-X at +X offset) while positive circulation swirls (+Z)");
    require(pullC > pullF + 0.3, "downward suction peaks inside the vortex core");

    water::WaveField withVortex = oceanWaves;
    withVortex.vortices = vortices;
    const water::WaveSample noV = water::sampleWaveField(oceanWaves, 50.0, 20.0, 25.0, true);
    const water::WaveSample hasV = water::sampleWaveField(withVortex, 50.0, 20.0, 25.0, true);
    require(hasV.height < noV.height - 1.5, "water::sampleWaveField subtracts an explicit vortex core depression");
    water::WaveField vortexOnly{};
    vortexOnly.vortices = vortices;
    const auto centerSide = water::sampleWaveField(vortexOnly, 59.33, 20.0, 25.0);
    constexpr double slopeStep = 1e-3;
    const double left = water::sampleWaveField(vortexOnly, 59.33 - slopeStep, 20.0, 25.0).height;
    const double right = water::sampleWaveField(vortexOnly, 59.33 + slopeStep, 20.0, 25.0).height;
    require(centerSide.normalX < 0.0
                && std::abs(-centerSide.normalX / centerSide.normalY - (right - left) / (2.0 * slopeStep)) < 1e-6,
            "the funnel surface rises outward and its normal tilts inward");

    // 8. End-to-end World water::WaterFlowGrid & water::WaveForcing build + bilinear sampling.
    const World world = makeWorld(42, 4.54e9, grid::PlanetaryGridSpec::fromLevels(4, 4, 6), 21);
    const geometry::Vec3 uProbe = normalized(geometry::Vec3{1.0, 0.25, 0.4});
    const geometry::TangentAnchor anchor = geometry::anchorAt(uProbe);
    const water::WaterFlowGrid grid = water::buildWaterFlowGrid(
        planet::planetTerrainContext(world.planet), world.sky.moon, anchor, 0.0, 0.0, world.planet.ocean.seaLevel, 0.2, 0.7, 9.0, 3.0, 12.0);
    require(grid.size == water::WaterFlowGridSize && grid.bedDepth.size() == size_t(water::WaterFlowGridSize * water::WaterFlowGridSize),
            "water::buildWaterFlowGrid populates a complete 64x64 coastal bathymetry & current grid");
    const water::WaterFlowSample fs = water::sampleWaterFlow(grid, 12.0, -8.0);
    require(fs.valid && std::isfinite(fs.bedDepth) && std::isfinite(fs.velX) && std::isfinite(fs.velZ)
                && fs.plumeTurbidity >= 0.0 && fs.plumeTurbidity <= 1.0,
            "water::sampleWaterFlow returns finite bathymetry, currents, and bounded estuarine plume");
    const water::WaveForcing forcing = water::computeWaveForcing(
        planet::planetTerrainContext(world.planet), anchor, 0.0, 0.0, 9.0, 3.0, world.planet.ocean.seaLevel, 0.2, fs.velX, fs.velZ, std::max(0.5, fs.bedDepth));
    require(forcing.fetchMeters >= 0.0 && forcing.fetchMeters <= 420000.0 && forcing.swellHeight >= 0.0 && forcing.swellHeight <= 2.15,
            "local forcing reports bounded wind fetch and boundary swell");
    const auto land = terrain::sampleTerrain(planet::planetTerrainContext(world.planet), anchor.up);
    const double drySea = std::min(world.planet.ocean.seaLevel, land.ground - 1.0);
    const water::WaveForcing dryForcing = water::computeWaveForcing(planet::planetTerrainContext(world.planet), anchor, 0.0, 0.0, 9.0, 3.0, drySea, 0.0, 0.0, 0.0, 40.0);
    require(dryForcing.fetchMeters == 0.0 && dryForcing.swellHeight == 0.0,
            "the dry query cannot acquire open-water fetch or swell");

    World openSea = world;
    std::fill(openSea.planet.topography.elevation.begin(), openSea.planet.topography.elevation.end(), float(world.planet.ocean.seaLevel - 2600.0));
    std::fill(openSea.planet.ocean.oceanMask.begin(), openSea.planet.ocean.oceanMask.end(), 1.0f);
    std::fill(openSea.planet.ocean.oceanWet.begin(), openSea.planet.ocean.oceanWet.end(), 1);
    const auto calmBasin = water::computeWaveForcing(planet::planetTerrainContext(openSea.planet), anchor, 0.0, 0.0, 0.0, 0.0, world.planet.ocean.seaLevel, 0.0);
    const auto windyBasin = water::computeWaveForcing(planet::planetTerrainContext(openSea.planet), anchor, 0.0, 0.0, -5.0, 2.0, world.planet.ocean.seaLevel, 0.0);
    require(calmBasin.fetchMeters == 0.0 && calmBasin.swellHeight > 1.0
                && calmBasin.swellHeight == windyBasin.swellHeight
                && calmBasin.swellDirX == windyBasin.swellDirX && calmBasin.swellDirZ == windyBasin.swellDirZ,
            "exposed ocean carries incoming swell with no local wind and keeps its direction when the wind turns");

    // Controlled descending reach ending at a dry bank. Wet faces and their
    // midpoint samples are fixed, so mass flow cannot appear in the dry cell.
    constexpr int n = water::WaterFlowGridSize;
    water::WaterFlowTerrain river;
    river.planetSeed = world.planet.seed;
    river.planetTime = world.planet.time;
    river.hasPlanet = true;
    river.anchor = anchor;
    river.originX = river.originZ = -4.0 * n;
    river.centers.assign(n * n, {100.0, ocean::DryWaterLevel, 0.0, false});
    river.midpoints.assign(2 * n * n, water::WaterFlowTerrain::Column{-40.0, 10.0, 0.0, false});
    const auto index = [](int x, int z) { return size_t(z) * n + size_t(x); };
    for (int z = 30; z <= 33; ++z) {
        for (int x = 24; x <= 34; ++x) {
            const double stage = 8.0 - 0.20 * (x - 24);
            const material::Material bed = z >= 32 ? material::Material::Silt : material::Material::Bedrock;
            river.centers[index(x, z)] = {stage - 0.4, stage, 80.0 * 31557600.0, false, bed};
        }
    }
    const auto reach = water::buildWaterFlowGrid(planet::planetTerrainContext(world.planet), world.sky.moon, anchor, 0.0, 0.0, world.planet.ocean.seaLevel,
                                          0.0, 0.0, 5.0, 0.0, 0.0, &river);
    const size_t middle = index(30, 31), bank = index(34, 31), dry = index(35, 31);
    require(reach.velX[middle] > 1.5f && reach.bankFoam[middle] == 0.0f
                && reach.velX[bank] == 0.0f && reach.bankFoam[bank] > 0.5f && reach.bankFoam[dry] == 0.0f,
            "only removed incoming normal flow foams at the obstruction and the bank blocks transport");
    require(reach.windFetch[middle] > 40.0f && reach.windFetch[index(24, 31)] == 4.0f
                && reach.windFetch[dry] == 0.0f, "inland wind fetch starts at connected upwind water and stops at a bank");
    require(reach.plumeTurbidity[index(30, 32)] > reach.plumeTurbidity[middle] + 0.05f,
            "the same current lifts a local optical sediment contribution over loose silt");
    for (auto& cell : river.centers) {
        if (cell.freshwaterLevel > ocean::DryWaterLevel) {
            cell.freshwaterLevel = 8.0;
            cell.ground = 7.6;
        }
    }
    const auto still = water::buildWaterFlowGrid(planet::planetTerrainContext(world.planet), world.sky.moon, anchor, 0.0, 0.0, world.planet.ocean.seaLevel,
                                          0.0, 0.0, 5.0, 0.0, 0.0, &river);
    require(still.bankFoam[bank] == 0.0f && still.plumeTurbidity[index(30, 32)] == 0.0f,
            "the same still shallow bed has no contact foam or resuspended sediment");

    // 7. Freshwater lake & river freezing (Stefan 1891; Ashton 1986; Gold 1971; Millero 1978).
    const auto warmLake = water::freshwaterIceState(8.0, 10.0, 0.0, 12.0, false);
    const auto coldLake = water::freshwaterIceState(-10.0, -6.0, 0.0, 12.0, false);
    const auto arcticLake = water::freshwaterIceState(-22.0, -14.0, 0.0, 12.0, false);
    const auto mildLake = water::freshwaterIceState(-2.0, -2.0, 0.0, 4.0, false);
    const auto fastRiverMild = water::freshwaterIceState(-2.0, -2.0, 120.0 * 31557600.0, 4.0, false, 1.5);
    const auto fastRiverArctic = water::freshwaterIceState(-15.0, -10.0, 120.0 * 31557600.0, 4.0, false, 1.5);
    const auto salineMild = water::freshwaterIceState(-1.2, -1.2, 0.0, 4.0, true);
    const auto shallowPond = water::freshwaterIceState(-18.0, -12.0, 0.0, 0.08, false);
    require(warmLake.cover == 0.0 && warmLake.thicknessM == 0.0 && !warmLake.walkable,
            "warm freshwater lake remains ice-free");
    require(coldLake.cover == 1.0 && coldLake.thicknessM >= 0.35 && coldLake.walkable
                && arcticLake.thicknessM > coldLake.thicknessM && coldLake.thicknessM > mildLake.thicknessM,
            "Stefan-law freshwater ice grows monotonically with coldness and becomes walkable >= 0.10 m");
    require(mildLake.cover > 0.5 && fastRiverMild.cover == 0.0 && fastRiverArctic.cover > 0.5,
            "fast turbulent river resists freezing at -2 C where a still lake freezes, but freezes in deep Arctic cold");
    require(salineMild.cover == 0.0 && water::freshwaterIceState(-1.2, -1.2, 0.0, 4.0, false).cover > 0.5,
            "saline inland pool uses Millero freezing-point depression below 0 C");
    require(shallowPond.thicknessM <= 0.08 * 0.90 + 1e-9 && !shallowPond.walkable,
            "shallow puddle ice thickness never exceeds available water depth");

    // water::WaterFlowGrid spatially resolves freezing in cold air (quiet lake freezes solid and damps surface flow).
    for (auto& cell : river.centers) {
        if (cell.freshwaterLevel > ocean::DryWaterLevel) cell.riverDischarge = 0.0;
    }
    const auto frozenStill = water::buildWaterFlowGrid(planet::planetTerrainContext(world.planet), world.sky.moon, anchor, 0.0, 0.0, world.planet.ocean.seaLevel,
                                                0.0, 0.0, 5.0, 0.0, 0.0, &river, nullptr, -18.0, 8.0);
    require(frozenStill.iceCover.size() == size_t(n) * size_t(n) && frozenStill.iceCover[middle] >= 0.99f
                && frozenStill.iceCover[dry] == 0.0f,
            "cold water::WaterFlowGrid populates freshwater iceCover on wet inland cells only");

    checkRetainedSeaCurrent();

    std::cout << "PASS [Waves] springTide=" << springCalm.tideHeight << "m stormHs=" << storm.significantHeight
              << "m bayHs=" << bayWaves.significantHeight << "m oceanHs=" << oceanWaves.significantHeight
              << "m vortexDrop=" << dropCenter << "m gridVortices=" << grid.vortices.size() << "\n";
}
