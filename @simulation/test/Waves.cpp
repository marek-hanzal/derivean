#include "astronomy/fn/Sky.hpp"
#include "geometry/constant/Sphere.hpp"
#include "water/fn/Waves.hpp"

#include <cmath>
#include <iostream>

using namespace derivean::sim;

namespace {

void require(bool condition, const char* message) {
    if (condition) return;
    std::cerr << "FAIL [Waves]: " << message << '\n';
    std::exit(1);
}

} // namespace

void testWaves() {
    const Vec3 observer{PlanetRadius, 0.0, 0.0};

    // 1. Astronomical spring vs neap tide & wind energy scaling.
    Sky springSky{};
    springSky.sun = {1.496e11, 0.0, 0.0};
    springSky.moon = {3.844e8, 0.0, 0.0}; // New Moon syzygy right overhead!

    Sky neapSky = springSky;
    neapSky.moon = {0.0, 3.844e8, 0.0};   // First Quarter quadrature!

    const WaveField springCalm = computeWaveField(springSky, observer, 0.0, 1.0, 0.0, 10.0);
    const WaveField neapCalm = computeWaveField(neapSky, observer, 0.0, 1.0, 0.0, 10.0);
    require(springCalm.springNeap > 0.99, "aligned Moon & Sun produce spring-tide syzygy");
    require(neapCalm.springNeap < 0.01, "orthogonal Moon & Sun produce neap quadrature");
    require(springCalm.tideHeight > 0.5 && springCalm.tideHeight > neapCalm.tideHeight + 0.5,
            "spring high tide under overhead Moon exceeds neap tide significantly");

    const WaveField storm = computeWaveField(springSky, observer, 0.0, 18.0, 6.0, 10.0, 1.0, 95000.0, 8.5);
    require(storm.significantHeight > springCalm.significantHeight * 3.0,
            "strong wind builds much higher significant wave height");
    require(storm.waveEnergy > springCalm.waveEnergy * 9.0,
            "wave energy scales quadratically with significant wave height");
    require(storm.barometricSurge > 0.55 && storm.barometricSurge < 0.72,
            "950 hPa cyclone raises ocean level by ~0.63 m via inverse barometer effect");
    require(storm.rainIntensity > 0.8 && springCalm.rainIntensity < 0.01,
            "rain intensity maps liquid precipitation cleanly to surface ripple drive");

    // 1b. Local water chemistry drives realistic Beer-Lambert absorption & scatter.
    const WaterChemistry tropicalClear{28.0, 35.0, 0.02, 0.3, 0.0, 4.6, 40.0};
    const WaterChemistry muddyClay{10.0, 8.0, 0.85, 0.0, 0.0, 4.6, 2.0};
    const WaveField clearSea = computeWaveField(springSky, observer, 0.0, 3.0, 0.0, 10.0, 1.0, 101325.0, 0.0, tropicalClear);
    const WaveField turbidSea = computeWaveField(springSky, observer, 0.0, 12.0, 0.0, 10.0, 1.0, 101325.0, 0.0, muddyClay);
    require(clearSea.absorption[2] < 0.025 && turbidSea.absorption[2] > clearSea.absorption[2] * 4.0,
            "tropical clear sea has crystal blue penetration while muddy clay shelf increases absorption");
    require(clearSea.scatter[2] > clearSea.scatter[0] * 10.0 && turbidSea.scatter[0] > clearSea.scatter[0] * 4.0,
            "clear ocean scatters jewel blue while suspended clay shifts scatter warmer");

    // 2. Shoaling & breaking near shore vs open water.
    const WaveSample shallow = sampleWaveField(storm, 12.0, 5.0, 0.25, true);
    const WaveSample deep = sampleWaveField(storm, 12.0, 5.0, 50.0, true);
    require(std::isfinite(shallow.height) && std::isfinite(deep.height), "wave samples are finite");
    require(std::abs(std::hypot(deep.normalX, deep.normalY, deep.normalZ) - 1.0) < 1e-6, "normal is unit length");

    // 3. Extensible radial impulses (volcano / earthquake / splash) propagate across BOTH oceans & lakes!
    WaveField lake = computeWaveField(springSky, observer, 120.0, 2.0, 0.0, 15.0);
    const WaveImpulse quake = makeWaveImpulse({0.0, 120.0, 0.0}, 10.0, 1e12, WaveImpulseKind::Earthquake);
    lake.impulses.push_back(quake);
    const double frontDist = quake.speed * 5.0; // after 5 seconds
    const WaveSample atFrontLake = sampleWaveField(lake, frontDist, 0.0, 12.0, false);
    const WaveSample farLake = sampleWaveField(lake, frontDist + 900.0, 0.0, 12.0, false);
    require(std::abs(atFrontLake.height) > std::abs(farLake.height) + 0.5,
            "earthquake wave impulse propagates radially across inland lake at its wave front");
    require(std::abs(farLake.height) < 0.35, "inland lake does not add ocean tide height");

    // 4. Pruning removes decayed impulses cleanly.
    std::vector<WaveImpulse> list{makeWaveImpulse({0, 0, 0}, 0.0, 500.0, WaveImpulseKind::Splash)};
    pruneWaveImpulses(list, 200.0);
    require(list.empty(), "expired splash impulses prune cleanly");

    std::cout << "PASS [Waves] springTide=" << springCalm.tideHeight << "m stormHs=" << storm.significantHeight
              << "m quakeFront=" << atFrontLake.height << "m\n";
}
