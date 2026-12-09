#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "post-impact-cooling/fn/BuildPostImpactCoolingSetup.hpp"
#include "post-impact-cooling/fn/EvaluatePostImpactCooling.hpp"
#include "post-impact-planet/fn/EvaluatePostImpactPlanetCooling.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "post-impact-planet-initial-state/fn/SeedPostImpactPlanetTemperature.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {

namespace {

[[nodiscard]] bool keepsInitialInventory(const sphere::VoronoiSphereGrid& grid) {
    using namespace postImpact;
    const auto offsets = seedPostImpactPlanetTemperature(grid, referenceImpactThermalSeed);
    const auto setup = buildPostImpactCoolingSetup(coolingSamplesPerDoubling);
    if (!setup) return false;
    double inventoryChange = 0.0;
    double totalRedistributedHeat = 0.0;
    for (std::size_t region = 0; region < offsets.size(); ++region) {
        PostImpactPlanetColumn column{setup->shells, mantlePotentialTemperatureKelvin + offsets[region]};
        if (!applyPostImpactColumnTemperatureOffset(column, setup->enthalpyTable, offsets[region])) return false;
        for (std::size_t layer = 0; layer < column.shells.size(); ++layer) {
            const auto& original = setup->shells[layer];
            const auto& seeded = column.shells[layer];
            const double heat = grid.cellAreasSquareMeters[region] *
                (seeded.initialEnthalpyJoulesPerSquareMeter - original.initialEnthalpyJoulesPerSquareMeter);
            inventoryChange += heat;
            totalRedistributedHeat += std::abs(heat);
            if (seeded.constituentsPerSquareMeter[0].massKilograms != original.constituentsPerSquareMeter[0].massKilograms ||
                seeded.constituentsPerSquareMeter[1].massKilograms != original.constituentsPerSquareMeter[1].massKilograms) return false;
        }
    }
    return totalRedistributedHeat > 0.0 && std::abs(inventoryChange) < 1.0e-12 * totalRedistributedHeat;
}

} // namespace

int runPostImpactPlanetCoolingTests() {
    using namespace postImpact;
    constexpr double tenDays = 10.0 * 86400.0;
    constexpr double julianYearSeconds = 365.25 * 86400.0;
    constexpr double solidControlAgeSeconds = 1000.0 * julianYearSeconds;
    const auto start = evaluatePostImpactPlanetCooling(0.0, false, std::nullopt);
    const auto uniform = evaluatePostImpactPlanetCooling(tenDays, false, std::nullopt);
    const auto radial = evaluatePostImpactCooling(tenDays);
    const auto sunlit = evaluatePostImpactPlanetCooling(tenDays, true, std::nullopt);
    const auto seeded = evaluatePostImpactPlanetCooling(0.0);
    const auto replayed = evaluatePostImpactPlanetCooling(0.0);
    const auto anotherSeed = evaluatePostImpactPlanetCooling(0.0, true, referenceImpactThermalSeed + 1U);
    const auto cooledSeed = evaluatePostImpactPlanetCooling(tenDays);
    const auto solidUniform = evaluatePostImpactPlanetCooling(solidControlAgeSeconds, false, std::nullopt);
    const auto solidRadial = evaluatePostImpactCooling(solidControlAgeSeconds);
    if (!start || !uniform || !radial || !sunlit || !seeded || !replayed || !anotherSeed || !cooledSeed ||
        !solidUniform || !solidRadial) return 1;

    const auto& grid = postImpactPlanetGrid();
    const auto [low, high] = std::ranges::minmax(sunlit->surfaceTemperaturesKelvin);
    const double residual = sunlit->storedEnergyLossJoules + sunlit->absorbedEnergyJoules - sunlit->radiatedEnergyJoules;
    const double projectedSunlight = astronomy::evaluatePlanetaryAstronomy({}, 0.0).solarConstantWattsPerSquareMeter *
        0.25 * grid.totalSurfaceAreaSquareMeters * tenDays;
    const bool uniformControl = std::ranges::all_of(start->surfaceTemperaturesKelvin, [](double temperature) {
        return temperature == mantlePotentialTemperatureKelvin;
    }) && std::ranges::all_of(uniform->surfaceTemperaturesKelvin, [&](double temperature) {
        return temperature == radial->surfaceTemperatureKelvin;
    }) && uniform->transferredHeatFromWarmRegionsJoules == 0.0 && uniform->absorbedEnergyJoules == 0.0;
    const bool sunlight = high > low && low >= radial->surfaceTemperatureKelvin &&
        sunlit->transferredHeatFromWarmRegionsJoules > 0.0 &&
        std::abs(sunlit->absorbedEnergyJoules - projectedSunlight) < 1.0e-12 * projectedSunlight &&
        std::abs(residual) < 1.0e-10 * sunlit->radiatedEnergyJoules;
    bool regions = grid.cellDirections.size() == postImpactPlanetRegionCount;
    for (std::size_t region = 0; region < grid.cellDirections.size(); ++region) {
        regions &= locatePostImpactPlanetRegion(grid.cellDirections[region]) == region;
    }
    const auto [seedLow, seedHigh] = std::ranges::minmax(seeded->surfaceTemperaturesKelvin);
    const auto [cooledLow, cooledHigh] = std::ranges::minmax(cooledSeed->surfaceTemperaturesKelvin);
    const double seededResidual = cooledSeed->storedEnergyLossJoules + cooledSeed->absorbedEnergyJoules - cooledSeed->radiatedEnergyJoules;
    const bool impact = seedLow < mantlePotentialTemperatureKelvin && seedHigh > mantlePotentialTemperatureKelvin &&
        seedHigh - seedLow <= initialImpactHemisphericContrastKelvin &&
        seeded->surfaceTemperaturesKelvin == replayed->surfaceTemperaturesKelvin &&
        seeded->surfaceTemperaturesKelvin != anotherSeed->surfaceTemperaturesKelvin &&
        cooledHigh - cooledLow > high - low && cooledSeed->transferredHeatFromWarmRegionsJoules > 0.0 &&
        std::abs(seededResidual) < 1.0e-10 * cooledSeed->radiatedEnergyJoules && keepsInitialInventory(grid);
    const bool contractionAtReset = seeded->solidLidVolumeChangeCubicMeters == 0.0 &&
        std::ranges::all_of(seeded->surfaceContraction, [](const auto& contraction) {
        return contraction.solidDepthMeters == 0.0 && contraction.volumeChangeCubicMetersPerSquareMeter == 0.0;
    });
    const double uniformVolume = solidRadial->volumeChangeCubicMetersPerSquareMeter * grid.totalSurfaceAreaSquareMeters;
    const bool uniformContraction = uniformVolume < 0.0 &&
        std::abs(solidUniform->solidLidVolumeChangeCubicMeters - uniformVolume) < 1e-12 * std::abs(uniformVolume) &&
        std::ranges::all_of(solidUniform->surfaceContraction, [&](const auto& contraction) {
            return contraction.solidDepthMeters == solidRadial->solidSurfaceDepthMeters &&
                contraction.volumeChangeCubicMetersPerSquareMeter == solidRadial->volumeChangeCubicMetersPerSquareMeter;
    });
    const auto measureContractionAtYears = [](double years, bool expectRegionalRelief) {
        const auto cooling = evaluatePostImpactPlanetCooling(years * julianYearSeconds);
        if (!cooling) return false;
        const auto [low, high] = std::ranges::minmax(cooling->surfaceContraction, {},
            &PostImpactSurfaceContraction::volumeChangeCubicMetersPerSquareMeter);
        const auto& grid = postImpactPlanetGrid();
        double reconstructedVolume = 0.0;
        for (std::size_t region = 0; region < cooling->surfaceContraction.size(); ++region) {
            reconstructedVolume += grid.cellAreasSquareMeters[region] *
                cooling->surfaceContraction[region].volumeChangeCubicMetersPerSquareMeter;
        }
        const double error = (cooling->storedEnergyLossJoules + cooling->absorbedEnergyJoules -
            cooling->radiatedEnergyJoules) / cooling->radiatedEnergyJoules;
        const bool valid = std::ranges::all_of(cooling->surfaceContraction, [](const auto& reading) {
            return std::isfinite(reading.solidDepthMeters) && reading.solidDepthMeters >= 0.0 &&
                std::isfinite(reading.volumeChangeCubicMetersPerSquareMeter) && reading.volumeChangeCubicMetersPerSquareMeter <= 0.0;
        }) && cooling->solidLidVolumeChangeCubicMeters == reconstructedVolume && std::abs(error) < 1.0e-10 &&
            (expectRegionalRelief ? low.volumeChangeCubicMetersPerSquareMeter < high.volumeChangeCubicMetersPerSquareMeter :
                low.volumeChangeCubicMetersPerSquareMeter == 0.0 && high.volumeChangeCubicMetersPerSquareMeter == 0.0);
        const auto [shallow, deep] = std::ranges::minmax(cooling->surfaceContraction, {},
            &PostImpactSurfaceContraction::solidDepthMeters);
        std::printf("[post-impact-relief] %s | %.0f yr: solid depth %.9g to %.9g m, volume change %+.9g to %+.9g m3/m2, thermal residual %+.3e\n",
            valid ? "PASS" : "FAIL", years, shallow.solidDepthMeters, deep.solidDepthMeters,
            low.volumeChangeCubicMetersPerSquareMeter, high.volumeChangeCubicMetersPerSquareMeter, error);
        return valid;
    };
    const bool tenYearRelief = measureContractionAtYears(10.0, false);
    const bool thousandYearRelief = measureContractionAtYears(1000.0, true);
    const bool hundredThousandYearRelief = measureContractionAtYears(100000.0, true);
    const bool relief = contractionAtReset && uniformContraction && tenYearRelief && thousandYearRelief && hundredThousandYearRelief;
    std::printf("[post-impact-planet] %s | uniform=%d regions=%d; %.3f–%.3f K at 10 days, energy residual %+.3e\n",
        uniformControl && sunlight && regions ? "PASS" : "FAIL", uniformControl, regions,
        low, high, residual / sunlit->radiatedEnergyJoules);
    std::printf("[post-impact-seed] %s | %.3f–%.3f K at reset, %.3f–%.3f K at 10 days, energy residual %+.3e\n",
        impact ? "PASS" : "FAIL", seedLow, seedHigh, cooledLow, cooledHigh, seededResidual / cooledSeed->radiatedEnergyJoules);
    std::printf("[post-impact-relief] %s | reset flat=%d uniform radial agreement=%d\n",
        relief ? "PASS" : "FAIL", contractionAtReset, uniformContraction);
    return uniformControl && sunlight && regions && impact && relief ? 0 : 1;
}

} // namespace derivean::simulation::test
