#include "SharedPostImpactSessionFixture.hpp"
#include "TestParallelExecutor.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "post-impact-cooling/fn/BuildPostImpactCoolingSetup.hpp"
#include "post-impact-cooling/fn/EvaluatePostImpactCooling.hpp"
#include "post-impact-cooling/fn/MeasurePostImpactSolidDepth.hpp"
#include "post-impact-lid-load/fn/MeasurePostImpactLidBoundaryLoad.hpp"
#include "post-impact-planet-initial-state/fn/SeedPostImpactPlanetTemperature.hpp"
#include "post-impact-planet/fn/EvaluatePostImpactPlanetCooling.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "post-impact-relief/fn/MeasurePostImpactLidVolumeChange.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {

namespace {

[[nodiscard]] bool keepsInitialInventory(const sphere::VoronoiSphereGrid& grid) {
    using namespace postImpact;
    const auto offsets = seedPostImpactPlanetTemperature(grid, referenceImpactThermalSeed);
    const auto setup = buildPostImpactCoolingSetup(coolingSamplesPerDoubling, PostImpactPhaseLaw::PressureDependent);
    if (!setup) {
        return false;
    }
    double inventoryChange = 0.0;
    double totalRedistributedHeat = 0.0;
    for (std::size_t region = 0; region < offsets.size(); ++region) {
        PostImpactPlanetColumn column{setup->shells, mantlePotentialTemperatureKelvin + offsets[region]};
        if (!applyPostImpactColumnTemperatureOffset(column, setup->enthalpyTable, offsets[region])) {
            return false;
        }
        for (std::size_t layer = 0; layer < column.shells.size(); ++layer) {
            const auto& original = setup->shells[layer];
            const auto& seeded = column.shells[layer];
            const double heat = grid.cellAreasSquareMeters[region] * (seeded.initialEnthalpyJoulesPerSquareMeter -
                                                                      original.initialEnthalpyJoulesPerSquareMeter);
            inventoryChange += heat;
            totalRedistributedHeat += std::abs(heat);
            if (seeded.constituentsPerSquareMeter[0].massKilograms !=
                    original.constituentsPerSquareMeter[0].massKilograms ||
                seeded.constituentsPerSquareMeter[1].massKilograms !=
                    original.constituentsPerSquareMeter[1].massKilograms) {
                return false;
            }
        }
    }
    return totalRedistributedHeat > 0.0 && std::abs(inventoryChange) < 1.0e-12 * totalRedistributedHeat;
}

[[nodiscard]] bool readsInheritedSolidAtTimeZero() {
    using namespace postImpact;
    auto session = buildPostImpactPlanetSession(false, std::nullopt);
    if (!session) {
        return false;
    }
    // Controlled alternate boundary condition: begin with a shallow solid skin in one region.
    const double surfaceTemperature =
        session->setup.shells.front().constituentsPerSquareMeter.front().enthalpy.fusion.solidusKelvin - 100.0;
    session->confirmed.columns.front().surfaceTemperatureKelvin = surfaceTemperature;
    const auto& shells = session->setup.shells;
    const double depth = measurePostImpactSolidDepthMeters(shells, surfaceTemperature);
    session->initialLidVolumeChangeCubicMetersPerSquareMeter.front() =
        measurePostImpactLidVolumeChange(shells, surfaceTemperature, depth).totalCubicMetersPerSquareMeter;
    const auto initial = samplePostImpactPlanetCooling(*session, 0.0);
    return initial && depth > 0.0 && depth < shells.front().midpointDepthMeters &&
           initial->surfaceContraction.front().solidDepthMeters == depth &&
           initial->surfaceContraction.front().volumeChangeCubicMetersPerSquareMeter == 0.0 &&
           initial->solidLidVolumeChangeCubicMeters == 0.0;
}

[[nodiscard]] bool verifiesLidLoadAgainstControlledStrips() {
    using namespace postImpact;
    using thermoelasticStrip::ThermalStrainSample;
    constexpr std::array<ThermalStrainSample, 2> colder{{{0.0, -0.003}, {4.0, -0.001}}};
    constexpr std::array<ThermalStrainSample, 2> warmer{{{0.0, -0.001}, {2.0, -0.001}}};
    const auto readout = measurePostImpactLidBoundaryLoad(colder, warmer);
    const auto reversed = measurePostImpactLidBoundaryLoad(warmer, colder);
    const auto equal = measurePostImpactLidBoundaryLoad(colder, colder);
    const auto disconnected = measurePostImpactLidBoundaryLoad(colder, {});
    // The colder profile averages -0.0025 in the first two metres. Force balance
    // gives a common strain of -0.00175 for both equal sections.
    constexpr double modulus = silicateElasticity::forsteriteYoungModulusPascalsAt1200Kelvin;
    constexpr double expectedStress = 0.00075 * modulus;
    constexpr double expectedForcePerWidth = expectedStress * 2.0;
    // Ramp the free-strain mismatch from 0 to 0.0015. The triangular force curve
    // supplies the work per metre of length and of the two combined strip widths.
    constexpr double expectedWorkPerArea = 0.25 * expectedForcePerWidth * 0.0015;
    const auto agrees = [](double actual, double expected) {
        return std::abs(actual - expected) < 1e-12 * std::abs(expected);
    };
    return readout.sharedSolidDepthMeters == 2.0 && agrees(readout.compatibleStrain, -0.00175) &&
           agrees(readout.firstStressPascals, expectedStress) &&
           agrees(readout.firstForcePerWidthNewtonsPerMeter, expectedForcePerWidth) &&
           agrees(readout.elasticEnergyJoulesPerSquareMeter, expectedWorkPerArea) &&
           reversed.firstStressPascals == -readout.firstStressPascals &&
           reversed.firstForcePerWidthNewtonsPerMeter == -readout.firstForcePerWidthNewtonsPerMeter &&
           reversed.elasticEnergyJoulesPerSquareMeter == readout.elasticEnergyJoulesPerSquareMeter &&
           equal.firstStressPascals == 0.0 && equal.elasticEnergyJoulesPerSquareMeter == 0.0 &&
           disconnected.sharedSolidDepthMeters == 0.0 && disconnected.firstStressPascals == 0.0 &&
           disconnected.elasticEnergyJoulesPerSquareMeter == 0.0;
}

[[nodiscard]] bool verifiesRegionalLoads(const postImpact::PostImpactPlanetCooling& cooling, bool expectLoad) {
    const auto& edges = postImpact::postImpactPlanetGrid().edges;
    double strongestForce = 0.0;
    double strongestStress = 0.0;
    double strongestDepth = 0.0;
    for (std::size_t edgeIndex = 0U; edgeIndex < edges.size(); ++edgeIndex) {
        const auto& load = cooling.lidBoundaryLoads[edgeIndex];
        const auto& edge = edges[edgeIndex];
        const double commonDepth = std::min(cooling.surfaceContraction[edge.firstCellIndex].solidDepthMeters,
                                            cooling.surfaceContraction[edge.secondCellIndex].solidDepthMeters);
        if (load.sharedSolidDepthMeters != commonDepth || !std::isfinite(load.firstStressPascals) ||
            !std::isfinite(load.elasticEnergyJoulesPerSquareMeter) || load.elasticEnergyJoulesPerSquareMeter < 0.0 ||
            (load.firstForcePerWidthNewtonsPerMeter == 0.0) != (load.elasticEnergyJoulesPerSquareMeter == 0.0)) {
            return false;
        }
        const double magnitude = std::abs(load.firstForcePerWidthNewtonsPerMeter);
        if (magnitude > strongestForce) {
            strongestForce = magnitude;
            strongestStress = std::abs(load.firstStressPascals);
            strongestDepth = commonDepth;
        }
    }
    const bool passed = (strongestForce > 0.0) == expectLoad;
    std::printf("[post-impact-lid-load] %s | peak %.6g N/m, stress %.6g MPa, shared solid depth %.6g m\n",
                passed ? "PASS" : "FAIL", strongestForce, strongestStress / 1e6, strongestDepth);
    return passed;
}

} // namespace

int runPostImpactPlanetCoolingTests() {
    using namespace postImpact;
    constexpr double tenDays = 10.0 * 86400.0;
    constexpr double julianYearSeconds = 365.25 * 86400.0;
    constexpr double solidControlAgeSeconds = 1000.0 * julianYearSeconds;
    const auto executor = makeTestParallelExecutor();
    const auto start = evaluatePostImpactPlanetCooling(0.0, false, std::nullopt, executor);
    const auto uniform = evaluatePostImpactPlanetCooling(tenDays, false, std::nullopt, executor);
    const auto radial = evaluatePostImpactCooling(tenDays, coolingSamplesPerDoubling, bareSurfaceEmissivity,
                                                  MantleConvection::Enabled, PostImpactPhaseLaw::PressureDependent);
    const auto sunlit = evaluatePostImpactPlanetCooling(tenDays, true, std::nullopt, executor);
    const auto seeded = evaluatePostImpactPlanetCooling(0.0, true, referenceImpactThermalSeed, executor);
    const auto replayed = evaluatePostImpactPlanetCooling(0.0, true, referenceImpactThermalSeed, executor);
    const auto anotherSeed = evaluatePostImpactPlanetCooling(0.0, true, referenceImpactThermalSeed + 1U, executor);
    const auto cooledSeed = evaluatePostImpactPlanetCooling(tenDays, true, referenceImpactThermalSeed, executor);
    const auto solidUniform = evaluatePostImpactPlanetCooling(solidControlAgeSeconds, false, std::nullopt, executor);
    const auto solidRadial =
        evaluatePostImpactCooling(solidControlAgeSeconds, coolingSamplesPerDoubling, bareSurfaceEmissivity,
                                  MantleConvection::Enabled, PostImpactPhaseLaw::PressureDependent);
    if (!start || !uniform || !radial || !sunlit || !seeded || !replayed || !anotherSeed || !cooledSeed ||
        !solidUniform || !solidRadial) {
        return 1;
    }

    const auto& grid = postImpactPlanetGrid();
    const auto [low, high] = std::ranges::minmax(sunlit->surfaceTemperaturesKelvin);
    const double residual =
        sunlit->storedEnergyLossJoules + sunlit->absorbedEnergyJoules - sunlit->radiatedEnergyJoules;
    const double projectedSunlight = astronomy::evaluatePlanetaryAstronomy({}, 0.0).solarConstantWattsPerSquareMeter *
                                     0.25 * grid.totalSurfaceAreaSquareMeters * tenDays;
    const bool uniformControl = std::ranges::all_of(start->surfaceTemperaturesKelvin,
                                                    [](double temperature) {
                                                        return temperature == mantlePotentialTemperatureKelvin;
                                                    }) &&
                                std::ranges::all_of(uniform->surfaceTemperaturesKelvin,
                                                    [&](double temperature) {
                                                        return temperature == radial->surfaceTemperatureKelvin;
                                                    }) &&
                                uniform->transferredHeatFromWarmRegionsJoules == 0.0 &&
                                uniform->absorbedEnergyJoules == 0.0;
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
    const double seededResidual =
        cooledSeed->storedEnergyLossJoules + cooledSeed->absorbedEnergyJoules - cooledSeed->radiatedEnergyJoules;
    const bool impact = seedLow < mantlePotentialTemperatureKelvin && seedHigh > mantlePotentialTemperatureKelvin &&
                        seedHigh - seedLow <= initialImpactHemisphericContrastKelvin &&
                        seeded->surfaceTemperaturesKelvin == replayed->surfaceTemperaturesKelvin &&
                        seeded->surfaceTemperaturesKelvin != anotherSeed->surfaceTemperaturesKelvin &&
                        cooledHigh - cooledLow > high - low && cooledSeed->transferredHeatFromWarmRegionsJoules > 0.0 &&
                        std::abs(seededResidual) < 1.0e-10 * cooledSeed->radiatedEnergyJoules &&
                        keepsInitialInventory(grid);
    const bool origin = seeded->origin.impactSeed == referenceImpactThermalSeed &&
                        seeded->origin.initialMinimumSurfaceTemperatureKelvin == seedLow &&
                        seeded->origin.initialMaximumSurfaceTemperatureKelvin == seedHigh &&
                        seeded->origin == replayed->origin && seeded->origin == cooledSeed->origin &&
                        anotherSeed->origin.impactSeed == referenceImpactThermalSeed + 1U &&
                        seeded->storedEnergyLossJoules == 0.0 && seeded->radiatedEnergyJoules == 0.0 &&
                        seeded->absorbedEnergyJoules == 0.0 && readsInheritedSolidAtTimeZero();
    const bool contractionAtReset =
        seeded->solidLidVolumeChangeCubicMeters == 0.0 &&
        std::ranges::all_of(seeded->surfaceContraction, [](const auto& contraction) {
            return contraction.solidDepthMeters == 0.0 && contraction.volumeChangeCubicMetersPerSquareMeter == 0.0;
        });
    const double uniformVolume = solidRadial->volumeChangeCubicMetersPerSquareMeter * grid.totalSurfaceAreaSquareMeters;
    const bool uniformContraction =
        uniformVolume < 0.0 &&
        std::abs(solidUniform->solidLidVolumeChangeCubicMeters - uniformVolume) < 1e-12 * std::abs(uniformVolume) &&
        std::ranges::all_of(
            solidUniform->surfaceContraction,
            [&](const auto& contraction) {
                return contraction.solidDepthMeters == solidRadial->solidSurfaceDepthMeters &&
                       contraction.volumeChangeCubicMetersPerSquareMeter ==
                           solidRadial->volumeChangeCubicMetersPerSquareMeter;
            });
    auto reliefSession = buildPostImpactPlanetSession(true, referenceImpactThermalSeed);
    if (!reliefSession) {
        return 1;
    }
    const auto measureContractionAtYears = [&](double years, bool expectRegionalRelief) {
        const auto cooling = samplePostImpactPlanetCooling(*reliefSession, years * julianYearSeconds, executor);
        if (!cooling || !cooling->lidDeformation) {
            return false;
        }
        const auto& fault = *cooling->lidDeformation;
        std::printf("[post-impact-lid-slip] %.0f yr: edge %zu, free %+.6f m, slip %+.6f m, fracture %.2f yr\n", years,
                    fault.edgeIndices.front(), fault.shear.contacts.front().loading.imposedOffsetMeters,
                    fault.shear.contacts.front().bands.front().slipMeters,
                    fault.shear.contacts.front().bands.front().fractureAgeSeconds.value_or(0.0) / julianYearSeconds);
        if (years == 100000.0 && (!fault.shear.contacts.front().bands.front().fractureAgeSeconds ||
                                  fault.shear.contacts.front().bands.front().slipMeters == 0.0)) {
            return false;
        }
        const auto [low, high] = std::ranges::minmax(
            cooling->surfaceContraction, {}, &PostImpactSurfaceContraction::volumeChangeCubicMetersPerSquareMeter);
        const auto& grid = postImpactPlanetGrid();
        double reconstructedVolume = 0.0;
        for (std::size_t region = 0; region < cooling->surfaceContraction.size(); ++region) {
            reconstructedVolume += grid.cellAreasSquareMeters[region] *
                                   cooling->surfaceContraction[region].volumeChangeCubicMetersPerSquareMeter;
        }
        const double error =
            (cooling->storedEnergyLossJoules + cooling->absorbedEnergyJoules - cooling->radiatedEnergyJoules) /
            cooling->radiatedEnergyJoules;
        const bool valid =
            std::ranges::all_of(cooling->surfaceContraction,
                                [](const auto& reading) {
                                    return std::isfinite(reading.solidDepthMeters) && reading.solidDepthMeters >= 0.0 &&
                                           std::isfinite(reading.volumeChangeCubicMetersPerSquareMeter) &&
                                           reading.volumeChangeCubicMetersPerSquareMeter <= 0.0;
                                }) &&
            cooling->solidLidVolumeChangeCubicMeters == reconstructedVolume && std::abs(error) < 1.0e-10 &&
            (expectRegionalRelief
                 ? low.volumeChangeCubicMetersPerSquareMeter < high.volumeChangeCubicMetersPerSquareMeter
                 : low.volumeChangeCubicMetersPerSquareMeter == 0.0 &&
                       high.volumeChangeCubicMetersPerSquareMeter == 0.0);
        const auto [shallow, deep] =
            std::ranges::minmax(cooling->surfaceContraction, {}, &PostImpactSurfaceContraction::solidDepthMeters);
        std::printf("[post-impact-relief] %s | %.0f yr: solid depth %.9g to %.9g m, volume change %+.9g to %+.9g "
                    "m3/m2, thermal residual %+.3e\n",
                    valid ? "PASS" : "FAIL", years, shallow.solidDepthMeters, deep.solidDepthMeters,
                    low.volumeChangeCubicMetersPerSquareMeter, high.volumeChangeCubicMetersPerSquareMeter, error);
        return valid && verifiesRegionalLoads(*cooling, expectRegionalRelief);
    };
    const bool tenYearRelief = measureContractionAtYears(10.0, false);
    const auto& shared700Session = sharedDefaultSeedSessionAt700Years();
    if (!shared700Session) {
        return 1;
    }
    reliefSession = *shared700Session;
    const bool thousandYearRelief = measureContractionAtYears(1000.0, true);
    const bool hundredThousandYearRelief = measureContractionAtYears(100000.0, true);
    const bool relief =
        contractionAtReset && uniformContraction && tenYearRelief && thousandYearRelief && hundredThousandYearRelief;
    std::printf("[post-impact-planet] %s | uniform=%d regions=%d; %.3f–%.3f K at 10 days, energy residual %+.3e\n",
                uniformControl && sunlight && regions ? "PASS" : "FAIL", uniformControl, regions, low, high,
                residual / sunlit->radiatedEnergyJoules);
    std::printf("[post-impact-seed] %s | %.3f–%.3f K at reset, %.3f–%.3f K at 10 days, energy residual %+.3e\n",
                impact ? "PASS" : "FAIL", seedLow, seedHigh, cooledLow, cooledHigh,
                seededResidual / cooledSeed->radiatedEnergyJoules);
    std::printf("[post-impact-relief] %s | reset flat=%d uniform radial agreement=%d\n", relief ? "PASS" : "FAIL",
                contractionAtReset, uniformContraction);
    const bool load = verifiesLidLoadAgainstControlledStrips() && verifiesRegionalLoads(*seeded, false) &&
                      verifiesRegionalLoads(*solidUniform, false);
    std::printf("[post-impact-lid-load] %s | compared with force balance and loading work\n", load ? "PASS" : "FAIL");
    std::printf("[post-impact-origin] %s | stable initial inventory readings and physical diagnostics at zero\n",
                origin ? "PASS" : "FAIL");
    return uniformControl && sunlight && regions && impact && origin && relief && load ? 0 : 1;
}

} // namespace derivean::simulation::test
