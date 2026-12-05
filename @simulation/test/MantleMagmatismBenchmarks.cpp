// Quantitative paper-truth benchmarks for @simulation/src/mantle/ & @simulation/src/magmatism/ (Wave 1).
// Locks Katz (2003), Turcotte & Schubert (2014), Solomatov (1995), Barnes et al. (2020) / Nimmo (2015),
// Hager & Richards (1989) / Kramer et al. (2021), and Bower et al. (2022) equations & constants.
#include "magmatism/fn/MeltSupply.hpp"
#include "mantle/constant/Mantle.hpp"
#include "mantle/fn/CoreHeat.hpp"
#include "mantle/fn/Mantle.hpp"
#include "mantle/fn/MantleMelting.hpp"
#include "mantle/fn/MantleStokes.hpp"
#include "mantle/fn/MantleWater.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "petrology/constant/Crust.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/Planet.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>

using namespace derivean;

namespace {

void require(bool condition, const char* message) {
    if (condition) return;
    std::cerr << "MantleMagmatismBenchmarks failed: " << message << '\n';
    std::exit(1);
}

void requireNear(double got, double expected, double relTol, const char* label) {
    const double scale = std::max(1.0e-30, std::abs(expected));
    const double relErr = std::abs(got - expected) / scale;
    if (relErr <= relTol) return;
    std::cerr << "MantleMagmatismBenchmarks failed [" << label << "]: got=" << got
              << " expected=" << expected << " relErr=" << relErr << " tol=" << relTol << '\n';
    std::exit(1);
}

void checkKatzDecompressionAndRoof() {
    // Katz, Spiegelman & Langmuir (2003) / White & McKenzie (1989) decompression melting column.
    // Dry MORB Tp = 1600 K, lid = 7 km -> ~5.80 km melt column (~6.40 km basalt crust).
    const auto dryMorb = mantle::decompressionMelting(1600.0, 7'000.0, 0.0, 0.0);
    requireNear(dryMorb.sourceDepthM, 66'715.0, 5.0e-3, "Katz03 MORB 1600K sourceDepth");
    requireNear(dryMorb.meltColumnM, 5'798.3, 1.0e-2, "Katz03 MORB 1600K meltColumn");
    requireNear(dryMorb.meltPotentialK, 1570.50, 2.0e-3, "Katz03 MORB 1600K meltPotentialK");

    // Hot plume Tp = 1700 K, lid = 7 km -> ~14.44 km melt column (~15.94 km basalt crust).
    const auto hotPlume = mantle::decompressionMelting(1700.0, 7'000.0, 0.0, 0.0);
    requireNear(hotPlume.sourceDepthM, 106'189.0, 5.0e-3, "Katz03 hot plume 1700K sourceDepth");
    requireNear(hotPlume.meltColumnM, 14'443.2, 1.0e-2, "Katz03 hot plume 1700K meltColumn");

    // Hydrous mantle Tp = 1600 K, lid = 7 km, 500 ppm H2O -> ~8.13 km melt column.
    const auto wetMorb = mantle::decompressionMelting(1600.0, 7'000.0, 0.0, 0.0005);
    requireNear(wetMorb.sourceDepthM, 124'033.0, 1.0e-2, "Katz03 hydrous 500ppm sourceDepth");
    requireNear(wetMorb.meltColumnM, 8'130.5, 2.0e-2, "Katz03 hydrous 500ppm meltColumn");

    // Bug M3 lock: no discontinuous jump at 2805 K (liquidusPotential now uses 5 GPa peak ~2833 K).
    const auto loLiq = mantle::decompressionMelting(2800.0, 7'000.0, 0.0, 0.0);
    const auto hiLiq = mantle::decompressionMelting(2810.0, 7'000.0, 0.0, 0.0);
    require(hiLiq.meltColumnM >= loLiq.meltColumnM && hiLiq.meltColumnM < loLiq.meltColumnM * 1.02,
            "dry melting table must be smooth across 2805 K (no 10 GPa liquidus discontinuity)");

    // Bug M2 lock: self-consistent MOR roof converges smoothly to ~6-7 km at Tp = 1600 K and is monotonic.
    const auto dryWater = mantle::prepareMantleWaterLookup(0.0);
    const double roof1600 = mantle::solveSelfConsistentMeltRoofM(1600.0, 0.0, 100'000.0, 0.0, dryWater);
    require(roof1600 > 5'500.0 && roof1600 < 7'000.0, "self-consistent MOR melt roof at 1600 K ~ 6 km");
    const double roof1650 = mantle::solveSelfConsistentMeltRoofM(1650.0, 0.0, 100'000.0, 0.0, dryWater);
    require(roof1650 > roof1600, "self-consistent melt roof increases monotonically with potential temperature");
}

void checkRadiogenicAndSilicateThermal() {
    // Turcotte & Schubert (2014) Table 4.2 / Jaupart et al. (2015) U/Th/K radiogenic decay.
    requireNear(mantle::radiogenicHeatAt(0.0), 5.089172, 1.0e-5, "TS14 radiogenic t=0");
    requireNear(mantle::radiogenicHeatAt(1.5e9), 2.441553, 1.0e-5, "TS14 radiogenic t=1.5 Ga");
    requireNear(mantle::radiogenicHeatAt(4.5e9), 1.000000, 1.0e-6, "TS14 radiogenic t=4.5 Ga");

    // Solomatov (1995) Eq. 29 / Lebrun et al. (2013) silicate mantle thermal state.
    requireNear(mantle::mantleSolidViscosityRatio(1600.0), 1.0, 1.0e-6, "Ref Earth viscosity ratio");
    requireNear(mantle::shallowMeltFraction(1600.0), 0.0250, 2.0e-2, "Ref Earth shallow melt fraction");
    requireNear(mantle::mantleSolidFraction(1600.0), 1.0, 1.0e-6, "Ref Earth solid mantle fraction");
    requireNear(mantle::mantleBoundaryDepth(1600.0, 288.0, 1.0), 57'536.9, 5.0e-3, "Ref mobile Earth TBL depth");
    requireNear(mantle::mantleBoundaryDepth(1600.0, 288.0, 0.0), 835'797.9, 5.0e-3, "Solomatov95 stagnant TBL depth");
    requireNear(mantle::mantleConvectionSpeed(1600.0, 288.0), 0.04, 1.0e-4, "Ref Earth plate speed 4 cm/yr");
    requireNear(mantle::mantleSolidViscosityRatio(1800.0), 0.13472, 1.0e-3, "Archean 1800 K viscosity ratio");
}

void checkCoreCoolingAndLindemann() {
    // Barnes et al. (2020) App. K / Nimmo (2015) core adiabat, Lindemann inner core & CMB flux.
    requireNear(mantle::innerCoreRadiusM(4200.0), 0.0, 1.0e-12, "Molten core at 4200 K");
    requireNear(mantle::coreEnthalpyJm2(4200.0), 1.685963e16, 1.0e-4, "Core enthalpy 4200 K");
    requireNear(mantle::cmbHeatFluxSurfaceWm2(4200.0, 1600.0), 0.029912, 1.0e-3, "CMB flux 4200 K (~15.3 TW)");
    requireNear(mantle::innerCoreRadiusM(4110.0), 1'213'388.0, 1.0e-3, "Modern-like inner core 4110 K (~1221 km)");
    requireNear(mantle::cmbHeatFluxSurfaceWm2(4110.0, 1600.0), 0.026970, 1.0e-3, "CMB flux 4110 K (~13.8 TW)");
    requireNear(mantle::innerCoreRadiusM(4000.0), 2'535'705.0, 1.0e-3, "Cooled inner core 4000 K");
}

void checkTwoAndThreeLayerStokesKernels() {
    // Hager & Richards (1989) Fig. 2 / Kramer, Davies & Wilson (2021) §2.3 free-slip spherical-shell Stokes.
    constexpr double InnerR = (6'371'000.0 - mantle::MantleShellDepthM) / 6'371'000.0;
    constexpr double IfaceR = (6'371'000.0 - mantle::MantleUpperLayerDepthM) / 6'371'000.0;

    requireNear(mantle::mantleStokesShellDynamicKernel(2, 1.0, InnerR), 0.435124, 1.0e-4, "Stokes iso whole l=2");
    requireNear(mantle::mantleStokesShellDynamicKernel(4, 1.0, InnerR), 0.434383, 1.0e-4, "Stokes iso whole l=4");
    requireNear(mantle::mantleStokesShellDynamicKernel(8, 1.0, InnerR), 0.311830, 1.0e-4, "Stokes iso whole l=8");
    requireNear(mantle::mantleStokesShellDynamicKernel(2, 1.0, 0.95), 0.933220, 1.0e-4, "Stokes iso shallow 0.95 l=2");
    requireNear(mantle::mantleStokesShellDynamicKernel(2, 20.0, IfaceR), 0.753134, 1.0e-4, "Stokes 20x upper l=2");
    requireNear(mantle::mantleStokesShellDynamicKernel(4, 20.0, IfaceR), 0.610105, 1.0e-4, "Stokes 20x upper l=4");

    // Bug M1 lock: interior baseRadius with vr=1 or vr=20 matches exact 3-layer Stokes kernels & interface continuity.
    requireNear(mantle::mantleStokesShellDynamicKernel(2, 1.0, 0.70), 0.610629, 1.0e-4, "Stokes iso baseRadius=0.70 l=2");
    requireNear(mantle::mantleStokesShellDynamicKernel(2, 20.0, 0.95), 0.872645, 1.0e-4, "Stokes 20x baseRadius=0.95 l=2");
    requireNear(mantle::mantleStokesShellDynamicKernel(2, 20.0, 0.70), 0.485993, 1.0e-4, "Stokes 20x baseRadius=0.70 l=2");
    const double kBelow = mantle::mantleStokesShellDynamicKernel(2, 20.0, IfaceR - 1.0e-4);
    const double kAt = mantle::mantleStokesShellDynamicKernel(2, 20.0, IfaceR);
    const double kAbove = mantle::mantleStokesShellDynamicKernel(2, 20.0, IfaceR + 1.0e-4);
    requireNear(kBelow, kAt, 1.0e-3, "Stokes 3-layer continuity below 660 km interface");
    requireNear(kAbove, kAt, 1.0e-3, "Stokes 3-layer continuity above 660 km interface");

    const auto topo = mantle::mantleStokesDynamicTopographyKernels();
    const auto gains = mantle::mantleStokesTangentialGains();
    requireNear(topo[2], 0.468948, 1.0e-4, "Composite Stokes H_2");
    requireNear(topo[4], 0.341506, 1.0e-4, "Composite Stokes H_4");
    requireNear(gains[2], -2.656365e-4, 1.0e-4, "Composite Stokes gain l=2");
    requireNear(mantle::mantleStokesBuoyancyLayerDepthM(), 937'780.0, 1.0e-3, "Stokes column integral depth ~938 km");

    // Bug M2/M4 lock: Stokes velocity uses upper-mantle alpha=3.0e-5 (no 2x double-discount) and is
    // strictly independent of surfaceKelvin at fixed potentialKelvin and lateral anomaly (no deltaT^-1/3 inversion).
    mantle::MantleState mA = mantle::makeMantle(42, 21), mB = mA;
    mantle::refreshMantleStokesVelocity(mA, mantle::ReferenceMantleKelvin, 288.0);
    mantle::refreshMantleStokesVelocity(mB, mantle::ReferenceMantleKelvin, 600.0);
    requireNear(mA.rmsSpeed, mB.rmsSpeed, 1.0e-12, "Stokes velocity has no inverted deltaT^-1/3 surfaceKelvin artifact");

    // Bug M3 lock: Sleep (1990) Eq. 1 plume divergence continuity (factor of 2 for linear shear taper).
    mantle::MantleState mp = mantle::makeMantle(42, 11);
    mantle::MantlePlume plume{};
    plume.id = 1;
    plume.position = {1.0, 0.0, 0.0};
    plume.excessKelvin = 200.0;
    plume.radiusRad = 200'000.0 / 6'371'000.0;
    plume.buoyancyFluxKgS = 1.5e3;
    plume.ageYears = 10.0e6;
    plume.headDurationYears = 3.0e6;
    plume.lifetimeYears = 100.0e6;
    mp.plumes.push_back(plume);
    const auto ps = mantle::samplePlumeAt(mp, {1.0, 0.0, 0.0});
    // Q_vol = 1500 / (3300 * 3e-5 * 200) = 75.7576 m^3/s -> axisSpeed = 0.0190226 m/yr;
    // linear-taper continuity requires 2 * axisSpeed / 200 km = 1.90226e-7 /yr.
    requireNear(ps.upwellingRatePerYr, 2.0 * (75.7575757576 * 31'557'600.0) / (3.14159265358979323846 * 200'000.0 * 200'000.0) / 200'000.0,
                1.0e-4, "Sleep (1990) Eq. 1 plume divergence preserves 2x shear-taper volume continuity");

    // Dalton et al. (2014) passive-ridge thermal spread: negative bgAnomaly must NOT be clamped to 0 when no plume is present.
    auto pRidge = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    const size_t nr = size_t(pRidge.grid->cells);
    pRidge.state.mantlePotentialKelvin = 1620.0;
    pRidge.climate.surfaceKelvin = 288.0;
    pRidge.lid.solidLid.assign(nr, 12'000.0f);
    pRidge.lid.divergence.assign(nr, 1.0e-7f);
    pRidge.tectonics.damage.assign(nr, 1.0f);
    pRidge.crust.felsic.assign(nr, 0.0);
    pRidge.crust.basalt.assign(nr, 5000.0 * pRidge.grid->area[0]);
    pRidge.crust.sediment.assign(nr, 0.0);
    pRidge.crust.basaltSediment.assign(nr, 0.0);
    pRidge.mantle.plumes.clear();
    const auto ridgeAt = [&](double bgK) {
        std::fill(pRidge.mantle.temp.begin(), pRidge.mantle.temp.end(), bgK);
        std::fill(pRidge.mantle.divergence.begin(), pRidge.mantle.divergence.end(), 0.0);
        return magmatism::mantleMeltSupply(planet::planetMeltSupplyContext(pRidge), 0, {}, 1.0e6).ridgeOpenVolume;
    };
    const double vCold = ridgeAt(-160.0), vMid = ridgeAt(0.0), vWarm = ridgeAt(+160.0);
    require(vCold > 0.0 && vCold < vMid && vMid < vWarm,
            "Dalton et al. (2014) negative bgAnomaly suppresses passive ridge melt when no plume is present");

    // Wave 6 lock: McKenzie & Bickle (1988) / Bown & White (1994) / Montesi & Behn (2007) smooth
    // riftRoofM necking and trench-dipole exclusion in DecompressionSupply.cpp.
    auto pNeck = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    const size_t nn = size_t(pNeck.grid->cells);
    pNeck.state.mantlePotentialKelvin = 1600.0; // modern dry MORB (Katz et al. 2003; sourceDepth ~66.7 km)
    pNeck.state.surfacePressurePa = 101'325.0;
    pNeck.ocean.surfaceWater = 0.0;
    pNeck.climate.surfaceKelvin = 288.0;
    pNeck.ledger.trappedWater = 0.0; // dry MORB mantle (McKenzie & Bickle 1988)
    pNeck.lid.solidLid.assign(nn, 50'000.0f);
    pNeck.lid.divergence.assign(nn, 0.0f);
    pNeck.lid.divergence[0] = 1.0e-7f;
    pNeck.lid.velocity.assign(nn, geometry::Vec3{});
    pNeck.crust.felsic.assign(nn, 0.0);
    pNeck.crust.basalt.assign(nn, 6000.0 * pNeck.grid->area[0]);
    pNeck.crust.sediment.assign(nn, 0.0);
    pNeck.crust.basaltSediment.assign(nn, 0.0);
    pNeck.mantle.plumes.clear();
    std::fill(pNeck.mantle.temp.begin(), pNeck.mantle.temp.end(), 0.0);
    std::fill(pNeck.mantle.divergence.begin(), pNeck.mantle.divergence.end(), 0.0);
    pNeck.tectonics.damage.assign(nn, 0.05f);
    const auto traceMelt = magmatism::mantleMeltSupply(planet::planetMeltSupplyContext(pNeck), 0, {}, 1.0e6);
    pNeck.tectonics.damage.assign(nn, 0.60f);
    const auto matureMelt = magmatism::mantleMeltSupply(planet::planetMeltSupplyContext(pNeck), 0, {}, 1.0e6);
    require(matureMelt.ridgeOpenVolume > 0.0 && matureMelt.ridgeOpenRoofM < 15'000.0
            && (traceMelt.ridgeOpenVolume == 0.0 || traceMelt.ridgeOpenRoofM > 38'000.0)
            && traceMelt.ridgeOpenVolume < 0.06 * matureMelt.ridgeOpenVolume,
            "Montesi & Behn (2007) / McKenzie & Bickle (1988): trace damage D=0.05 on 50 km plate keeps roof >38 km and yields <6% of mature ridge melt");

    // Strongly converging trench neighbor (divergence < -0.25*passive) must NOT collapse conductiveRoofM.
    auto pDipole = pNeck;
    pDipole.lid.divergence[0] = 1.0e-9f; // ultraslow divergence where conductiveRoofM matters
    pDipole.tectonics.damage.assign(nn, 0.60f);
    const auto baseUltra = magmatism::mantleMeltSupply(planet::planetMeltSupplyContext(pDipole), 0, {}, 1.0e6);
    const int trenchNb = pDipole.grid->neighbors[0][0];
    pDipole.lid.divergence[size_t(trenchNb)] = -5.0e-8f;
    const geometry::Vec3 dirToNb = normalized(pDipole.grid->centre[size_t(trenchNb)] - pDipole.grid->centre[0]);
    pDipole.lid.velocity[size_t(trenchNb)] = dirToNb * 0.10; // 10 cm/yr moving away into trench
    const auto withTrenchNb = magmatism::mantleMeltSupply(planet::planetMeltSupplyContext(pDipole), 0, {}, 1.0e6);
    requireNear(withTrenchNb.ridgeOpenVolume, baseUltra.ridgeOpenVolume, 1.0e-12,
                "strongly converging trench neighbor does not collapse conductiveRoofM via dipole velocity jump");
}

void checkBowerMagmaOceanWater() {
    // Bower et al. (2022) Table 1 / Hamano et al. (2013) magma-ocean H2O partitioning.
    requireNear(mantle::dissolvedWaterCapacity(1.0), 534.0e-6 / std::sqrt(1.0e5), 1.0e-6, "Bower22 H2O solubility");
    // Exact closed-lid Rayleigh crystallization at 50% melt reduction (M/M0 = 0.5):
    // D_eff = 0.01 + 0.99 * 1e-4 = 0.010099 => isolated/W0 = 0.5^D_eff = 0.993024, retained/W0 = 0.006976.
    const double area = 4.0 * 3.14159265358979323846 * 6'371'000.0 * 6'371'000.0;
    mantle::MantleWaterInput probe{};
    probe.magmaOceanClosed = true;
    const double meltAt1900 = mantle::mantleWaterAt(probe, 1900.0).meltKgM2;
    mantle::MantleWaterInput in{};
    in.equilibratingMeltKgM2 = 2.0 * meltAt1900; // M / M0 = 0.5
    in.dissolvedWaterVolume = 1.0e15; // undersaturated at high P
    in.surfacePressurePa = 1.0e8;
    in.magmaOceanClosed = true;
    const double w0KgM2 = (in.dissolvedWaterVolume * 1000.0) / area;
    const auto part = mantle::mantleWaterAt(in, 1900.0);
    requireNear(part.isolatedKgM2 / w0KgM2, 0.993024, 1.0e-5, "Hamano13/Bower22 Rayleigh isolated fraction at M/M0=0.5");
    requireNear(part.trappedKgM2 / w0KgM2, 0.006976, 5.0e-4, "Hamano13/Bower22 Rayleigh trapped fraction at M/M0=0.5");
    requireNear(part.isolatedKgM2 + part.trappedKgM2, w0KgM2, 1.0e-9, "Bower22 exact H2O conservation");
}

} // namespace

void testMantleMagmatismBenchmarks() {
    checkKatzDecompressionAndRoof();
    checkRadiogenicAndSilicateThermal();
    checkCoreCoolingAndLindemann();
    checkTwoAndThreeLayerStokesKernels();
    checkBowerMagmaOceanWater();
    std::cout << "  [Papers] MantleMagmatismBenchmarks PASS (Katz03, TS14, Solomatov95, Barnes20, Hager89 2L+3L Stokes, Bower22)\n";
}
