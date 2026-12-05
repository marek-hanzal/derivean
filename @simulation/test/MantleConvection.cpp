// Cohesive mantle convection, 2-layer Stokes dynamic topography, discrete plume/LIP/EventLedger,
// magma-ocean solidification perturbation growth, melting and water-budget unit suite (866 lines).
#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "chronology/constant/Timeline.hpp"
#include "mantle/constant/Mantle.hpp"
#include "petrology/constant/Silicate.hpp"
#include "physics/constant/Water.hpp"
#include "mantle/fn/Mantle.hpp"
#include "mantle/fn/MantleMelting.hpp"
#include "mantle/fn/MantleStokes.hpp"
#include "mantle/fn/MantleWater.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "petrology/constant/Crust.hpp"
#include "mantle/fn/MantleMelting.hpp"
#include "mantle/fn/MantleStokes.hpp"
#include "rheology/fn/LidConductance.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "planet/fn/PlanetHeat.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "spectral/fn/SpectralBasis.hpp"
#include "magmatism/fn/HeatPipes.hpp"
#include "magmatism/fn/MeltSupply.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/Planet.hpp"
#include "tectonics/fn/CrustTransport.hpp"
#include "tectonics/fn/Tectonics.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include "isostasy/fn/SurfaceElevation.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <numbers>
#include <vector>

using namespace derivean;
using namespace derivean::planet;

namespace {

void require(bool condition, const char* message) {
    if (condition) return;
    std::cerr << "MantleConvection check failed: " << message << '\n';
    std::exit(1);
}

void checkHelmholtzAndPolarAdvection() {
    const spectral::SpectralBasis b = spectral::makeSpectralBasis(21);
    std::vector<double> psiRe(size_t(b.modes), 0.0), psiIm(size_t(b.modes), 0.0);
    std::vector<double> chiRe(size_t(b.modes), 0.0), chiIm(size_t(b.modes), 0.0);
    psiRe[size_t(spectral::spectralMode(21, 2, 1))] = 1.5e7;
    psiIm[size_t(spectral::spectralMode(21, 3, 2))] = -0.8e7;
    chiRe[size_t(spectral::spectralMode(21, 2, 0))] = 2.0e7;
    std::vector<double> torE, torN, gradE, gradN, outE, outN;
    spectral::windFromStream(b, psiRe, psiIm, torE, torN);
    spectral::gradFromScalar(b, chiRe, chiIm, gradE, gradN);
    std::vector<double> mixE(torE.size()), mixN(torN.size());
    for (size_t i = 0; i < mixE.size(); ++i) { mixE[i] = torE[i] + gradE[i]; mixN[i] = torN[i] + gradN[i]; }
    spectral::helmholtzToroidal(b, mixE, mixN, outE, outN);
    double maxErr = 0.0, scale = 0.0;
    for (size_t i = 0; i < outE.size(); ++i) {
        maxErr = std::max({maxErr, std::abs(outE[i] - torE[i]), std::abs(outN[i] - torN[i])});
        scale = std::max({scale, std::abs(torE[i]), std::abs(torN[i])});
    }
    require(maxErr <= 1.0e-12 * scale, "helmholtzToroidal recovers toroidal field and rejects pure gradient");

    mantle::MantleState pole = mantle::makeMantle(7, 21);
    const spectral::SpectralBasis& pb = pole.spectralBasis();
    const int nLat = pb.nLat, nLon = pb.nLon;
    double mean0 = 0.0, area0 = 0.0;
    for (int j = 0; j < nLat; ++j) {
        for (int i = 0; i < nLon; ++i) {
            const geometry::Vec3 u{pb.cosLat[size_t(j)] * pb.cosLon[size_t(i)],
                         pb.cosLat[size_t(j)] * pb.sinLon[size_t(i)], pb.mu[size_t(j)]};
            const double d = dot(u, normalized(geometry::Vec3{0.25, 0.0, 0.968}));
            const double val = 200.0 * core::exact::exp(-20.0 * std::max(0.0, 1.0 - d));
            pole.temp[size_t(j * nLon + i)] = val;
            mean0 += pb.weight[size_t(j)] * val;
            area0 += pb.weight[size_t(j)];
        }
    }
    mean0 /= area0;
    for (double& t : pole.temp) t -= mean0;
    const auto [min0, max0] = std::ranges::minmax_element(pole.temp);
    const double initMin = *min0, initPeak = *max0;
    std::vector<double> pRe(size_t(b.modes), 0.0), pIm(size_t(b.modes), 0.0), vE, vN;
    pRe[size_t(spectral::spectralMode(21, 1, 1))] = 5.0e6;
    spectral::windFromStream(b, pRe, pIm, vE, vN);
    mantle::stepMantle(pole, {}, {}, 0.0, 5.0e6, vE, vN);
    const auto [minT, maxT] = std::ranges::minmax_element(pole.temp);
    require(*minT >= initMin - 2.0 && *maxT >= 0.80 * initPeak, "transpolar bicubic advection is quasi-monotone");

    mantle::MantleState polarVec = mantle::makeMantle(9, 21);
    const spectral::SpectralBasis& pvb = polarVec.spectralBasis();
    const geometry::Vec3 V{1.0, 0.0, 0.0};
    for (int j = 0; j < nLat; ++j) {
        const double sinLat = pvb.mu[size_t(j)], cosLat = pvb.cosLat[size_t(j)];
        for (int i = 0; i < nLon; ++i) {
            const double sinLon = pvb.sinLon[size_t(i)], cosLon = pvb.cosLon[size_t(i)];
            const geometry::Vec3 east{-sinLon, cosLon, 0.0}, north{-sinLat * cosLon, -sinLat * sinLon, cosLat};
            polarVec.velEast[size_t(j * nLon + i)] = dot(V, east);
            polarVec.velNorth[size_t(j * nLon + i)] = dot(V, north);
        }
    }
    const geometry::Vec3 nearPole = normalized(geometry::Vec3{0.008, 0.0, 1.0});
    const auto sPole = mantle::sampleMantleAt(polarVec, geometry::Vec3{0.0, 0.0, 1.0});
    const auto sNear = mantle::sampleMantleAt(polarVec, nearPole);
    require(length(sPole.velocity - V) < 0.02 && length(sNear.velocity - (V - nearPole * dot(V, nearPole))) < 0.02,
            "ECEF velocity interpolation stays continuous across the polar cap");
    mantle::setMantleConvectionSpeed(polarVec, -0.05);
    require(polarVec.rmsSpeed == 0.0 && polarVec.peakSpeed == 0.0, "negative speed zeroes mantle flow");
}

void checkStokesScalingAndMagmaDecay() {
    const auto gains = mantle::mantleStokesTangentialGains();
    const auto work = mantle::mantleStokesModalWork();
    require(gains[1] < 0.0 && work[4] > work[1] && std::sqrt(6.0) * std::abs(gains[2]) > std::sqrt(2.0) * std::abs(gains[1]),
            "2-layer Stokes kernel suppresses degree-1 work relative to broadband convection");

    mantle::MantleState open = mantle::makeMantle(42, 21);
    const spectral::SpectralBasis& ob = open.spectralBasis();
    mantle::stepMantle(open, {{}, 0.0, 2400.0, 1800.0, false, {}}, {}, 0.0, 30'000.0);
    double sumSq = 0.0, wSum = 0.0;
    for (int j = 0; j < ob.nLat; ++j) {
        const double w = ob.weight[size_t(j)];
        for (int i = 0; i < ob.nLon; ++i) {
            const double t = open.temp[size_t(j * ob.nLon + i)];
            sumSq += w * t * t;
            wSum += w;
        }
    }
    require(std::sqrt(sumSq / wSum) < 10.0 && open.rmsSpeed == 0.0,
            "open magma ocean relaxes lateral anomalies with zero solid velocity");

    mantle::MantleState m1 = mantle::makeMantle(42, 21);
    mantle::refreshMantleStokesVelocity(m1, mantle::ReferenceMantleKelvin, 288.0);
    mantle::MantleState mHalf = m1, mCool = m1;
    for (double& t : mHalf.temp) t *= 0.5;
    mantle::refreshMantleStokesVelocity(mHalf, mantle::ReferenceMantleKelvin, 288.0);
    mantle::refreshMantleStokesVelocity(mCool, 1450.0, 288.0);
    const double coolVisc = mantle::mantleSolidViscosityRatio(1450.0);
    const double expectedCoolScale = std::sqrt(core::exact::cbrt(coolVisc)) / coolVisc;
    require(m1.rmsSpeed > 0.01 && std::abs(mHalf.rmsSpeed - 0.5 * m1.rmsSpeed) < 1.0e-12 * m1.rmsSpeed &&
            std::abs(mCool.rmsSpeed - expectedCoolScale * m1.rmsSpeed) < 1.0e-12 * m1.rmsSpeed,
            "Stokes buoyancy velocity scales linearly with thermal anomaly and boundary-layer Ra^(2/3) viscosity");
}

void checkSupercontinentNoDipoleCollapse() {
    planet::Planet planet = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(3, 3, 5));
    planet.state.magmaOceanClosed = true;
    planet.state.mantlePotentialKelvin = mantle::ReferenceMantleKelvin;
    planet.climate.surfaceKelvin = 288.0;
    planet.state.surfaceThermalResponse = 0.0;
    for (double& t : planet.mantle.temp) t *= 4.0 / 75.0;
    mantle::refreshMantleStokesVelocity(planet.mantle, mantle::ReferenceMantleKelvin, 288.0);

    const grid::IcoGrid& grid = *planet.grid;
    const geometry::Vec3 omega = normalized(geometry::Vec3{1.0, 0.3, 0.0}) * (0.025 / geometry::PlanetRadius);
    for (int i = 0; i < grid.cells; ++i) {
        const double area = grid.area[size_t(i)];
        const bool isCap = grid.centre[size_t(i)].z >= 0.5;
        planet.crust.felsic[size_t(i)] = isCap ? 38'000.0 * area : 0.0;
        planet.crust.basalt[size_t(i)] = isCap ? 0.0 : 7'000.0 * area;
        planet.lid.solidLid[size_t(i)] = isCap ? 160'000.0f : 70'000.0f;
        planet.lid.velocity[size_t(i)] = cross(omega, grid.centre[size_t(i)]) * geometry::PlanetRadius;
    }

    const double boundaryM = mantle::mantleBoundaryDepth(mantle::ReferenceMantleKelvin, 288.0);
    for (int step = 0; step < 200; ++step) {
        std::vector<double> cond, slab, velE, velN, rad;
        tectonics::projectTectonicFeedbackToMantle(planet::planetMantleFeedbackInput(planet), boundaryM, cond, slab, &velE, &velN, &rad);
        mantle::stepMantle(planet.mantle, {cond, mantle::ReferenceMantleKelvin - 288.0, mantle::ReferenceMantleKelvin, 288.0, true, rad},
                         slab, double(step) * 2.5e6, 2.5e6, velE, velN);
    }

    const spectral::SpectralBasis& b = planet.mantle.spectralBasis();
    std::vector<double> tRe, tIm;
    spectral::toSpectral(b, planet.mantle.temp, tRe, tIm);
    double p1 = 0.0, p26 = 0.0, pTot = 0.0;
    for (int m = 0; m <= b.truncation; ++m) {
        const double w = m == 0 ? 1.0 : 2.0;
        for (int l = std::max(1, m); l <= b.truncation; ++l) {
            const int k = spectral::spectralMode(b.truncation, l, m);
            const double p = w * (tRe[size_t(k)] * tRe[size_t(k)] + tIm[size_t(k)] * tIm[size_t(k)]);
            pTot += p;
            if (l == 1) p1 += p;
            if (l >= 2 && l <= 6) p26 += p;
        }
    }
    const double maxTheta = *std::max_element(planet.mantle.temp.begin(), planet.mantle.temp.end());
    require(pTot > 0.0 && (p1 / pTot) < 0.35 && (p26 / pTot) >= 0.50 && maxTheta >= 120.0,
            "500 Myr 25%-area supercontinent prevents l=1 collapse and sustains l=2..6 convection with plumes >= 120 K");

    // Stationary supercontinent (plateVel = 0) and purely poloidal plateVel must also sustain
    // l=2..6 convection without collapsing into an l=1 dipole (Helmholtz zeroes poloidal velocity).
    planet::Planet statPlanet = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(3, 3, 5));
    statPlanet.state.magmaOceanClosed = true;
    statPlanet.state.mantlePotentialKelvin = mantle::ReferenceMantleKelvin;
    statPlanet.climate.surfaceKelvin = 288.0;
    for (int i = 0; i < grid.cells; ++i) {
        const double area = grid.area[size_t(i)];
        const bool isCap = grid.centre[size_t(i)].z >= 0.5;
        statPlanet.crust.felsic[size_t(i)] = isCap ? 38'000.0 * area : 0.0;
        statPlanet.crust.basalt[size_t(i)] = isCap ? 0.0 : 7'000.0 * area;
        statPlanet.lid.solidLid[size_t(i)] = isCap ? 160'000.0f : 70'000.0f;
        statPlanet.lid.velocity[size_t(i)] = {};
    }
    for (int step = 0; step < 120; ++step) {
        std::vector<double> cond, slab, rad;
        tectonics::projectTectonicFeedbackToMantle(planet::planetMantleFeedbackInput(statPlanet), boundaryM, cond, slab, nullptr, nullptr, &rad);
        mantle::stepMantle(statPlanet.mantle, {cond, mantle::ReferenceMantleKelvin - 288.0, mantle::ReferenceMantleKelvin, 288.0, true, rad},
                         slab, double(step) * 2.5e6, 2.5e6);
    }
    spectral::toSpectral(b, statPlanet.mantle.temp, tRe, tIm);
    double sp1 = 0.0, sp26 = 0.0, spTot = 0.0;
    for (int m = 0; m <= b.truncation; ++m) {
        const double w = m == 0 ? 1.0 : 2.0;
        for (int l = std::max(1, m); l <= b.truncation; ++l) {
            const int k = spectral::spectralMode(b.truncation, l, m);
            const double p = w * (tRe[size_t(k)] * tRe[size_t(k)] + tIm[size_t(k)] * tIm[size_t(k)]);
            spTot += p;
            if (l == 1) sp1 += p;
            if (l >= 2 && l <= 6) sp26 += p;
        }
    }
    require(spTot > 0.0 && (sp1 / spTot) < 0.35 && (sp26 / spTot) >= 0.50,
            "stationary supercontinent (plateVel = 0) prevents l=1 collapse and sustains l=2..6 convection");

    // Verify purely poloidal plate velocity produces zero toroidal advection (identical to plateVel = 0).
    std::vector<double> potRe(size_t(b.modes), 0.0), potIm(size_t(b.modes), 0.0);
    potRe[size_t(spectral::spectralMode(b.truncation, 2, 1))] = 1.0e5;
    std::vector<double> polE, polN;
    spectral::gradFromScalar(b, potRe, potIm, polE, polN);
    mantle::MantleState mZero = mantle::makeMantle(99);
    mantle::MantleState mPol = mZero;
    mantle::refreshMantleStokesVelocity(mZero, mantle::ReferenceMantleKelvin, 288.0);
    mantle::refreshMantleStokesVelocity(mPol, mantle::ReferenceMantleKelvin, 288.0);
    std::vector<double> zeroSlab(mZero.temp.size(), 0.0);
    mantle::stepMantle(mZero, {{}, 0.0, mantle::ReferenceMantleKelvin, 288.0, true, {}}, zeroSlab, 0.0, 2.0e6);
    mantle::stepMantle(mPol, {{}, 0.0, mantle::ReferenceMantleKelvin, 288.0, true, {}}, zeroSlab, 0.0, 2.0e6, polE, polN);
    double maxPolDiff = 0.0;
    for (size_t i = 0; i < mZero.temp.size(); ++i)
        maxPolDiff = std::max(maxPolDiff, std::abs(mZero.temp[i] - mPol.temp[i]));
    require(maxPolDiff < 1.0e-9, "purely poloidal plateVel is completely removed by Helmholtz toroidal projection");

    // Verify isotropic seeding (m=0 vs m>0 variance balance) and ~60 K target RMS across seeds.
    double rmsMean = 0.0, zonalPowSum = 0.0, nonZonalPowSum = 0.0;
    int zonalModes = 0, nonZonalModes = 0;
    for (uint64_t s = 1; s <= 12; ++s) {
        const mantle::MantleState sm = mantle::makeMantle(1000 + s);
        std::vector<double> sr, si;
        const spectral::SpectralBasis& smb = sm.spectralBasis();
        spectral::toSpectral(smb, sm.temp, sr, si);
        double totP = 0.0;
        for (int m = 0; m <= 18; ++m) {
            for (int l = std::max(1, m); l <= 18; ++l) {
                const int k = spectral::spectralMode(smb.truncation, l, m);
                const double p = (m == 0 ? 1.0 : 2.0) * (sr[size_t(k)] * sr[size_t(k)] + si[size_t(k)] * si[size_t(k)]);
                totP += p;
                if (l == 4) {
                    if (m == 0) { zonalPowSum += p; ++zonalModes; }
                    else { nonZonalPowSum += p; nonZonalModes += 2; }
                }
            }
        }
        rmsMean += std::sqrt(totP);
    }
    rmsMean /= 12.0;
    const double isoRatio = (nonZonalPowSum / double(nonZonalModes)) / std::max(1.0e-12, zonalPowSum / double(zonalModes));
    require(rmsMean > 52.0 && rmsMean < 68.0 && isoRatio > 0.65 && isoRatio < 1.45,
            "mantle thermal seeding is isotropic across m=0 vs m>0 and matches ~60 K target RMS");

    // Verify at present-Earth Tp = 1600 K that degree l = 2 is strictly supercritical and carries
    // meaningful saturation power alongside l = 3..6 while l = 1 decays.
    mantle::MantleState mSpec = mantle::makeMantle(77);
    mantle::refreshMantleStokesVelocity(mSpec, mantle::ReferenceMantleKelvin, 288.0);
    for (int step = 0; step < 60; ++step) {
        mantle::stepMantle(mSpec, {{}, 0.0, mantle::ReferenceMantleKelvin, 288.0, true, {}}, zeroSlab,
                         double(step) * 5.0e6, 5.0e6);
    }
    spectral::toSpectral(b, mSpec.temp, tRe, tIm);
    double e1 = 0.0, e2 = 0.0, e26 = 0.0, eTot = 0.0;
    for (int m = 0; m <= b.truncation; ++m) {
        const double w = m == 0 ? 1.0 : 2.0;
        for (int l = std::max(1, m); l <= b.truncation; ++l) {
            const int k = spectral::spectralMode(b.truncation, l, m);
            const double p = w * (tRe[size_t(k)] * tRe[size_t(k)] + tIm[size_t(k)] * tIm[size_t(k)]);
            eTot += p;
            if (l == 1) e1 += p;
            if (l == 2) e2 += p;
            if (l >= 2 && l <= 6) e26 += p;
        }
    }
    require(eTot > 0.0 && (e1 / eTot) < 0.05 && (e2 / eTot) >= 0.06 && (e26 / eTot) >= 0.75,
            "present-Earth Tp = 1600 K keeps l=1 damped while sustaining supercritical l=2 and l=2..6 convection");
}
void checkSubCratonicPlumeMelting() {
    const auto sub = mantle::decompressionMelting(1600.0, 180'000.0, 1.0, 2.0e-4);
    const auto hydrousPlume = mantle::decompressionMelting(1750.0, 180'000.0, 1.0, 2.0e-4);
    const auto dryPlume = mantle::decompressionMelting(1850.0, 180'000.0, 1.0, 0.0);
    const auto below4GPa = mantle::decompressionMelting(1750.0, 120'000.0, 1.0, 0.0);
    const auto above4GPa = mantle::decompressionMelting(1750.0, 130'000.0, 1.0, 0.0);
    require(sub.meltColumnM == 0.0 && hydrousPlume.meltColumnM > 0.0 && dryPlume.meltColumnM > 0.0 &&
            below4GPa.meltColumnM >= above4GPa.meltColumnM && above4GPa.meltColumnM > 0.0,
            "hot plumes melt beneath 180 km cratons while 1600 K ambient mantle remains subsolidus");

    // Shallow hydrous melting pockets at Earth-like mantle water (80-500 ppmw) just above the
    // hydrous solidus must never be skipped by coarse pressure stepping.
    const auto pocket80 = mantle::decompressionMelting(1350.0, 0.0, 0.0, 80.0e-6);
    const auto pocket140 = mantle::decompressionMelting(1335.0, 0.0, 0.0, 140.0e-6);
    const auto pocket220 = mantle::decompressionMelting(1320.0, 0.0, 0.0, 220.0e-6);
    const auto pocket500 = mantle::decompressionMelting(1250.0, 0.0, 0.0, 500.0e-6);
    require(pocket80.meltColumnM > 0.0 && pocket140.meltColumnM > 0.0 &&
            pocket220.meltColumnM > 0.0 && pocket500.meltColumnM > 0.0,
            "dense shallow hydrous scan resolves melting pockets across 80-500 ppmw mantle water");
    planet::Planet p = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    p.state.magmaOceanClosed = true;
    p.state.mantlePotentialKelvin = 1600.0;
    p.climate.surfaceKelvin = 288.0;
    p.state.surfaceThermalResponse = 0.0;
    p.ledger.trappedWater = 0.05 * p.ledger.waterInventory;
    p.lid.solidLid[0] = 180'000.0f;
    p.crust.felsic[0] = 38'000.0 * p.grid->area[0];
    p.lid.divergence[0] = 0.0f;
    std::fill(p.mantle.temp.begin(), p.mantle.temp.end(), 220.0);
    std::fill(p.mantle.divergence.begin(), p.mantle.divergence.end(), 1.0e-8);
    const auto supply = magmatism::mantleMeltSupply(planet::planetMeltSupplyContext(p), 0, {}, 1.0e6);
    require(supply.magma.volume > 0.0 && supply.buoyantVolume > 0.0 && supply.magma.enthalpy > 0.0,
            "mantleMeltSupply generates buoyant plume melt beneath a 180 km craton");
}
void checkMagmaOceanWaterConvergenceAndSlabSink() {
    planet::Planet base = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    base.time = 4.5e9;
    base.state.magmaOceanClosed = true;
    base.state.mantlePotentialKelvin = 1585.0;
    base.state.equilibratingMeltKgM2 = mantle::mantleMeltMassKgM2(1585.0);
    base.state.lithosphereM = 20'000.0;
    base.state.magmaExtractionFlux = 3.0;
    base.climate.surfaceKelvin = 350.0;
    base.ledger.dissolvedWater = 0.30 * base.ledger.waterInventory;
    base.ledger.trappedWater = 0.0;
    base.ocean.surfaceWater = base.ledger.waterInventory - base.ledger.dissolvedWater;
    const auto lid = rheology::lidConductance(base.grid.get(), base.lid.solidLid, base.state.lithosphereM);
    auto coarse = base, fine = base;
    constexpr double DtCoarse = 50'000.0, DtFine = DtCoarse * 0.25;
    for (int s = 0; s < 50; ++s) { stepPlanetHeat(coarse, coarse.time + 0.5 * DtCoarse, DtCoarse * astronomy::JulianYear, lid); coarse.time += DtCoarse; }
    for (int s = 0; s < 200; ++s) { stepPlanetHeat(fine, fine.time + 0.5 * DtFine, DtFine * astronomy::JulianYear, lid); fine.time += DtFine; }
    const double relDiff = std::abs(coarse.ledger.trappedWater - fine.ledger.trappedWater) / std::max(1.0, fine.ledger.trappedWater);
    require(coarse.state.equilibratingMeltKgM2 == 0.0 && fine.state.equilibratingMeltKgM2 == 0.0 &&
            relDiff < 0.01 && coarse.ledger.trappedWater < 0.10 * coarse.ledger.waterInventory &&
            waterBudgetError(coarse) < 1.0e-12 && waterBudgetError(fine) < 1.0e-12,
            "magma-ocean final freeze trappedWater converges within < 1% across dt vs dt/4");

    // Undersaturated Rayleigh fractionation branch (starting well below saturation -> crossover -> freeze).
    planet::Planet underBase = base;
    underBase.ledger.dissolvedWater = 0.02 * underBase.ledger.waterInventory;
    underBase.ocean.surfaceWater = 0.0;
    underBase.ledger.waterInventory = underBase.ledger.dissolvedWater;
    auto uCoarse = underBase, uFine = underBase;
    for (int s = 0; s < 50; ++s) { stepPlanetHeat(uCoarse, uCoarse.time + 0.5 * DtCoarse, DtCoarse * astronomy::JulianYear, lid); uCoarse.time += DtCoarse; }
    for (int s = 0; s < 200; ++s) { stepPlanetHeat(uFine, uFine.time + 0.5 * DtFine, DtFine * astronomy::JulianYear, lid); uFine.time += DtFine; }
    const double uRelDiff = std::abs(uCoarse.ledger.trappedWater - uFine.ledger.trappedWater) / std::max(1.0, uFine.ledger.trappedWater);
    require(uCoarse.state.equilibratingMeltKgM2 == 0.0 && uFine.state.equilibratingMeltKgM2 == 0.0 &&
            uRelDiff < 0.01 && uCoarse.ledger.trappedWater > 0.0 &&
            uCoarse.ledger.trappedWater < 0.5 * uCoarse.ledger.waterInventory &&
            waterBudgetError(uCoarse) < 1.0e-12 && waterBudgetError(uFine) < 1.0e-12,
            "undersaturated Rayleigh magma-ocean freeze converges within < 1% across dt vs dt/4");

    // Verify exact down-dip spatial placement of slabCooling beneath the overriding plate
    // (centroid on overriding side > 0.5 * SlabArcOffsetM and within 3 degrees of dipCenter)
    // and confirm stepMantle treats slabCooling as zero-mean lateral redistribution.
    planet::Planet slabTest = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    slabTest.state.magmaOceanClosed = true;
    slabTest.state.mantlePotentialKelvin = 1600.0;
    slabTest.climate.surfaceKelvin = 300.0;
    slabTest.lid.solidLid[0] = 80'000.0f;
    slabTest.crust.basalt[0] = 7'000.0 * slabTest.grid->area[0];
    slabTest.tectonics.slabBasalt[0][0] = 6'000.0 * slabTest.grid->area[0];
    std::vector<double> cond, slabCooling;
    tectonics::projectTectonicFeedbackToMantle(planet::planetMantleFeedbackInput(slabTest), 50'000.0, cond, slabCooling);
    const geometry::Vec3 cDonor = slabTest.grid->centre[0];
    const geometry::Vec3 cOver = slabTest.grid->centre[size_t(slabTest.grid->neighbors[0][0])];
    const geometry::Vec3 trenchMid = normalized(cDonor + cOver);
    const geometry::Vec3 toward = normalized(cOver - trenchMid * dot(cOver, trenchMid));
    const double ang = petrology::SlabArcOffsetM / geometry::PlanetRadius;
    const geometry::Vec3 dipCenter = normalized(trenchMid * core::exact::cos(ang) + toward * core::exact::sin(ang));
    const spectral::SpectralBasis& sb = slabTest.mantle.spectralBasis();
    geometry::Vec3 weightedPos{};
    double totalWeight = 0.0, antipodeFlux = 0.0;
    for (int j = 0; j < sb.nLat; ++j) {
        for (int i = 0; i < sb.nLon; ++i) {
            const geometry::Vec3 dir{sb.cosLat[size_t(j)] * sb.cosLon[size_t(i)], sb.cosLat[size_t(j)] * sb.sinLon[size_t(i)], sb.mu[size_t(j)]};
            const double val = slabCooling[size_t(j * sb.nLon + i)];
            if (val > 0.0) {
                const double w = sb.weight[size_t(j)] * val;
                weightedPos = weightedPos + dir * w;
                totalWeight += w;
            }
            if (dot(dir, dipCenter) < -0.5) antipodeFlux = std::max(antipodeFlux, val);
        }
    }
    const geometry::Vec3 centroid = totalWeight > 0.0 ? normalized(weightedPos) : geometry::Vec3{};
    const double overOffsetM = dot(centroid - trenchMid, toward) * geometry::PlanetRadius;
    const double cosErr = dot(centroid, dipCenter);
    require(totalWeight > 0.0 && antipodeFlux == 0.0 &&
            overOffsetM > 0.5 * petrology::SlabArcOffsetM && cosErr > core::exact::cos(3.0 * std::numbers::pi / 180.0),
            "slabCooling centroid lies down-dip on overriding side (>0.5*SlabArcOffsetM, within 3 deg of dipCenter)");

    // Global thermal step conserves total planetary energy to < 1e-9 without artificial slab heating.
    const double e0 = mantle::mantleEnthalpyJm2(slabTest.state.mantlePotentialKelvin) + surfaceEnthalpyJm2(slabTest);
    const auto flux = stepPlanetHeat(slabTest, 1.0e6, 1.0e6 * astronomy::JulianYear,
                                     rheology::lidConductance(slabTest.grid.get(), slabTest.lid.solidLid, slabTest.state.lithosphereM));
    const double e1 = mantle::mantleEnthalpyJm2(slabTest.state.mantlePotentialKelvin) + surfaceEnthalpyJm2(slabTest);
    const double expectedDE = (flux.absorbed + flux.radiogenic - flux.outgoing) * (1.0e6 * astronomy::JulianYear);
    require(std::abs((e1 - e0) - expectedDE) / std::abs(e0) < 1.0e-9,
            "global planetary thermal step conserves energy to < 1e-9");
}

void checkSlabEnthalpyConservationAndContinentalBlanketing() {
    // 1. Exact 24 Myr residence-time slab thermal conservation with 35% upper-mantle fraction
    //    and 7 km standard oceanic crust floor (McKenzie 1969; Stein & Stein 1996; Syracuse et al. 2010).
    planet::Planet p = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    p.state.magmaOceanClosed = true;
    p.state.mantlePotentialKelvin = 1600.0;
    p.climate.surfaceKelvin = 300.0;
    p.lid.solidLid[0] = 60'000.0f;
    p.crust.basalt[0] = 7'000.0 * p.grid->area[0];
    p.tectonics.slabBasalt[0][0] = 5'000.0 * p.grid->area[0];

    std::vector<double> cond, slabStd, slabThin;
    tectonics::projectTectonicFeedbackToMantle(planet::planetMantleFeedbackInput(p), 50'000.0, cond, slabStd);
    // Depleted 2 km donor basalt must NOT inflate slab enthalpy above the 7 km MORB floor.
    p.crust.basalt[0] = 2'000.0 * p.grid->area[0];
    tectonics::projectTectonicFeedbackToMantle(planet::planetMantleFeedbackInput(p), 50'000.0, cond, slabThin);

    const spectral::SpectralBasis& sb = p.mantle.spectralBasis();
    const double dLon = 2.0 * std::numbers::pi / double(sb.nLon);
    const double r2 = geometry::PlanetRadius * geometry::PlanetRadius;
    double powerStdW = 0.0, powerThinW = 0.0;
    for (int j = 0; j < sb.nLat; ++j) {
        const double nodeArea = sb.weight[size_t(j)] * dLon * r2;
        for (int i = 0; i < sb.nLon; ++i) {
            const size_t idx = size_t(j * sb.nLon + i);
            powerStdW += slabStd[idx] * nodeArea;
            powerThinW += slabThin[idx] * nodeArea;
        }
    }
    const double deltaTLid = 1600.0 - 0.5 * (300.0 + std::min(petrology::PrimordialSolidusK, 1600.0));
    const double expectedPowerW = 0.35 * petrology::MantleDensity * petrology::SilicateHeatCapacity * deltaTLid
        * (60'000.0 / 7'000.0) * p.tectonics.slabBasalt[0][0] / (24.0 * chronology::Myr * astronomy::JulianYear);
    require(std::abs(powerStdW - expectedPowerW) / expectedPowerW < 1.0e-6
            && std::abs(powerThinW - powerStdW) / powerStdW < 1.0e-12,
            "slabCooling conserves exact 24 Myr upper-mantle enthalpy without thin-basalt inflation");

    // 2. Stationary supercontinent bordered by an active trench warms its continental interior
    //    via thermal blanketing (Gurnis 1988; Coltice et al. 2007) instead of freezing under slab spill.
    planet::Planet blank = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(3, 3, 5));
    blank.state.magmaOceanClosed = true;
    blank.state.mantlePotentialKelvin = mantle::ReferenceMantleKelvin;
    blank.climate.surfaceKelvin = 288.0;
    blank.state.surfaceThermalResponse = 0.0;
    std::fill(blank.mantle.temp.begin(), blank.mantle.temp.end(), 0.0);
    mantle::refreshMantleStokesVelocity(blank.mantle, mantle::ReferenceMantleKelvin, 288.0);
    const grid::IcoGrid& g = *blank.grid;
    for (int i = 0; i < g.cells; ++i) {
        const double area = g.area[size_t(i)];
        const bool isCap = g.centre[size_t(i)].z >= 0.45;
        blank.crust.felsic[size_t(i)] = isCap ? 38'000.0 * area : 0.0;
        blank.crust.basalt[size_t(i)] = isCap ? 0.0 : 7'000.0 * area;
        blank.lid.solidLid[size_t(i)] = isCap ? 150'000.0f : 60'000.0f;
        blank.lid.velocity[size_t(i)] = {};
    }
    // Seed an active oceanic trench along one rim of the continental cap.
    for (int i = 0; i < g.cells; ++i) {
        if (g.centre[size_t(i)].z >= 0.45) continue;
        for (uint8_t k = 0; k < g.degree[size_t(i)]; ++k) {
            const int nb = g.neighbors[size_t(i)][k];
            if (g.centre[size_t(nb)].z >= 0.45 && g.centre[size_t(i)].x > 0.0) {
                blank.tectonics.slabBasalt[size_t(i)][k] = 3'500.0 * g.area[size_t(i)];
            }
        }
    }
    const double boundaryM = mantle::mantleBoundaryDepth(mantle::ReferenceMantleKelvin, 288.0);
    for (int step = 0; step < 80; ++step) {
        std::vector<double> cFlux, sFlux, rFlux;
        tectonics::projectTectonicFeedbackToMantle(planet::planetMantleFeedbackInput(blank), boundaryM, cFlux, sFlux, nullptr, nullptr, &rFlux);
        mantle::stepMantle(blank.mantle, {cFlux, mantle::ReferenceMantleKelvin - 288.0, mantle::ReferenceMantleKelvin, 288.0, true, rFlux},
                         sFlux, double(step) * 2.5e6, 2.5e6);
    }
    double capInteriorSum = 0.0, capInteriorWeight = 0.0;
    const spectral::SpectralBasis& bb = blank.mantle.spectralBasis();
    for (int j = 0; j < bb.nLat; ++j) {
        if (bb.mu[size_t(j)] < 0.72) continue;
        for (int i = 0; i < bb.nLon; ++i) {
            capInteriorSum += bb.weight[size_t(j)] * blank.mantle.temp[size_t(j * bb.nLon + i)];
            capInteriorWeight += bb.weight[size_t(j)];
        }
    }
    const double meanInteriorK = capInteriorSum / std::max(1.0e-12, capInteriorWeight);
    require(meanInteriorK > 15.0,
            "thermal blanketing warms a rim-subducted continental interior over 200 Myr instead of freezing it");
}

void checkMagmaSolidificationPerturbationGrowth() {
    // Issue #52: solid-state convection velocity stays physically bounded through the magma-ocean
    // mush transition (no 232 km/yr mush-viscosity velocity spike), and tiny thermal perturbations
    // grow monotonically across solidification without underflowing to 1e-45 K.
    const double uMush = mantle::mantleConvectionSpeed(1825.0, 420.0);
    const double uLockup = mantle::mantleConvectionSpeed(1800.0, 410.0);
    require(uMush > 0.01 && uMush < 1.0 && uLockup > 0.05 && uLockup < 1.0,
            "solid-state mantleConvectionSpeed stays bounded (O(10 cm/yr)) across magma-ocean mush lockup");

    mantle::MantleState m = mantle::makeMantle(42, 21);
    const spectral::SpectralBasis& b = m.spectralBasis();
    const auto fieldRms = [&](const std::vector<double>& f) {
        double sumSq = 0.0, wSum = 0.0;
        for (int j = 0; j < b.nLat; ++j) {
            const double w = b.weight[size_t(j)];
            for (int i = 0; i < b.nLon; ++i) {
                const double v = f[size_t(j * b.nLon + i)];
                sumSq += w * v * v;
                wSum += w;
            }
        }
        return std::sqrt(sumSq / std::max(1.0e-30, wSum));
    };

    // Relax down to small ~1e-3 K perturbations during open magma ocean, then step across mush
    // transition (1825 K, open lid) into solid-state lockup (1795 K, closed lid).
    mantle::stepMantle(m, {{}, 0.0, 2400.0, 1800.0, false, {}}, {}, 0.0, 100'000.0);
    const double initRms = fieldRms(m.temp);
    require(initRms > 0.0 && initRms < 1.0,
            "open magma ocean relaxes initial thermal field to sub-kelvin fluctuations");
    // Scale down to 1e-3 K (testing small post-lockup perturbation growth without any floor hack).
    const double scaleToMilliK = 1.0e-3 / initRms;
    for (double& t : m.temp) t *= scaleToMilliK;
    mantle::refreshMantleStokesVelocity(m, 1825.0, 420.0);

    // Mush-transition steps (!magmaOceanClosed, liquidWeight < 0.5) must amplify rather than underflow.
    double prevRms = fieldRms(m.temp);
    for (int s = 0; s < 4; ++s) {
        mantle::stepMantle(m, {{}, 0.0, 1825.0, 420.0, false, {}}, {}, 2.0e5 + double(s) * 5.0e4, 5.0e4);
        const double curRms = fieldRms(m.temp);
        require(curRms >= 0.9 * prevRms && curRms > 5.0e-4,
                "mush transition does not over-diffuse or underflow tiny thermal perturbations");
        prevRms = curRms;
    }

    // Closed-lid solid-state steps must grow perturbations cleanly to O(20-60 K) and ignite uMnt > 5 cm/yr.
    const std::vector<double> zeroSlab(m.temp.size(), 0.0);
    for (int s = 0; s < 18; ++s) {
        mantle::stepMantle(m, {{}, 0.0, 1795.0, 410.0, true, {}}, zeroSlab, 1.0e6 + double(s) * 1.0e6, 1.0e6);
    }
    const double finalRms = fieldRms(m.temp);
    require(finalRms > 20.0 && finalRms < 120.0 && m.rmsSpeed > 0.05 && m.rmsSpeed < 0.50,
            "solid-state Rayleigh-Bénard instability ignites from 1e-3 K to O(20-60 K) with sustained uMnt > 5 cm/yr");
}

void checkStokesDynamicTopographyKernel() {
    // 1. Constant-viscosity analytical benchmarks (Hager & Richards 1989 Fig. 2; Kramer et al. 2021):
    //    - Shallow anomaly shell (x0 = 0.98) at l = 2 approaches full isostatic compensation (H_2 -> 1).
    //    - Whole-mantle shell (x0 = InnerRadius) has H_l in (0, 1) decaying smoothly with degree l.
    //    - Stiffening the lower mantle (eta_lower / eta_upper = 20 vs 1) increases H_2 for upper-mantle loads.
    constexpr double innerR = (geometry::PlanetRadius - mantle::MantleShellDepthM) / geometry::PlanetRadius;
    constexpr double ifaceR = (geometry::PlanetRadius - mantle::MantleUpperLayerDepthM) / geometry::PlanetRadius;
    const double hShallow2 = mantle::mantleStokesShellDynamicKernel(2, 1.0, 0.98);
    const double hWhole2 = mantle::mantleStokesShellDynamicKernel(2, 1.0, innerR);
    const double hWhole4 = mantle::mantleStokesShellDynamicKernel(4, 1.0, innerR);
    const double hWhole8 = mantle::mantleStokesShellDynamicKernel(8, 1.0, innerR);
    const double hWhole16 = mantle::mantleStokesShellDynamicKernel(16, 1.0, innerR);
    require(hShallow2 > 0.90 && hShallow2 <= 1.0,
            "shallow constant-viscosity buoyancy shell approaches full isostatic compensation (H_2 -> 1)");
    require(hWhole2 > 0.30 && hWhole2 < 1.0 && hWhole2 > hWhole4 && hWhole4 > hWhole8 && hWhole8 > hWhole16 && hWhole16 > 0.0,
            "whole-mantle constant-viscosity dynamic topography kernel decays monotonically with degree l");

    // Hager (1984) & Hager & Richards (1989) Fig. 2: a 20x stiffer lower mantle supports more of an
    // upper-mantle load from below across 660 km, reducing surface admittance H_l relative to uniform viscosity.
    const double hUpperConst2 = mantle::mantleStokesShellDynamicKernel(2, 1.0, ifaceR);
    const double hUpperStiff2 = mantle::mantleStokesShellDynamicKernel(2, 20.0, ifaceR);
    require(hUpperStiff2 > 0.50 && hUpperStiff2 < hUpperConst2 && hUpperConst2 < 1.0,
            "20x lower-mantle viscosity jump reduces surface admittance of upper-mantle loads (Hager 1984; Hager & Richards 1989)");

    // 2. Earth 2-layer admittance table H_l and zero-mean spherical-harmonic field transform.
    const auto kernels = mantle::mantleStokesDynamicTopographyKernels();
    require(kernels[0] == 0.0 && kernels[2] > 0.35 && kernels[2] < 1.0
            && kernels[2] > kernels[4] && kernels[4] > kernels[8] && kernels[8] > kernels[16] && kernels[16] > 0.0,
            "2-layer Stokes dynamic topography kernels H_l stay in (0, 1) with smooth degree-l rolloff");

    mantle::MantleState m = mantle::makeMantle(42, 21);
    const spectral::SpectralBasis& b = m.spectralBasis();
    constexpr double PoleAnomalyK = 150.0;
    // Pure degree-2 zonal harmonic P_2(mu) = 0.5 * (3 * mu^2 - 1): +150 K at poles, -75 K at equator.
    for (int j = 0; j < b.nLat; ++j) {
        const double mu = b.mu[size_t(j)];
        const double val = PoleAnomalyK * 0.5 * (3.0 * mu * mu - 1.0);
        for (int i = 0; i < b.nLon; ++i) m.temp[size_t(j * b.nLon + i)] = val;
    }
    mantle::refreshMantleDynamicTopography(m);
    double meanH = 0.0, wSum = 0.0;
    for (int j = 0; j < b.nLat; ++j) {
        for (int i = 0; i < b.nLon; ++i) {
            meanH += b.weight[size_t(j)] * m.dynamicTopographyM[size_t(j * b.nLon + i)];
            wSum += b.weight[size_t(j)];
        }
    }
    meanH /= wSum;
    const double hPole = mantle::sampleMantleDynamicTopographyM(m, geometry::Vec3{0.0, 0.0, 1.0});
    const double hEq = mantle::sampleMantleDynamicTopographyM(m, geometry::Vec3{1.0, 0.0, 0.0});
    const double expectedPole = (mantle::UpperMantleDensity / petrology::AsthenosphereDensity)
        * kernels[2] * petrology::LithosphereExpansion * mantle::mantleStokesBuoyancyLayerDepthM() * PoleAnomalyK;
    require(std::abs(meanH) < 1.0e-10 && hPole > 1000.0 && hPole < 3000.0 && hEq < -500.0
            && std::abs(hPole - expectedPole) < 35.0 && std::abs(hEq + 0.5 * expectedPole) < 35.0,
            "Stokes dynamic topography field is zero-mean, uplifts hot upwellings (~2 km at +150 K), and matches exact H_2 mode");

    // 3. SphereSurface coupling: hot upwelling uplifts dry crust by ~h_dyn,air and submarine crust by ~h_dyn,air / kNorm.
    planet::Planet dry = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    const grid::IcoGrid& g = *dry.grid;
    const size_t n = size_t(g.cells);
    dry.state.magmaOceanClosed = true;
    dry.state.mantlePotentialKelvin = mantle::ReferenceMantleKelvin;
    dry.climate.surfaceKelvin = 288.0;
    dry.state.surfaceThermalResponse = 0.0;
    dry.ocean.surfaceWater = 0.0;
    dry.ocean.seaLevel = ocean::DryWaterLevel;
    dry.ocean.oceanWet.assign(n, 0);
    std::fill(dry.crust.magmaShare.begin(), dry.crust.magmaShare.end(), 0.0f);
    std::fill(dry.lid.solidLid.begin(), dry.lid.solidLid.end(), 80'000.0f);
    for (size_t i = 0; i < n; ++i) {
        dry.crust.felsic[i] = 0.0;
        dry.crust.basalt[i] = 7'100.0 * g.area[i];
    }
    dry.mantle = m;
    for (size_t i = 0; i < n; ++i)
        dry.mantleTemp[i] = float(mantle::sampleMantleAt(dry.mantle, g.centre[i], (*dry.mantleCellSamples)[i]).temp);
    isostasy::updateElevation(planet::planetElevationContext(dry));

    planet::Planet flat = dry;
    std::fill(flat.mantleTemp.begin(), flat.mantleTemp.end(), 0.0f);
    isostasy::updateElevation(planet::planetElevationContext(flat));

    int poleCell = 0, eqCell = 0;
    for (int i = 1; i < g.cells; ++i) {
        if (g.centre[size_t(i)].z > g.centre[size_t(poleCell)].z) poleCell = i;
        if (std::abs(g.centre[size_t(i)].z) < std::abs(g.centre[size_t(eqCell)].z)) eqCell = i;
    }
    const double dryPoleDelta = double(dry.topography.elevation[size_t(poleCell)]) - double(flat.topography.elevation[size_t(poleCell)]);
    const double dryEqDelta = double(dry.topography.elevation[size_t(eqCell)]) - double(flat.topography.elevation[size_t(eqCell)]);
    require(dryPoleDelta > 0.85 * expectedPole && dryPoleDelta < 1.15 * expectedPole && dryEqDelta < -0.35 * expectedPole,
            "SphereSurface applies exact Stokes dynamic topography uplift/subsidence on dry lithosphere");

    // Submarine seawater loading amplifies long-wavelength dynamic topography by 1 / kNorm (~1.47x).
    planet::Planet wet = dry;
    wet.ocean.surfaceWater = 1.0e18;
    wet.ocean.seaLevel = 0.0;
    wet.ocean.oceanWet.assign(n, 1);
    isostasy::updateElevation(planet::planetElevationContext(wet));
    planet::Planet wetFlat = flat;
    wetFlat.ocean.surfaceWater = 1.0e18;
    wetFlat.ocean.seaLevel = 0.0;
    wetFlat.ocean.oceanWet.assign(n, 1);
    isostasy::updateElevation(planet::planetElevationContext(wetFlat));
    const double wetPoleDelta = double(wet.topography.elevation[size_t(poleCell)]) - double(wetFlat.topography.elevation[size_t(poleCell)]);
    const double expectedSubRatio = petrology::AsthenosphereDensity / (petrology::AsthenosphereDensity - physics::SeawaterDensity);
    require(wetPoleDelta > 1.30 * dryPoleDelta && std::abs(wetPoleDelta / dryPoleDelta - expectedSubRatio) < 0.12,
            "SphereSurface applies exact submarine seawater restoring amplification (1 / kNorm) to Stokes dynamic topography");
}

void checkDiscretePlumesHotspotTrackAndEventLedger() {
    // 1. Deterministic CMB-budgeted plume nucleation, head->tail narrowing, and slow lower-mantle drift.
    mantle::MantleState m = mantle::makeMantle(42, 21);
    const spectral::SpectralBasis& b = m.spectralBasis();
    const geometry::Vec3 hotAxis = normalized(geometry::Vec3{1.0, 0.0, 0.0});
    for (int j = 0; j < b.nLat; ++j) {
        const double sinL = b.mu[size_t(j)], cosL = b.cosLat[size_t(j)];
        for (int i = 0; i < b.nLon; ++i) {
            const geometry::Vec3 pos{cosL * b.cosLon[size_t(i)], cosL * b.sinLon[size_t(i)], sinL};
            m.temp[size_t(j * b.nLon + i)] = 160.0 * dot(pos, hotAxis);
        }
    }
    mantle::refreshMantleStokesVelocity(m, mantle::ReferenceMantleKelvin, 288.0);
    const std::vector<double> zeroSlab(m.temp.size(), 0.0);
    constexpr double CmbCapWm2 = 0.025; // ~12.8 TW Earth-like CMB heat flux
    mantle::stepMantle(m, {{}, 0.0, mantle::ReferenceMantleKelvin, 288.0, true, {}, CmbCapWm2}, zeroSlab, 0.0, 1.0e6);
    require(m.plumes.size() == 1 && m.plumes[0].isHeadActive(),
            "sustained hot mantle upwelling deterministically nucleates an active plume head");
    const double headRadiusRad = m.plumes[0].radiusRad;
    const double headBuoyancy = m.plumes[0].buoyancyFluxKgS;
    bool isHead = false;
    const double axisExcess = mantle::samplePlumeAnomalyK(m, m.plumes[0].position, &isHead);
    require(isHead && axisExcess >= 150.0 && axisExcess <= 300.0,
            "samplePlumeAnomalyK reports plume-head thermal excess and active head flag");
    constexpr double PlanetArea = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
    const double plumeHeatWm2 = (m.plumes[0].buoyancyFluxKgS * (petrology::SilicateHeatCapacity / petrology::LithosphereExpansion)) / PlanetArea;
    require(plumeHeatWm2 <= CmbCapWm2 + 1.0e-12,
            "active plume heat flux never exceeds physical CMB thermal boundary layer budget");

    // Advance past headDurationYears (3 Myr) -> transitions to narrow steady plume tail.
    for (int s = 0; s < 5; ++s) {
        mantle::stepMantle(m, {{}, 0.0, mantle::ReferenceMantleKelvin, 288.0, true, {}, CmbCapWm2},
                         zeroSlab, (1.0 + double(s)) * 2.0e6, 2.0e6);
    }
    require(!m.plumes.empty() && !m.plumes[0].isHeadActive()
            && m.plumes[0].radiusRad < 0.6 * headRadiusRad
            && m.plumes[0].buoyancyFluxKgS < 0.6 * headBuoyancy,
            "plume head narrows smoothly into a steady narrow plume tail after head impingement");

    // 2. Age-progressive Hawaiian-style hotspot track across a moving oceanic plate (exact mass conservation).
    planet::Planet track = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(4, 4, 6));
    const grid::IcoGrid& tg = *track.grid;
    const size_t tn = size_t(tg.cells);
    track.state.magmaOceanClosed = true;
    track.state.mantlePotentialKelvin = 1600.0;
    track.state.lithosphereM = 65'000.0;
    track.state.mantleHeatFlux = 0.08;
    track.state.cmbHeatFlux = 0.025;
    track.climate.surfaceKelvin = 288.0;
    track.state.surfaceThermalResponse = 0.0;
    track.ocean.surfaceWater = 0.0;
    track.ocean.seaLevel = ocean::DryWaterLevel;
    track.ocean.oceanWet.assign(tn, 0);
    track.crust.primordialMafic.clear();
    track.tectonics.damage.assign(tn, 0.0f);
    std::fill(track.crust.magmaShare.begin(), track.crust.magmaShare.end(), 0.0f);
    std::fill(track.mantle.temp.begin(), track.mantle.temp.end(), 0.0);
    std::fill(track.mantle.divergence.begin(), track.mantle.divergence.end(), 0.0);
    std::fill(track.mantleTemp.begin(), track.mantleTemp.end(), 0.0f);
    std::fill(track.lid.divergence.begin(), track.lid.divergence.end(), 0.0f);
    track.mantle.plumes.clear();
    // Anchor plume tail on an equatorial cell so L4 resolves the ~220 km conduit cleanly.
    int plumeCell = 0;
    for (int i = 1; i < tg.cells; ++i) {
        if (tg.centre[size_t(i)].x > tg.centre[size_t(plumeCell)].x) plumeCell = i;
    }
    const geometry::Vec3 plumePos = tg.centre[size_t(plumeCell)];
    track.mantle.plumes.push_back(mantle::MantlePlume{
        .id = 1,
        .position = plumePos,
        .excessKelvin = 240.0,
        .radiusRad = 220'000.0 / geometry::PlanetRadius,
        .ageYears = 10.0 * chronology::Myr,
        .headDurationYears = 3.0 * chronology::Myr,
        .lifetimeYears = 120.0 * chronology::Myr,
        .buoyancyFluxKgS = 3.5e3,
    });
    for (size_t i = 0; i < tn; ++i) {
        track.crust.felsic[i] = 0.0;
        track.crust.basalt[i] = 7'000.0 * tg.area[i];
        track.lid.solidLid[i] = 65'000.0f;
        track.crust.crustAge[i] = float(50.0 * chronology::Myr);
        track.crust.meltTime[i] = 0.0f;
    }
    track.ledger.initialBasalt = track.ledger.interiorBasalt;
    for (size_t i = 0; i < tn; ++i) track.ledger.initialBasalt += track.crust.basalt[i];
    // Rigid eastward plate rotation at 8 cm/yr across the stationary plume tail.
    const geometry::Vec3 omegaEast{0.0, 0.0, 0.08 / geometry::PlanetRadius};
    std::vector<double> edgeFlux(tg.edges.size(), 0.0);
    for (size_t i = 0; i < tn; ++i) track.lid.velocity[i] = cross(omegaEast, tg.centre[i]) * geometry::PlanetRadius;
    for (size_t e = 0; e < tg.edges.size(); ++e) {
        const grid::IcoEdge& edge = tg.edges[e];
        const geometry::Vec3 mid = normalized(tg.centre[size_t(edge.left)] + tg.centre[size_t(edge.right)]);
        const geometry::Vec3 vel = cross(omegaEast, mid) * geometry::PlanetRadius;
        edgeFlux[e] = dot(vel, edge.normal) * edge.length;
    }
    for (int step = 0; step < 5; ++step) {
        planet::applyHeatPipeResult(track, magmatism::stepHeatPipes(planet::planetHeatPipesContext(track), 2.5e6));
        track.time += 2.5e6;
        tectonics::moveCrust(planet::planetCrustTransportContext(track), edgeFlux, 2.5e6, nullptr, false);
    }
    const geometry::Vec3 eastAtPlume = normalized(cross(geometry::Vec3{0.0, 0.0, 1.0}, plumePos));
    const geometry::Vec3 northAtPlume = normalized(cross(plumePos, eastAtPlume));
    double plumeAxisThickM = 0.0, downstreamThickM = 0.0, upstreamThickM = 0.0;
    double downstreamCount = 0.0, upstreamCount = 0.0;
    for (int i = 0; i < tg.cells; ++i) {
        const geometry::Vec3 c = tg.centre[size_t(i)];
        const double crossTrack = std::abs(dot(c, northAtPlume));
        if (crossTrack > 0.12) continue;
        const double along = dot(c, eastAtPlume);
        const double thickM = track.crust.basalt[size_t(i)] / tg.area[size_t(i)];
        if (dot(c, plumePos) > core::exact::cos(250'000.0 / geometry::PlanetRadius)) {
            plumeAxisThickM = std::max(plumeAxisThickM, thickM);
        } else if (dot(c, plumePos) > 0.80 && along > 0.04 && along < 0.30) {
            downstreamThickM += thickM;
            downstreamCount += 1.0;
        } else if (dot(c, plumePos) > 0.80 && along < -0.04 && along > -0.30) {
            upstreamThickM += thickM;
            upstreamCount += 1.0;
        }
    }
    const double downAvg = downstreamCount > 0.0 ? downstreamThickM / downstreamCount : 0.0;
    const double upAvg = upstreamCount > 0.0 ? upstreamThickM / upstreamCount : 0.0;
    require(plumeAxisThickM > 7'200.0 && downstreamCount > 0.0 && upstreamCount > 0.0
            && downAvg > upAvg + 50.0
            && tectonics::rockBudgetError(planet::planetRockBudgetInput(track)) < 1.0e-12 && waterBudgetError(track) < 1.0e-12,
            "stationary plume tail carves an asymmetric downstream hotspot track across a moving plate with < 1e-12 conservation");

    // 3. Simultaneous opposite-hemisphere plume-head LIP surges & authoritative EventLedger integrity:
    //    - Both opposite-hemisphere LIPs record simultaneously (NO global 15 Myr cooldown).
    //    - Recorded volume/mass/energy are ACTUAL integrated erupted inventory (NO pulseScale extrapolation).
    //    - Consecutive steps of the same active province merge cleanly into the existing EventLedger entries.
    planet::Planet lip = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(4, 4, 6));
    const grid::IcoGrid& lg = *lip.grid;
    const size_t ln = size_t(lg.cells);
    lip.state.magmaOceanClosed = true;
    lip.state.mantlePotentialKelvin = 1650.0;
    lip.state.lithosphereM = 55'000.0;
    lip.state.mantleHeatFlux = 0.12;
    lip.state.cmbHeatFlux = 0.05;
    lip.climate.surfaceKelvin = 288.0;
    lip.state.surfaceThermalResponse = 0.0;
    lip.ocean.surfaceWater = 0.0;
    lip.ocean.seaLevel = ocean::DryWaterLevel;
    lip.ocean.oceanWet.assign(ln, 0);
    lip.crust.primordialMafic.clear();
    lip.tectonics.damage.assign(ln, 0.0f);
    std::fill(lip.crust.magmaShare.begin(), lip.crust.magmaShare.end(), 0.0f);
    std::fill(lip.mantle.temp.begin(), lip.mantle.temp.end(), 0.0);
    std::fill(lip.mantle.divergence.begin(), lip.mantle.divergence.end(), 0.0);
    std::fill(lip.mantleTemp.begin(), lip.mantleTemp.end(), 0.0f);
    std::fill(lip.lid.divergence.begin(), lip.lid.divergence.end(), 0.0f);
    lip.events.events.clear();
    lip.mantle.plumes = {
        mantle::MantlePlume{.id = 10, .position = geometry::Vec3{1.0, 0.0, 0.0}, .excessKelvin = 260.0,
                    .radiusRad = 750'000.0 / geometry::PlanetRadius, .ageYears = 0.0,
                    .headDurationYears = 3.0 * chronology::Myr, .lifetimeYears = 100.0 * chronology::Myr, .buoyancyFluxKgS = 1.2e4},
        mantle::MantlePlume{.id = 11, .position = geometry::Vec3{-1.0, 0.0, 0.0}, .excessKelvin = 260.0,
                    .radiusRad = 750'000.0 / geometry::PlanetRadius, .ageYears = 0.0,
                    .headDurationYears = 3.0 * chronology::Myr, .lifetimeYears = 100.0 * chronology::Myr, .buoyancyFluxKgS = 1.2e4},
    };
    for (size_t i = 0; i < ln; ++i) {
        lip.crust.felsic[i] = 0.0;
        lip.crust.basalt[i] = 7'000.0 * lg.area[i];
        lip.lid.solidLid[i] = 55'000.0f;
    }
    lip.ledger.initialBasalt = lip.ledger.interiorBasalt;
    for (size_t i = 0; i < ln; ++i) lip.ledger.initialBasalt += lip.crust.basalt[i];
    lip.ledger.erupted = 0.0;

    std::vector<magmatism::ProvinceEruptionPulse> pulses1;
    planet::applyHeatPipeResult(lip, magmatism::stepHeatPipes(planet::planetHeatPipesContext(lip), 1.5e6, nullptr, &pulses1));
    for (const auto& pulse : pulses1) lip.events.recordOrMerge(pulse);
    lip.time += 1.5e6;
    require(lip.events.events.size() == 2,
            "two simultaneous opposite-hemisphere plume-head LIPs both record in EventLedger without global cooldown");
    const auto* e0 = std::get_if<magmatism::ProvinceEruption>(&lip.events.events[0].payload);
    const auto* e1 = std::get_if<magmatism::ProvinceEruption>(&lip.events.events[1].payload);
    require(e0 != nullptr && e1 != nullptr, "LIP events store typed magmatism::ProvinceEruption payloads");
    const double e0Km3 = e0->eruptedKm3;
    const double e1Km3 = e1->eruptedKm3;
    const double sumVol1M3 = (e0Km3 + e1Km3) * 1.0e9;
    require(e0->isLip() && e1->isLip()
            && dot(e0->unitDir, e1->unitDir) < -0.9
            && std::abs(sumVol1M3 - lip.ledger.erupted) <= 1.0e-9 * std::max(1.0, lip.ledger.erupted)
            && std::abs(e0->eruptedMassKg - e0Km3 * 1.0e9 * petrology::BasaltDensity) <= 1.0e-9 * e0->eruptedMassKg
            && e0->thermalEnergyJ > 0.0 && e1->thermalEnergyJ > 0.0
            && tectonics::rockBudgetError(planet::planetRockBudgetInput(lip)) < 1.0e-12 && planet::waterBudgetError(lip) < 1.0e-12,
            "EventLedger records exact actual integrated erupted volume, mass, and energy (zero extrapolation)");

    // Step 2 on the same two active plume heads merges into the same 2 province entries.
    std::vector<magmatism::ProvinceEruptionPulse> pulses2;
    planet::applyHeatPipeResult(lip, magmatism::stepHeatPipes(planet::planetHeatPipesContext(lip), 1.5e6, nullptr, &pulses2));
    for (const auto& pulse : pulses2) lip.events.recordOrMerge(pulse);
    lip.time += 1.5e6;
    const auto* m0 = std::get_if<magmatism::ProvinceEruption>(&lip.events.events[0].payload);
    const auto* m1 = std::get_if<magmatism::ProvinceEruption>(&lip.events.events[1].payload);
    const double sumVol2M3 = ((m0 ? m0->eruptedKm3 : 0.0) + (m1 ? m1->eruptedKm3 : 0.0)) * 1.0e9;
    require(lip.events.events.size() == 2
            && m0 != nullptr && m1 != nullptr
            && m0->eruptedKm3 > e0Km3
            && m1->eruptedKm3 > e1Km3
            && std::abs(sumVol2M3 - lip.ledger.erupted) <= 1.0e-9 * std::max(1.0, lip.ledger.erupted)
            && tectonics::rockBudgetError(planet::planetRockBudgetInput(lip)) < 1.0e-12 && planet::waterBudgetError(lip) < 1.0e-12,
            "consecutive steps of active LIP provinces merge actual integrated inventory into the same EventLedger entries");
}
} // namespace
void testMantleConvection() {
    checkHelmholtzAndPolarAdvection();
    checkStokesScalingAndMagmaDecay();
    checkSupercontinentNoDipoleCollapse();
    checkSubCratonicPlumeMelting();
    checkMagmaOceanWaterConvergenceAndSlabSink();
    checkSlabEnthalpyConservationAndContinentalBlanketing();
    checkMagmaSolidificationPerturbationGrowth();
    checkStokesDynamicTopographyKernel();
    checkDiscretePlumesHotspotTrackAndEventLedger();
}
