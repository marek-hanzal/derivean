// Cohesive W1 mantle convection, 2-layer Stokes, Helmholtz, melting and water-budget unit suite (412 lines).
#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "hydrology/constant/Water.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/fn/LidConductance.hpp"
#include "sphere/fn/MantleMelting.hpp"
#include "sphere/fn/MantleStokes.hpp"
#include "sphere/fn/MantleWater.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/SpectralBasis.hpp"
#include "sphere/fn/SphereMantle.hpp"
#include "sphere/fn/SphereMeltSupply.hpp"
#include "sphere/fn/SpherePlanet.hpp"
#include "sphere/fn/SphereTectonics.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <numbers>
#include <vector>

using namespace derivean::sim;

namespace {

void require(bool condition, const char* message) {
    if (condition) return;
    std::cerr << "MantleConvection check failed: " << message << '\n';
    std::exit(1);
}

void checkHelmholtzAndPolarAdvection() {
    const SpectralBasis b = makeSpectralBasis(21);
    std::vector<double> psiRe(size_t(b.modes), 0.0), psiIm(size_t(b.modes), 0.0);
    std::vector<double> chiRe(size_t(b.modes), 0.0), chiIm(size_t(b.modes), 0.0);
    psiRe[size_t(spectralMode(21, 2, 1))] = 1.5e7;
    psiIm[size_t(spectralMode(21, 3, 2))] = -0.8e7;
    chiRe[size_t(spectralMode(21, 2, 0))] = 2.0e7;
    std::vector<double> torE, torN, gradE, gradN, outE, outN;
    windFromStream(b, psiRe, psiIm, torE, torN);
    gradFromScalar(b, chiRe, chiIm, gradE, gradN);
    std::vector<double> mixE(torE.size()), mixN(torN.size());
    for (size_t i = 0; i < mixE.size(); ++i) { mixE[i] = torE[i] + gradE[i]; mixN[i] = torN[i] + gradN[i]; }
    helmholtzToroidal(b, mixE, mixN, outE, outN);
    double maxErr = 0.0, scale = 0.0;
    for (size_t i = 0; i < outE.size(); ++i) {
        maxErr = std::max({maxErr, std::abs(outE[i] - torE[i]), std::abs(outN[i] - torN[i])});
        scale = std::max({scale, std::abs(torE[i]), std::abs(torN[i])});
    }
    require(maxErr <= 1.0e-12 * scale, "helmholtzToroidal recovers toroidal field and rejects pure gradient");

    SphereMantle pole = makeSphereMantle(7, 21);
    const SpectralBasis& pb = pole.spectralBasis();
    const int nLat = pb.nLat, nLon = pb.nLon;
    double mean0 = 0.0, area0 = 0.0;
    for (int j = 0; j < nLat; ++j) {
        for (int i = 0; i < nLon; ++i) {
            const Vec3 u{pb.cosLat[size_t(j)] * pb.cosLon[size_t(i)],
                         pb.cosLat[size_t(j)] * pb.sinLon[size_t(i)], pb.mu[size_t(j)]};
            const double d = dot(u, normalized(Vec3{0.25, 0.0, 0.968}));
            const double val = 200.0 * exact::exp(-20.0 * std::max(0.0, 1.0 - d));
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
    pRe[size_t(spectralMode(21, 1, 1))] = 5.0e6;
    windFromStream(b, pRe, pIm, vE, vN);
    stepSphereMantle(pole, {}, {}, 0.0, 5.0e6, vE, vN);
    const auto [minT, maxT] = std::ranges::minmax_element(pole.temp);
    require(*minT >= initMin - 2.0 && *maxT >= 0.80 * initPeak, "transpolar bicubic advection is quasi-monotone");

    SphereMantle polarVec = makeSphereMantle(9, 21);
    const SpectralBasis& pvb = polarVec.spectralBasis();
    const Vec3 V{1.0, 0.0, 0.0};
    for (int j = 0; j < nLat; ++j) {
        const double sinLat = pvb.mu[size_t(j)], cosLat = pvb.cosLat[size_t(j)];
        for (int i = 0; i < nLon; ++i) {
            const double sinLon = pvb.sinLon[size_t(i)], cosLon = pvb.cosLon[size_t(i)];
            const Vec3 east{-sinLon, cosLon, 0.0}, north{-sinLat * cosLon, -sinLat * sinLon, cosLat};
            polarVec.velEast[size_t(j * nLon + i)] = dot(V, east);
            polarVec.velNorth[size_t(j * nLon + i)] = dot(V, north);
        }
    }
    const Vec3 nearPole = normalized(Vec3{0.008, 0.0, 1.0});
    const auto sPole = sampleMantleAt(polarVec, Vec3{0.0, 0.0, 1.0});
    const auto sNear = sampleMantleAt(polarVec, nearPole);
    require(length(sPole.velocity - V) < 0.02 && length(sNear.velocity - (V - nearPole * dot(V, nearPole))) < 0.02,
            "ECEF velocity interpolation stays continuous across the polar cap");
    setMantleConvectionSpeed(polarVec, -0.05);
    require(polarVec.rmsSpeed == 0.0 && polarVec.peakSpeed == 0.0, "negative speed zeroes mantle flow");
}

void checkStokesScalingAndMagmaDecay() {
    const auto gains = mantleStokesTangentialGains();
    const auto work = mantleStokesModalWork();
    require(gains[1] < 0.0 && work[4] > work[1] && std::sqrt(6.0) * std::abs(gains[2]) > std::sqrt(2.0) * std::abs(gains[1]),
            "2-layer Stokes kernel suppresses degree-1 work relative to broadband convection");

    SphereMantle open = makeSphereMantle(42, 21);
    const SpectralBasis& ob = open.spectralBasis();
    stepSphereMantle(open, {{}, 0.0, 2400.0, 1800.0, false, {}}, {}, 0.0, 30'000.0);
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

    SphereMantle m1 = makeSphereMantle(42, 21);
    refreshMantleStokesVelocity(m1, ReferenceMantleKelvin, 288.0);
    SphereMantle mHalf = m1, mCool = m1;
    for (double& t : mHalf.temp) t *= 0.5;
    refreshMantleStokesVelocity(mHalf, ReferenceMantleKelvin, 288.0);
    refreshMantleStokesVelocity(mCool, 1450.0, 288.0);
    const double expectedCoolScale = exact::cbrt(mantleSolidViscosityRatio(1450.0) / ((1450.0 - 288.0) / (ReferenceMantleKelvin - 288.0)))
        / mantleSolidViscosityRatio(1450.0);
    require(m1.rmsSpeed > 0.01 && std::abs(mHalf.rmsSpeed - 0.5 * m1.rmsSpeed) < 1.0e-12 * m1.rmsSpeed &&
            std::abs(mCool.rmsSpeed - expectedCoolScale * m1.rmsSpeed) < 1.0e-12 * m1.rmsSpeed,
            "Stokes buoyancy velocity scales linearly with thermal anomaly and boundary-layer Ra^(2/3) viscosity");
}

void checkSupercontinentNoDipoleCollapse() {
    SpherePlanet planet = evolveSpherePlanet(42, 0.0, 3);
    planet.state.magmaOceanClosed = true;
    planet.state.mantlePotentialKelvin = ReferenceMantleKelvin;
    planet.surfaceKelvin = 288.0;
    planet.state.surfaceThermalResponse = 0.0;
    for (double& t : planet.mantle.temp) t *= 4.0 / 75.0;
    refreshMantleStokesVelocity(planet.mantle, ReferenceMantleKelvin, 288.0);

    const IcoGrid& grid = *planet.grid;
    const Vec3 omega = normalized(Vec3{1.0, 0.3, 0.0}) * (0.025 / PlanetRadius);
    for (int i = 0; i < grid.cells; ++i) {
        const double area = grid.area[size_t(i)];
        const bool isCap = grid.centre[size_t(i)].z >= 0.5;
        planet.felsic[size_t(i)] = isCap ? 38'000.0 * area : 0.0;
        planet.basalt[size_t(i)] = isCap ? 0.0 : 7'000.0 * area;
        planet.solidLid[size_t(i)] = isCap ? 160'000.0f : 70'000.0f;
        planet.velocity[size_t(i)] = cross(omega, grid.centre[size_t(i)]) * PlanetRadius;
    }

    const double boundaryM = mantleBoundaryDepth(ReferenceMantleKelvin, 288.0);
    for (int step = 0; step < 200; ++step) {
        std::vector<double> cond, slab, velE, velN, rad;
        projectTectonicFeedbackToMantle(planet, boundaryM, cond, slab, &velE, &velN, &rad);
        stepSphereMantle(planet.mantle, {cond, ReferenceMantleKelvin - 288.0, ReferenceMantleKelvin, 288.0, true, rad},
                         slab, double(step) * 2.5e6, 2.5e6, velE, velN);
    }

    const SpectralBasis& b = planet.mantle.spectralBasis();
    std::vector<double> tRe, tIm;
    toSpectral(b, planet.mantle.temp, tRe, tIm);
    double p1 = 0.0, p26 = 0.0, pTot = 0.0;
    for (int m = 0; m <= b.truncation; ++m) {
        const double w = m == 0 ? 1.0 : 2.0;
        for (int l = std::max(1, m); l <= b.truncation; ++l) {
            const int k = spectralMode(b.truncation, l, m);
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
    SpherePlanet statPlanet = evolveSpherePlanet(42, 0.0, 3);
    statPlanet.state.magmaOceanClosed = true;
    statPlanet.state.mantlePotentialKelvin = ReferenceMantleKelvin;
    statPlanet.surfaceKelvin = 288.0;
    for (int i = 0; i < grid.cells; ++i) {
        const double area = grid.area[size_t(i)];
        const bool isCap = grid.centre[size_t(i)].z >= 0.5;
        statPlanet.felsic[size_t(i)] = isCap ? 38'000.0 * area : 0.0;
        statPlanet.basalt[size_t(i)] = isCap ? 0.0 : 7'000.0 * area;
        statPlanet.solidLid[size_t(i)] = isCap ? 160'000.0f : 70'000.0f;
        statPlanet.velocity[size_t(i)] = {};
    }
    for (int step = 0; step < 120; ++step) {
        std::vector<double> cond, slab, rad;
        projectTectonicFeedbackToMantle(statPlanet, boundaryM, cond, slab, nullptr, nullptr, &rad);
        stepSphereMantle(statPlanet.mantle, {cond, ReferenceMantleKelvin - 288.0, ReferenceMantleKelvin, 288.0, true, rad},
                         slab, double(step) * 2.5e6, 2.5e6);
    }
    toSpectral(b, statPlanet.mantle.temp, tRe, tIm);
    double sp1 = 0.0, sp26 = 0.0, spTot = 0.0;
    for (int m = 0; m <= b.truncation; ++m) {
        const double w = m == 0 ? 1.0 : 2.0;
        for (int l = std::max(1, m); l <= b.truncation; ++l) {
            const int k = spectralMode(b.truncation, l, m);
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
    potRe[size_t(spectralMode(b.truncation, 2, 1))] = 1.0e5;
    std::vector<double> polE, polN;
    gradFromScalar(b, potRe, potIm, polE, polN);
    SphereMantle mZero = makeSphereMantle(99);
    SphereMantle mPol = mZero;
    refreshMantleStokesVelocity(mZero, ReferenceMantleKelvin, 288.0);
    refreshMantleStokesVelocity(mPol, ReferenceMantleKelvin, 288.0);
    std::vector<double> zeroSlab(mZero.temp.size(), 0.0);
    stepSphereMantle(mZero, {{}, 0.0, ReferenceMantleKelvin, 288.0, true, {}}, zeroSlab, 0.0, 2.0e6);
    stepSphereMantle(mPol, {{}, 0.0, ReferenceMantleKelvin, 288.0, true, {}}, zeroSlab, 0.0, 2.0e6, polE, polN);
    double maxPolDiff = 0.0;
    for (size_t i = 0; i < mZero.temp.size(); ++i)
        maxPolDiff = std::max(maxPolDiff, std::abs(mZero.temp[i] - mPol.temp[i]));
    require(maxPolDiff < 1.0e-9, "purely poloidal plateVel is completely removed by Helmholtz toroidal projection");

    // Verify isotropic seeding (m=0 vs m>0 variance balance) and ~60 K target RMS across seeds.
    double rmsMean = 0.0, zonalPowSum = 0.0, nonZonalPowSum = 0.0;
    int zonalModes = 0, nonZonalModes = 0;
    for (uint64_t s = 1; s <= 12; ++s) {
        const SphereMantle sm = makeSphereMantle(1000 + s);
        std::vector<double> sr, si;
        const SpectralBasis& smb = sm.spectralBasis();
        toSpectral(smb, sm.temp, sr, si);
        double totP = 0.0;
        for (int m = 0; m <= 18; ++m) {
            for (int l = std::max(1, m); l <= 18; ++l) {
                const int k = spectralMode(smb.truncation, l, m);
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
    SphereMantle mSpec = makeSphereMantle(77);
    refreshMantleStokesVelocity(mSpec, ReferenceMantleKelvin, 288.0);
    for (int step = 0; step < 60; ++step) {
        stepSphereMantle(mSpec, {{}, 0.0, ReferenceMantleKelvin, 288.0, true, {}}, zeroSlab,
                         double(step) * 5.0e6, 5.0e6);
    }
    toSpectral(b, mSpec.temp, tRe, tIm);
    double e1 = 0.0, e2 = 0.0, e26 = 0.0, eTot = 0.0;
    for (int m = 0; m <= b.truncation; ++m) {
        const double w = m == 0 ? 1.0 : 2.0;
        for (int l = std::max(1, m); l <= b.truncation; ++l) {
            const int k = spectralMode(b.truncation, l, m);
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
    const auto sub = decompressionMelting(1600.0, 180'000.0, 1.0, 2.0e-4);
    const auto hydrousPlume = decompressionMelting(1750.0, 180'000.0, 1.0, 2.0e-4);
    const auto dryPlume = decompressionMelting(1850.0, 180'000.0, 1.0, 0.0);
    const auto below4GPa = decompressionMelting(1750.0, 120'000.0, 1.0, 0.0);
    const auto above4GPa = decompressionMelting(1750.0, 130'000.0, 1.0, 0.0);
    require(sub.meltColumnM == 0.0 && hydrousPlume.meltColumnM > 0.0 && dryPlume.meltColumnM > 0.0 &&
            below4GPa.meltColumnM >= above4GPa.meltColumnM && above4GPa.meltColumnM > 0.0,
            "hot plumes melt beneath 180 km cratons while 1600 K ambient mantle remains subsolidus");

    // Shallow hydrous melting pockets at Earth-like mantle water (80-500 ppmw) just above the
    // hydrous solidus must never be skipped by coarse pressure stepping.
    const auto pocket80 = decompressionMelting(1350.0, 0.0, 0.0, 80.0e-6);
    const auto pocket140 = decompressionMelting(1335.0, 0.0, 0.0, 140.0e-6);
    const auto pocket220 = decompressionMelting(1320.0, 0.0, 0.0, 220.0e-6);
    const auto pocket500 = decompressionMelting(1250.0, 0.0, 0.0, 500.0e-6);
    require(pocket80.meltColumnM > 0.0 && pocket140.meltColumnM > 0.0 &&
            pocket220.meltColumnM > 0.0 && pocket500.meltColumnM > 0.0,
            "dense shallow hydrous scan resolves melting pockets across 80-500 ppmw mantle water");
    SpherePlanet p = evolveSpherePlanet(42, 0.0, 1);
    p.state.magmaOceanClosed = true;
    p.state.mantlePotentialKelvin = 1600.0;
    p.surfaceKelvin = 288.0;
    p.state.surfaceThermalResponse = 0.0;
    p.ledger.trappedWater = 0.05 * p.ledger.waterInventory;
    p.solidLid[0] = 180'000.0f;
    p.felsic[0] = 38'000.0 * p.grid->area[0];
    p.divergence[0] = 0.0f;
    std::fill(p.mantle.temp.begin(), p.mantle.temp.end(), 220.0);
    std::fill(p.mantle.divergence.begin(), p.mantle.divergence.end(), 1.0e-8);
    const auto supply = mantleMeltSupply(p, 0, {}, 1.0e6);
    require(supply.magma.volume > 0.0 && supply.buoyantVolume > 0.0 && supply.magma.enthalpy > 0.0,
            "mantleMeltSupply generates buoyant plume melt beneath a 180 km craton");
}
void checkMagmaOceanWaterConvergenceAndSlabSink() {
    SpherePlanet base = evolveSpherePlanet(42, 0.0, 1);
    base.time = 4.5e9;
    base.state.magmaOceanClosed = true;
    base.state.mantlePotentialKelvin = 1585.0;
    base.state.equilibratingMeltKgM2 = mantleMeltMassKgM2(1585.0);
    base.state.lithosphereM = 20'000.0;
    base.state.magmaExtractionFlux = 3.0;
    base.surfaceKelvin = 350.0;
    base.ledger.dissolvedWater = 0.30 * base.ledger.waterInventory;
    base.ledger.trappedWater = 0.0;
    base.surfaceWater = base.ledger.waterInventory - base.ledger.dissolvedWater;
    const auto lid = lidConductance(base);
    auto coarse = base, fine = base;
    constexpr double DtCoarse = 50'000.0, DtFine = DtCoarse * 0.25;
    for (int s = 0; s < 50; ++s) { stepPlanetHeat(coarse, coarse.time + 0.5 * DtCoarse, DtCoarse * JulianYear, lid); coarse.time += DtCoarse; }
    for (int s = 0; s < 200; ++s) { stepPlanetHeat(fine, fine.time + 0.5 * DtFine, DtFine * JulianYear, lid); fine.time += DtFine; }
    const double relDiff = std::abs(coarse.ledger.trappedWater - fine.ledger.trappedWater) / std::max(1.0, fine.ledger.trappedWater);
    require(coarse.state.equilibratingMeltKgM2 == 0.0 && fine.state.equilibratingMeltKgM2 == 0.0 &&
            relDiff < 0.01 && coarse.ledger.trappedWater < 0.10 * coarse.ledger.waterInventory &&
            waterBudgetError(coarse) < 1.0e-12 && waterBudgetError(fine) < 1.0e-12,
            "magma-ocean final freeze trappedWater converges within < 1% across dt vs dt/4");

    // Undersaturated Rayleigh fractionation branch (starting well below saturation -> crossover -> freeze).
    SpherePlanet underBase = base;
    underBase.ledger.dissolvedWater = 0.02 * underBase.ledger.waterInventory;
    underBase.surfaceWater = 0.0;
    underBase.ledger.waterInventory = underBase.ledger.dissolvedWater;
    auto uCoarse = underBase, uFine = underBase;
    for (int s = 0; s < 50; ++s) { stepPlanetHeat(uCoarse, uCoarse.time + 0.5 * DtCoarse, DtCoarse * JulianYear, lid); uCoarse.time += DtCoarse; }
    for (int s = 0; s < 200; ++s) { stepPlanetHeat(uFine, uFine.time + 0.5 * DtFine, DtFine * JulianYear, lid); uFine.time += DtFine; }
    const double uRelDiff = std::abs(uCoarse.ledger.trappedWater - uFine.ledger.trappedWater) / std::max(1.0, uFine.ledger.trappedWater);
    require(uCoarse.state.equilibratingMeltKgM2 == 0.0 && uFine.state.equilibratingMeltKgM2 == 0.0 &&
            uRelDiff < 0.01 && uCoarse.ledger.trappedWater > 0.0 &&
            uCoarse.ledger.trappedWater < 0.5 * uCoarse.ledger.waterInventory &&
            waterBudgetError(uCoarse) < 1.0e-12 && waterBudgetError(uFine) < 1.0e-12,
            "undersaturated Rayleigh magma-ocean freeze converges within < 1% across dt vs dt/4");

    // Verify exact down-dip spatial placement of slabCooling beneath the overriding plate
    // (centroid on overriding side > 0.5 * SlabArcOffsetM and within 3 degrees of dipCenter)
    // and confirm stepSphereMantle treats slabCooling as zero-mean lateral redistribution.
    SpherePlanet slabTest = evolveSpherePlanet(42, 0.0, 2);
    slabTest.state.magmaOceanClosed = true;
    slabTest.state.mantlePotentialKelvin = 1600.0;
    slabTest.surfaceKelvin = 300.0;
    slabTest.solidLid[0] = 80'000.0f;
    slabTest.basalt[0] = 7'000.0 * slabTest.grid->area[0];
    slabTest.tectonics.slabBasalt[0][0] = 6'000.0 * slabTest.grid->area[0];
    std::vector<double> cond, slabCooling;
    projectTectonicFeedbackToMantle(slabTest, 50'000.0, cond, slabCooling);
    const Vec3 cDonor = slabTest.grid->centre[0];
    const Vec3 cOver = slabTest.grid->centre[size_t(slabTest.grid->neighbors[0][0])];
    const Vec3 trenchMid = normalized(cDonor + cOver);
    const Vec3 toward = normalized(cOver - trenchMid * dot(cOver, trenchMid));
    const double ang = SlabArcOffsetM / PlanetRadius;
    const Vec3 dipCenter = normalized(trenchMid * exact::cos(ang) + toward * exact::sin(ang));
    const SpectralBasis& sb = slabTest.mantle.spectralBasis();
    Vec3 weightedPos{};
    double totalWeight = 0.0, antipodeFlux = 0.0;
    for (int j = 0; j < sb.nLat; ++j) {
        for (int i = 0; i < sb.nLon; ++i) {
            const Vec3 dir{sb.cosLat[size_t(j)] * sb.cosLon[size_t(i)], sb.cosLat[size_t(j)] * sb.sinLon[size_t(i)], sb.mu[size_t(j)]};
            const double val = slabCooling[size_t(j * sb.nLon + i)];
            if (val > 0.0) {
                const double w = sb.weight[size_t(j)] * val;
                weightedPos = weightedPos + dir * w;
                totalWeight += w;
            }
            if (dot(dir, dipCenter) < -0.5) antipodeFlux = std::max(antipodeFlux, val);
        }
    }
    const Vec3 centroid = totalWeight > 0.0 ? normalized(weightedPos) : Vec3{};
    const double overOffsetM = dot(centroid - trenchMid, toward) * PlanetRadius;
    const double cosErr = dot(centroid, dipCenter);
    require(totalWeight > 0.0 && antipodeFlux == 0.0 &&
            overOffsetM > 0.5 * SlabArcOffsetM && cosErr > exact::cos(3.0 * std::numbers::pi / 180.0),
            "slabCooling centroid lies down-dip on overriding side (>0.5*SlabArcOffsetM, within 3 deg of dipCenter)");

    // Global thermal step conserves total planetary energy to < 1e-9 without artificial slab heating.
    const double e0 = mantleEnthalpyJm2(slabTest.state.mantlePotentialKelvin) + surfaceEnthalpyJm2(slabTest);
    const auto flux = stepPlanetHeat(slabTest, 1.0e6, 1.0e6 * JulianYear, lidConductance(slabTest));
    const double e1 = mantleEnthalpyJm2(slabTest.state.mantlePotentialKelvin) + surfaceEnthalpyJm2(slabTest);
    const double expectedDE = (flux.absorbed + flux.radiogenic - flux.outgoing) * (1.0e6 * JulianYear);
    require(std::abs((e1 - e0) - expectedDE) / std::abs(e0) < 1.0e-9,
            "global planetary thermal step conserves energy to < 1e-9");
}

void checkSlabEnthalpyConservationAndContinentalBlanketing() {
    // 1. Exact 24 Myr residence-time slab thermal conservation with 35% upper-mantle fraction
    //    and 7 km standard oceanic crust floor (McKenzie 1969; Stein & Stein 1996; Syracuse et al. 2010).
    SpherePlanet p = evolveSpherePlanet(42, 0.0, 2);
    p.state.magmaOceanClosed = true;
    p.state.mantlePotentialKelvin = 1600.0;
    p.surfaceKelvin = 300.0;
    p.solidLid[0] = 60'000.0f;
    p.basalt[0] = 7'000.0 * p.grid->area[0];
    p.tectonics.slabBasalt[0][0] = 5'000.0 * p.grid->area[0];

    std::vector<double> cond, slabStd, slabThin;
    projectTectonicFeedbackToMantle(p, 50'000.0, cond, slabStd);
    // Depleted 2 km donor basalt must NOT inflate slab enthalpy above the 7 km MORB floor.
    p.basalt[0] = 2'000.0 * p.grid->area[0];
    projectTectonicFeedbackToMantle(p, 50'000.0, cond, slabThin);

    const SpectralBasis& sb = p.mantle.spectralBasis();
    const double dLon = 2.0 * std::numbers::pi / double(sb.nLon);
    const double r2 = PlanetRadius * PlanetRadius;
    double powerStdW = 0.0, powerThinW = 0.0;
    for (int j = 0; j < sb.nLat; ++j) {
        const double nodeArea = sb.weight[size_t(j)] * dLon * r2;
        for (int i = 0; i < sb.nLon; ++i) {
            const size_t idx = size_t(j * sb.nLon + i);
            powerStdW += slabStd[idx] * nodeArea;
            powerThinW += slabThin[idx] * nodeArea;
        }
    }
    const double deltaTLid = 1600.0 - 0.5 * (300.0 + std::min(PrimordialSolidusK, 1600.0));
    const double expectedPowerW = 0.35 * MantleDensity * SilicateHeatCapacity * deltaTLid
        * (60'000.0 / 7'000.0) * p.tectonics.slabBasalt[0][0] / (24.0 * Myr * JulianYear);
    require(std::abs(powerStdW - expectedPowerW) / expectedPowerW < 1.0e-6
            && std::abs(powerThinW - powerStdW) / powerStdW < 1.0e-12,
            "slabCooling conserves exact 24 Myr upper-mantle enthalpy without thin-basalt inflation");

    // 2. Stationary supercontinent bordered by an active trench warms its continental interior
    //    via thermal blanketing (Gurnis 1988; Coltice et al. 2007) instead of freezing under slab spill.
    SpherePlanet blank = evolveSpherePlanet(42, 0.0, 3);
    blank.state.magmaOceanClosed = true;
    blank.state.mantlePotentialKelvin = ReferenceMantleKelvin;
    blank.surfaceKelvin = 288.0;
    blank.state.surfaceThermalResponse = 0.0;
    std::fill(blank.mantle.temp.begin(), blank.mantle.temp.end(), 0.0);
    refreshMantleStokesVelocity(blank.mantle, ReferenceMantleKelvin, 288.0);
    const IcoGrid& g = *blank.grid;
    for (int i = 0; i < g.cells; ++i) {
        const double area = g.area[size_t(i)];
        const bool isCap = g.centre[size_t(i)].z >= 0.45;
        blank.felsic[size_t(i)] = isCap ? 38'000.0 * area : 0.0;
        blank.basalt[size_t(i)] = isCap ? 0.0 : 7'000.0 * area;
        blank.solidLid[size_t(i)] = isCap ? 150'000.0f : 60'000.0f;
        blank.velocity[size_t(i)] = {};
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
    const double boundaryM = mantleBoundaryDepth(ReferenceMantleKelvin, 288.0);
    for (int step = 0; step < 80; ++step) {
        std::vector<double> cFlux, sFlux, rFlux;
        projectTectonicFeedbackToMantle(blank, boundaryM, cFlux, sFlux, nullptr, nullptr, &rFlux);
        stepSphereMantle(blank.mantle, {cFlux, ReferenceMantleKelvin - 288.0, ReferenceMantleKelvin, 288.0, true, rFlux},
                         sFlux, double(step) * 2.5e6, 2.5e6);
    }
    double capInteriorSum = 0.0, capInteriorWeight = 0.0;
    const SpectralBasis& bb = blank.mantle.spectralBasis();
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
} // namespace
void testMantleConvection() {
    checkHelmholtzAndPolarAdvection();
    checkStokesScalingAndMagmaDecay();
    checkSupercontinentNoDipoleCollapse();
    checkSubCratonicPlumeMelting();
    checkMagmaOceanWaterConvergenceAndSlabSink();
    checkSlabEnthalpyConservationAndContinentalBlanketing();
}
