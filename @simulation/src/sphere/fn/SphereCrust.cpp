// Cohesive crustal column budget, craton keel maturation, burial diagenesis, mafic foundering,
// lower-crustal Poiseuille channel flow and conductive geotherm/brittle-ductile floor (403 lines).
#include "sphere/fn/SphereCrust.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "hydrology/constant/Water.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/fn/CrustFluidDarcy.hpp"
#include "sphere/fn/CrustHydration.hpp"
#include "sphere/fn/LidStrength.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/SphereColumnLoad.hpp"
#include "sphere/fn/SphereCrustWater.hpp"
#include "sphere/fn/SphereLid.hpp"
#include "sphere/fn/SphereMarine.hpp"
#include "sphere/fn/SphereSurface.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

namespace derivean::sim {

void remeltOpenCrust(SpherePlanet& planet) {
    double dissolvedWater = 0.0;
    double returnedBasalt = 0.0, returnedFelsic = 0.0;
    for (int i = 0; i < planet.grid->cells; ++i) {
        if (lithosphereDepthAt(planet, size_t(i)) > 0.0) continue;
        returnedBasalt += planet.basalt[i] + planet.basaltSediment[i];
        returnedFelsic += planet.felsic[i] + planet.sediment[i];
        if (!planet.alteredCrust.empty()) {
            auto& altered = planet.alteredCrust[i];
            returnedBasalt += altered.residue;
            dissolvedWater += altered.shallowWater + altered.buriedWater;
            altered = {};
        }
        planet.basalt[i] = planet.basaltSediment[i] = planet.felsic[i] = planet.sediment[i] = 0.0;
        planet.crustAge[i] = planet.tectonics.damage[i] = 0.0f;
        if (planet.tectonics.faultPlasticSlipM.size() == planet.basalt.size())
            planet.tectonics.faultPlasticSlipM[i] = 0.0f;
        if (!planet.cratonKeel.empty()) planet.cratonKeel[i] = 0.0f;
    }
    planet.ledger.interiorBasalt += returnedBasalt;
    planet.ledger.interiorFelsic += returnedFelsic;
    releaseBoundWater(planet, dissolvedWater, CrustWaterDestination::MantleMelt);
}

void exchangeSphereCrust(SpherePlanet& planet, double dtYears, Workers* workers) {
    const IcoGrid& grid = *planet.grid;
    const int n = grid.cells;
    const bool hasLid = !planet.solidLid.empty();
    const bool hasAltered = !planet.alteredCrust.empty();
    const bool hasMantleTemp = !planet.mantleTemp.empty();
    const bool hasDamage = !planet.tectonics.damage.empty();
    const double seconds = dtYears * JulianYear;
    const double basalViscosity = basalLidViscosity();
    const bool hasLocalWater = !planet.marineCellM3.empty();
    const bool liquidSurface = planet.surfaceWater > 0.0 && planet.surfaceKelvin < planet.state.boilingKelvin;
    const bool placeWater = liquidSurface && hasLocalWater;
    // Metamorphic greenschist->amphibolite->granulite/eclogite dehydration expels ~94%
    // of bound crustal H2O upward before basalt reaches basal remelting or foundering
    // temperatures (Hacker et al. 2003; van Keken et al. 2011).
    constexpr double DewaterSurfaceShare = 0.94;
    constexpr double heatDiffusivity = 1.0e-6;
    constexpr double basalLayer = 8000.0;
    constexpr double meltRate = heatDiffusivity * JulianYear / (basalLayer * basalLayer);
    const double meltFraction = -approx::expm1(-dtYears * meltRate);

    const int blockSize = n <= 8192 ? 256 : 1024;
    const int blockCount = (n + blockSize - 1) / blockSize;
    struct BlockResult {
        double remeltedWater{};
        double founderedWater{};
        double dewateredSurface{};
        double returnedBasalt{};
        double lidVolume{};
        double surfaceArea{};
        std::vector<std::pair<size_t, double>> surfaceWater;
    };
    std::vector<BlockResult> results(static_cast<size_t>(blockCount));

    const auto processBlocks = [&](int bBegin, int bEnd) {
        for (int b = bBegin; b < bEnd; ++b) {
            auto& res = results[size_t(b)];
            const int first = b * blockSize;
            const int last = std::min(first + blockSize, n);
            for (int i = first; i < last; ++i) {
                const size_t idx = size_t(i);
                const double area = grid.area[idx];
                const auto column = sphereColumnLoadAt(planet, idx);
                const double rigidDepth = lithosphereDepthAt(planet, idx);
                const double basaltM = planet.basalt[idx] / area;
                // Convert compressed mafic thickness below the Stefan front back to reference volume
                // using the same P-T densified basalt density computed in sphereColumnLoadAt.
                const double hotRoot = std::clamp((column.basaltBaseM - rigidDepth)
                    * (column.basaltDensityKgM3 / BasaltDensity), 0.0, basaltM);
                const double remelted = std::min(planet.basalt[idx], area * hotRoot * meltFraction);
                auto* altered = hasAltered ? &planet.alteredCrust[idx] : nullptr;
                double localSurfaceWater = 0.0;
                if (altered && remelted > 0.0) {
                    const double w = cutCrustWater(*altered, area, planet.basalt[idx], remelted, CrustSide::Base);
                    localSurfaceWater += w * DewaterSurfaceShare;
                    res.remeltedWater += w * (1.0 - DewaterSurfaceShare);
                }
                planet.basalt[idx] -= remelted;
                res.returnedBasalt += remelted;

                // Garnet-granulite -> eclogite densification in mafic lower crust begins
                // at ~1.15 GPa (~39 km; Green & Ringwood 1967; Ito & Kennedy 1971; Jull &
                // Kelemen 2001) and ramps smoothly to full 3490 kg/m³ eclogite by 1.95 GPa,
                // with Rayleigh-Taylor prefactor 0.20 (Houseman & Molnar 1997) so Archean
                // plateaus differentiate TTG (0.72–1.15 GPa) before dense mafic roots founder.
                constexpr double EclogiteOnsetPa = 1.15e9;
                constexpr double EclogiteFullPa = 1.95e9;
                constexpr double RayleighTaylorPrefactor = 0.20;
                const double residue = altered ? altered->residue : 0.0;
                const double basaltBasePressure = sphereSurfaceOverburden(planet, idx)
                    + Gravity * (column.basaltBaseLoadKgM2 - BasaltDensity * remelted / area);
                const double basaltTopPressure = basaltBasePressure - Gravity * BasaltDensity * (planet.basalt[idx] / area);
                double denseBasalt = 0.0;
                if (basaltBasePressure > EclogiteOnsetPa && planet.basalt[idx] > 0.0) {
                    const double pLo = std::max(basaltTopPressure, EclogiteOnsetPa);
                    const double pHi = basaltBasePressure;
                    const double thickInWindow = (pHi - pLo) / (Gravity * BasaltDensity);
                    const double pMid = 0.5 * (pLo + pHi);
                    const double eclogiteFrac = std::clamp((pMid - EclogiteOnsetPa) / (EclogiteFullPa - EclogiteOnsetPa), 0.0, 1.0);
                    denseBasalt = std::clamp(thickInWindow * eclogiteFrac, 0.0, planet.basalt[idx] / area);
                }
                const double unstableRoot = residueVolume(residue + denseBasalt * area) / area;
                const double mTemp = hasMantleTemp ? double(planet.mantleTemp[idx]) : 0.0;
                const double ambientK = planet.state.mantlePotentialKelvin + mTemp;
                const double rootViscosity = basalViscosity * mantleSolidViscosityRatio(ambientK);
                const double rootRate = RayleighTaylorPrefactor * (ResidualDensity - MantleDensity)
                    * Gravity * unstableRoot * JulianYear / rootViscosity;
                const double detached = unstableRoot > 0.0 ? -approx::expm1(-dtYears * rootRate) : 0.0;
                const double founderedResidue = residue * detached;
                const double founderedBasalt = denseBasalt * area * detached;
                const double surfaceK = planet.surfaceKelvin + planet.state.surfaceThermalResponse * mTemp;
                const double lidBaseK = std::min(PrimordialSolidusK, std::max(surfaceK, ambientK));
                if (altered) {
                    altered->residue -= founderedResidue;
                    if (founderedBasalt > 0.0) {
                        const double w = cutCrustWater(*altered, area, planet.basalt[idx], founderedBasalt, CrustSide::Base);
                        localSurfaceWater += w * DewaterSurfaceShare;
                        res.founderedWater += w * (1.0 - DewaterSurfaceShare);
                    }
                    if (altered->buriedWater > 0.0 && rigidDepth > 0.0) {
                        const double spanK = std::max(1.0, lidBaseK - surfaceK);
                        const double coverM = (planet.felsic[idx] + sedimentVolume(planet, idx)) / area;
                        // Upper amphibolite stability reaches ~800 °C (1073.15 K; Rapp & Watson
                        // 1995; Palin et al. 2016) with unified HydratedBasaltWaterFraction (1.5 wt%).
                        const double amphDepth = rigidDepth * std::clamp((1073.15 - surfaceK) / spanK, 0.0, 1.0);
                        const double buriedBasaltM = std::max(0.0,
                            std::min(planet.basalt[idx] / area, std::max(0.0, amphDepth - coverM)) - CrustHydrationDepthM);
                        double maxBuriedWater = buriedBasaltM * area
                            * (BasaltDensity * HydratedBasaltWaterFraction / LiquidEquivalentDensity);
                        const double dmg = hasDamage ? std::clamp(double(planet.tectonics.damage[idx]), 0.0, 1.0) : 0.0;
                        const double bendShare = std::clamp((dmg - 0.35) / 0.65, 0.0, 1.0);
                        if (bendShare > 0.0 && rigidDepth >= 35'000.0 && planet.felsic[idx] / area < 8'000.0
                            && planet.basalt[idx] / area > CrustHydrationDepthM) {
                            const double serpDepth = rigidDepth * std::clamp((673.15 - surfaceK) / spanK, 0.0, 1.0);
                            const double bendRoom = std::min(std::max(0.0, serpDepth - coverM - CrustHydrationDepthM), 3'000.0 * bendShare);
                            constexpr double SerpentiniteWaterFraction = 0.020;
                            maxBuriedWater = std::max(maxBuriedWater,
                                bendRoom * area * (MantleDensity * SerpentiniteWaterFraction / LiquidEquivalentDensity));
                        }
                        if (altered->buriedWater > maxBuriedWater) {
                            const double excess = altered->buriedWater - maxBuriedWater;
                            // Darcy dewatering along the Ingebritsen & Manning (1999) permeability-depth
                            // curve with Lyubetskaya & Ague (2010) pore storage (credits/planet.md).
                            const double remBasaltM = planet.basalt[idx] / area;
                            const double deepBasaltM = std::max(100.0, remBasaltM - CrustHydrationDepthM);
                            const double donorDepthM = std::max({1000.0, amphDepth,
                                coverM + CrustHydrationDepthM + 0.5 * deepBasaltM});
                            const double surfPa = sphereSurfaceOverburden(planet, idx);
                            const double lithoPa = surfPa + Gravity * (coverM * FelsicDensity
                                + std::max(0.0, donorDepthM - coverM) * BasaltDensity);
                            const double hydroPa = surfPa + Gravity * LiquidEquivalentDensity * donorDepthM;
                            const double hostRockM3 = deepBasaltM * area;
                            const CrustFluidPath path{donorDepthM, area, hostRockM3, hydroPa, lithoPa};
                            const double discharged = crustFluidDischargeM3(
                                path, excess + CrustFluidPorosity * hostRockM3, seconds);
                            const double expelled = std::min(excess, discharged);
                            altered->buriedWater -= expelled;
                            localSurfaceWater += expelled;
                        }
                    }
                }
                if (localSurfaceWater > 0.0) {
                    res.dewateredSurface += localSurfaceWater;
                    if (placeWater) res.surfaceWater.emplace_back(idx, localSurfaceWater);
                }
                planet.basalt[idx] -= founderedBasalt;
                res.returnedBasalt += founderedBasalt + founderedResidue;

                // Burial diagenesis / greenschist compaction (Allen & Allen 2013, credits/planet.md):
                // sediment buried deeper than ~4 km compacts and lithifies into crystalline felsic/
                // mafic crust with exact rock-mass conservation (planet.sediment is already stored in
                // felsic-equivalent solid volume, planet.basaltSediment in basalt-equivalent volume).
                if (dtYears > 0.0) {
                    constexpr double DiagenesisDepthM = 4'000.0;
                    const double sedVol = sedimentVolume(planet, idx);
                    const double sedM = sedVol / area;
                    if (sedM > DiagenesisDepthM && sedVol > 0.0) {
                        const double excessShare = (sedM - DiagenesisDepthM) / sedM;
                        const double lithifiedShare = excessShare * (-approx::expm1(-dtYears / (20.0 * Myr)));
                        const double fLith = planet.sediment[idx] * lithifiedShare;
                        planet.sediment[idx] -= fLith;
                        planet.felsic[idx] += fLith;
                        if (!planet.basaltSediment.empty() && planet.basaltSediment[idx] > 0.0) {
                            const double bLith = planet.basaltSediment[idx] * lithifiedShare;
                            planet.basaltSediment[idx] -= bLith;
                            planet.basalt[idx] += bLith;
                        }
                    }
                }

                const double felsicM = planet.felsic[idx] / area;
                if (!planet.cratonKeel.empty()) {
                    // Advected cratonization / depleted harzburgite keel (Jordan 1978;
                    // Poudjom Djomani et al. 2001; Lenardic et al. 2003; Lee et al. 2011):
                    // forms beneath genuinely thick, cold continental shield cores (>16 km felsic, >55 km lid)
                    // so passive margins, shelves, and thin platforms stay fertile/keel-free,
                    // and erodes thermally over hot plumes (>140 K) or thinned/rifted margins.
                    const double coreFactor = std::clamp((felsicM - 16'000.0) / 18'000.0, 0.0, 1.0);
                    const double coldFactor = std::clamp((rigidDepth - 55'000.0) / 65'000.0, 0.0, 1.0);
                    const double targetKeel = coreFactor * coldFactor;
                    double keel = std::clamp(double(planet.cratonKeel[idx]), 0.0, 1.0);
                    if (targetKeel > keel) {
                        keel += (targetKeel - keel) * (-approx::expm1(-dtYears / (320.0 * Myr)));
                    } else if (rigidDepth < 48'000.0 || mTemp > 140.0 || felsicM < 14'000.0) {
                        const double erodeTau = mTemp > 140.0 ? 80.0 * Myr : 200.0 * Myr;
                        keel += (targetKeel - keel) * (-approx::expm1(-dtYears / erodeTau));
                    }
                    planet.cratonKeel[idx] = float(std::clamp(keel, 0.0, 1.0));
                }
                const double cratonShare = cratonShareAt(planet, idx);
                if (hasLid) {
                    const double compressedRemovedBasaltM = ((remelted + founderedBasalt)
                        * (BasaltDensity / column.basaltDensityKgM3)) / area;
                    const double crustM = std::max(0.0, column.crustM - compressedRemovedBasaltM
                        - residueVolume(founderedResidue) / area);
                    // Depleted cratonic harzburgite stabilizes keels up to ~250 km via Schutt & Lesher
                    // (2006) pressure-dependent compositional buoyancy inside Conrad & Molnar (1997)
                    // Eq. 61 Rayleigh-Taylor stability; pass half the peak sub-Moho contrast to match
                    // the tapered (1 - d/root) profile used in SphereColumnLoad.cpp.
                    const double deepCraton = cratonShare * std::clamp((260'000.0 - rigidDepth) / 60'000.0, 0.0, 1.0);
                    const double rootM = std::max(0.0, rigidDepth - crustM);
                    const double rootMidPressurePa = Gravity * (crustM * FelsicDensity + 0.5 * MantleDensity * rootM);
                    const double chemicalDensityKgM3 = 0.5 * mantleRootDensityAnomalyKgM3(30.0 * deepCraton, rootMidPressurePa);
                    const double contrastK = std::max(0.0, lidBaseK - surfaceK);
                    const double lidVisc = lidRootViscosity(deepCraton) * mantleSolidViscosityRatio(ambientK);
                    // Lithospheric roots pushed deeper than the ~300 km asthenospheric shear
                    // ceiling (Jordan 1978; Lee et al. 2011) detach into convecting mantle.
                    constexpr double MaxLithosphereDepthM = 300'000.0;
                    const double drippedLid = unstableLidAfter(rigidDepth, crustM, contrastK, lidVisc, seconds,
                                                               chemicalDensityKgM3);
                    planet.solidLid[idx] = float(std::min(drippedLid, MaxLithosphereDepthM));
                    res.lidVolume += area * planet.solidLid[idx];
                    res.surfaceArea += area;
                }
                const bool hasSupport = hasLid ? planet.solidLid[idx] > 0.0f : planet.basalt[idx] + planet.felsic[idx] > 0.0;
                if (!hasSupport) {
                    planet.tectonics.damage[idx] = 0.0f;
                    if (planet.tectonics.faultPlasticSlipM.size() == size_t(n))
                        planet.tectonics.faultPlasticSlipM[idx] = 0.0f;
                    if (!planet.cratonKeel.empty()) planet.cratonKeel[idx] = 0.0f;
                }
                if (planet.magmaShare[idx] > 0.35) planet.basement[idx] = Basement::Primordial;
                else if (planet.basement[idx] == Basement::Arc && planet.meltTime[idx] == float(planet.time)) continue;
                else if (felsicM > 8000.0 && planet.divergence[idx] < -1.0e-8) planet.basement[idx] = Basement::Orogen;
                else planet.basement[idx] = (felsicM > 8000.0 || cratonShare > 0.25) ? Basement::Craton : Basement::Oceanic;
            }
        }
    };
    if (workers && n >= 1024 && blockCount > 1) workers->parallelFor(blockCount, processBlocks);
    else processBlocks(0, blockCount);

    double remeltedWater = 0.0, founderedWater = 0.0, dewateredSurface = 0.0;
    double returnedBasalt = 0.0, lidVolume = 0.0, surfaceArea = 0.0;
    for (const auto& res : results) {
        remeltedWater += res.remeltedWater;
        founderedWater += res.founderedWater;
        dewateredSurface += res.dewateredSurface;
        returnedBasalt += res.returnedBasalt;
        lidVolume += res.lidVolume;
        surfaceArea += res.surfaceArea;
        for (const auto& [cell, w] : res.surfaceWater) placeSphereSurfaceWater(planet, cell, w);
    }
    if (hasLid) planet.state.lithosphereM = lidVolume / surfaceArea;
    planet.ledger.interiorBasalt += returnedBasalt;
    releaseBoundWater(planet, dewateredSurface,
                      liquidSurface ? CrustWaterDestination::Surface : CrustWaterDestination::Vapor);
    releaseBoundWater(planet, remeltedWater, CrustWaterDestination::MantleMelt);
    releaseBoundWater(planet, founderedWater, CrustWaterDestination::Mantle);

    // Lower-crustal ductile lateral channel flow in overthickened continental crust (>36 km felsic;
    // Bird 1991; Clark & Royden 2000; Rey et al. 2001; Rosenberg & Handy 2005): Poiseuille
    // flux q = (ρ_f g (1 - ρ_f/ρ_a) h_ch³ / (12 η_lc)) ∇h_f with anatectic weakening across
    // 52–67 km relaxes post-orogenic collision plateaus back toward Earth's ~35–37 km continental
    // equilibrium thickness while sustaining active 4–6 km mountain belts with zero mass loss.
    if (dtYears > 0.0 && !planet.felsic.empty()) {
        constexpr double OrogenFlowOnsetM = 36'000.0;
        constexpr double BaseLowerCrustEtaPaS = 2.0e19; // hot wet-quartz lower crust (>800 K, Bird 1991; Gleason & Tullis 1995; Rey et al. 2001)
        constexpr double AnatecticEtaPaS = 1.5e18;      // partial-melt weakened migmatite (52-67 km ramp, Rosenberg & Handy 2005)
        constexpr double BuoyancyFactor = FelsicDensity * Gravity * (1.0 - FelsicDensity / AsthenosphereDensity);
        constexpr int FlowSubsteps = 4;
        const double subSeconds = seconds / double(FlowSubsteps);
        struct FlowEdge {
            size_t donor{};
            size_t recv{};
            double proposed{};
        };
        std::vector<FlowEdge> flowEdges;
        std::vector<double> proposedOut;
        std::vector<double> deltaFelsic;
        for (int sub = 0; sub < FlowSubsteps; ++sub) {
            flowEdges.clear();
            bool anyOver = false;
            for (int i = 0; i < n; ++i) {
                if (planet.felsic[size_t(i)] > OrogenFlowOnsetM * grid.area[size_t(i)]) {
                    anyOver = true;
                    break;
                }
            }
            if (!anyOver) break;
            proposedOut.assign(size_t(n), 0.0);
            for (const auto& edge : grid.edges) {
                const size_t a = size_t(edge.left), b = size_t(edge.right);
                const double ha = planet.felsic[a] / grid.area[a];
                const double hb = planet.felsic[b] / grid.area[b];
                const double peak = std::max(ha, hb);
                if (peak <= OrogenFlowOnsetM) continue;
                const size_t donor = ha >= hb ? a : b;
                const size_t recv = donor == a ? b : a;
                const double hDonor = ha >= hb ? ha : hb;
                const double hRecv = ha >= hb ? hb : ha;
                // Flow into continental/margin crust; only overflow onto ocean slopes above 75 km.
                if (hDonor <= hRecv || (hRecv < 4'000.0 && hDonor < 75'000.0)) continue;
                const double excess = hDonor - OrogenFlowOnsetM;
                const double channelM = std::max(10'000.0, hDonor - 22'000.0);
                const double meltRamp = std::clamp((hDonor - 52'000.0) / 15'000.0, 0.0, 1.0);
                static const double LogEtaRatio = exact::log(AnatecticEtaPaS / BaseLowerCrustEtaPaS);
                const double etaLc = BaseLowerCrustEtaPaS * approx::exp(meltRamp * LogEtaRatio);
                const double diffM2S = BuoyancyFactor * channelM * channelM * channelM / (12.0 * etaLc);
                const double gradScale = std::min(1.0, excess / 8'000.0);
                const double rawVol = diffM2S * subSeconds * gradScale * edge.weight * (hDonor - hRecv);
                const double pairCap = 0.40 * (hDonor - hRecv) * std::min(grid.area[donor], grid.area[recv]);
                const double proposed = std::min(rawVol, std::max(0.0, pairCap));
                if (proposed > 0.0) {
                    flowEdges.push_back({donor, recv, proposed});
                    proposedOut[donor] += proposed;
                }
            }
            if (flowEdges.empty()) break;
            deltaFelsic.assign(size_t(n), 0.0);
            for (const auto& fe : flowEdges) {
                const double hDonor = planet.felsic[fe.donor] / grid.area[fe.donor];
                const double maxDonorOut = 0.45 * std::max(0.0, hDonor - OrogenFlowOnsetM) * grid.area[fe.donor];
                const double scale = proposedOut[fe.donor] > maxDonorOut
                    ? maxDonorOut / proposedOut[fe.donor]
                    : 1.0;
                const double transfer = fe.proposed * scale;
                deltaFelsic[fe.donor] -= transfer;
                deltaFelsic[fe.recv] += transfer;
            }
            for (int i = 0; i < n; ++i) planet.felsic[size_t(i)] += deltaFelsic[size_t(i)];
        }
    }
}

void updateSphereCrustGeotherm(SpherePlanet& planet, Workers* workers) {
    if (!planet.grid) return;
    const IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    planet.geotherm.resize(n);
    planet.digFloor.resize(n);
    const bool hasTemp = planet.temperature.size() == n;
    const bool hasMelt = planet.meltTime.size() == n;
    const bool hasFelsic = planet.felsic.size() == n;
    const auto compute = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            const double hf = hasFelsic ? (planet.felsic[i] / grid.area[i]) : 0.0;
            const bool cont = hf >= 12000.0;
            const double recentMelt = hasMelt && (planet.time - double(planet.meltTime[i])) < 35.0 * Myr ? 0.024 : 0.0;
            const double g = ((cont ? 0.022 : 0.032) * (0.65 + 0.35 * planet.mantle.radiogenicHeat)) + recentMelt;
            planet.geotherm[i] = float(g);
            const double creepTemp = cont ? 623.0 : 873.0;
            const double surfT = std::min(580.0, hasTemp ? double(planet.temperature[i]) : planet.surfaceKelvin);
            planet.digFloor[i] = float(std::clamp((creepTemp - surfT) / std::max(0.01, g), 500.0, 38000.0));
        }
    };
    if (workers && grid.cells >= 4096) workers->parallelFor(grid.cells, compute, 2048);
    else compute(0, grid.cells);
}

} // namespace derivean::sim
