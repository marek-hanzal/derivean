// Cohesive crustal column budget, craton keel maturation, burial diagenesis, mafic foundering,
// lower-crustal non-Newtonian channel flow and conductive geotherm/brittle-ductile floor (638 lines).
#include "sphere/fn/SphereCrust.hpp"

#include "mantle/fn/SilicateThermal.hpp"
#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "mantle/constant/Mantle.hpp"
#include "physics/constant/Codata.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/fn/CrustFluidDarcy.hpp"
#include "petrology/fn/CrustHydration.hpp"
#include "petrology/fn/FelsicChannelProfile.hpp"
#include "petrology/fn/FelsicCreep.hpp"
#include "rheology/fn/LidStrength.hpp"
#include "petrology/fn/MaficReaction.hpp"
#include "sphere/fn/SphereColumnLoad.hpp"
#include "sphere/fn/SphereCrustWater.hpp"
#include "sphere/fn/SphereLid.hpp"
#include "mantle/fn/Mantle.hpp"
#include "ocean/fn/Marine.hpp"
#include "planet/type/Planet.hpp"
#include "isostasy/fn/SurfaceCut.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <utility>
#include <vector>

namespace derivean::sim {
namespace {

// Cloos (1993) Fig. 6 & Table 1 collisional-jam felsic thickness against mature oceanic plate
// (H_eq = 95 km, Stein & Stein 1992; credits/planet.md).
constexpr double OceanicEquilibriumLidM = 95'000.0;
// Christensen & Mooney (1995) Table 3 mean continental shield thickness and Jordan (1978) /
// Lee et al. (2011) Archean cratonic tectosphere depth (credits/planet.md).
constexpr double ContinentalShieldCrustM = 41'500.0;
constexpr double CratonTectosphereDepthM = 250'000.0;
// Wet-quartz brittle-ductile transition isotherm (Beaumont et al. 2004; Burov & Diament 1995).
constexpr double WetQuartzDuctileK = 600.0;

} // namespace

void remeltOpenCrust(planet::Planet& planet) {
    double dissolvedWater = 0.0;
    double returnedBasalt = 0.0, returnedFelsic = 0.0;
    for (int i = 0; i < planet.grid->cells; ++i) {
        if (lithosphereDepthAt(planet, size_t(i)) > 0.0) continue;
        returnedBasalt += planet.crust.basalt[i] + planet.crust.basaltSediment[i];
        returnedFelsic += planet.crust.felsic[i] + planet.crust.sediment[i];
        if (!planet.crust.alteredCrust.empty()) {
            auto& altered = planet.crust.alteredCrust[i];
            returnedBasalt += altered.residue;
            dissolvedWater += altered.shallowWater + altered.buriedWater;
            altered = {};
        }
        planet.crust.basalt[i] = planet.crust.basaltSediment[i] = planet.crust.felsic[i] = planet.crust.sediment[i] = 0.0;
        planet.crust.crustAge[i] = planet.tectonics.damage[i] = 0.0f;
        if (planet.tectonics.faultPlasticSlipM.size() == planet.crust.basalt.size())
            planet.tectonics.faultPlasticSlipM[i] = 0.0f;
        if (!planet.crust.cratonKeel.empty()) planet.crust.cratonKeel[i] = 0.0f;
    }
    planet.ledger.interiorBasalt += returnedBasalt;
    planet.ledger.interiorFelsic += returnedFelsic;
    releaseBoundWater(planet, dissolvedWater, CrustWaterDestination::MantleMelt);
}

void exchangeSphereCrust(planet::Planet& planet, double dtYears, core::Workers* workers) {
    const grid::IcoGrid& grid = *planet.grid;
    const int n = grid.cells;
    const bool hasLid = !planet.lid.solidLid.empty();
    const bool hasAltered = !planet.crust.alteredCrust.empty();
    const bool hasMantleTemp = !planet.mantleTemp.empty();
    const bool hasDamage = !planet.tectonics.damage.empty();
    const double seconds = dtYears * astronomy::JulianYear;
    const bool hasLocalWater = !planet.ocean.marineCellM3.empty();
    const bool liquidSurface = planet.ocean.surfaceWater > 0.0 && planet.climate.surfaceKelvin < planet.state.boilingKelvin;
    const bool placeWater = liquidSurface && hasLocalWater;
    // Metamorphic greenschist->amphibolite->granulite/eclogite dehydration expels ~94%
    // of bound crustal H2O upward before basalt reaches basal remelting or foundering
    // temperatures (Hacker et al. 2003; van Keken et al. 2011).
    constexpr double DewaterSurfaceShare = 0.94;
    // Conductive thermal diffusion penetration squared (2 * kappa * dt; Turcotte & Schubert 2014,
    // §4.15, credits/planet.md): solving dh/dt = -kappa / h gives step-size-invariant basal root
    // remelting bounded by crustal thickness.
    const double basalDiffSqM2 = 2.0 * mantle::SilicateThermalDiffusivity * std::max(0.0, seconds);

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

    const double radScale = mantle::radiogenicHeatAt(planet.time);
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
                const double basaltM = planet.crust.basalt[idx] / area;
                // Convert compressed mafic thickness below the Stefan front back to reference volume
                // using the same P-T densified basalt density computed in sphereColumnLoadAt, then
                // remelt along the conductive diffusion length sqrt(2 * kappa * dt) bounded by crust.
                const double hotRoot = std::clamp((column.basaltBaseM - rigidDepth)
                    * (column.basaltDensityKgM3 / petrology::BasaltDensity), 0.0, std::min(basaltM, column.crustM));
                double remeltM = 0.0;
                if (hotRoot > 0.0 && basalDiffSqM2 > 0.0) {
                    const double remSq = hotRoot * hotRoot - basalDiffSqM2;
                    remeltM = remSq > 0.0 ? basalDiffSqM2 / (hotRoot + std::sqrt(remSq)) : hotRoot;
                }
                const double remelted = std::min(planet.crust.basalt[idx], area * remeltM);
                auto* altered = hasAltered ? &planet.crust.alteredCrust[idx] : nullptr;
                double localSurfaceWater = 0.0;
                if (altered && remelted > 0.0) {
                    const double w = cutCrustWater(*altered, area, planet.crust.basalt[idx], remelted, CrustSide::Base);
                    localSurfaceWater += w * DewaterSurfaceShare;
                    res.remeltedWater += w * (1.0 - DewaterSurfaceShare);
                }
                planet.crust.basalt[idx] -= remelted;
                res.returnedBasalt += remelted;

                // Perple_X MORB gabbro -> eclogite P-T densification with wet pressure shift and
                // kinetic inhibition (Davies et al. 2024; Morgan et al. 2025; Petersen et al. 2021;
                // Ahrens & Schubert 1975, credits/planet.md) and Houseman & Molnar (1997) /
                // Jull & Kelemen (2001 §3.3) Rayleigh-Taylor prefactor 0.20 for negatively buoyant
                // eclogite root foundering governed by local sub-Moho olivine viscosity.
                constexpr double RayleighTaylorPrefactor = 0.20;
                constexpr double WetOlivineEffActK = 480'000.0 / (3.5 * physics::MolarGasConstant);
                const double residue = altered ? altered->residue : 0.0;
                const double mTemp = hasMantleTemp ? double(planet.mantleTemp[idx]) : 0.0;
                const double ambientK = planet.state.mantlePotentialKelvin + mTemp;
                const double surfaceK = planet.climate.surfaceKelvin + planet.state.surfaceThermalResponse * mTemp;
                const double lidBaseK = std::min(mantle::PrimordialSolidusK, std::max(surfaceK, ambientK));
                const double cratonShare = cratonShareAt(planet, idx);
                const double felsicM0 = planet.crust.felsic[idx] / area;
                const double cellRadProd = felsicM0 > 0.0
                    ? crustalRadiogenicProductionWm3(radScale, cratonShare) : 0.0;
                const double remBasaltM = planet.crust.basalt[idx] / area;
                const double basaltBasePressure = ocean::surfaceOverburden(planet, idx)
                    + physics::Gravity * (column.basaltBaseLoadKgM2 - petrology::BasaltDensity * remelted / area);
                const double basaltTopPressure = basaltBasePressure - physics::Gravity * petrology::BasaltDensity * remBasaltM;
                const double basaltTopM = std::max(0.0, column.basaltBaseM
                    - basaltM * (petrology::BasaltDensity / column.basaltDensityKgM3));
                const double basaltBotM = basaltTopM + remBasaltM * (petrology::BasaltDensity / column.basaltDensityKgM3);
                double denseBasalt = 0.0;
                double botK = lidBaseK;
                if (basaltBasePressure > petrology::MaficGarnetOnsetPa && planet.crust.basalt[idx] > 0.0) {
                    const double waterVol = altered ? (altered->shallowWater + altered->buriedWater) : 0.0;
                    const bool shallowHyd = altered && altered->shallowWater > altered->buriedWater;
                    // Grain-boundary fluid catalysis threshold (~0.15 wt% bulk H2O; Austrheim 1987;
                    // Rubie 1990; Ahrens & Schubert 1975), shared via MaficReaction.hpp.
                    const double satMassKg = planet.crust.basalt[idx] * petrology::BasaltDensity * petrology::EclogiteCatalyticWaterFraction;
                    const double hydFrac = (waterVol > 0.0 && satMassKg > 0.0)
                        ? std::clamp((waterVol * physics::LiquidEquivalentDensity) / satMassKg, 0.0, 1.0) : 0.0;
                    const double topK = conductiveGeothermAt(basaltTopM, rigidDepth, felsicM0, surfaceK, lidBaseK, cellRadProd);
                    botK = conductiveGeothermAt(basaltBotM, rigidDepth, felsicM0, surfaceK, lidBaseK, cellRadProd);
                    // Three-point Gauss-Legendre integration across the active >= 1.15 GPa sub-interval
                    // of the basalt layer (Temme, credits/numerics.md), using maficEffectiveDensityKgM3
                    // (wet pressure shift + kinetics + garnet ramp) so buoyant gabbro and wet amphibolite
                    // (effRho <= MantleDensity) never founder as eclogite.
                    constexpr double GaussOff = 0.3872983346207417; // 0.5 * sqrt(3/5)
                    constexpr double GaussWEnd = 5.0 / 18.0;
                    constexpr double GaussWMid = 8.0 / 18.0;
                    const double dp = basaltBasePressure - basaltTopPressure;
                    const double tStart = dp > 0.0
                        ? std::clamp((petrology::MaficGarnetOnsetPa - basaltTopPressure) / dp, 0.0, 1.0) : 0.0;
                    const double activeSpan = 1.0 - tStart;
                    const auto unstableShareAt = [&](double u) {
                        const double t = std::fma(u, activeSpan, tStart);
                        const double p = std::fma(t, dp, basaltTopPressure);
                        const double tempK = std::fma(t, botK - topK, topK);
                        const double effRho = petrology::maficEffectiveDensityKgM3(p, tempK, hydFrac, shallowHyd);
                        if (effRho <= mantle::MantleDensity) return 0.0;
                        return std::clamp((effRho - mantle::MantleDensity) / (petrology::ResidualDensity - mantle::MantleDensity), 0.0, 1.0);
                    };
                    denseBasalt = remBasaltM * activeSpan
                        * (GaussWEnd * (unstableShareAt(0.5 - GaussOff) + unstableShareAt(0.5 + GaussOff))
                           + GaussWMid * unstableShareAt(0.5));
                } else if (residue > 0.0) {
                    botK = conductiveGeothermAt(basaltBotM, rigidDepth, felsicM0, surfaceK, lidBaseK, cellRadProd);
                }
                const double unstableRoot = isostasy::residueVolume(residue + denseBasalt * area) / area;
                double detached = 0.0;
                if (unstableRoot > 0.0) {
                    // Local sub-Moho viscosity (Jull & Kelemen 2001 §3.3; Hirth & Kohlstedt 1996):
                    // anchored at hot-arc Moho (~850 C = 1123.15 K) where wet/fertile subcrustal
                    // olivine approaches ~10^20 Pa s (decoupled from oceanic LVZ AsthenosphereViscosity
                    // used for plate basal drag), stiffening exponentially to >= 10^22 Pa s under cold
                    // cratons (T_Moho < 600 C).
                    constexpr double HotMohoRefK = 1123.15;
                    const double mohoK = std::max(300.0, botK);
                    const double asthenoVisc = mantle::SubMohoRefViscosity * mantle::mantleSolidViscosityRatio(ambientK);
                    const double mohoThermalFactor = mohoK < HotMohoRefK
                        ? core::approx::exp(std::min(30.0, WetOlivineEffActK * (1.0 / mohoK - 1.0 / HotMohoRefK)))
                        : 1.0;
                    // Hirth & Kohlstedt (2003) Table 1 dry vs wet (C_OH = 1000 H/10^6 Si) olivine
                    // dislocation-creep contrast, consistent with LidStrength.cpp:
                    //   eta_dry / eta_wet = (A_wet C_wet^r / A_dry)^(1/n) * exp(((E_dry-E_wet) + P(V_dry-V_wet))/(n R T)).
                    static const double LogDryWetPref =
                        (1.0 / 3.5) * core::exact::log((90.0 * core::exact::pow(1000.0, 1.2)) / 1.1e5);
                    constexpr double DryWetDeltaE = 530'000.0 - 480'000.0;
                    constexpr double DryWetDeltaV = 18.0e-6 - 11.0e-6;
                    const double mohoPressurePa = physics::Gravity * (felsicM0 * petrology::FelsicDensity
                        + std::max(0.0, basaltBotM - felsicM0) * petrology::BasaltDensity);
                    const double dryWetExp = (DryWetDeltaE + mohoPressurePa * DryWetDeltaV)
                        / (3.5 * physics::MolarGasConstant * mohoK);
                    const double cratonDryFactor = cratonShare > 0.0
                        ? core::approx::exp(std::clamp(cratonShare * (LogDryWetPref + dryWetExp), 0.0, 15.0))
                        : 1.0;
                    const double localRootViscosity = asthenoVisc * mohoThermalFactor * cratonDryFactor;
                    const double rootRate = RayleighTaylorPrefactor * (petrology::ResidualDensity - mantle::MantleDensity)
                        * physics::Gravity * unstableRoot * astronomy::JulianYear / localRootViscosity;
                    detached = -core::approx::expm1(-dtYears * rootRate);
                }
                const double founderedResidue = residue * detached;
                const double founderedBasalt = std::min(planet.crust.basalt[idx], denseBasalt * area * detached);
                if (altered) {
                    altered->residue -= founderedResidue;
                    if (founderedBasalt > 0.0) {
                        const double w = cutCrustWater(*altered, area, planet.crust.basalt[idx], founderedBasalt, CrustSide::Base);
                        localSurfaceWater += w * DewaterSurfaceShare;
                        res.founderedWater += w * (1.0 - DewaterSurfaceShare);
                    }
                    if (altered->buriedWater > 0.0 && rigidDepth > 0.0) {
                        const double spanK = std::max(1.0, lidBaseK - surfaceK);
                        const double coverM = (planet.crust.felsic[idx] + isostasy::sedimentVolume(planet, idx)) / area;
                        // Upper amphibolite stability reaches ~800 °C (1073.15 K; Rapp & Watson
                        // 1995; Palin et al. 2016) with unified HydratedBasaltWaterFraction (1.5 wt%).
                        const double amphDepth = rigidDepth * std::clamp((1073.15 - surfaceK) / spanK, 0.0, 1.0);
                        const double buriedBasaltM = std::max(0.0,
                            std::min(planet.crust.basalt[idx] / area, std::max(0.0, amphDepth - coverM)) - petrology::CrustHydrationDepthM);
                        double maxBuriedWater = buriedBasaltM * area
                            * (petrology::BasaltDensity * petrology::HydratedBasaltWaterFraction / physics::LiquidEquivalentDensity);
                        const double dmg = hasDamage ? std::clamp(double(planet.tectonics.damage[idx]), 0.0, 1.0) : 0.0;
                        if (dmg > 0.0) {
                            // Continuous bend-fault serpentinization retention below the 2 km sheeted-dike
                            // section weighted smoothly by fault damage (Ranero et al. 2003; Faccenda et al.
                            // 2009; van Keken et al. 2011, credits/planet.md).
                            const double coverSeal = petrology::hydrothermalCoverAttenuation(coverM);
                            const double gradientKm = spanK / rigidDepth;
                            const double fullBendRoom = petrology::bendFaultSerpentiniteDepthM(
                                rigidDepth, planet.crust.felsic[idx] / area, planet.crust.basalt[idx] / area,
                                coverM, surfaceK, gradientKm, 1.0, coverSeal);
                            const double bendRoom = dmg * fullBendRoom;
                            maxBuriedWater = std::max(maxBuriedWater,
                                bendRoom * area * (mantle::MantleDensity * petrology::SerpentiniteWaterFraction / physics::LiquidEquivalentDensity));
                        }
                        if (altered->buriedWater > maxBuriedWater) {
                            const double excess = altered->buriedWater - maxBuriedWater;
                            // Darcy dewatering along the Ingebritsen & Manning (1999) permeability-depth
                            // curve with Lyubetskaya & Ague (2010) pore storage (credits/planet.md).
                            const double dewaterBasaltM = planet.crust.basalt[idx] / area;
                            const double deepBasaltM = std::max(100.0, dewaterBasaltM - petrology::CrustHydrationDepthM);
                            const double donorDepthM = std::max({1000.0, amphDepth,
                                coverM + petrology::CrustHydrationDepthM + 0.5 * deepBasaltM});
                            const double surfPa = ocean::surfaceOverburden(planet, idx);
                            const double lithoPa = surfPa + physics::Gravity * (coverM * petrology::FelsicDensity
                                + std::max(0.0, donorDepthM - coverM) * petrology::BasaltDensity);
                            const double hydroPa = surfPa + physics::Gravity * physics::LiquidEquivalentDensity * donorDepthM;
                            const double hostRockM3 = deepBasaltM * area;
                            const petrology::CrustFluidPath path{donorDepthM, area, hostRockM3, hydroPa, lithoPa};
                            const double discharged = petrology::crustFluidDischargeM3(
                                path, excess + petrology::CrustFluidPorosity * hostRockM3, seconds);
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
                planet.crust.basalt[idx] -= founderedBasalt;
                res.returnedBasalt += founderedBasalt + founderedResidue;

                // Burial compaction and diagenesis (Sclater & Christie 1980 Table 1a; Allen & Allen 2013
                // §9.2.1 Eq. 9.1; Turcotte & Schubert 2014, credits/planet.md): clastic shale-sandstone
                // porosity decays exponentially over z_c = 1 / (0.51 km^-1) ≈ 1961 m. Sediment buried
                // deeper than 2 * z_c (1 - e^-2 = 86.5% porosity loss) lithifies into crystalline felsic/
                // mafic crust over the basin conductive thermal equilibration timescale z_sed^2 / kappa
                // weighted by its Sclater & Christie compaction completion 1 - exp(-(z - 2 z_c)/z_c).
                if (dtYears > 0.0) {
                    constexpr double CompactionDecayPerM = 0.51e-3; // Sclater & Christie (1980) Table 1a shale
                    constexpr double CompactionDepthM = 1.0 / CompactionDecayPerM;
                    constexpr double DiagenesisDepthM = 2.0 * CompactionDepthM;
                    const double sedVol = isostasy::sedimentVolume(planet, idx);
                    const double sedM = sedVol / area;
                    if (sedM > DiagenesisDepthM && sedVol > 0.0) {
                        const double excessM = sedM - DiagenesisDepthM;
                        const double excessShare = excessM / sedM;
                        const double compactionProgress = -core::approx::expm1(-excessM / CompactionDepthM);
                        const double condRatePerSec = mantle::SilicateThermalDiffusivity / (sedM * sedM);
                        const double lithifiedShare = excessShare * (-core::approx::expm1(-compactionProgress * condRatePerSec * seconds));
                        const double fLith = planet.crust.sediment[idx] * lithifiedShare;
                        planet.crust.sediment[idx] -= fLith;
                        planet.crust.felsic[idx] += fLith;
                        if (!planet.crust.basaltSediment.empty() && planet.crust.basaltSediment[idx] > 0.0) {
                            const double bLith = planet.crust.basaltSediment[idx] * lithifiedShare;
                            planet.crust.basaltSediment[idx] -= bLith;
                            planet.crust.basalt[idx] += bLith;
                        }
                    }
                }

                const double felsicM = planet.crust.felsic[idx] / area;
                const double contrastK = std::max(0.0, lidBaseK - surfaceK);
                if (!planet.crust.cratonKeel.empty()) {
                    // Physical thermal-compositional craton keel maturation & convective/plume erosion
                    // (Jordan 1978; Cloos 1993; Stein & Stein 1992; Christensen & Mooney 1995;
                    // Lee et al. 2011; Turcotte & Schubert 2014; Davies 1994; Sleep 1994;
                    // Houseman & Molnar 1997, credits/planet.md).
                    // Keel forms only where felsic crust exceeds Cloos collisional jam thickness toward
                    // 41.5 km shields and conductive lid exceeds the 95 km oceanic equilibrium plate
                    // toward the 250 km tectosphere on the conductive diffusion time H_lid^2 / (pi^2 kappa).
                    const double jamM = continentalJamThicknessM(contrastK);
                    const double coreFactor = std::clamp(
                        (felsicM - jamM) / std::max(1.0, ContinentalShieldCrustM - jamM), 0.0, 1.0);
                    const double coldFactor = std::clamp(
                        (rigidDepth - OceanicEquilibriumLidM) / (CratonTectosphereDepthM - OceanicEquilibriumLidM), 0.0, 1.0);
                    const double targetKeel = coreFactor * coldFactor;
                    double keel = std::clamp(double(planet.crust.cratonKeel[idx]), 0.0, 1.0);
                    if (targetKeel > keel && rigidDepth > 0.0) {
                        const double condTauSec = (rigidDepth * rigidDepth)
                            / (std::numbers::pi * std::numbers::pi * mantle::SilicateThermalDiffusivity);
                        keel += (targetKeel - keel) * (-core::approx::expm1(-seconds / std::max(1.0, condTauSec)));
                    } else if (targetKeel < keel) {
                        double erodeRateSec = 0.0;
                        // Basal thermal erosion by impinging hot plumes (> MantlePlumeExcessK = 80 K)
                        // or asthenospheric temperature reaching solidus (Davies 1994; Sleep 1994; Lee et al. 2011).
                        const double thermalExcessK = std::max(mTemp - mantle::MantlePlumeExcessK, ambientK - mantle::PrimordialSolidusK);
                        if (thermalExcessK > 0.0) {
                            constexpr double PlumeBoundaryM = 5'000.0; // Davies (1994); Sleep (1994) TBL
                            const double viscScale = std::max(0.05, core::approx::cbrt(mantle::mantleSolidViscosityRatio(ambientK)));
                            erodeRateSec += (2.0 * mantle::SilicateThermalDiffusivity * thermalExcessK)
                                / (PlumeBoundaryM * viscScale * std::max(50.0, contrastK)
                                   * std::max(OceanicEquilibriumLidM, rigidDepth));
                        }
                        // Convective Rayleigh-Taylor / conductive thinning where the lid thins below
                        // the 95 km oceanic equilibrium plate or rifted crust drops below jamM
                        // (Houseman & Molnar 1997; Lee et al. 2011).
                        if (rigidDepth < OceanicEquilibriumLidM || felsicM < jamM) {
                            const double rootM = std::max(0.0, rigidDepth - column.crustM);
                            if (rootM > 0.0) {
                                constexpr double ViscousRtPrefactor = 0.15; // Houseman & Molnar (1997)
                                const double keelVisc = rheology::lidRootViscosity(keel) * mantle::mantleSolidViscosityRatio(ambientK);
                                erodeRateSec += ViscousRtPrefactor * mantle::MantleDensity * petrology::LithosphereExpansion
                                    * contrastK * physics::Gravity * rootM / std::max(1.0, keelVisc);
                            } else {
                                const double thinH = std::max(1'000.0, rigidDepth);
                                erodeRateSec += (std::numbers::pi * std::numbers::pi * mantle::SilicateThermalDiffusivity)
                                    / (thinH * thinH);
                            }
                        }
                        if (erodeRateSec > 0.0)
                            keel += (targetKeel - keel) * (-core::approx::expm1(-seconds * erodeRateSec));
                    }
                    planet.crust.cratonKeel[idx] = float(std::clamp(keel, 0.0, 1.0));
                }
                const double postCratonShare = cratonShareAt(planet, idx);
                if (hasLid) {
                    const double compressedRemovedBasaltM = ((remelted + founderedBasalt)
                        * (petrology::BasaltDensity / column.basaltDensityKgM3)) / area;
                    const double crustM = std::max(0.0, column.crustM - compressedRemovedBasaltM
                        - isostasy::residueVolume(founderedResidue) / area);
                    // Depleted cratonic harzburgite spans the Jordan (1978) / Lee et al. (2011)
                    // 250 km tectosphere; deeper conductive cooling freezes fertile asthenosphere,
                    // diluting bulk root depletion geometrically by (CratonTectosphereDepthM - crustM) / rootM.
                    // Pass half the peak sub-Moho contrast to match the tapered (1 - d/root) profile
                    // used in SphereColumnLoad.cpp inside Conrad & Molnar (1997) Eq. 61 RT stability.
                    const double rootM = std::max(0.0, rigidDepth - crustM);
                    const double depletedRootShare = rootM > 0.0
                        ? std::clamp((CratonTectosphereDepthM - crustM) / rootM, 0.0, 1.0)
                        : 1.0;
                    const double deepCraton = postCratonShare * depletedRootShare;
                    const double rootMidPressurePa = physics::Gravity * (crustM * petrology::FelsicDensity + 0.5 * mantle::MantleDensity * rootM);
                    const double chemicalDensityKgM3 = 0.5 * mantleRootDensityAnomalyKgM3(petrology::CratonMaxDepletionPercent * deepCraton, rootMidPressurePa);
                    const double lidVisc = rheology::lidRootViscosity(deepCraton) * mantle::mantleSolidViscosityRatio(ambientK);
                    // Lithospheric roots pushed deeper than MaxLithosphereDepthM (~300 km;
                    // Jordan 1978; Lee et al. 2011) detach into convecting mantle.
                    const double drippedLid = unstableLidAfter(rigidDepth, crustM, contrastK, lidVisc, seconds,
                                                               chemicalDensityKgM3);
                    planet.lid.solidLid[idx] = float(std::min(drippedLid, petrology::MaxLithosphereDepthM));
                    res.lidVolume += area * planet.lid.solidLid[idx];
                    res.surfaceArea += area;
                }
                const bool hasSupport = hasLid ? planet.lid.solidLid[idx] > 0.0f : planet.crust.basalt[idx] + planet.crust.felsic[idx] > 0.0;
                if (!hasSupport) {
                    planet.tectonics.damage[idx] = 0.0f;
                    if (planet.tectonics.faultPlasticSlipM.size() == size_t(n))
                        planet.tectonics.faultPlasticSlipM[idx] = 0.0f;
                    if (!planet.crust.cratonKeel.empty()) planet.crust.cratonKeel[idx] = 0.0f;
                }
                // Ground basement classification in Cloos (1993) continental jam thickness and
                // Kohlstedt et al. (1995) tectonic reference strain rate (1e-15 s^-1).
                constexpr double TectonicRefStrainPerYear = 1.0e-15 * astronomy::JulianYear;
                const double jamThicknessM = continentalJamThicknessM(std::max(0.0, lidBaseK - surfaceK));
                if (planet.crust.magmaShare[idx] > float(mantle::CriticalMeltFraction)) planet.crust.basement[idx] = petrology::Basement::Primordial;
                else if (planet.crust.basement[idx] == petrology::Basement::Arc && planet.crust.meltTime[idx] == float(planet.time)) continue;
                else if (felsicM >= jamThicknessM && planet.lid.divergence[idx] < -TectonicRefStrainPerYear)
                    planet.crust.basement[idx] = petrology::Basement::Orogen;
                else
                    planet.crust.basement[idx] = (felsicM >= jamThicknessM || postCratonShare > 0.0)
                        ? petrology::Basement::Craton : petrology::Basement::Oceanic;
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
        for (const auto& [cell, w] : res.surfaceWater) ocean::placeSurfaceWater(planet, cell, w);
    }
    if (hasLid) planet.state.lithosphereM = lidVolume / surfaceArea;
    planet.ledger.interiorBasalt += returnedBasalt;
    releaseBoundWater(planet, dewateredSurface,
                      liquidSurface ? CrustWaterDestination::Surface : CrustWaterDestination::Vapor);
    releaseBoundWater(planet, remeltedWater, CrustWaterDestination::MantleMelt);
    releaseBoundWater(planet, founderedWater, CrustWaterDestination::Mantle);

    // Non-Newtonian lower-crustal ductile lateral channel flow (Wen et al. 2021 n=4.2, Q=260 kJ/mol;
    // Jones & Maclennan 2005 variable-viscosity channel profile; Beaumont et al. 2004 §9 exact
    // pressure-relaxation ODE; Jaupart & Mareschal 2015 radiogenic self-heating, credits/planet.md).
    if (dtYears > 0.0 && !planet.crust.felsic.empty()) {
        constexpr double AiryShare = 1.0 - petrology::FelsicDensity / petrology::AsthenosphereDensity;
        constexpr double BuoyancyFactor = petrology::FelsicDensity * physics::Gravity * AiryShare;
        constexpr int FlowSubsteps = 2;
        const double subSeconds = seconds / double(FlowSubsteps);
        const bool hasMagma = !planet.crust.magmaticCrust.empty();
        struct CellChannel {
            double solidM{};
            double mobilityK{};
            double sweptShare{};
        };
        struct FlowEdge {
            size_t donor{};
            size_t recv{};
            double proposed{};
        };
        struct ChannelWorkspace {
            std::vector<CellChannel> cells;
            std::vector<std::vector<FlowEdge>> blockEdges;
            std::vector<double> proposedOut;
            std::vector<double> deltaFelsic;
        };
        static thread_local ChannelWorkspace tlsCh;
        auto& ch = tlsCh;
        ch.cells.resize(size_t(n));
        const int edgeCount = int(grid.edges.size());
        const int edgeBlockSize = edgeCount <= 16384 ? 512 : 1024;
        const int edgeBlocks = (edgeCount + edgeBlockSize - 1) / edgeBlockSize;
        if (int(ch.blockEdges.size()) < edgeBlocks) ch.blockEdges.resize(size_t(edgeBlocks));
        for (int sub = 0; sub < FlowSubsteps; ++sub) {
            const auto evalCells = [&](int begin, int end) {
                for (int i = begin; i < end; ++i) {
                    const size_t idx = size_t(i);
                    const double area = grid.area[idx];
                    const double hf = planet.crust.felsic[idx] / area;
                    if (!(hf > 0.0)) {
                        ch.cells[idx] = {};
                        continue;
                    }
                    const double lid = lithosphereDepthAt(planet, idx);
                    const double lavaM = hasMagma ? (planet.crust.magmaticCrust[idx].lava.volume / area) : 0.0;
                    const double coverM = isostasy::sedimentVolume(planet, idx) / area + lavaM;
                    const double solidM = std::min(hf, std::max(0.0, lid - coverM));
                    if (!(solidM > 0.0)) {
                        ch.cells[idx] = {};
                        continue;
                    }
                    const double mTemp = hasMantleTemp ? double(planet.mantleTemp[idx]) : 0.0;
                    const double ambientK = planet.state.mantlePotentialKelvin + mTemp;
                    const double surfaceK = planet.climate.surfaceKelvin + planet.state.surfaceThermalResponse * mTemp;
                    const double lidBaseK = std::min(mantle::PrimordialSolidusK, std::max(surfaceK, ambientK));
                    const double craton = cratonShareAt(planet, idx);
                    const double cellRadProd = crustalRadiogenicProductionWm3(radScale, craton);
                    // Exact two-layer steady conductive + craton-depleted radiogenic geotherm
                    // (Jaupart & Mareschal 2015, credits/planet.md): stays bounded by lidBaseK <=
                    // PrimordialSolidusK so all cells hit the 33x129 LUT in FelsicChannelProfile.
                    // Beaumont et al. (2004): lower-crustal ductile channel flow occurs only where
                    // the felsic crust extends below the ~600 K wet-quartz brittle-ductile isotherm.
                    const double totalFelsicColM = coverM + solidM;
                    const double zQuartz = crustalIsothermDepthM(
                        WetQuartzDuctileK, lid, totalFelsicColM, surfaceK, lidBaseK, cellRadProd);
                    if (!(zQuartz < totalFelsicColM)) {
                        ch.cells[idx] = {solidM, 0.0, 0.0};
                        continue;
                    }
                    const double topK = conductiveGeothermAt(coverM, lid, totalFelsicColM, surfaceK, lidBaseK, cellRadProd);
                    const double botK = conductiveGeothermAt(totalFelsicColM, lid, totalFelsicColM, surfaceK, lidBaseK, cellRadProd);
                    const petrology::FelsicChannelProfile prof = petrology::felsicChannelProfile(topK, botK);
                    ch.cells[idx] = {solidM, prof.mobilityKelvin, prof.sweptShare};
                }
            };
            if (workers && n >= 1024) workers->parallelFor(n, evalCells, 256);
            else evalCells(0, n);
            bool anyMobile = false;
            for (int i = 0; i < n; ++i) {
                if (ch.cells[size_t(i)].mobilityK > 0.0 && ch.cells[size_t(i)].sweptShare > 0.0) {
                    anyMobile = true;
                    break;
                }
            }
            if (!anyMobile) break;

            const auto evalEdgeBlocks = [&](int bBegin, int bEnd) {
                for (int b = bBegin; b < bEnd; ++b) {
                    auto& out = ch.blockEdges[size_t(b)];
                    out.clear();
                    const int first = b * edgeBlockSize;
                    const int last = std::min(first + edgeBlockSize, edgeCount);
                    for (int e = first; e < last; ++e) {
                        const auto& edge = grid.edges[size_t(e)];
                        const size_t a = size_t(edge.left), bIdx = size_t(edge.right);
                        const auto& ca = ch.cells[a];
                        const auto& cb = ch.cells[bIdx];
                        // Both half-channels must extend below the 600 K wet-quartz ductile isotherm
                        // (series resistance of cold foreland/oceanic crust, Beaumont et al. 2004 §9);
                        // zero-felsic or cold thin passive-margin crust naturally has mobilityK == 0.
                        if (ca.mobilityK <= 0.0 || cb.mobilityK <= 0.0) continue;
                        const double ha = planet.crust.felsic[a] / grid.area[a];
                        const double hb = planet.crust.felsic[bIdx] / grid.area[bIdx];
                        if (ha == hb) continue;
                        const double thickness = std::min(ca.solidM, cb.solidM);
                        if (!(thickness > 0.0)) continue;
                        const double headPa = BuoyancyFactor * (ha - hb);
                        const double pressureDropPaPerM3 = BuoyancyFactor * (1.0 / grid.area[a] + 1.0 / grid.area[bIdx]);
                        const double reliefM = AiryShare * (ha - hb);
                        const double pathM = std::sqrt(edge.distance * edge.distance + reliefM * reliefM);
                        const double normalThicknessM = thickness * (edge.distance / pathM);
                        const double request = petrology::advanceFelsicFaceM3(headPa, pressureDropPaPerM3,
                                                                   edge.length, pathM, normalThicknessM,
                                                                   ca.mobilityK, cb.mobilityK, subSeconds);
                        if (request == 0.0) continue;
                        const bool leftToRight = request > 0.0;
                        const size_t donor = leftToRight ? a : bIdx;
                        const size_t recv = leftToRight ? bIdx : a;
                        const double sweptCap = grid.area[donor] * thickness * ch.cells[donor].sweptShare;
                        const double proposed = std::min(std::abs(request), std::min(sweptCap, planet.crust.felsic[donor]));
                        if (proposed > 0.0) out.push_back({donor, recv, proposed});
                    }
                }
            };
            if (workers && edgeBlocks > 1 && edgeCount >= 4096) workers->parallelFor(edgeBlocks, evalEdgeBlocks);
            else evalEdgeBlocks(0, edgeBlocks);

            bool anyFlow = false;
            ch.proposedOut.assign(size_t(n), 0.0);
            for (int b = 0; b < edgeBlocks; ++b) {
                for (const auto& fe : ch.blockEdges[size_t(b)]) {
                    ch.proposedOut[fe.donor] += fe.proposed;
                    anyFlow = true;
                }
            }
            if (!anyFlow) break;
            ch.deltaFelsic.assign(size_t(n), 0.0);
            for (int b = 0; b < edgeBlocks; ++b) {
                for (const auto& fe : ch.blockEdges[size_t(b)]) {
                    const double maxDonorOut = std::min(
                        planet.crust.felsic[fe.donor],
                        0.5 * grid.area[fe.donor] * ch.cells[fe.donor].solidM * ch.cells[fe.donor].sweptShare);
                    const double scale = ch.proposedOut[fe.donor] > maxDonorOut && ch.proposedOut[fe.donor] > 0.0
                        ? maxDonorOut / ch.proposedOut[fe.donor] : 1.0;
                    const double transfer = fe.proposed * scale;
                    ch.deltaFelsic[fe.donor] -= transfer;
                    ch.deltaFelsic[fe.recv] += transfer;
                }
            }
            for (int i = 0; i < n; ++i) planet.crust.felsic[size_t(i)] += ch.deltaFelsic[size_t(i)];
        }
    }
}

void updateSphereCrustGeotherm(planet::Planet& planet, core::Workers* workers) {
    if (!planet.grid) return;
    const grid::IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    planet.crust.geotherm.resize(n);
    planet.crust.digFloor.resize(n);
    const bool hasTemp = planet.climate.temperature.size() == n;
    const bool hasMantleTemp = planet.mantleTemp.size() == n;
    const bool hasFelsic = planet.crust.felsic.size() == n;
    const double radScale = std::max(0.0, planet.mantle.radiogenicHeat);
    const auto compute = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            const double hf = hasFelsic ? (planet.crust.felsic[i] / grid.area[i]) : 0.0;
            const double lid = lithosphereDepthAt(planet, i);
            const double surfT = hasTemp ? double(planet.climate.temperature[i]) : planet.climate.surfaceKelvin;
            const double ambientK = planet.state.mantlePotentialKelvin
                + (hasMantleTemp ? double(planet.mantleTemp[i]) : 0.0);
            const double lidBaseK = std::min(mantle::PrimordialSolidusK, std::max(surfT, ambientK));
            if (!(lid > 0.0) || !(lidBaseK > surfT)) {
                planet.crust.geotherm[i] = 0.05f;
                planet.crust.digFloor[i] = 500.0f;
                continue;
            }
            const double radProd = crustalRadiogenicProductionWm3(radScale, cratonShareAt(planet, i));
            // Derive surface geothermal gradient and brittle-ductile dig floor directly from
            // the unified two-layer conductive geotherm (Jaupart & Mareschal 2015) rather than
            // a hardcoded linear proxy. Creep onset smoothly interpolates wet quartz (623 K)
            // in felsic crust vs dry basalt/olivine (873 K) in mafic crust.
            const double probeM = std::min(1'000.0, 0.25 * lid);
            const double tProbe = conductiveGeothermAt(probeM, lid, hf, surfT, lidBaseK, radProd);
            const double g = std::max(1.0e-3, (tProbe - surfT) / probeM);
            planet.crust.geotherm[i] = float(g);
            const double felsicShare = std::clamp(hf / 12'000.0, 0.0, 1.0);
            const double creepTemp = std::lerp(873.0, 623.0, felsicShare);
            const double bdtM = crustalIsothermDepthM(creepTemp, lid, hf, surfT, lidBaseK, radProd);
            planet.crust.digFloor[i] = float(std::clamp(bdtM, 500.0, 38'000.0));
        }
    };
    if (workers && grid.cells >= 4096) workers->parallelFor(grid.cells, compute, 2048);
    else compute(0, grid.cells);
}

} // namespace derivean::sim
