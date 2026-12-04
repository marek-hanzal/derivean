#include "tectonics/fn/CrustInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "mantle/constant/Mantle.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/CrustFluidDarcy.hpp"
#include "petrology/fn/CrustHydration.hpp"
#include "petrology/fn/MaficReaction.hpp"
#include "physics/constant/Codata.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "planet/type/Planet.hpp"
#include "rheology/fn/LidStrength.hpp"
#include "ocean/fn/Marine.hpp"
#include "isostasy/fn/SurfaceCut.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/CrustWater.hpp"
#include "tectonics/fn/LidCooling.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::tectonics {

void exchangeCrustCell(planet::Planet& planet, std::size_t idx, const CrustExchangeContext& ctx,
                       CrustExchangeBlockResult& res) {
    constexpr double DewaterSurfaceShare = 0.94;
    const double area = planet.grid->area[idx];
    const auto column = columnLoadAt(planet, idx);
    const double rigidDepth = lithosphereDepthAt(planet, idx);
    const double basaltM = planet.crust.basalt[idx] / area;
    const double hotRoot = std::clamp((column.basaltBaseM - rigidDepth)
        * (column.basaltDensityKgM3 / petrology::BasaltDensity), 0.0, std::min(basaltM, column.crustM));
    double remeltM = 0.0;
    if (hotRoot > 0.0 && ctx.basalDiffSqM2 > 0.0) {
        const double remSq = hotRoot * hotRoot - ctx.basalDiffSqM2;
        remeltM = remSq > 0.0 ? ctx.basalDiffSqM2 / (hotRoot + std::sqrt(remSq)) : hotRoot;
    }
    const double remelted = std::min(planet.crust.basalt[idx], area * remeltM);
    auto* altered = ctx.hasAltered ? &planet.crust.alteredCrust[idx] : nullptr;
    double localSurfaceWater = 0.0;
    if (altered && remelted > 0.0) {
        const double w = cutCrustWater(*altered, area, planet.crust.basalt[idx], remelted, CrustSide::Base);
        localSurfaceWater += w * DewaterSurfaceShare;
        res.remeltedWater += w * (1.0 - DewaterSurfaceShare);
    }
    planet.crust.basalt[idx] -= remelted;
    res.returnedBasalt += remelted;

    constexpr double RayleighTaylorPrefactor = 0.20;
    constexpr double WetOlivineEffActK = 480'000.0 / (3.5 * physics::MolarGasConstant);
    const double residue = altered ? altered->residue : 0.0;
    const double mTemp = ctx.hasMantleTemp ? double(planet.mantleTemp[idx]) : 0.0;
    const double ambientK = planet.state.mantlePotentialKelvin + mTemp;
    const double surfaceK = planet.climate.surfaceKelvin + planet.state.surfaceThermalResponse * mTemp;
    const double lidBaseK = std::min(petrology::PrimordialSolidusK, std::max(surfaceK, ambientK));
    const double cratonShare = cratonShareAt(planet, idx);
    const double felsicM0 = planet.crust.felsic[idx] / area;
    const double cellRadProd = felsicM0 > 0.0 ? crustalRadiogenicProductionWm3(ctx.radScale, cratonShare) : 0.0;
    const double remBasaltM = planet.crust.basalt[idx] / area;
    const double basaltBasePressure = ocean::surfaceOverburden(planet.state.surfacePressurePa, planet.ocean, planet.grid->area, planet.topography.elevation, planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterLevel, idx)
        + physics::Gravity * (column.basaltBaseLoadKgM2 - petrology::BasaltDensity * remelted / area);
    const double basaltTopPressure = basaltBasePressure - physics::Gravity * petrology::BasaltDensity * remBasaltM;
    const double basaltTopM = std::max(0.0, column.basaltBaseM - basaltM * (petrology::BasaltDensity / column.basaltDensityKgM3));
    const double basaltBotM = basaltTopM + remBasaltM * (petrology::BasaltDensity / column.basaltDensityKgM3);
    double denseBasalt = 0.0;
    double botK = lidBaseK;
    if (basaltBasePressure > petrology::MaficGarnetOnsetPa && planet.crust.basalt[idx] > 0.0) {
        const double waterVol = altered ? (altered->shallowWater + altered->buriedWater) : 0.0;
        const bool shallowHyd = altered && altered->shallowWater > altered->buriedWater;
        const double satMassKg = planet.crust.basalt[idx] * petrology::BasaltDensity * petrology::EclogiteCatalyticWaterFraction;
        const double hydFrac = (waterVol > 0.0 && satMassKg > 0.0)
            ? std::clamp((waterVol * physics::LiquidEquivalentDensity) / satMassKg, 0.0, 1.0) : 0.0;
        const double topK = conductiveGeothermAt(basaltTopM, rigidDepth, felsicM0, surfaceK, lidBaseK, cellRadProd);
        botK = conductiveGeothermAt(basaltBotM, rigidDepth, felsicM0, surfaceK, lidBaseK, cellRadProd);
        constexpr double GaussOff = 0.3872983346207417;
        constexpr double GaussWEnd = 5.0 / 18.0;
        constexpr double GaussWMid = 8.0 / 18.0;
        const double dp = basaltBasePressure - basaltTopPressure;
        const double tStart = dp > 0.0 ? std::clamp((petrology::MaficGarnetOnsetPa - basaltTopPressure) / dp, 0.0, 1.0) : 0.0;
        const double activeSpan = 1.0 - tStart;
        const auto unstableShareAt = [&](double u) {
            const double t = std::fma(u, activeSpan, tStart);
            const double p = std::fma(t, dp, basaltTopPressure);
            const double tempK = std::fma(t, botK - topK, topK);
            const double effRho = petrology::maficEffectiveDensityKgM3(p, tempK, hydFrac, shallowHyd);
            if (effRho <= petrology::MantleDensity) return 0.0;
            return std::clamp((effRho - petrology::MantleDensity) / (petrology::ResidualDensity - petrology::MantleDensity), 0.0, 1.0);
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
        constexpr double HotMohoRefK = 1123.15;
        const double mohoK = std::max(300.0, botK);
        const double asthenoVisc = mantle::SubMohoRefViscosity * mantle::mantleSolidViscosityRatio(ambientK);
        const double mohoThermalFactor = mohoK < HotMohoRefK
            ? core::approx::exp(std::min(30.0, WetOlivineEffActK * (1.0 / mohoK - 1.0 / HotMohoRefK))) : 1.0;
        static const double LogDryWetPref =
            (1.0 / 3.5) * core::exact::log((90.0 * core::exact::pow(1000.0, 1.2)) / 1.1e5);
        constexpr double DryWetDeltaE = 530'000.0 - 480'000.0;
        constexpr double DryWetDeltaV = 18.0e-6 - 11.0e-6;
        const double mohoPressurePa = physics::Gravity * (felsicM0 * petrology::FelsicDensity
            + std::max(0.0, basaltBotM - felsicM0) * petrology::BasaltDensity);
        const double dryWetExp = (DryWetDeltaE + mohoPressurePa * DryWetDeltaV) / (3.5 * physics::MolarGasConstant * mohoK);
        const double cratonDryFactor = cratonShare > 0.0
            ? core::approx::exp(std::clamp(cratonShare * (LogDryWetPref + dryWetExp), 0.0, 15.0)) : 1.0;
        const double localRootViscosity = asthenoVisc * mohoThermalFactor * cratonDryFactor;
        const double rootRate = RayleighTaylorPrefactor * (petrology::ResidualDensity - petrology::MantleDensity)
            * physics::Gravity * unstableRoot * astronomy::JulianYear / localRootViscosity;
        detached = -core::approx::expm1(-ctx.dtYears * rootRate);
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
            const double amphDepth = rigidDepth * std::clamp((1073.15 - surfaceK) / spanK, 0.0, 1.0);
            const double buriedBasaltM = std::max(0.0,
                std::min(planet.crust.basalt[idx] / area, std::max(0.0, amphDepth - coverM)) - petrology::CrustHydrationDepthM);
            double maxBuriedWater = buriedBasaltM * area
                * (petrology::BasaltDensity * petrology::HydratedBasaltWaterFraction / physics::LiquidEquivalentDensity);
            const double dmg = ctx.hasDamage ? std::clamp(double(planet.tectonics.damage[idx]), 0.0, 1.0) : 0.0;
            if (dmg > 0.0) {
                const double coverSeal = petrology::hydrothermalCoverAttenuation(coverM);
                const double fullBendRoom = petrology::bendFaultSerpentiniteDepthM(
                    rigidDepth, planet.crust.felsic[idx] / area, planet.crust.basalt[idx] / area,
                    coverM, surfaceK, spanK / rigidDepth, 1.0, coverSeal);
                maxBuriedWater = std::max(maxBuriedWater,
                    dmg * fullBendRoom * area * (petrology::MantleDensity * petrology::SerpentiniteWaterFraction / physics::LiquidEquivalentDensity));
            }
            if (altered->buriedWater > maxBuriedWater) {
                const double excess = altered->buriedWater - maxBuriedWater;
                const double deepBasaltM = std::max(100.0, planet.crust.basalt[idx] / area - petrology::CrustHydrationDepthM);
                const double donorDepthM = std::max({1000.0, amphDepth, coverM + petrology::CrustHydrationDepthM + 0.5 * deepBasaltM});
                const double surfPa = ocean::surfaceOverburden(planet.state.surfacePressurePa, planet.ocean, planet.grid->area, planet.topography.elevation, planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterLevel, idx);
                const double lithoPa = surfPa + physics::Gravity * (coverM * petrology::FelsicDensity
                    + std::max(0.0, donorDepthM - coverM) * petrology::BasaltDensity);
                const double hydroPa = surfPa + physics::Gravity * physics::LiquidEquivalentDensity * donorDepthM;
                const double hostRockM3 = deepBasaltM * area;
                const double discharged = petrology::crustFluidDischargeM3(
                    {donorDepthM, area, hostRockM3, hydroPa, lithoPa}, excess + petrology::CrustFluidPorosity * hostRockM3, ctx.seconds);
                const double expelled = std::min(excess, discharged);
                altered->buriedWater -= expelled;
                localSurfaceWater += expelled;
            }
        }
    }
    if (localSurfaceWater > 0.0) {
        res.dewateredSurface += localSurfaceWater;
        if (ctx.placeWater) res.surfaceWater.emplace_back(idx, localSurfaceWater);
    }
    planet.crust.basalt[idx] -= founderedBasalt;
    res.returnedBasalt += founderedBasalt + founderedResidue;

    if (ctx.dtYears > 0.0) {
        constexpr double CompactionDecayPerM = 0.51e-3;
        constexpr double CompactionDepthM = 1.0 / CompactionDecayPerM;
        constexpr double DiagenesisDepthM = 2.0 * CompactionDepthM;
        const double sedVol = isostasy::sedimentVolume(planet, idx);
        const double sedM = sedVol / area;
        if (sedM > DiagenesisDepthM && sedVol > 0.0) {
            const double excessM = sedM - DiagenesisDepthM;
            const double compactionProgress = -core::approx::expm1(-excessM / CompactionDepthM);
            const double condRatePerSec = mantle::SilicateThermalDiffusivity / (sedM * sedM);
            const double lithifiedShare = (excessM / sedM) * (-core::approx::expm1(-compactionProgress * condRatePerSec * ctx.seconds));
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
    evolveCratonKeelAndLid(planet, idx, column, area, rigidDepth, remelted, founderedBasalt,
                           founderedResidue, mTemp, ambientK, surfaceK, lidBaseK, ctx, res);
}

} // namespace derivean::tectonics
