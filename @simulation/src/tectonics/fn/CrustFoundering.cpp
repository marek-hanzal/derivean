#include "tectonics/fn/CrustInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "grid/type/IcoGrid.hpp"
#include "mantle/constant/Mantle.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "ocean/fn/Marine.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/CrustFluidDarcy.hpp"
#include "petrology/fn/CrustHydration.hpp"
#include "petrology/fn/MaficReaction.hpp"
#include "petrology/fn/SedimentCompaction.hpp"
#include "physics/constant/Codata.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "rheology/fn/LidStrength.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "tectonics/fn/CrustWater.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/type/CrustState.hpp"
#include "tectonics/type/TectonicsState.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::tectonics {

void exchangeCrustCell(const CrustExchangeInput& in, std::size_t idx, const CrustExchangeContext& ctx,
                       CrustExchangeBlockResult& res) {
    constexpr double DewaterSurfaceShare = 0.94;
    const double area = in.grid.area[idx];
    const ColumnLoadView loadView{in.grid, in.crust, in.lid, in.ocean, in.elevation, in.freshwaterCellM3,
                                  in.freshwaterLevel, in.mantleTemp, in.surfaceKelvin, in.surfaceThermalResponse,
                                  in.mantlePotentialKelvin, in.surfacePressurePa, in.lithosphereM, in.ageYears};
    const auto column = columnLoadAt(loadView, idx);
    const double rigidDepth = lithosphereDepthAt(in.lid, in.lithosphereM, idx);
    const double basaltM = in.crust.basalt[idx] / area;
    const double hotRoot = std::clamp((column.basaltBaseM - rigidDepth)
        * (column.basaltDensityKgM3 / petrology::BasaltDensity), 0.0, std::min(basaltM, column.crustM));
    double remeltM = 0.0;
    if (hotRoot > 0.0 && ctx.seconds > 0.0) {
        // Basal convective-conductive ablation of sub-lithospheric mafic roots immersed in
        // asthenosphere across the ~8 km convective thermal boundary layer (Davies 1994;
        // Sleep 1994; Turcotte & Schubert 2014 §4.15, credits/planet.md).
        constexpr double BasalAblationLayerM = 8'000.0;
        const double meltFrac = -core::approx::expm1(
            -ctx.seconds * mantle::SilicateThermalDiffusivity / (BasalAblationLayerM * BasalAblationLayerM));
        remeltM = hotRoot * meltFrac;
    }
    const double remelted = std::min(in.crust.basalt[idx], area * remeltM);
    auto* altered = ctx.hasAltered ? &in.crust.alteredCrust[idx] : nullptr;
    double localSurfaceWater = 0.0;
    if (altered && remelted > 0.0) {
        const double w = cutCrustWater(*altered, area, in.crust.basalt[idx], remelted, CrustSide::Base);
        localSurfaceWater += w * DewaterSurfaceShare;
        res.remeltedWater += w * (1.0 - DewaterSurfaceShare);
    }
    in.crust.basalt[idx] -= remelted;
    res.returnedBasalt += remelted;

    constexpr double RayleighTaylorPrefactor = 0.20;
    constexpr double WetOlivineEffActK = 480'000.0 / (3.5 * physics::MolarGasConstant);
    const double residue = altered ? altered->residue : 0.0;
    const double mTemp = ctx.hasMantleTemp ? double(in.mantleTemp[idx]) : 0.0;
    const double ambientK = in.mantlePotentialKelvin + mTemp;
    const double surfaceK = in.surfaceKelvin + in.surfaceThermalResponse * mTemp;
    const double lidBaseK = std::min(petrology::PrimordialSolidusK, std::max(surfaceK, ambientK));
    const double cratonShare = cratonShareAt(in.crust, idx);
    const double felsicM0 = in.crust.felsic[idx] / area;
    const double cellRadProd = felsicM0 > 0.0 ? crustalRadiogenicProductionWm3(ctx.radScale, cratonShare) : 0.0;
    const double remBasaltM = in.crust.basalt[idx] / area;
    const double basaltBasePressure = ocean::surfaceOverburden(in.surfacePressurePa, in.ocean, in.grid.area, in.elevation, in.freshwaterCellM3, in.freshwaterLevel, idx)
        + physics::Gravity * (column.basaltBaseLoadKgM2 - petrology::BasaltDensity * remelted / area);
    const double basaltTopPressure = basaltBasePressure - physics::Gravity * petrology::BasaltDensity * remBasaltM;
    const double basaltTopM = std::max(0.0, column.basaltBaseM - basaltM * (petrology::BasaltDensity / column.basaltDensityKgM3));
    const double basaltBotM = basaltTopM + remBasaltM * (petrology::BasaltDensity / column.basaltDensityKgM3);
    // Bound non-cratonic Moho thermal lithosphere depth (~125 km, Stein & Stein 1992; up to 250 km
    // in chemically depleted cratonic keels, Jordan 1978) so transient convergence never freezes an
    // overthickened mafic arc root at an artificial 840 K cratonic geotherm.
    const double thermalLidM = std::min(rigidDepth, std::lerp(125'000.0, 250'000.0, cratonShare));
    double denseBasalt = 0.0;
    double botK = lidBaseK;
    if (basaltBasePressure > petrology::MaficGarnetOnsetPa && in.crust.basalt[idx] > 0.0) {
        const double waterVol = altered ? (altered->shallowWater + altered->buriedWater) : 0.0;
        const bool shallowHyd = altered && altered->shallowWater > altered->buriedWater;
        const double satMassKg = in.crust.basalt[idx] * petrology::BasaltDensity * petrology::EclogiteCatalyticWaterFraction;
        const double hydFrac = (waterVol > 0.0 && satMassKg > 0.0)
            ? std::clamp((waterVol * physics::LiquidEquivalentDensity) / satMassKg, 0.0, 1.0) : 0.0;
        const double topK = conductiveGeothermAt(basaltTopM, thermalLidM, felsicM0, surfaceK, lidBaseK, cellRadProd);
        botK = conductiveGeothermAt(basaltBotM, thermalLidM, felsicM0, surfaceK, lidBaseK, cellRadProd);
        constexpr double GaussOff = 0.3872983346207417;
        constexpr double GaussWEnd = 5.0 / 18.0;
        constexpr double GaussWMid = 8.0 / 18.0;
        const double dp = basaltBasePressure - basaltTopPressure;
        const double tStart = dp > 0.0 ? std::clamp((petrology::MaficGarnetOnsetPa - basaltTopPressure) / dp, 0.0, 1.0) : 0.0;
        const double activeSpan = 1.0 - tStart;
        // Align foundering buoyancy datum with ColumnLoad AsthenosphereDensity (Jull & Kelemen 2001 §3.3)
        // so negatively buoyant garnet granulite (3200–3300 kg/m³) cannot pile up indefinitely.
        const auto unstableShareAt = [&](double u) {
            const double t = std::fma(u, activeSpan, tStart);
            const double p = std::fma(t, dp, basaltTopPressure);
            const double tempK = std::fma(t, botK - topK, topK);
            const double effRho = petrology::maficEffectiveDensityKgM3(p, tempK, hydFrac, shallowHyd);
            if (effRho <= petrology::AsthenosphereDensity) return 0.0;
            return std::clamp((effRho - petrology::AsthenosphereDensity) / (petrology::ResidualDensity - petrology::AsthenosphereDensity), 0.0, 1.0);
        };
        denseBasalt = remBasaltM * activeSpan
            * (GaussWEnd * (unstableShareAt(0.5 - GaussOff) + unstableShareAt(0.5 + GaussOff))
               + GaussWMid * unstableShareAt(0.5));
    } else if (residue > 0.0) {
        botK = conductiveGeothermAt(basaltBotM, thermalLidM, felsicM0, surfaceK, lidBaseK, cellRadProd);
    }
    const double unstableRoot = residueVolume(residue + denseBasalt * area) / area;
    double detached = 0.0;
    if (unstableRoot > 0.0) {
        // Jull & Kelemen (2001, Fig. 6 & §3.2): wet-olivine non-Newtonian Rayleigh-Taylor
        // lower-crustal drip viscosity (~2e19 Pa s at T_Moho = 850 C / 1123 K, softening smoothly
        // at hotter Moho temperatures down to the ambient asthenosphere floor).
        constexpr double HotMohoRefK = 1123.15;
        constexpr double FounderingRefViscPaS = 2.0e19;
        const double mohoK = std::max(300.0, botK);
        const double asthenoFloor = 1.0e18 * mantle::mantleSolidViscosityRatio(ambientK);
        const double mohoThermalFactor = core::approx::exp(
            std::clamp(WetOlivineEffActK * (1.0 / mohoK - 1.0 / HotMohoRefK), -10.0, 30.0));
        static const double LogDryWetPref =
            (1.0 / 3.5) * core::exact::log((90.0 * core::exact::pow(1000.0, 1.2)) / 1.1e5);
        constexpr double DryWetDeltaE = 530'000.0 - 480'000.0;
        constexpr double DryWetDeltaV = 18.0e-6 - 11.0e-6;
        const double mohoPressurePa = physics::Gravity * (felsicM0 * petrology::FelsicDensity
            + std::max(0.0, basaltBotM - felsicM0) * petrology::BasaltDensity);
        const double dryWetExp = (DryWetDeltaE + mohoPressurePa * DryWetDeltaV) / (3.5 * physics::MolarGasConstant * mohoK);
        const double cratonDryFactor = cratonShare > 0.0
            ? core::approx::exp(std::clamp(cratonShare * (LogDryWetPref + dryWetExp), 0.0, 15.0)) : 1.0;
        const double localRootViscosity = std::max(asthenoFloor, FounderingRefViscPaS * mohoThermalFactor) * cratonDryFactor;
        const double rootRate = RayleighTaylorPrefactor * (petrology::ResidualDensity - petrology::AsthenosphereDensity)
            * physics::Gravity * unstableRoot * astronomy::JulianYear / localRootViscosity;
        detached = -core::approx::expm1(-ctx.dtYears * rootRate);
    }
    const double founderedResidue = residue * detached;
    const double founderedBasalt = std::min(in.crust.basalt[idx], denseBasalt * area * detached);
    if (altered) {
        altered->residue -= founderedResidue;
        if (founderedBasalt > 0.0) {
            const double w = cutCrustWater(*altered, area, in.crust.basalt[idx], founderedBasalt, CrustSide::Base);
            localSurfaceWater += w * DewaterSurfaceShare;
            res.founderedWater += w * (1.0 - DewaterSurfaceShare);
        }
        if (altered->buriedWater > 0.0 && rigidDepth > 0.0) {
            const double spanK = std::max(1.0, lidBaseK - surfaceK);
            const double coverM = (in.crust.felsic[idx] + sedimentVolume(in.crust, idx)) / area;
            const double amphDepth = rigidDepth * std::clamp((1073.15 - surfaceK) / spanK, 0.0, 1.0);
            const double buriedBasaltM = std::max(0.0,
                std::min(in.crust.basalt[idx] / area, std::max(0.0, amphDepth - coverM)) - petrology::CrustHydrationDepthM);
            double maxBuriedWater = buriedBasaltM * area
                * (petrology::BasaltDensity * petrology::HydratedBasaltWaterFraction / physics::LiquidEquivalentDensity);
            const double dmg = ctx.hasDamage ? rheology::grainDamageSoftening(in.tectonics.damage[idx]) : 0.0;
            if (dmg > 0.0) {
                const double coverSeal = petrology::hydrothermalCoverAttenuation(coverM);
                const double fullBendRoom = petrology::bendFaultSerpentiniteDepthM(
                    rigidDepth, in.crust.felsic[idx] / area, in.crust.basalt[idx] / area,
                    coverM, surfaceK, spanK / rigidDepth, 1.0, coverSeal);
                maxBuriedWater = std::max(maxBuriedWater,
                    dmg * fullBendRoom * area * (petrology::MantleDensity * petrology::SerpentiniteWaterFraction / physics::LiquidEquivalentDensity));
            }
            if (altered->buriedWater > maxBuriedWater) {
                const double excess = altered->buriedWater - maxBuriedWater;
                const double deepBasaltM = std::max(100.0, in.crust.basalt[idx] / area - petrology::CrustHydrationDepthM);
                const double donorDepthM = std::max({1000.0, amphDepth, coverM + petrology::CrustHydrationDepthM + 0.5 * deepBasaltM});
                const double surfPa = ocean::surfaceOverburden(in.surfacePressurePa, in.ocean, in.grid.area, in.elevation, in.freshwaterCellM3, in.freshwaterLevel, idx);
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
    in.crust.basalt[idx] -= founderedBasalt;
    res.returnedBasalt += founderedBasalt + founderedResidue;

    if (ctx.dtYears > 0.0) {
        // Continuous Athy (1930) / Sclater & Christie (1980) / Walderhaug (1996) burial diagenesis
        // above SedimentDiagenesisDepthM (4000 m), conserving 100% of solid-grain rock mass
        // and expelling liberated pore water conservatively back to surface water.
        const double felSedM = in.crust.sediment.empty() ? 0.0 : in.crust.sediment[idx] / area;
        const double basSedM = in.crust.basaltSediment.empty() ? 0.0 : in.crust.basaltSediment[idx] / area;
        if (felSedM + basSedM > 0.0) {
            const auto params = petrology::sedimentCompactionParams(felSedM, basSedM);
            const auto before = petrology::compactSedimentColumn(felSedM + basSedM, params, 0.0);
            const double burialK = conductiveGeothermAt(
                petrology::SedimentDiagenesisDepthM, thermalLidM, felsicM0 + felSedM,
                surfaceK, lidBaseK, cellRadProd);
            const double lithifiedShare = petrology::sedimentDiagenesisShare(
                before.compactedThicknessM, params.compactionScaleM,
                mantle::SilicateThermalDiffusivity, ctx.seconds,
                burialK, params.surfacePorosity);
            if (lithifiedShare > 0.0) {
                const double fLith = in.crust.sediment[idx] * lithifiedShare;
                in.crust.sediment[idx] -= fLith;
                in.crust.felsic[idx] += fLith;
                if (!in.crust.basaltSediment.empty() && in.crust.basaltSediment[idx] > 0.0) {
                    const double bLith = in.crust.basaltSediment[idx] * lithifiedShare;
                    in.crust.basaltSediment[idx] -= bLith;
                    in.crust.basalt[idx] += bLith;
                }
                if (altered && altered->sedimentPoreWater > 0.0) {
                    const double felAfterM = in.crust.sediment[idx] / area;
                    const double basAfterM = in.crust.basaltSediment.empty() ? 0.0 : in.crust.basaltSediment[idx] / area;
                    const auto after = petrology::compactSedimentColumn(felAfterM, basAfterM, 0.0);
                    const double expelledPore = std::max(0.0, altered->sedimentPoreWater - area * after.poreHeightM);
                    if (expelledPore > 0.0) {
                        altered->sedimentPoreWater -= expelledPore;
                        localSurfaceWater += expelledPore;
                    }
                }
            }
        }
    }
    if (localSurfaceWater > 0.0) {
        res.dewateredSurface += localSurfaceWater;
        if (ctx.placeWater) res.surfaceWater.emplace_back(idx, localSurfaceWater);
    }
    evolveCratonKeelAndLid(in, idx, column, area, rigidDepth, remelted, founderedBasalt,
                           founderedResidue, mTemp, ambientK, surfaceK, lidBaseK, ctx, res);
}

} // namespace derivean::tectonics
