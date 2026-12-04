#include "tectonics/fn/ColumnLoad.hpp"

#include "grid/type/IcoGrid.hpp"
#include "mantle/fn/Mantle.hpp"
#include "ocean/fn/Marine.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/CrustHydration.hpp"
#include "petrology/fn/MaficReaction.hpp"
#include "petrology/fn/SedimentCompaction.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/type/CrustState.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::tectonics {
namespace {

double basaltHydratedFraction(const CrustState& crust, std::size_t cell,
                              double basaltVolM3, bool& shallowHydration) {
    shallowHydration = false;
    if (crust.alteredCrust.empty() || !(basaltVolM3 > 0.0)) return 0.0;
    const auto& alt = crust.alteredCrust[cell];
    const double waterVol = alt.shallowWater + alt.buriedWater;
    if (!(waterVol > 0.0)) return 0.0;
    shallowHydration = alt.shallowWater > alt.buriedWater;
    // Grain-boundary fluid catalyzes gabbro -> eclogite above ~0.15 wt% H2O
    // (Austrheim 1987; Rubie 1990; Ahrens & Schubert 1975, credits/planet.md).
    const double satMassKg = basaltVolM3 * petrology::BasaltDensity * petrology::EclogiteCatalyticWaterFraction;
    return satMassKg > 0.0 ? std::clamp((waterVol * physics::LiquidEquivalentDensity) / satMassKg, 0.0, 1.0) : 0.0;
}

double sedimentPoreSaturation(const CrustState& crust, std::size_t cell, double poreVolumeM3) {
    // Strictly read recorded sediment pore water rather than fabricating water from surface depth;
    // water enters and leaves pores conservatively via stepCrustWater (Athy 1930; Sclater & Christie 1980).
    if (!crust.alteredCrust.empty() && poreVolumeM3 > 0.0 && crust.alteredCrust[cell].sedimentPoreWater > 0.0)
        return std::clamp(crust.alteredCrust[cell].sedimentPoreWater / poreVolumeM3, 0.0, 1.0);
    return 0.0;
}

// Depth-integrated Perple_X MORB gabbro -> garnet granulite -> eclogite P-T densification
// (Davies et al. 2024; Morgan et al. 2025; Petersen et al. 2021; Green & Ringwood 1967):
// 3-point Gauss-Legendre harmonic integration over [MaficGarnetOnsetPa, botP] keeps shallow
// P < 1.15 GPa gabbro at 2990 kg/m³ while densifying only the deep garnet-bearing root.
double effectiveBasaltDensityAt(const ColumnLoadView& view, std::size_t cell, double crustAboveM,
                                double massAboveKgM2, double lid, double felsicM, double basaltRefM,
                                double cratonDepletionShare, double surfaceK, double localMantleK) {
    if (!(basaltRefM > 0.0)) return petrology::BasaltDensity;
    const double surfOver = !view.elevation.empty()
        ? ocean::surfaceOverburden(view.surfacePressurePa, view.ocean, view.grid.area, view.elevation,
                                   view.freshwaterCellM3, view.freshwaterLevel, cell)
        : view.surfacePressurePa;
    const double topP = surfOver + physics::Gravity * massAboveKgM2;
    const double dp = physics::Gravity * basaltRefM * petrology::BasaltDensity;
    const double botP = topP + dp;
    if (!(botP > petrology::MaficGarnetOnsetPa) || !(dp > 0.0)) return petrology::BasaltDensity;

    bool shallowHydration = false;
    const double hydratedFraction = basaltHydratedFraction(view.crust, cell, view.crust.basalt[cell], shallowHydration);
    const double radProdWm3 = felsicM > 0.0
        ? crustalRadiogenicProductionWm3(mantle::radiogenicHeatAt(view.ageYears), cratonDepletionShare) : 0.0;
    const double topK = conductiveGeothermAt(crustAboveM, lid, felsicM, surfaceK, localMantleK, radProdWm3);
    const double botK = conductiveGeothermAt(crustAboveM + basaltRefM, lid, felsicM, surfaceK, localMantleK, radProdWm3);
    const double tStart = std::clamp((petrology::MaficGarnetOnsetPa - topP) / dp, 0.0, 1.0);
    const double activeSpan = 1.0 - tStart;
    constexpr double GaussOff = 0.3872983346207417;
    constexpr double GaussWEnd = 5.0 / 18.0;
    constexpr double GaussWMid = 8.0 / 18.0;
    const auto invRhoAt = [&](double u) {
        const double t = std::fma(u, activeSpan, tStart);
        const double p = std::fma(t, dp, topP);
        const double tempK = std::fma(t, botK - topK, topK);
        return 1.0 / petrology::maficEffectiveDensityKgM3(p, tempK, hydratedFraction, shallowHydration);
    };
    const double invRhoMean = (tStart / petrology::BasaltDensity)
        + activeSpan * (GaussWEnd * (invRhoAt(0.5 - GaussOff) + invRhoAt(0.5 + GaussOff))
                        + GaussWMid * invRhoAt(0.5));
    return invRhoMean > 0.0 ? (1.0 / invRhoMean) : petrology::BasaltDensity;
}

ColumnLoad evaluateColumnLoad(const ColumnLoadView& view, std::size_t cell, double lid, bool withIsostasy) {
    double crust = 0.0, mass = 0.0, momentFromTop = 0.0, sinkingLid = 0.0;
    double buoyantDeficit = 0.0, buoyantDepthMoment = 0.0;
    SinkingLoad sinking;
    const double area = view.grid.area[cell];
    const double inverseArea = 1.0 / area;
    const auto addLayer = [&](double volume, double density, bool canSink) {
        const double thickness = volume * inverseArea;
        if (!(thickness > 0.0)) return 0.0;
        const double layerMass = thickness * density;
        if (withIsostasy) {
            momentFromTop += layerMass * (crust + 0.5 * thickness);
            const double posDeficit = std::max(0.0, petrology::AsthenosphereDensity - density);
            if (posDeficit > 0.0) {
                const double deficitMass = thickness * posDeficit;
                buoyantDeficit += deficitMass;
                buoyantDepthMoment += deficitMass * (crust + 0.5 * thickness);
            }
        }
        const double attached = canSink ? std::clamp(lid - crust, 0.0, thickness) : 0.0;
        if (attached > 0.0) {
            sinkingLid += attached;
            sinking.excessKgM2 += attached * (density - petrology::MantleDensity);
        }
        mass += layerMass;
        crust += thickness;
        return attached > 0.0 ? attached / thickness : 0.0;
    };

    static constexpr MagmaticCrust EmptyMagma{};
    const auto& magma = view.crust.magmaticCrust.empty() ? EmptyMagma : view.crust.magmaticCrust[cell];
    // Stored magma volume is solid-rock equivalent V_solid; molten silicate expands to
    // V_melt = V_solid / MoltenDensityFactor (Stolper et al. 1981; Lange & Carmichael 1987).
    constexpr double InvMoltenDensityFactor = 1.0 / petrology::MoltenDensityFactor;
    addLayer(magma.lava.volume * InvMoltenDensityFactor, petrology::BasaltDensity * petrology::MoltenDensityFactor, false);
    const auto sed = compactedSedimentAt(view.crust, cell, area);
    if (sed.compactedThicknessM > 0.0) {
        sinking.sedimentShare = addLayer(sed.compactedThicknessM * area, sed.bulkDensityKgM3, true);
        sinking.sedimentExcessKgM2 = sinking.sedimentShare * sed.compactedThicknessM
            * (sed.bulkDensityKgM3 - petrology::MantleDensity);
    }
    const double surface = view.surfaceKelvin + view.surfaceThermalResponse * view.mantleTemp[cell];
    const double localMantleK = std::min(petrology::PrimordialSolidusK,
        view.mantlePotentialKelvin + double(view.mantleTemp[cell]));
    const double contrast = std::max(0.0, localMantleK - surface);
    const double felsicM = view.crust.felsic[cell] * inverseArea;
    const double cratonDepletionShare = cratonShareAt(view.crust, cell);
    addLayer(view.crust.felsic[cell], petrology::FelsicDensity, false);
    const double basaltRefM = view.crust.basalt[cell] * inverseArea;
    const double effBasaltDensity = effectiveBasaltDensityAt(
        view, cell, crust, mass, lid, felsicM, basaltRefM, cratonDepletionShare, surface, localMantleK);
    const double compressedBasaltVol = view.crust.basalt[cell] * (petrology::BasaltDensity / effBasaltDensity);
    sinking.basaltShare = addLayer(compressedBasaltVol, effBasaltDensity, true);
    const double attachedBasaltM = sinking.basaltShare * basaltRefM;
    const double basaltBaseM = crust, basaltBaseLoad = mass;
    double maficThermalExcess = 0.0, maficThermalMoment = 0.0;
    const auto addMaficThermal = [&](double attachedM, double density, double baseM) {
        if (!(lid > 0.0) || !(attachedM > 0.0)) return;
        const double midM = std::max(0.0, std::min(baseM, lid) - 0.5 * attachedM);
        const double share = std::clamp(1.0 - midM / lid, 0.0, 1.0);
        const double ex = attachedM * density * petrology::LithosphereExpansion * contrast * share;
        maficThermalExcess += ex;
        maficThermalMoment += ex * midM;
    };
    addMaficThermal(sinking.basaltShare * compressedBasaltVol * inverseArea, effBasaltDensity, basaltBaseM);
    addLayer(magma.felsic.volume * InvMoltenDensityFactor, petrology::FelsicDensity * petrology::MoltenDensityFactor, false);
    addLayer(magma.intrusion.volume * InvMoltenDensityFactor, petrology::BasaltDensity * petrology::MoltenDensityFactor, false);
    if (!view.crust.alteredCrust.empty()) {
        const auto& alt = view.crust.alteredCrust[cell];
        if (alt.granulite > 0.0) {
            const double granVol = alt.granulite * (petrology::BasaltDensity / petrology::GarnetGranuliteDensity);
            const double granShare = addLayer(granVol, petrology::GarnetGranuliteDensity, true);
            addMaficThermal(granShare * granVol * inverseArea, petrology::GarnetGranuliteDensity, crust);
        }
        const double resVol = residueVolume(alt.residue);
        sinking.residueShare = addLayer(resVol, petrology::ResidualDensity, true);
        addMaficThermal(sinking.residueShare * resVol * inverseArea, petrology::ResidualDensity, crust);
    }

    const double root = std::max(0.0, lid - crust);
    const double rootMidPressurePa = physics::Gravity * (mass + 0.5 * petrology::MantleDensity * root);
    const double depletionKgM3 = -mantleRootDensityAnomalyKgM3(petrology::CratonMaxDepletionPercent * cratonDepletionShare, rootMidPressurePa);
    const double rootSinkingThermal = root > 0.0
        ? 0.5 * petrology::MantleDensity * petrology::LithosphereExpansion * contrast * (root / lid) * root
        : 0.0;
    const double sinkingExcess = std::max(0.0, rootSinkingThermal - std::min(rootSinkingThermal, 0.5 * depletionKgM3 * root)) + maficThermalExcess;
    const double felsicBuoyancy = felsicM * (petrology::FelsicDensity - petrology::MantleDensity);
    sinking.excessKgM2 += sinkingExcess;
    sinking.wholeColumnExcessKgM2 = sinking.excessKgM2 + felsicBuoyancy;
    sinking.thermalExcessKgM2 = sinkingExcess;
    const double eclogiteGain = attachedBasaltM * petrology::BasaltDensity * petrology::MantleDensity
        * (1.0 / effBasaltDensity - 1.0 / petrology::ResidualDensity);
    sinking.eclogiteExcessKgM2 = sinking.excessKgM2 + eclogiteGain;
    // Cloos (1993) Fig. 6 collisional-jam balance + buoyant depleted cratonic keels (Jordan 1978).
    sinking.continental = (felsicM >= continentalJamThicknessM(contrast))
                        || (cratonDepletionShare > 0.0 && (sinking.wholeColumnExcessKgM2 + eclogiteGain) <= 0.0);

    if (!withIsostasy)
        return {crust, 0.0, 0.0, 0.0, sinkingLid + root, basaltBaseM, basaltBaseLoad, effBasaltDensity, sinking};

    const double moment = crust * (mass + maficThermalExcess) - (momentFromTop + maficThermalMoment);
    const double thermalExcess = root > 0.0
        ? 0.5 * petrology::AsthenosphereDensity * petrology::LithosphereExpansion * contrast * (root / lid) * root
        : 0.0;
    const double appliedDepletion = std::min(thermalExcess, 0.5 * depletionKgM3 * root);
    const double excess = (thermalExcess - appliedDepletion) + maficThermalExcess;
    mass += excess;
    const double rise = crust - mass / petrology::AsthenosphereDensity;
    // Fleitout & Froidevaux (1982): separate thermal-triangle centroid (z = crust + root/3) from
    // uniform cratonic depletion centroid (z = crust + root/2) so isopycnic keels preserve their vertical dipole.
    const double rootMoment = -root * thermalExcess / 3.0 + root * appliedDepletion / 2.0;
    const double potential = physics::Gravity * (moment - 0.5 * mass * mass / petrology::AsthenosphereDensity + rootMoment);
    const double restoringPotential = physics::Gravity * std::max(
        0.0, 2.0 * buoyantDepthMoment - (buoyantDeficit * buoyantDeficit) / petrology::AsthenosphereDensity);
    return {crust, rise, potential, restoringPotential, sinkingLid + root, basaltBaseM, basaltBaseLoad, effBasaltDensity, sinking};
}

} // namespace

petrology::CompactedSediment compactedSedimentAt(const CrustState& crust, std::size_t cell, double area) {
    if (!(area > 0.0)) return {};
    const double inverseArea = 1.0 / area;
    const double felSedM = crust.sediment.empty() ? 0.0 : crust.sediment[cell] * inverseArea;
    const double basSedM = crust.basaltSediment.empty() ? 0.0 : crust.basaltSediment[cell] * inverseArea;
    if (!(felSedM + basSedM > 0.0)) return {};
    // Continuous Athy (1930) / Sclater & Christie (1980) compaction conserving solid-grain
    // mass and accounting for pore-water overburden when submerged or hydrated.
    auto comp = petrology::compactSedimentColumn(felSedM, basSedM, 0.0);
    const double sat = sedimentPoreSaturation(crust, cell, comp.poreHeightM * area);
    if (sat > 0.0 && comp.compactedThicknessM > 0.0) {
        comp.poreWaterMassKgM2 = comp.poreHeightM * sat * physics::LiquidEquivalentDensity;
        comp.bulkDensityKgM3 = (comp.solidMassKgM2 + comp.poreWaterMassKgM2) / comp.compactedThicknessM;
    }
    return comp;
}

ColumnLoad columnLoadAt(const ColumnLoadView& view, std::size_t cell) {
    return evaluateColumnLoad(view, cell, lithosphereDepthAt(view.lid, view.lithosphereM, cell), true);
}

ColumnLoad subductionColumnAt(const ColumnLoadView& view, std::size_t cell, double lid) {
    return evaluateColumnLoad(view, cell, lid, false);
}

} // namespace derivean::tectonics
