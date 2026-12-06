#include "magmatism/fn/HeatPipesInternal.hpp"

#include "mantle/fn/Mantle.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/CrustHydration.hpp"
#include "petrology/fn/MagmaticWater.hpp"
#include "physics/constant/Earth.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "tectonics/fn/CrustWater.hpp"
#include "tectonics/type/CrustState.hpp"

#include <algorithm>

namespace derivean::magmatism {
namespace {

double drainMagmaStock(tectonics::MagmaticStock& stock, double maxDrainVol, bool isFelsic, MeltTransfer& transfer) {
    if (!(maxDrainVol > 0.0) || !(stock.volume > 0.0)) return 0.0;
    const double drainVol = std::min(stock.volume, maxDrainVol);
    const bool drainAll = drainVol >= stock.volume;
    const double frac = drainAll ? 1.0 : drainVol / stock.volume;
    const double drainH = drainAll ? stock.enthalpy : stock.enthalpy * frac;
    const double drainW = drainAll ? stock.water : stock.water * frac;
    const double drainC = drainAll ? stock.carbonMol : stock.carbonMol * frac;
    if (isFelsic) transfer.felsicToMantle += drainVol;
    else transfer.volumeToMantle += drainVol;
    transfer.heatToMantle += drainH;
    transfer.waterToMantle += drainW;
    transfer.carbonToMantle += drainC;
    stock.volume = drainAll ? 0.0 : stock.volume - drainVol;
    stock.enthalpy = drainAll ? 0.0 : stock.enthalpy - drainH;
    stock.water = drainAll ? 0.0 : stock.water - drainW;
    stock.carbonMol = drainAll ? 0.0 : stock.carbonMol - drainC;
    return drainVol;
}

} // namespace

void drainSubLidMagma(tectonics::MagmaticCrust& hot, double area, double depth, MeltTransfer& transfer) {
    // Dense mafic liquid magma exceeding solidLid protrudes into convecting asthenosphere
    // and drains back to the mantle conservatively; buoyant felsic melt stays in the crust.
    const double maficMagmaM = (hot.lava.volume + hot.intrusion.volume) / area;
    if (maficMagmaM <= depth) return;
    double excessVol = (maficMagmaM - depth) * area;
    excessVol -= drainMagmaStock(hot.intrusion, excessVol, false, transfer);
    if (hot.lava.volume / area > depth)
        drainMagmaStock(hot.lava, hot.lava.volume - depth * area, false, transfer);
}

void exsolveAndCommitCellMagma(
    const HeatPipesContext& ctx, int cell, tectonics::MagmaticCrust& hot,
    tectonics::MagmaticStock& crystallizedIntrusion, tectonics::MagmaticStock& crystallizedLava,
    tectonics::MagmaticStock& crystallizedFelsic, double earlyMaficCumulate,
    const tectonics::MagmaticStock& basalMelt, double reactionConductedHeat,
    double area, double basaltTop, double basaltBottom, double contact,
    double felsicMeltDepth, double felsicBottom, double emplacementDepth,
    double coverMass, double felsicCover, double sedimentCover, double surfacePressure,
    tectonics::CrustAlteration* alteration, MeltTransfer& transfer, std::vector<double>& waterAtVent) {
    const bool hasMagmaWater = hot.intrusion.water > 0.0 || hot.lava.water > 0.0 || hot.felsic.water > 0.0;
    const bool hasMagmaCarbon = hot.intrusion.carbonMol > 0.0 || hot.lava.carbonMol > 0.0 || hot.felsic.carbonMol > 0.0;
    if (hasMagmaWater || hasMagmaCarbon) {
        const double aboveBasalt = basaltTop > 0.0 ? std::min(1.0, emplacementDepth / basaltTop) * coverMass : 0.0;
        const double aboveIntrusion = aboveBasalt + petrology::BasaltDensity * std::max(0.0, contact - basaltTop)
                                    + petrology::FelsicDensity * std::clamp(emplacementDepth - basaltBottom, 0.0, felsicMeltDepth)
                                    + petrology::MantleDensity * std::max(0.0, emplacementDepth - felsicBottom);
        const double aboveFelsic = (petrology::FelsicDensity * (felsicCover + crystallizedFelsic.volume + 0.5 * hot.felsic.volume)
            + petrology::BasaltDensity * (ctx.crust.basalt[cell] + crystallizedIntrusion.volume + crystallizedLava.volume
                                          + earlyMaficCumulate + hot.lava.volume)
            + petrology::SedimentDensity * sedimentCover) / area;
        const double intrusionPa = surfacePressure + physics::Gravity * aboveIntrusion;
        const double felsicPa = surfacePressure + physics::Gravity * aboveFelsic;
        if (hasMagmaWater) {
            double released = exsolveWater(hot.intrusion, crystallizedIntrusion,
                intrusionPa, petrology::BasaltDensity, petrology::MaficCrystalWaterPartition);
            released += exsolveWater(hot.lava, crystallizedLava,
                surfacePressure, petrology::BasaltDensity, petrology::MaficCrystalWaterPartition);
            released += exsolveWater(hot.felsic, crystallizedFelsic,
                felsicPa, petrology::FelsicDensity, 0.0, true);
            transfer.waterExsolved += released;
            if (!waterAtVent.empty()) waterAtVent[cell] = released;
        }
        if (hasMagmaCarbon) {
            const double intrReleasedC = exsolveCarbon(hot.intrusion, intrusionPa, petrology::BasaltDensity);
            if (emplacementDepth <= petrology::CrustHydrationDepthM) transfer.carbonExsolved += intrReleasedC;
            else transfer.carbonToMantle += intrReleasedC;
            transfer.carbonExsolved += exsolveCarbon(hot.lava, surfacePressure, petrology::BasaltDensity);
            transfer.carbonExsolved += exsolveCarbon(hot.felsic, felsicPa, petrology::FelsicDensity);
        }
    }
    transfer.heatAtSurface += crystallizedIntrusion.enthalpy - basalMelt.enthalpy
                            + crystallizedLava.enthalpy + crystallizedFelsic.enthalpy + reactionConductedHeat;
    const double solid = crystallizedIntrusion.volume + crystallizedLava.volume + earlyMaficCumulate;
    if (solid > 0.0 || crystallizedFelsic.volume > 0.0) {
        const double oldBasalt = ctx.crust.basalt[cell];
        ctx.crust.basalt[cell] += solid;
        ctx.crust.felsic[cell] += crystallizedFelsic.volume;
        if (solid > 0.0) ctx.crust.crustAge[cell] *= float(oldBasalt / ctx.crust.basalt[cell]);
        if (alteration) {
            tectonics::buryCrustWater(*alteration, area, crystallizedLava.volume, ctx.crust.basalt[cell]);
            alteration->shallowWater += crystallizedLava.water;
            double& hostWater = emplacementDepth <= petrology::CrustHydrationDepthM ? alteration->shallowWater : alteration->buriedWater;
            hostWater += crystallizedIntrusion.water;
            transfer.waterCrystallized += crystallizedLava.water + crystallizedIntrusion.water;
        }
    }
}

void recordUnderplateThermalAnomaly(
    const HeatPipesContext& ctx, int cell, double area, double depth,
    double localSurface, double mantleAnomalyK, double intrusiveCrystVol,
    double intrusiveReleasedEnthalpyJ, double maficVolBefore,
    double remainingIntrusionVol, const tectonics::CrustAlteration* alteration) {
    if (ctx.crust.underplateAnomalyK.empty() || !(area > 0.0) || !(depth > 0.0)) return;
    if (!(intrusiveCrystVol > 0.0) || !(intrusiveReleasedEnthalpyJ > 0.0)) return;
    const std::size_t idx = std::size_t(cell);
    // Mafic-sill underplating heats the lower crust strictly from excess enthalpy released by
    // intrusive crystallization during this step (Baird et al. 1995; Kaminski & Jaupart 2000;
    // Sleep 2009, credits/planet.md), never re-charging surviving molten stock across steps.
    const double ambientK = ctx.mantlePotentialKelvin + mantleAnomalyK;
    const double lidBaseK = std::min(petrology::PrimordialSolidusK, std::max(localSurface, ambientK));
    const double craton = tectonics::cratonShareAt(ctx.crust, idx);
    const double radScale = mantle::radiogenicHeatAt(ctx.ageYears);
    const double felsicM = ctx.crust.felsic[idx] / area;
    const double sedM = tectonics::sedimentVolume(ctx.crust, idx) / area;
    const double granVol = alteration ? std::max(0.0, alteration->granulite) : 0.0;
    const double basaltBotM = sedM + felsicM + (ctx.crust.basalt[idx] + granVol) / area;
    const double mohoEqK = tectonics::conductiveGeothermAt(
        basaltBotM, depth, felsicM, localSurface, lidBaseK,
        tectonics::crustalRadiogenicProductionWm3(radScale, craton));
    const double maxExcessK = std::max(0.0, lidBaseK - mohoEqK);
    const double vTotAfter = ctx.crust.basalt[idx] + granVol + std::max(0.0, remainingIntrusionVol);
    if (!(vTotAfter > 0.0) || !(maxExcessK > 0.0)) return;
    const double baselineH = intrusiveCrystVol * petrology::BasaltDensity * petrology::SilicateHeatCapacity
        * std::max(0.0, mohoEqK - localSurface);
    const double excessKVol = std::max(0.0, intrusiveReleasedEnthalpyJ - baselineH)
        / (petrology::BasaltDensity * petrology::SilicateHeatCapacity);
    if (!(excessKVol > 0.0)) return;
    const double priorK = std::max(0.0, double(ctx.crust.underplateAnomalyK[idx]));
    const double retainedVol = std::min(std::max(0.0, maficVolBefore), vTotAfter);
    const double nextK = (retainedVol * priorK + excessKVol) / vTotAfter;
    ctx.crust.underplateAnomalyK[idx] = float(std::min(maxExcessK, nextK));
}

} // namespace derivean::magmatism
