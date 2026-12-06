#include "magmatism/fn/HeatPipesInternal.hpp"

#include "grid/type/IcoGrid.hpp"
#include "magmatism/fn/CrustMelt.hpp"
#include "mantle/constant/Mantle.hpp"
#include "mantle/fn/Mantle.hpp"
#include "material/definition/Basalt.hpp"
#include "material/definition/Granite.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/type/OceanState.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/BasaltCarbonSolubility.hpp"
#include "petrology/fn/CrustHydration.hpp"
#include "petrology/fn/MagmaticWater.hpp"
#include "physics/constant/Earth.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "tectonics/fn/CrustWater.hpp"
#include "tectonics/type/CrustState.hpp"

#include <algorithm>

namespace derivean::magmatism {

void emplaceHeatPipesBlock(const HeatPipesContext& ctx, int begin, int end,
                           std::span<const MeltSupply> arrival, std::span<const double> arcWaterAbsorbed,
                           double fraction, double waterPerSourceVolume, double carbonPerSourceVolume,
                           double dtYears, double seconds, double diffusionDepth,
                           MeltTransfer& transfer, std::vector<double>& waterAtVent,
                           double& localErupted, std::vector<ActiveVolcanicCell>& localActive) {
    const auto& mantle = ctx.mantle;
    const auto samples = ctx.mantleCellSamples;
    const auto& grid = ctx.grid;
    const int cells = grid.cells;

    const bool hasWaterAtVent = !waterAtVent.empty();
    const bool hasArcWater = !arcWaterAbsorbed.empty();
    for (int i = begin; i < end; ++i) {
        if (hasWaterAtVent) waterAtVent[std::size_t(i)] = 0.0;
        auto& hot = ctx.crust.magmaticCrust[i];
        const double depth = ctx.lid.solidLid[i];
        if (depth <= 0.0) {
            transfer.volumeToMantle += hot.intrusion.volume + hot.lava.volume;
            transfer.felsicToMantle += hot.felsic.volume;
            transfer.heatToMantle += hot.intrusion.enthalpy + hot.lava.enthalpy + hot.felsic.enthalpy;
            transfer.waterToMantle += hot.intrusion.water + hot.lava.water + hot.felsic.water;
            transfer.carbonToMantle += hot.intrusion.carbonMol + hot.lava.carbonMol + hot.felsic.carbonMol;
            hot = {};
            if (!ctx.crust.underplateAnomalyK.empty()) ctx.crust.underplateAnomalyK[i] = 0.0f;
            continue;
        }
        const double area = grid.area[i];
        drainSubLidMagma(hot, area, depth, transfer);
        const double maficVolBefore = ctx.crust.basalt[i] + hot.intrusion.volume
            + (ctx.crust.alteredCrust.empty() ? 0.0 : ctx.crust.alteredCrust[i].granulite);

        const double volume = fraction * arrival[i].magma.volume;
        const double enthalpy = fraction * arrival[i].magma.enthalpy;
        const double mantleWater = waterPerSourceVolume * arrival[i].waterSourceVolume;
        const double arcSlabWater = hasArcWater ? arcWaterAbsorbed[std::size_t(i)] : 0.0;
        const double water = mantleWater + arcSlabWater;
        if (volume <= 0.0 && hot.intrusion.volume <= 0.0 && hot.lava.volume <= 0.0 && hot.felsic.volume <= 0.0
            && hot.intrusion.carbonMol <= 0.0 && hot.lava.carbonMol <= 0.0 && hot.felsic.carbonMol <= 0.0) continue;

        const double surfacePressure = ocean::surfaceOverburden(ctx.surfacePressurePa, ctx.ocean, grid.area, ctx.elevation, ctx.freshwaterCellM3, ctx.freshwaterLevel, std::size_t(i));
        const double anomaly = mantle::interpolateMantle(samples[i], mantle.temp);
        const double localSurface = ctx.surfaceKelvin + ctx.surfaceThermalResponse * anomaly;
        const double felsicCover = ctx.crust.felsic[i];
        const double felsicMeltDepth = hot.felsic.volume / area;
        const double sedimentCover = tectonics::sedimentVolume(ctx.crust, i);
        const double sedM = sedimentCover / area;
        const double felsicM = felsicCover / area;
        const double basaltM = ctx.crust.basalt[i] / area;
        const double arcPart = volume > 0.0 ? std::min(volume, fraction * arrival[i].arcVolume) : 0.0;
        const double plumePart = volume > 0.0 ? std::min(volume - arcPart, fraction * arrival[i].buoyantVolume) : 0.0;
        const double ridgePart = std::max(0.0, volume - arcPart - plumePart);
        if (volume > 0.0) {
            transfer.arcVolume += arcPart;
            transfer.plumeVolume += plumePart;
            transfer.ridgeVolume += ridgePart;
        }
        const double ridgeOpenPart = volume > 0.0
            ? std::min(ridgePart, fraction * arrival[i].ridgeOpenVolume) : 0.0;
        const double bgPart = std::max(0.0, volume - ridgeOpenPart - arcPart);
        const double ridgeMantleWater = volume > 0.0 ? mantleWater * (ridgeOpenPart / volume) : 0.0;
        const double arcMantleWater = volume > 0.0 ? mantleWater * (arcPart / volume) : 0.0;
        const double bgMantleWater = std::max(0.0, mantleWater - ridgeMantleWater - arcMantleWater);
        const double arcTotalWater = arcMantleWater + arcSlabWater;
        const mantle::PlumeSample plumeHit{
            .excessKelvin = arrival[i].plumeExcessK,
            .plumeId = arrival[i].plumeId,
        };
        const auto ext = computeStreamExtrusion(
            ctx, i, arrival[i], plumeHit, volume, enthalpy, ridgeOpenPart, arcPart, bgPart,
            ridgeMantleWater, arcTotalWater, arcSlabWater, bgMantleWater,
            area, depth, seconds, localSurface, surfacePressure,
            sedM, felsicM, basaltM, felsicCover, sedimentCover);
        const double extrusiveVol = std::min(volume, ext.ridgeExtrusiveVol + ext.arcExtrusiveVol + ext.bgExtrusiveVol);
        const double extrusiveShare = volume > 0.0 ? std::clamp(extrusiveVol / volume, 0.0, 1.0) : 0.0;
        const double ridgeExtrusiveWater = ridgeOpenPart > 0.0
            ? ridgeMantleWater * std::clamp(ext.ridgeExtrusiveVol / ridgeOpenPart, 0.0, 1.0) : 0.0;
        const double arcExtrusiveFrac = arcPart > 0.0 ? std::clamp(ext.arcExtrusiveVol / arcPart, 0.0, 1.0) : 0.0;
        const double arcExtrusiveWater = arcTotalWater * arcExtrusiveFrac;
        const double bgExtrusiveWater = bgPart > 0.0
            ? bgMantleWater * std::clamp(ext.bgExtrusiveVol / bgPart, 0.0, 1.0) : 0.0;
        const double extrusiveWater = std::min(water, ridgeExtrusiveWater + arcExtrusiveWater + bgExtrusiveWater);
        tectonics::MagmaticStock extrusive{extrusiveVol, enthalpy * extrusiveShare, extrusiveWater, 0.0};
        tectonics::MagmaticStock intrusive{volume - extrusive.volume, enthalpy - extrusive.enthalpy, water - extrusive.water, 0.0};
        const double arcIntrusiveVol = std::min(intrusive.volume, std::max(0.0, arcPart - ext.arcExtrusiveVol));
        const double arcIntrusiveSlabWater = arcSlabWater * (1.0 - arcExtrusiveFrac);
        const double arcIntrusiveWater = std::min(intrusive.water, arcTotalWater - arcExtrusiveWater);
        localErupted += extrusive.volume;
        if (extrusive.volume > 0.0)
            ctx.volcanicFeed[i] = {extrusive.volume / seconds, std::min(extrusive.volume, ext.arcExtrusiveVol) / seconds};

        const double lavaDepth = (hot.lava.volume + 0.5 * extrusive.volume) / area;
        const double basaltTop = (felsicCover + sedimentCover) / area + lavaDepth;
        const double coverMass = (felsicCover * petrology::FelsicDensity + sedimentCover * petrology::SedimentDensity) / area
                               + lavaDepth * petrology::BasaltDensity;
        const double basaltBottom = basaltTop + basaltM;
        if (arrival[i].carbonSourceVolume > 0.0 && carbonPerSourceVolume > 0.0) {
            const double extractedCarbon = arrival[i].carbonSourceVolume * carbonPerSourceVolume;
            const double extrusiveCarbon = extractedCarbon * extrusiveShare;
            const double intrusiveCarbon = extractedCarbon - extrusiveCarbon;
            const double extrusiveCap = extrusive.volume * petrology::BasaltDensity * petrology::basaltCarbonCapacityMolPerKg(surfacePressure);
            const double intrusivePressure = surfacePressure
                + physics::Gravity * (coverMass + 0.5 * petrology::BasaltDensity * (ctx.crust.basalt[i] / area));
            const double intrusiveCap = intrusive.volume * petrology::BasaltDensity * petrology::basaltCarbonCapacityMolPerKg(intrusivePressure);
            const double extrusiveDegassed = std::max(0.0, extrusiveCarbon - extrusiveCap);
            const double intrusiveDegassed = std::max(0.0, intrusiveCarbon - intrusiveCap);
            transfer.carbonExsolved += extrusiveDegassed + intrusiveDegassed;
            extrusive.carbonMol = extrusiveCarbon - extrusiveDegassed;
            intrusive.carbonMol = intrusiveCarbon - intrusiveDegassed;
        }
        auto* alteration = ctx.crust.alteredCrust.empty() ? nullptr : &ctx.crust.alteredCrust[i];
        const auto fracOut = fractionateArcIntrusive(
            ctx, i, intrusive, arcIntrusiveVol, arcIntrusiveSlabWater, arcIntrusiveWater,
            surfacePressure, coverMass, area, localSurface, alteration, transfer);

        const double felsicBottom = basaltBottom + felsicMeltDepth;
        const double emplacementDepth = felsicBottom > 0.0 ? std::min(depth, felsicBottom) : depth;
        constexpr double MaxChamberCoolingHaloM = 35'000.0;
        constexpr double BasaltMeltSpanK = double(material::definition::Basalt.liquidus - material::definition::Basalt.solidus);
        constexpr double FelsicMeltSpanK = double(material::definition::Granite.liquidus - material::definition::Granite.solidus);
        const double coolingHaloM = std::min(depth, MaxChamberCoolingHaloM);
        const double solidRoofM = std::min(depth, (sedimentCover + felsicCover + ctx.crust.basalt[i]) / area);
        const double intrusionRoofM = std::clamp(
            solidRoofM > 0.0 ? solidRoofM : depth, std::min(1'000.0, depth), std::max(1'000.0, coolingHaloM));
        const double felsicRoofM = std::clamp(
            solidRoofM > 0.0 ? solidRoofM : basaltBottom, std::min(1'000.0, depth), std::max(1'000.0, coolingHaloM));
        const double intrusionThickM = (hot.intrusion.volume + 0.5 * fracOut.maficIntrusive.volume) / area;
        const double felsicThickM = (hot.felsic.volume + 0.5 * fracOut.arcFelsicIncoming.volume) / area;
        const double intrusionConvect = magmaChamberNusselt(
            petrology::BasaltLiquidDensityKgM3, BasaltMeltSpanK, intrusionThickM, BasaltMushViscosityPaS);
        const double felsicConvect = magmaChamberNusselt(
            SilicicLiquidDensityKgM3, FelsicMeltSpanK, felsicThickM, FelsicMushViscosityPaS);
        auto crystallizedIntrusion = coolStock(hot.intrusion, fracOut.maficIntrusive, intrusionRoofM, localSurface, seconds,
                                               petrology::PrimordialSolidusK, intrusionConvect);
        const bool submarineCell = ctx.ocean.surfaceWater > 0.0 && ctx.surfaceKelvin < ctx.boilingKelvin
            && ctx.ocean.oceanWet.size() == std::size_t(cells) && ctx.ocean.oceanWet[i] != 0;
        const double lavaRbNu = magmaChamberNusselt(
            petrology::BasaltLiquidDensityKgM3, BasaltMeltSpanK, lavaDepth, BasaltMushViscosityPaS);
        const double lavaHydroNu = submarineCell
            ? (HydrothermalCrackSpeedMps * lavaDepth) / mantle::SilicateThermalDiffusivity
            : 0.0;
        auto crystallizedLava = coolStock(hot.lava, extrusive, lavaDepth, localSurface, seconds,
                                          petrology::PrimordialSolidusK, lavaRbNu + lavaHydroNu);
        auto crystallizedFelsic = coolStock(hot.felsic, fracOut.arcFelsicIncoming,
                                            felsicRoofM, localSurface, seconds, material::definition::Granite.solidus, felsicConvect);

        const double contact = std::min(emplacementDepth, basaltBottom);
        const double gap = emplacementDepth - contact;
        const double reach = std::max(0.0, diffusionDepth - gap);
        const auto reaction = meltHydratedCrust(ctx.crust, grid.area, ctx.lid, ctx.lithosphereM, i, crystallizedIntrusion,
                                                {basaltTop, contact, gap, coverMass, surfacePressure}, diffusionDepth, localSurface,
                                                ctx.mantlePotentialKelvin + anomaly);
        crystallizedIntrusion.enthalpy -= reaction.felsic.enthalpy + reaction.conductedHeat;
        hot.felsic.volume += reaction.felsic.volume;
        hot.felsic.enthalpy += reaction.felsic.enthalpy;
        hot.felsic.water += reaction.releasedWater;
        transfer.felsicMade += reaction.felsic.volume;
        transfer.waterMelted += reaction.releasedWater;

        const double layer = area * std::clamp(contact - basaltTop, 0.0, reach);
        const auto basalMelt = remeltBasalt(crystallizedIntrusion,
                                            std::min(ctx.crust.basalt[i], layer), localSurface);
        if (alteration && basalMelt.volume > 0.0) {
            const double remelted = tectonics::cutCrustWater(*alteration, area, ctx.crust.basalt[i], basalMelt.volume, tectonics::CrustSide::Base);
            hot.intrusion.water += remelted;
            transfer.waterMelted += remelted;
        }
        ctx.crust.basalt[i] -= basalMelt.volume;
        hot.intrusion.volume += basalMelt.volume;
        hot.intrusion.enthalpy += basalMelt.enthalpy;

        exsolveAndCommitCellMagma(ctx, i, hot, crystallizedIntrusion, crystallizedLava, crystallizedFelsic,
                                  fracOut.earlyMaficCumulate, basalMelt, reaction.conductedHeat,
                                  area, basaltTop, basaltBottom, contact, felsicMeltDepth, felsicBottom,
                                  emplacementDepth, coverMass, felsicCover, sedimentCover, surfacePressure,
                                  alteration, transfer, waterAtVent);
        drainSubLidMagma(hot, area, depth, transfer);
        const double intrusiveReleasedH = std::max(0.0,
            crystallizedIntrusion.enthalpy - basalMelt.enthalpy + reaction.conductedHeat + fracOut.earlyMaficCumulateEnthalpy);
        recordUnderplateThermalAnomaly(ctx, i, area, depth, localSurface, std::max(anomaly, plumeHit.excessKelvin),
                                       crystallizedIntrusion.volume + fracOut.earlyMaficCumulate,
                                       intrusiveReleasedH, maficVolBefore, hot.intrusion.volume, alteration);
        transfer.waterInMagma += hot.intrusion.water + hot.lava.water + hot.felsic.water;
        transfer.carbonInMagma += hot.intrusion.carbonMol + hot.lava.carbonMol + hot.felsic.carbonMol;
        transfer.molten |= hot.intrusion.volume > 0.0 || hot.lava.volume > 0.0 || hot.felsic.volume > 0.0;

        if (extrusive.volume > 0.0) {
            ctx.crust.meltTime[i] = float(ctx.ageYears + dtYears);
            const bool arcDominated = ext.arcExtrusiveVol > 0.5 * extrusive.volume;
            if (arcDominated) ctx.crust.basement[i] = petrology::Basement::Arc;
            else if (ctx.crust.basement[i] == petrology::Basement::Arc) ctx.crust.basement[i] = petrology::Basement::Oceanic;
            const double totalRawExtr = ext.ridgeExtrusiveVol + ext.arcExtrusiveVol + ext.bgExtrusiveVol;
            const double extrRatio = totalRawExtr > 0.0 ? extrusive.volume / totalRawExtr : 0.0;
            const double hPerVol = extrusive.enthalpy / extrusive.volume;
            const bool silicicEvent = arcDominated || reaction.felsic.volume > 0.25 * extrusive.volume;
            double plumeVolActual = 0.0;
            if (!silicicEvent && ext.bgExtrusiveVol > 0.0 && bgPart > 0.0 && plumePart > 0.0) {
                plumeVolActual = (ext.bgExtrusiveVol * extrRatio) * std::min(1.0, plumePart / bgPart);
            }
            const double silicicVolActual = silicicEvent ? extrusive.volume : 0.0;
            if (plumeVolActual > 0.0 || silicicVolActual > 0.0) {
                localActive.push_back(ActiveVolcanicCell{
                    .cell = int32_t(i),
                    .plumeId = plumeHit.plumeId,
                    .plumeVolumeM3 = plumeVolActual,
                    .plumeEnthalpyJ = plumeVolActual * hPerVol,
                    .silicicVolumeM3 = silicicVolActual,
                    .silicicEnthalpyJ = silicicVolActual * hPerVol,
                });
            }
        }
    }
}

} // namespace derivean::magmatism
