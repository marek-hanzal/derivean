#include "magmatism/fn/HeatPipesInternal.hpp"

#include "mantle/type/MantlePlume.hpp"
#include "mantle/type/MantleSample.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/ArcFractionation.hpp"
#include "petrology/fn/DikeAscent.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "tectonics/type/CrustState.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <span>

namespace derivean::magmatism {

StreamExtrusionResult computeStreamExtrusion(
    const HeatPipesContext& ctx, int cell, const MeltSupply& supply, const mantle::PlumeSample& plumeHit,
    double volume, double enthalpy, double ridgeOpenPart, double arcPart, double bgPart,
    double ridgeMantleWater, double arcTotalWater, double arcSlabWater, double bgMantleWater,
    double area, double depth, double seconds, double localSurface, double surfacePressure,
    double sedM, double felsicM, double basaltM, double felsicCover, double sedimentCover) {
    StreamExtrusionResult out;
    if (!(volume > 0.0)) return out;

    const double magmaK = localSurface
        + std::max(0.0, enthalpy / (volume * petrology::BasaltDensity) - petrology::SilicateFusionJkg) / petrology::SilicateHeatCapacity;
    const double localMantleK = ctx.mantlePotentialKelvin
        + std::max(double(ctx.mantleTemp[cell]), plumeHit.excessKelvin);
    const double lidBaseK = std::min(petrology::PrimordialSolidusK, std::max(localSurface, localMantleK));
    const auto streamExtrusive = [&](double partVol, double partWater, double streamArea, double roofM,
                                     double rSed, double rFel, double rBas,
                                     double liquidDensityKgM3 = petrology::BasaltLiquidDensityKgM3) {
        if (!(partVol > 0.0) || !(streamArea > 0.0)) return 0.0;
        std::array<petrology::DikeRoofLayer, 4> layers{};
        const std::size_t nLayers = buildColumnRoof(roofM, rSed, rFel, rBas, localSurface, lidBaseK, layers);
        return partVol * petrology::dikeExtrusiveShare({streamArea, partVol, partWater, magmaK, seconds,
                                                        petrology::MantleDensity, liquidDensityKgM3},
                                                       std::span(layers.data(), nLayers));
    };
    const double beltArea = std::min(area, NeovolcanicBeltWidthM * std::sqrt(area));
    if (ridgeOpenPart > 0.0) {
        const double meltRoof = supply.ridgeOpenRoofM;
        const double dikeRoof = supply.ridgeDikeRoofM;
        // Below the axial brittle lid (dikeRoof), melt fills the opening lower-crustal
        // gabbroic section intrusively (Alt et al. 1996); only the upper-crustal share
        // ascends through dikeRoof to feed seafloor dikes and pillow lavas.
        const double upperShare = meltRoof > 0.0 ? std::clamp(dikeRoof / meltRoof, 0.0, 1.0) : 1.0;
        out.ridgeExtrusiveVol = std::min(ridgeOpenPart,
            streamExtrusive(ridgeOpenPart * upperShare, ridgeMantleWater * upperShare,
                            beltArea, dikeRoof, 0.0, 0.0, basaltM));
    }
    if (arcPart > 0.0) {
        const double arcColumnM = std::min(depth, petrology::ArcSourceDepthM);
        // Derive brittle-ductile arc conduit roof directly from the ~873 K brittle-ductile
        // isotherm rather than arbitrary 4-14 km clamps (Crisp 1984; White et al. 2006).
        const double arcIsothermM = lidBaseK > localSurface
            ? depth * std::clamp((873.15 - localSurface) / (lidBaseK - localSurface), 0.0, 1.0)
            : arcColumnM;
        const double arcDikeRoofM = std::clamp(arcIsothermM, std::min(2'000.0, arcColumnM), arcColumnM);
        const double upperArcShare = arcColumnM > 0.0 ? std::clamp(arcDikeRoofM / arcColumnM, 0.0, 1.0) : 1.0;
        const double arcUpperWater = arcTotalWater * upperArcShare;
        // Derive differentiated arc melt density from Moho fractionation pressure and
        // actual slab-supplied water via ideal-mixing specific volume between basaltic
        // and silicic liquid (Bottinga & Weill 1970; Lange & Carmichael 1987; Nandedkar et al. 2014).
        const double mohoPrePa = surfacePressure + physics::Gravity * (
            (felsicCover * petrology::FelsicDensity + sedimentCover * petrology::SedimentDensity + ctx.crust.basalt[cell] * petrology::BasaltDensity) / area);
        const petrology::ArcFractionation prePhase = petrology::arcFractionation(std::min(mohoPrePa, 1.0e9));
        const double preWaterPerDry = (arcSlabWater * physics::LiquidEquivalentDensity) / (arcPart * petrology::BasaltDensity);
        const double preEligibility = prePhase.waterPerDryMass > 0.0
            ? std::clamp(preWaterPerDry / prePhase.waterPerDryMass, 0.0, 1.0) : 0.0;
        const double diffShare = std::clamp(prePhase.liquidShare * preEligibility, 0.0, 1.0);
        const double arcMeltDensity = 1.0
            / ((1.0 - diffShare) / petrology::BasaltLiquidDensityKgM3 + diffShare / SilicicLiquidDensityKgM3);
        out.arcExtrusiveVol = std::min(arcPart,
            streamExtrusive(arcPart * upperArcShare, arcUpperWater, beltArea, arcDikeRoofM,
                            sedM, felsicM, basaltM, arcMeltDensity));
    }
    if (bgPart > 0.0) {
        // Discrete deep-mantle plumes ascend through localized volcanic rift / radiating
        // dike-swarm feeder zones rather than uniformly across a 50,000 km² Voronoi cell
        // (Richards et al. 1989; White et al. 2006; Macdonald 1982).
        const double bgArea = plumeHit.plumeId > 0 ? beltArea : area;
        out.bgExtrusiveVol = std::min(bgPart,
            streamExtrusive(bgPart, bgMantleWater, bgArea, depth, sedM, felsicM, basaltM));
    }
    return out;
}

ArcFractionationOutput fractionateArcIntrusive(
    const HeatPipesContext& ctx, int cell, const tectonics::MagmaticStock& intrusive,
    double arcIntrusiveVol, double arcIntrusiveSlabWater, double arcIntrusiveWater,
    double surfacePressure, double coverMass, double area, double localSurface,
    tectonics::CrustAlteration* alteration, MeltTransfer& transfer) {
    // Hydrous arc magma fractionation (Nandedkar 2014; Nandedkar et al. 2014;
    // Ulmer et al. 2018; Müntener & Ulmer 2006, credits/planet.md): experimental
    // 0.4–1.0 GPa liquid line of descent to 64 wt% dry SiO2 dacite at extractKelvin,
    // plus early ultramafic/gabbroic cumulate (earlyCumulateShare) and dense garnet
    // cumulate residue (deepCumulateShare). Clamp high Moho pressures to 1.0 GPa so
    // >35 km Andean arcs continue differentiating along the deep experimental curve.
    ArcFractionationOutput out{intrusive, {}, 0.0};
    if (!(arcIntrusiveVol > 0.0 && arcIntrusiveSlabWater > 0.0 && intrusive.volume > 0.0)) return out;

    const double mohoPressure = surfacePressure
        + physics::Gravity * (coverMass + petrology::BasaltDensity * (ctx.crust.basalt[cell] / area));
    constexpr double MaxArcFractionationPa = 1.0e9;
    const petrology::ArcFractionation phase = petrology::arcFractionation(std::min(mohoPressure, MaxArcFractionationPa));
    if (!(phase.liquidShare > 0.0)) return out;

    const double arcWaterPerDry = (arcIntrusiveSlabWater * physics::LiquidEquivalentDensity)
        / (arcIntrusiveVol * petrology::BasaltDensity);
    const double waterEligibility = phase.waterPerDryMass > 0.0
        ? std::clamp(arcWaterPerDry / phase.waterPerDryMass, 0.0, 1.0) : 0.0;
    const double reactedBasalt = std::min(out.maficIntrusive.volume,
                                          arcIntrusiveVol * phase.liquidShare * waterEligibility);
    if (!(reactedBasalt > 0.0)) return out;

    const double volFrac = reactedBasalt / out.maficIntrusive.volume;
    const double felsicVol = reactedBasalt * (petrology::BasaltDensity / petrology::FelsicDensity);
    const double reactedEnthalpy = out.maficIntrusive.enthalpy * volFrac;
    const double daciteEnthalpy = felsicVol * petrology::FelsicDensity
        * (petrology::SilicateFusionJkg + petrology::SilicateHeatCapacity * std::max(0.0, phase.extractKelvin - localSurface));
    const double felsicEnthalpy = std::min(reactedEnthalpy, daciteEnthalpy);
    const double felsicWater = std::min(out.maficIntrusive.water,
        arcIntrusiveWater * std::clamp(reactedBasalt / arcIntrusiveVol, 0.0, 1.0));
    const double felsicCarbon = out.maficIntrusive.carbonMol * volFrac;
    out.maficIntrusive.volume -= reactedBasalt;
    out.maficIntrusive.enthalpy -= reactedEnthalpy;
    out.maficIntrusive.water -= felsicWater;
    out.maficIntrusive.carbonMol -= felsicCarbon;
    transfer.heatAtSurface += reactedEnthalpy - felsicEnthalpy;
    out.arcFelsicIncoming = {felsicVol, felsicEnthalpy, felsicWater, felsicCarbon};
    transfer.felsicMade += felsicVol;

    double remainingArcBasalt = std::max(0.0, arcIntrusiveVol - reactedBasalt);
    if (alteration && phase.deepCumulateShare > 0.0 && remainingArcBasalt > 0.0 && out.maficIntrusive.volume > 0.0) {
        const double arcCumulate = std::min({out.maficIntrusive.volume, remainingArcBasalt,
                                             arcIntrusiveVol * phase.deepCumulateShare * waterEligibility});
        const double cumulateHeat = out.maficIntrusive.enthalpy * (arcCumulate / out.maficIntrusive.volume);
        out.maficIntrusive.volume -= arcCumulate;
        out.maficIntrusive.enthalpy -= cumulateHeat;
        remainingArcBasalt -= arcCumulate;
        transfer.heatAtSurface += cumulateHeat;
        alteration->residue += arcCumulate;
    }
    const double shallowEarlyShare = std::max(0.0, phase.earlyCumulateShare - phase.deepCumulateShare);
    if (shallowEarlyShare > 0.0 && remainingArcBasalt > 0.0 && out.maficIntrusive.volume > 0.0) {
        out.earlyMaficCumulate = std::min({out.maficIntrusive.volume, remainingArcBasalt,
                                           arcIntrusiveVol * shallowEarlyShare * waterEligibility});
        const double earlyHeat = out.maficIntrusive.enthalpy * (out.earlyMaficCumulate / out.maficIntrusive.volume);
        out.earlyMaficCumulateEnthalpy = earlyHeat;
        out.maficIntrusive.volume -= out.earlyMaficCumulate;
        out.maficIntrusive.enthalpy -= earlyHeat;
        transfer.heatAtSurface += earlyHeat;
    }
    if (out.maficIntrusive.volume <= 0.0 && out.maficIntrusive.carbonMol > 0.0) {
        transfer.carbonExsolved += out.maficIntrusive.carbonMol;
        out.maficIntrusive.carbonMol = 0.0;
    }
    return out;
}

} // namespace derivean::magmatism
