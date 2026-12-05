#include "magmatism/fn/MeltSupply.hpp"
#include "magmatism/fn/MeltSupplyInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/type/IcoGrid.hpp"
#include "mantle/fn/Mantle.hpp"
#include "mantle/fn/MantleMelting.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "mantle/type/MantleState.hpp"
#include "ocean/fn/Marine.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/BasaltCarbonSolubility.hpp"
#include "petrology/fn/CrustHydration.hpp"
#include "petrology/fn/MagmaticWater.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "rheology/fn/LidStrength.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "tectonics/type/CrustState.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::magmatism {
namespace {

MeltSupply decompressionSupply(double sweptArea, double potentialKelvin, double surfaceKelvin,
                               double lidM, double plumeExcessK, const mantle::MantleWaterSliceLookup& water,
                               double basaltFraction) {
    if (sweptArea <= 0.0) return {};
    const bool active = plumeExcessK > 0.0;
    const auto column = mantle::decompressionMelting(potentialKelvin, lidM, active ? 1.0 : 0.0, water, basaltFraction);
    if (column.meltColumnM <= 0.0) return {};
    const double sensible = petrology::SilicateHeatCapacity * std::max(0.0, column.meltPotentialK - surfaceKelvin);
    const double magmaHeat = petrology::BasaltDensity * column.meltColumnM * (petrology::SilicateFusionJkg + sensible);
    if (active) {
        // Sleep (1990), Eqs. 4–5, credits/planet.md. The incoming hot
        // mantle flux carries its excess sensible heat over the ambient
        // adiabat. Bound the heat attributed to active magma by this flux.
        // One accepted share carries its rock and both incompatible tracers.
        const double excessHeat = petrology::BasaltDensity * column.sourceFluxDepthM * petrology::SilicateHeatCapacity * plumeExcessK;
        sweptArea *= std::min(1.0, excessHeat / magmaHeat);
    }
    const double volume = sweptArea * column.meltColumnM;
    return {.magma = {volume, sweptArea * magmaHeat},
            .waterSourceVolume = sweptArea * column.waterEquivalentColumnM,
            .carbonSourceVolume = sweptArea * column.carbonEquivalentColumnM};
}

} // namespace

double mantleBasaltFraction(double initialBasalt, double interiorBasalt, double mantlePotentialKelvin) {
    // Secular whole-mantle MORB depletion (Nakagawa et al. 2012 Table 1; Nielsen & Hopper 2004;
    // Xie & Tackley 2004; Dziewonski & Anderson 1981 PREM, credits/planet.md): compare extracted
    // crustal/slab basalt mass directly against the whole solid mantle (~4.01e24 kg).
    if (!(initialBasalt > 0.0)) return petrology::PrimordialBasaltFraction;
    if (!(interiorBasalt > 0.0)) return 0.0;
    const double extractedBasalt = std::max(0.0, initialBasalt - interiorBasalt);
    const double solidMantleMass = mantle::mantleSolidMassKgM2(mantlePotentialKelvin)
        * 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
    return solidMantleMass > 0.0
        ? std::max(0.0, petrology::PrimordialBasaltFraction - (extractedBasalt * petrology::BasaltDensity) / solidMantleMass)
        : petrology::PrimordialBasaltFraction;
}

MeltSupply mantleMeltSupply(const MeltSupplyContext& ctx, int cell, tectonics::ArcSupply arc, double dtYears,
                            const mantle::MantleWaterSliceLookup* externalWaterLookup,
                            double externalBasaltFraction) {
    const double lid = ctx.lid.solidLid[cell];
    if (!(lid > 0.0) || !(dtYears > 0.0)) return {};
    const auto& mantle = ctx.mantle;
    const auto& sample = ctx.mantleCellSamples[cell];
    const double mantleDivergence = mantle::interpolateMantle(sample, mantle.divergence);
    // Passive ridge decompression is driven directly by lithospheric separation
    // (McKenzie & Bickle 1988, credits/planet.md). Continuity requires asthenosphere
    // to rise to fill the opening gap even if deep mantle flow is neutral.
    const double lidRate = ctx.lid.divergence[cell];
    const double opening = std::max(0.0, lidRate);
    const double passive = opening;
    // Exact adiabatic solidus-crossing decompression (Katz et al. 2003; White & McKenzie 1989;
    // Sleep 1990 Eqs. 1 & 4–5; Richards et al. 1989; Campbell & Griffiths 1990): combine broad
    // convective mantle anomaly with any focused discrete deep-mantle plume conduit beneath this
    // cell without double-counting overlapping thermal excess or upwelling divergence.
    const double bgAnomaly = mantle::interpolateMantle(sample, mantle.temp);
    const mantle::PlumeSample plumeHit = mantle.plumes.empty()
        ? mantle::PlumeSample{}
        : mantle::samplePlumeAt(mantle, ctx.grid.centre[std::size_t(cell)]);
    const double anomaly = plumeHit.excessKelvin > 0.0 ? std::max(bgAnomaly, plumeHit.excessKelvin) : bgAnomaly;
    const double bgBuoyant = bgAnomaly > 0.0 ? std::max(0.0, mantleDivergence - opening) : 0.0;
    const double buoyant = std::max(bgBuoyant, plumeHit.upwellingRatePerYr);
    // Localized plate-boundary rifting (damage) opens a spreading or continental-rift
    // strip where passive upwelling competes with downward thermal conduction and actual
    // crustal Moho load (White & McKenzie 1989; Bown & White 1994; Montési & Behn 2007).
    // Intact unfailed plates (damage == 0) do not generate mid-ocean ridge decompression
    // magma from elastic/viscous interior divergence noise (Hirschmann 2010).
    const double riftShare = passive > 0.0
        ? (ctx.tectonics.damage.empty() ? 1.0 : rheology::grainDamageSoftening(double(ctx.tectonics.damage[cell])))
        : 0.0;
    const bool hasRidge = passive > 0.0 && riftShare > 0.0;
    const bool hasPlume = buoyant > 0.0 && anomaly > 0.0;
    const bool hasArc = arc.water > 0.0;
    if (!hasRidge && !hasPlume && !hasArc) return {};
    const double potential = ctx.mantlePotentialKelvin + anomaly;
    const double ridgePotential = potential;
    const double surface = ctx.surfaceKelvin + ctx.surfaceThermalResponse * bgAnomaly;
    // Radial source volumes are in metres per unit divergence. Convert the
    // mass through each source column to basalt-equivalent volume.
    const double area = ctx.grid.area[cell];
    const double sweptArea = area * dtYears * (petrology::MantleDensity / petrology::BasaltDensity);
    const double felsicM = ctx.crust.felsic[cell] / area;
    const double basaltM = ctx.crust.basalt[cell] / area;
    const double sedM = tectonics::sedimentVolume(ctx.crust, std::size_t(cell)) / area;
    const double crustM = felsicM + basaltM + sedM;
    const double crustLoadKgM2 = felsicM * petrology::FelsicDensity + basaltM * petrology::BasaltDensity + sedM * petrology::SedimentDensity;
    const double surfaceOverburdenPa = ocean::surfaceOverburden(ctx.surfacePressurePa, ctx.ocean, ctx.grid.area, ctx.elevation, ctx.freshwaterCellM3, ctx.freshwaterLevel, std::size_t(cell));
    const double surfaceOverburdenM = surfaceOverburdenPa / (physics::Gravity * petrology::MantleDensity);
    const double mohoDepthM = surfaceOverburdenM + crustLoadKgM2 / petrology::MantleDensity;
    mantle::MantleWaterSliceLookup localWaterLookup;
    if (!externalWaterLookup && (hasRidge || hasPlume)) {
        const double solidMantleMass = mantle::mantleSolidMassKgM2(ctx.mantlePotentialKelvin)
            * 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
        const double mantleWaterFraction = solidMantleMass > 0.0
            ? std::clamp(ctx.trappedWater * physics::LiquidEquivalentDensity / solidMantleMass, 0.0, 0.05)
            : 0.0;
        localWaterLookup = mantle::prepareMantleWaterLookup(mantleWaterFraction);
    }
    const double basaltFraction = externalBasaltFraction >= 0.0
        ? externalBasaltFraction : mantleBasaltFraction(ctx.initialBasalt, ctx.interiorBasalt, ctx.mantlePotentialKelvin);
    const mantle::MantleWaterSliceLookup& waterLookup = externalWaterLookup ? *externalWaterLookup : localWaterLookup;

    MeltSupply riftRidge{};
    double riftRoofM = 0.0, ridgeDikeRoofM = 0.0;
    if (hasRidge) {
        constexpr double ThermalDiffusivity = petrology::SilicateConductivity / (petrology::MantleDensity * petrology::SilicateHeatCapacity);
        // Mesh-independent half-spreading speed from actual edge opening velocity jumps when
        // velocity is available (falling back to passive * sqrt(area) for standalone unit tests).
        double openingSpeedMPerYr = passive * std::sqrt(area);
        if (ctx.lid.velocity.size() == std::size_t(ctx.grid.cells)) {
            const auto& grid = ctx.grid;
            const geometry::Vec3 vi = ctx.lid.velocity[std::size_t(cell)];
            const geometry::Vec3 ci = grid.centre[std::size_t(cell)];
            double maxJump = 0.0;
            for (uint8_t k = 0; k < grid.degree[std::size_t(cell)]; ++k) {
                const int nb = grid.neighbors[std::size_t(cell)][k];
                // Exclude strongly converging trench neighbors so a subducting donor cannot collapse conductiveRoofM.
                if (double(ctx.lid.divergence[std::size_t(nb)]) < -0.25 * passive) continue;
                const geometry::Vec3 d = grid.centre[std::size_t(nb)] - ci;
                const double len = length(d);
                if (len > 0.0) {
                    const double jump = dot(ctx.lid.velocity[std::size_t(nb)] - vi, d) / len;
                    if (jump > maxJump) maxJump = jump;
                }
            }
            if (maxJump > 0.0) openingSpeedMPerYr = std::max(openingSpeedMPerYr, maxJump);
        }
        const double halfSpreadingMps = 0.5 * openingSpeedMPerYr / astronomy::JulianYear;
        const double conductiveRoofM = halfSpreadingMps > 0.0
            ? (2.0 * ThermalDiffusivity) / halfSpreadingMps
            : lid;
        // McKenzie & Bickle (1988), §4, credits/planet.md: axial decompression stops
        // at or below the base of the newly generated oceanic crust (self-consistent
        // Moho load z >= surfaceOverburdenM + meltColumnM, preventing thin-crust cells
        // from over-melting all the way to the seafloor).
        double axialRoofM = std::max(mohoDepthM, conductiveRoofM);
        if (axialRoofM < lid)
            axialRoofM = mantle::solveSelfConsistentMeltRoofM(ridgePotential, axialRoofM, lid, surfaceOverburdenM,
                                                              waterLookup, basaltFraction);
        // Passive mantle decompression cannot rise above the overlying crustal Moho load
        // (mohoDepthM; White & McKenzie 1989; McKenzie & Bickle 1988 §4) and necks smoothly from
        // intact lithosphere (lid) to the spreading axis (axialRoofM) as rift damage localizes
        // (Bown & White 1994; Montési & Behn 2007), preventing trace-damaged plates from melting as MORs.
        const double neckedRoofM = std::lerp(lid, std::min(lid, axialRoofM), riftShare);
        riftRoofM = std::max(mohoDepthM, neckedRoofM);
        // Above the axial magma lens, hydrothermal cooling maintains a brittle dike
        // lid at least CrustHydrationDepthM (~2 km; Alt et al. 1996) thick, thickening
        // with the mean axial conductive boundary layer (0.5 * conductiveRoofM) at slow
        // and ultraslow ridges (Bown & White 1994; Montési & Behn 2007).
        ridgeDikeRoofM = std::min(riftRoofM, std::max(petrology::CrustHydrationDepthM, 0.5 * conductiveRoofM));
        // A single Eulerian cell of area A holds one finite upper-mantle source column: newly opened
        // passive area within one melting step cannot exceed 100% of the cell's own area (McKenzie &
        // Bickle 1988; White & McKenzie 1989; Katz et al. 2003), preserving exact linearity for all
        // normal spreading rates (passive * dt <= 1) while bounding transient divergence spikes.
        const double passiveOpenArea = area * std::min(1.0, passive * dtYears) * (petrology::MantleDensity / petrology::BasaltDensity) * riftShare;
        riftRidge = decompressionSupply(passiveOpenArea, ridgePotential, surface, riftRoofM, 0.0, waterLookup, basaltFraction);
    }
    // McKenzie & Bickle (1988); White & McKenzie (1989): active plume decompression stops at
    // whichever is deeper — the conductive thermal lithosphere base or the overlying crustal Moho load —
    // preventing stationary plumes from decompressing mantle peridotite inside thickened basalt plateaus.
    const double plumeRoofM = std::max(lid, mohoDepthM);
    const auto plume = hasPlume
        ? decompressionSupply(sweptArea * buoyant, potential, surface, plumeRoofM, anomaly, waterLookup, basaltFraction) : MeltSupply{};
    // Corner flow in the sub-arc mantle wedge draws ambient asthenosphere from
    // the back-arc side rather than the cold deep-slab anomaly beneath the trench
    // (Syracuse et al. 2010; Grove et al. 2012).
    const double wedgePotential = std::max(potential, ctx.mantlePotentialKelvin);
    double wedgeThroughput = 0.0;
    const auto wedge = hasArc ? arcMelt(arc, wedgePotential, surface, lid, crustM, crustLoadKgM2,
                                        surfaceOverburdenPa, basaltFraction, wedgeThroughput) : ArcMelt{};
    const double wedgeSensible = petrology::SilicateHeatCapacity * std::max(0.0, wedge.potentialK - surface);
    const double wedgeHeat = petrology::BasaltDensity * wedge.volume * (petrology::SilicateFusionJkg + wedgeSensible);
    const double wedgeFraction = wedgeThroughput > 0.0 ? std::min(1.0, wedge.volume / wedgeThroughput) : 0.0;
    // Slab-derived H2O partitioned into primary hydrous arc basalt (Grove et al. 2012),
    // capped at the 4.2 wt% Almeev et al. (2007) calibration range for dike buoyancy/liquidus.
    constexpr double MaxArcWaterVolRatio = 0.042 * petrology::BasaltDensity / physics::LiquidEquivalentDensity;
    const double arcDissolvedWater = wedge.volume > 0.0
        ? std::min(arc.water * petrology::batchMeltWaterFraction(wedgeFraction), wedge.volume * MaxArcWaterVolRatio)
        : 0.0;
    return {.magma = {riftRidge.magma.volume + plume.magma.volume + wedge.volume,
                      riftRidge.magma.enthalpy + plume.magma.enthalpy + wedgeHeat},
            .arcVolume = wedge.volume,
            .waterSourceVolume = riftRidge.waterSourceVolume + plume.waterSourceVolume
                               + wedgeThroughput * petrology::batchMeltWaterFraction(wedgeFraction),
            .carbonSourceVolume = riftRidge.carbonSourceVolume + plume.carbonSourceVolume
                                + wedgeThroughput * petrology::batchMeltCarbonFraction(wedgeFraction),
            .buoyantVolume = plume.magma.volume,
            .buoyantEnthalpy = plume.magma.enthalpy,
            .buoyantWaterSource = plume.waterSourceVolume,
            .buoyantCarbonSource = plume.carbonSourceVolume,
            .ridgeOpenVolume = riftRidge.magma.volume,
            .ridgeOpenRoofM = riftRidge.magma.volume > 0.0 ? riftRoofM : 0.0,
            .ridgeDikeRoofM = riftRidge.magma.volume > 0.0 ? ridgeDikeRoofM : 0.0,
            .arcDissolvedWaterM3 = arcDissolvedWater,
            .plumeId = plumeHit.plumeId,
            .plumeExcessK = plumeHit.excessKelvin};
}

} // namespace derivean::magmatism
