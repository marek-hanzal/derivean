// Cohesive mantle decompression, plume excess-heat and hydrous arc-wedge melt supply (268 lines).
#include "sphere/fn/SphereMeltSupply.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "hydrology/constant/Water.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/constant/Mantle.hpp"
#include "sphere/fn/ArcPetrology.hpp"
#include "sphere/fn/ArcWedge.hpp"
#include "sphere/fn/CrustHydration.hpp"
#include "sphere/fn/MagmaticWater.hpp"
#include "sphere/fn/MantleMelting.hpp"
#include "sphere/fn/PlanetCarbon.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/SphereMantle.hpp"
#include "sphere/fn/SphereMarine.hpp"
#include "sphere/fn/SphereSurface.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

struct ArcMelt {
    double volume{};
    double potentialK{};
};

MeltSupply decompressionSupply(double sweptArea, double potentialKelvin, double surfaceKelvin,
                                double lidM, double plumeExcessK, const MantleWaterSliceLookup& water,
                                double basaltFraction) {
    if (sweptArea <= 0.0) return {};
    const bool active = plumeExcessK > 0.0;
    const auto column = decompressionMelting(potentialKelvin, lidM, active ? 1.0 : 0.0, water, basaltFraction);
    if (column.meltColumnM <= 0.0) return {};
    const double sensible = SilicateHeatCapacity * std::max(0.0, column.meltPotentialK - surfaceKelvin);
    const double magmaHeat = BasaltDensity * column.meltColumnM * (SilicateFusionJkg + sensible);
    if (active) {
        // Sleep (1990), Eqs. 4–5, credits/planet.md. The incoming hot
        // mantle flux carries its excess sensible heat over the ambient
        // adiabat. Bound the heat attributed to active magma by this flux.
        // One accepted share carries its rock and both incompatible tracers.
        const double excessHeat = BasaltDensity * column.sourceFluxDepthM * SilicateHeatCapacity * plumeExcessK;
        sweptArea *= std::min(1.0, excessHeat / magmaHeat);
    }
    const double volume = sweptArea * column.meltColumnM;
    return {.magma = {volume, sweptArea * magmaHeat},
            .waterSourceVolume = sweptArea * column.waterEquivalentColumnM,
            .carbonSourceVolume = sweptArea * column.carbonEquivalentColumnM};
}

ArcMelt arcMelt(ArcSupply arc, double potentialKelvin, double surfaceKelvin, double lidM,
                double crustM, double crustLoadKgM2, double surfaceOverburdenPa,
                double basaltFraction, double& wedgeVolumeOut) {
    wedgeVolumeOut = 0.0;
    if (arc.water <= 0.0) return {};
    const double waterMassKg = arc.water * LiquidEquivalentDensity;
    if (arc.sweptAreaM2 > 0.0 && arc.activeLengthMYears > 0.0) {
        // McKenzie (1969), England & Wilkins (2004), Cagnioncle et al. (2007), and
        // Wada & Wang (2009), credits/planet.md: analytic corner flow between the overriding
        // wedge roof and the descending slab sets reactive peridotite throughflow and core
        // thermal contrast. Cap the overriding thermal lid at the global 70 km slab-mantle
        // decoupling depth (Wada & Wang 2009 §4.1, 5.2) so deep cratonic keels inside a
        // coarse cell do not extinguish active continental (Andean) arcs, while thick crust
        // (>100 km) still closes the wedge aperture.
        const double roofM = std::max(std::min(lidM, ArcDecouplingDepthM), crustM);
        const double apertureM = ArcDepthM - roofM;
        if (apertureM <= 0.0) return {};
        const ArcCornerFlow flow = arcCornerFlow(apertureM, arc.sweptAreaM2, arc.activeLengthMYears);
        if (flow.solidM3 <= 0.0) return {};
        const double sourceKg = MantleDensity * flow.solidM3;
        const double coreDepthM = roofM + flow.coreDepthM;
        const double pressurePa = surfaceOverburdenPa
            + Gravity * (crustLoadKgM2 + MantleDensity * std::max(0.0, coreDepthM - crustM));
        const double adiabaticFactor = exact::exp(SilicateExpansion * Gravity * coreDepthM / SilicateHeatCapacity);
        const double coreAdiabatK = potentialKelvin * adiabaticFactor;
        const double kelvin = std::fma(flow.thermalShare, coreAdiabatK - surfaceKelvin, surfaceKelvin);
        const double waterFraction = waterMassKg / (sourceKg + waterMassKg);
        const double wedgeVolume = sourceKg / BasaltDensity;
        wedgeVolumeOut = wedgeVolume;
        return {wedgeVolume * hydrousMantleMeltEnhancement(pressurePa, kelvin, waterFraction, basaltFraction),
                kelvin / adiabaticFactor};
    }
    if (arc.basalt <= 0.0) return {};
    // Fallback for synthetic tests providing legacy ArcSupply{basalt, water} without sweptAreaM2.
    constexpr double WedgeCoreDepthM = 55'000.0;
    constexpr double pressure = MantleDensity * Gravity * WedgeCoreDepthM;
    static const double adiabaticFactor = exact::exp(SilicateExpansion * Gravity * WedgeCoreDepthM / SilicateHeatCapacity);
    const double wedgeAdiabatK = potentialKelvin * adiabaticFactor;
    const double conductK = std::fma(std::min(1.0, WedgeCoreDepthM / lidM), wedgeAdiabatK - surfaceKelvin, surfaceKelvin);
    const double cornerFlowShare = std::clamp((140'000.0 - lidM) / 80'000.0, 0.0, 1.0);
    const double targetK = std::max(conductK, 0.99 * wedgeAdiabatK);
    const double kelvin = std::fma(cornerFlowShare, targetK - conductK, conductK);
    constexpr double TargetWedgeWaterFraction = 0.0018;
    const double fluidFluxedVolume = waterMassKg / (BasaltDensity * TargetWedgeWaterFraction);
    const double wedgeVolume = std::min(10.0 * arc.basalt, fluidFluxedVolume);
    if (wedgeVolume <= 0.0) return {};
    wedgeVolumeOut = wedgeVolume;
    const double waterFraction = waterMassKg / (wedgeVolume * BasaltDensity);
    return {wedgeVolume * hydrousMantleMeltEnhancement(pressure, kelvin, waterFraction, basaltFraction),
            kelvin / adiabaticFactor};
}

} // namespace

double mantleBasaltFraction(const SpherePlanet& planet) {
    // Secular whole-mantle MORB depletion (Nakagawa et al. 2012 Table 1; Nielsen & Hopper 2004;
    // Xie & Tackley 2004; Dziewonski & Anderson 1981 PREM, credits/planet.md): compare extracted
    // crustal/slab basalt mass against the whole solid mantle (~4.01e24 kg) rather than the
    // smaller upper-mantle ledger cap, with a smooth reserve taper over the final 10% of stock.
    if (!(planet.ledger.initialBasalt > 0.0)) return PrimordialBasaltFraction;
    const double extractedBasalt = std::max(0.0, planet.ledger.initialBasalt - planet.ledger.interiorBasalt);
    const double solidMantleMass = mantleSolidMassKgM2(planet.state.mantlePotentialKelvin)
        * 4.0 * std::numbers::pi * PlanetRadius * PlanetRadius;
    const double physFraction = solidMantleMass > 0.0
        ? std::max(0.0, PrimordialBasaltFraction - (extractedBasalt * BasaltDensity) / solidMantleMass)
        : PrimordialBasaltFraction;
    const double reserveScale = std::clamp(planet.ledger.interiorBasalt / (0.10 * planet.ledger.initialBasalt), 0.0, 1.0);
    return physFraction * reserveScale;
}

MeltSupply mantleMeltSupply(const SpherePlanet& planet, int cell, ArcSupply arc, double dtYears,
                            const MantleWaterSliceLookup* externalWaterLookup,
                            double externalBasaltFraction) {
    const double lid = planet.solidLid[cell];
    if (!(lid > 0.0) || !(dtYears > 0.0)) return {};
    const auto& mantle = planet.mantle;
    const auto& sample = (*planet.mantleCellSamples)[cell];
    const double mantleDivergence = interpolateMantle(sample, mantle.divergence);
    // Passive ridge decompression is driven directly by lithospheric separation
    // (McKenzie & Bickle 1988, credits/planet.md). Continuity requires asthenosphere
    // to rise to fill the opening gap even if deep mantle flow is neutral.
    const double lidRate = planet.divergence[cell];
    const double opening = std::max(0.0, lidRate);
    const double passive = opening;
    // Active plume ascent beneath a non-opening lid requires a genuine hot
    // thermal plume anomaly (> MantlePlumeExcessK above ambient upper-mantle convection;
    // Davies 1988; Sleep 1990; Crisp 1984; Herzberg et al. 2007, credits/planet.md).
    const double anomaly = interpolateMantle(sample, mantle.temp);
    const double plumeFocus = std::clamp((anomaly - MantlePlumeExcessK) / 100.0, 0.0, 1.0);
    const double buoyant = std::max(0.0, mantleDivergence - opening) * plumeFocus;
    if (passive <= 0.0 && buoyant <= 0.0 && arc.water <= 0.0) return {};
    const double potential = planet.state.mantlePotentialKelvin + anomaly;
    // Passive mid-ocean ridges sample ambient upper asthenosphere (Dalton et al. 2014;
    // ~±40 K spread around ambient Tp), whereas active mantle plumes carry the full
    // deep thermal excess (Sleep 1990).
    const double ridgePotential = planet.state.mantlePotentialKelvin + 0.25 * anomaly;
    const double surface = planet.surfaceKelvin + planet.state.surfaceThermalResponse * anomaly;
    // Radial source volumes are in metres per unit divergence. Convert the
    // mass through each source column to basalt-equivalent volume.
    const double area = planet.grid->area[cell];
    const double sweptArea = area * dtYears * (MantleDensity / BasaltDensity);
    const double felsicM = planet.felsic[cell] / area;
    const double basaltM = planet.basalt[cell] / area;
    const double sedM = sedimentVolume(planet, size_t(cell)) / area;
    const double crustM = felsicM + basaltM + sedM;
    const double crustLoadKgM2 = felsicM * FelsicDensity + basaltM * BasaltDensity + sedM * SedimentDensity;
    const double surfaceOverburdenPa = sphereSurfaceOverburden(planet, size_t(cell));
    const double surfaceOverburdenM = surfaceOverburdenPa / (Gravity * MantleDensity);
    const double mohoDepthM = surfaceOverburdenM + crustLoadKgM2 / MantleDensity;
    // Localized plate-boundary rifting (damage) opens a spreading or continental-rift
    // strip where passive upwelling competes with downward thermal conduction and actual
    // crustal Moho load (White & McKenzie 1989; Bown & White 1994; Montési & Behn 2007).
    // Intact unfailed plates (damage == 0) do not generate mid-ocean ridge decompression
    // magma from elastic/viscous interior divergence noise (Hirschmann 2010).
    const double riftShare = planet.tectonics.damage.empty()
        ? 1.0 : std::clamp(double(planet.tectonics.damage[cell]), 0.0, 1.0);
    constexpr double ThermalDiffusivity = SilicateConductivity / (MantleDensity * SilicateHeatCapacity);
    // Mesh-independent half-spreading speed from actual edge opening velocity jumps when
    // velocity is available (falling back to passive * sqrt(area) for standalone unit tests).
    double openingSpeedMPerYr = passive * std::sqrt(area);
    if (passive > 0.0 && planet.velocity.size() == size_t(planet.grid->cells)) {
        const auto& grid = *planet.grid;
        const Vec3 vi = planet.velocity[size_t(cell)];
        const Vec3 ci = grid.centre[size_t(cell)];
        double maxJump = 0.0;
        for (uint8_t k = 0; k < grid.degree[size_t(cell)]; ++k) {
            const int nb = grid.neighbors[size_t(cell)][k];
            const Vec3 d = grid.centre[size_t(nb)] - ci;
            const double len = length(d);
            if (len > 0.0) {
                const double jump = dot(planet.velocity[size_t(nb)] - vi, d) / len;
                if (jump > maxJump) maxJump = jump;
            }
        }
        if (maxJump > 0.0) openingSpeedMPerYr = std::max(openingSpeedMPerYr, maxJump);
    }
    const double halfSpreadingMps = 0.5 * openingSpeedMPerYr / JulianYear;
    const double conductiveRoofM = halfSpreadingMps > 0.0
        ? (2.0 * ThermalDiffusivity) / halfSpreadingMps
        : lid;
    // McKenzie & Bickle (1988), §4, credits/planet.md: axial decompression stops
    // at or below the base of the newly generated oceanic crust (self-consistent
    // Moho load z >= surfaceOverburdenM + meltColumnM, preventing thin-crust cells
    // from over-melting all the way to the seafloor).
    MantleWaterSliceLookup localWaterLookup;
    if (!externalWaterLookup) {
        const double solidMantleMass = mantleSolidMassKgM2(planet.state.mantlePotentialKelvin)
            * 4.0 * std::numbers::pi * PlanetRadius * PlanetRadius;
        const double mantleWaterFraction = solidMantleMass > 0.0
            ? std::clamp(planet.ledger.trappedWater * LiquidEquivalentDensity / solidMantleMass, 0.0, 0.05)
            : 0.0;
        localWaterLookup = prepareMantleWaterLookup(mantleWaterFraction);
    }
    const double basaltFraction = externalBasaltFraction >= 0.0
        ? externalBasaltFraction : mantleBasaltFraction(planet);
    const MantleWaterSliceLookup& waterLookup = externalWaterLookup ? *externalWaterLookup : localWaterLookup;
    double axialRoofM = std::max(mohoDepthM, conductiveRoofM);
    if (riftShare > 0.0 && passive > 0.0 && axialRoofM < lid)
        axialRoofM = solveSelfConsistentMeltRoofM(ridgePotential, axialRoofM, lid, surfaceOverburdenM,
                                                  waterLookup, basaltFraction);
    const double riftRoofM = std::min(lid, axialRoofM);
    // Above the axial magma lens, hydrothermal cooling maintains a brittle dike
    // lid at least CrustHydrationDepthM (~2 km; Alt et al. 1996) thick, thickening
    // with the mean axial conductive boundary layer (0.5 * conductiveRoofM) at slow
    // and ultraslow ridges (Bown & White 1994; Montési & Behn 2007).
    const double ridgeDikeRoofM = std::min(riftRoofM, std::max(CrustHydrationDepthM, 0.5 * conductiveRoofM));
    const auto riftRidge = riftShare > 0.0
        ? decompressionSupply(sweptArea * passive * riftShare, ridgePotential, surface, riftRoofM, 0.0, waterLookup, basaltFraction)
        : MeltSupply{};
    const auto plume = (buoyant > 0.0 && anomaly > 0.0)
        ? decompressionSupply(sweptArea * buoyant, potential, surface, lid, anomaly, waterLookup, basaltFraction) : MeltSupply{};
    // Corner flow in the sub-arc mantle wedge draws ambient asthenosphere from
    // the back-arc side rather than the cold deep-slab anomaly beneath the trench
    // (Syracuse et al. 2010; Grove et al. 2012).
    const double wedgePotential = std::max(potential, planet.state.mantlePotentialKelvin);
    double wedgeThroughput = 0.0;
    const auto wedge = arcMelt(arc, wedgePotential, surface, lid, crustM, crustLoadKgM2,
                               surfaceOverburdenPa, basaltFraction, wedgeThroughput);
    const double wedgeSensible = SilicateHeatCapacity * std::max(0.0, wedge.potentialK - surface);
    const double wedgeHeat = BasaltDensity * wedge.volume * (SilicateFusionJkg + wedgeSensible);
    const double wedgeFraction = wedgeThroughput > 0.0 ? std::min(1.0, wedge.volume / wedgeThroughput) : 0.0;
    // Slab-derived H2O partitioned into primary hydrous arc basalt (Grove et al. 2012),
    // capped at the 4.2 wt% Almeev et al. (2007) calibration range for dike buoyancy/liquidus.
    constexpr double MaxArcWaterVolRatio = 0.042 * BasaltDensity / LiquidEquivalentDensity;
    const double arcDissolvedWater = wedge.volume > 0.0
        ? std::min(arc.water * batchMeltWaterFraction(wedgeFraction), wedge.volume * MaxArcWaterVolRatio)
        : 0.0;
    return {.magma = {riftRidge.magma.volume + plume.magma.volume + wedge.volume,
                      riftRidge.magma.enthalpy + plume.magma.enthalpy + wedgeHeat},
            .arcVolume = wedge.volume,
            .waterSourceVolume = riftRidge.waterSourceVolume + plume.waterSourceVolume
                               + wedgeThroughput * batchMeltWaterFraction(wedgeFraction),
            .carbonSourceVolume = riftRidge.carbonSourceVolume + plume.carbonSourceVolume
                                + wedgeThroughput * batchMeltCarbonFraction(wedgeFraction),
            .buoyantVolume = plume.magma.volume,
            .buoyantEnthalpy = plume.magma.enthalpy,
            .buoyantWaterSource = plume.waterSourceVolume,
            .buoyantCarbonSource = plume.carbonSourceVolume,
            .ridgeOpenVolume = riftRidge.magma.volume,
            .ridgeOpenRoofM = riftRidge.magma.volume > 0.0 ? riftRoofM : 0.0,
            .ridgeDikeRoofM = riftRidge.magma.volume > 0.0 ? ridgeDikeRoofM : 0.0,
            .arcDissolvedWaterM3 = arcDissolvedWater};
}

} // namespace derivean::sim
