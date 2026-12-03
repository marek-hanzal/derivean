// Cohesive mantle decompression, plume excess-heat and hydrous arc-wedge melt supply (275 lines).
#include "sphere/fn/SphereMeltSupply.hpp"

#include "mantle/fn/SilicateThermal.hpp"
#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "mantle/constant/Mantle.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/fn/ArcPetrology.hpp"
#include "petrology/fn/ArcWedge.hpp"
#include "petrology/fn/BasaltCarbonSolubility.hpp"
#include "petrology/fn/CrustHydration.hpp"
#include "petrology/fn/MagmaticWater.hpp"
#include "mantle/fn/Mantle.hpp"
#include "mantle/fn/MantleMelting.hpp"
#include "ocean/fn/Marine.hpp"
#include "isostasy/fn/SurfaceCut.hpp"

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
                                double lidM, double plumeExcessK, const mantle::MantleWaterSliceLookup& water,
                                double basaltFraction) {
    if (sweptArea <= 0.0) return {};
    const bool active = plumeExcessK > 0.0;
    const auto column = mantle::decompressionMelting(potentialKelvin, lidM, active ? 1.0 : 0.0, water, basaltFraction);
    if (column.meltColumnM <= 0.0) return {};
    const double sensible = mantle::SilicateHeatCapacity * std::max(0.0, column.meltPotentialK - surfaceKelvin);
    const double magmaHeat = petrology::BasaltDensity * column.meltColumnM * (mantle::SilicateFusionJkg + sensible);
    if (active) {
        // Sleep (1990), Eqs. 4–5, credits/planet.md. The incoming hot
        // mantle flux carries its excess sensible heat over the ambient
        // adiabat. Bound the heat attributed to active magma by this flux.
        // One accepted share carries its rock and both incompatible tracers.
        const double excessHeat = petrology::BasaltDensity * column.sourceFluxDepthM * mantle::SilicateHeatCapacity * plumeExcessK;
        sweptArea *= std::min(1.0, excessHeat / magmaHeat);
    }
    const double volume = sweptArea * column.meltColumnM;
    return {.magma = {volume, sweptArea * magmaHeat},
            .waterSourceVolume = sweptArea * column.waterEquivalentColumnM,
            .carbonSourceVolume = sweptArea * column.carbonEquivalentColumnM};
}

ArcMelt arcMelt(tectonics::ArcSupply arc, double potentialKelvin, double surfaceKelvin, double lidM,
                double crustM, double crustLoadKgM2, double surfaceOverburdenPa,
                double basaltFraction, double& wedgeVolumeOut) {
    wedgeVolumeOut = 0.0;
    if (arc.water <= 0.0) return {};
    const double waterMassKg = arc.water * physics::LiquidEquivalentDensity;
    if (arc.sweptAreaM2 > 0.0 && arc.activeLengthMYears > 0.0) {
        // McKenzie (1969), England & Wilkins (2004), Cagnioncle et al. (2007), and
        // Wada & Wang (2009), credits/planet.md: analytic corner flow between the overriding
        // wedge roof and the descending slab sets reactive peridotite throughflow and core
        // thermal contrast. Cap the overriding thermal lid at the global 70 km slab-mantle
        // decoupling depth (Wada & Wang 2009 §4.1, 5.2) so deep cratonic keels inside a
        // coarse cell do not extinguish active continental (Andean) arcs, while thick crust
        // (>100 km) still closes the wedge aperture.
        const double roofM = std::max(std::min(lidM, petrology::ArcDecouplingDepthM), crustM);
        const double apertureM = petrology::ArcDepthM - roofM;
        if (apertureM <= 0.0) return {};
        const petrology::ArcCornerFlow flow = petrology::arcCornerFlow(apertureM, arc.sweptAreaM2, arc.activeLengthMYears);
        if (flow.solidM3 <= 0.0) return {};
        const double sourceKg = mantle::MantleDensity * flow.solidM3;
        const double coreDepthM = roofM + flow.coreDepthM;
        const double pressurePa = surfaceOverburdenPa
            + physics::Gravity * (crustLoadKgM2 + mantle::MantleDensity * std::max(0.0, coreDepthM - crustM));
        const double adiabaticFactor = core::exact::exp(mantle::SilicateExpansion * physics::Gravity * coreDepthM / mantle::SilicateHeatCapacity);
        const double coreAdiabatK = potentialKelvin * adiabaticFactor;
        const double kelvin = std::fma(flow.thermalShare, coreAdiabatK - surfaceKelvin, surfaceKelvin);
        const double waterFraction = waterMassKg / (sourceKg + waterMassKg);
        const double wedgeVolume = sourceKg / petrology::BasaltDensity;
        wedgeVolumeOut = wedgeVolume;
        return {wedgeVolume * petrology::hydrousMantleMeltEnhancement(pressurePa, kelvin, waterFraction, basaltFraction),
                kelvin / adiabaticFactor};
    }
    if (arc.basalt <= 0.0) return {};
    // Fallback for synthetic tests providing legacy ArcSupply{basalt, water} without sweptAreaM2:
    // use the same Crust.hpp arc geometry (ArcDepthM, ArcDecouplingDepthM, ArcSourceDepthM;
    // Syracuse & Abers 2006; Wada & Wang 2009) and standard oceanic basalt crust thickness (7.1 km;
    // White, McKenzie & O'Nions 1992) to derive swept slab area and reactive mantle-wedge volume.
    constexpr double StandardOceanicCrustM = 7'100.0;
    const double roofM = std::max(std::min(lidM, petrology::ArcDecouplingDepthM), crustM);
    const double apertureM = petrology::ArcDepthM - roofM;
    if (apertureM <= 0.0) return {};
    const double coreDepthM = std::max(petrology::ArcSourceDepthM, roofM + 0.5 * apertureM);
    const double pressurePa = surfaceOverburdenPa
        + physics::Gravity * (crustLoadKgM2 + mantle::MantleDensity * std::max(0.0, coreDepthM - crustM));
    const double adiabaticFactor = core::exact::exp(mantle::SilicateExpansion * physics::Gravity * coreDepthM / mantle::SilicateHeatCapacity);
    const double kelvin = potentialKelvin * adiabaticFactor;
    const double sweptAreaM2 = arc.basalt / StandardOceanicCrustM;
    const double sourceKg = mantle::MantleDensity * sweptAreaM2 * apertureM;
    if (sourceKg <= 0.0) return {};
    const double wedgeVolume = sourceKg / petrology::BasaltDensity;
    wedgeVolumeOut = wedgeVolume;
    const double waterFraction = waterMassKg / (sourceKg + waterMassKg);
    return {wedgeVolume * petrology::hydrousMantleMeltEnhancement(pressurePa, kelvin, waterFraction, basaltFraction),
            kelvin / adiabaticFactor};
}

} // namespace

double mantleBasaltFraction(const planet::Planet& planet) {
    // Secular whole-mantle MORB depletion (Nakagawa et al. 2012 Table 1; Nielsen & Hopper 2004;
    // Xie & Tackley 2004; Dziewonski & Anderson 1981 PREM, credits/planet.md): compare extracted
    // crustal/slab basalt mass directly against the whole solid mantle (~4.01e24 kg).
    if (!(planet.ledger.initialBasalt > 0.0)) return petrology::PrimordialBasaltFraction;
    if (!(planet.ledger.interiorBasalt > 0.0)) return 0.0;
    const double extractedBasalt = std::max(0.0, planet.ledger.initialBasalt - planet.ledger.interiorBasalt);
    const double solidMantleMass = mantle::mantleSolidMassKgM2(planet.state.mantlePotentialKelvin)
        * 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
    return solidMantleMass > 0.0
        ? std::max(0.0, petrology::PrimordialBasaltFraction - (extractedBasalt * petrology::BasaltDensity) / solidMantleMass)
        : petrology::PrimordialBasaltFraction;
}

MeltSupply mantleMeltSupply(const planet::Planet& planet, int cell, tectonics::ArcSupply arc, double dtYears,
                            const mantle::MantleWaterSliceLookup* externalWaterLookup,
                            double externalBasaltFraction) {
    const double lid = planet.lid.solidLid[cell];
    if (!(lid > 0.0) || !(dtYears > 0.0)) return {};
    const auto& mantle = planet.mantle;
    const auto& sample = (*planet.mantleCellSamples)[cell];
    const double mantleDivergence = mantle::interpolateMantle(sample, mantle.divergence);
    // Passive ridge decompression is driven directly by lithospheric separation
    // (McKenzie & Bickle 1988, credits/planet.md). Continuity requires asthenosphere
    // to rise to fill the opening gap even if deep mantle flow is neutral.
    const double lidRate = planet.lid.divergence[cell];
    const double opening = std::max(0.0, lidRate);
    const double passive = opening;
    // Exact adiabatic solidus-crossing decompression (Katz et al. 2003; White & McKenzie 1989;
    // Sleep 1990 Eqs. 1 & 4–5; Richards et al. 1989; Campbell & Griffiths 1990): combine broad
    // convective mantle anomaly with any focused discrete deep-mantle plume conduit beneath this
    // cell without double-counting overlapping thermal excess or upwelling divergence.
    const double bgAnomaly = mantle::interpolateMantle(sample, mantle.temp);
    const mantle::PlumeSample plumeHit = mantle::samplePlumeAt(mantle, planet.grid->centre[size_t(cell)]);
    const double anomaly = std::max(bgAnomaly, plumeHit.excessKelvin);
    const double bgBuoyant = bgAnomaly > 0.0 ? std::max(0.0, mantleDivergence - opening) : 0.0;
    const double buoyant = std::max(bgBuoyant, plumeHit.upwellingRatePerYr);
    if (passive <= 0.0 && buoyant <= 0.0 && arc.water <= 0.0) return {};
    const double potential = planet.state.mantlePotentialKelvin + anomaly;
    const double ridgePotential = potential;
    const double surface = planet.climate.surfaceKelvin + planet.state.surfaceThermalResponse * bgAnomaly;
    // Radial source volumes are in metres per unit divergence. Convert the
    // mass through each source column to basalt-equivalent volume.
    const double area = planet.grid->area[cell];
    const double sweptArea = area * dtYears * (mantle::MantleDensity / petrology::BasaltDensity);
    const double felsicM = planet.crust.felsic[cell] / area;
    const double basaltM = planet.crust.basalt[cell] / area;
    const double sedM = isostasy::sedimentVolume(planet, size_t(cell)) / area;
    const double crustM = felsicM + basaltM + sedM;
    const double crustLoadKgM2 = felsicM * petrology::FelsicDensity + basaltM * petrology::BasaltDensity + sedM * petrology::SedimentDensity;
    const double surfaceOverburdenPa = ocean::surfaceOverburden(planet, size_t(cell));
    const double surfaceOverburdenM = surfaceOverburdenPa / (physics::Gravity * mantle::MantleDensity);
    const double mohoDepthM = surfaceOverburdenM + crustLoadKgM2 / mantle::MantleDensity;
    // Localized plate-boundary rifting (damage) opens a spreading or continental-rift
    // strip where passive upwelling competes with downward thermal conduction and actual
    // crustal Moho load (White & McKenzie 1989; Bown & White 1994; Montési & Behn 2007).
    // Intact unfailed plates (damage == 0) do not generate mid-ocean ridge decompression
    // magma from elastic/viscous interior divergence noise (Hirschmann 2010).
    const double riftShare = planet.tectonics.damage.empty()
        ? 1.0 : std::clamp(double(planet.tectonics.damage[cell]), 0.0, 1.0);
    constexpr double ThermalDiffusivity = mantle::SilicateConductivity / (mantle::MantleDensity * mantle::SilicateHeatCapacity);
    // Mesh-independent half-spreading speed from actual edge opening velocity jumps when
    // velocity is available (falling back to passive * sqrt(area) for standalone unit tests).
    double openingSpeedMPerYr = passive * std::sqrt(area);
    if (passive > 0.0 && planet.lid.velocity.size() == size_t(planet.grid->cells)) {
        const auto& grid = *planet.grid;
        const geometry::Vec3 vi = planet.lid.velocity[size_t(cell)];
        const geometry::Vec3 ci = grid.centre[size_t(cell)];
        double maxJump = 0.0;
        for (uint8_t k = 0; k < grid.degree[size_t(cell)]; ++k) {
            const int nb = grid.neighbors[size_t(cell)][k];
            const geometry::Vec3 d = grid.centre[size_t(nb)] - ci;
            const double len = length(d);
            if (len > 0.0) {
                const double jump = dot(planet.lid.velocity[size_t(nb)] - vi, d) / len;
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
    mantle::MantleWaterSliceLookup localWaterLookup;
    if (!externalWaterLookup) {
        const double solidMantleMass = mantle::mantleSolidMassKgM2(planet.state.mantlePotentialKelvin)
            * 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
        const double mantleWaterFraction = solidMantleMass > 0.0
            ? std::clamp(planet.ledger.trappedWater * physics::LiquidEquivalentDensity / solidMantleMass, 0.0, 0.05)
            : 0.0;
        localWaterLookup = mantle::prepareMantleWaterLookup(mantleWaterFraction);
    }
    const double basaltFraction = externalBasaltFraction >= 0.0
        ? externalBasaltFraction : mantleBasaltFraction(planet);
    const mantle::MantleWaterSliceLookup& waterLookup = externalWaterLookup ? *externalWaterLookup : localWaterLookup;
    double axialRoofM = std::max(mohoDepthM, conductiveRoofM);
    if (riftShare > 0.0 && passive > 0.0 && axialRoofM < lid)
        axialRoofM = mantle::solveSelfConsistentMeltRoofM(ridgePotential, axialRoofM, lid, surfaceOverburdenM,
                                                          waterLookup, basaltFraction);
    // Passive mantle decompression can never rise above the actual overlying crustal Moho load
    // (mohoDepthM, matching plumeRoofM; White & McKenzie 1989; McKenzie & Bickle 1988 §4), even
    // when a transient near-zero residual solidLid sits beneath pre-existing crust.
    const double riftRoofM = std::max(mohoDepthM, std::min(lid, axialRoofM));
    // Above the axial magma lens, hydrothermal cooling maintains a brittle dike
    // lid at least CrustHydrationDepthM (~2 km; Alt et al. 1996) thick, thickening
    // with the mean axial conductive boundary layer (0.5 * conductiveRoofM) at slow
    // and ultraslow ridges (Bown & White 1994; Montési & Behn 2007).
    const double ridgeDikeRoofM = std::min(riftRoofM, std::max(petrology::CrustHydrationDepthM, 0.5 * conductiveRoofM));
    // A single Eulerian cell of area A holds one finite upper-mantle source column: newly opened
    // passive area within one melting step cannot exceed 100% of the cell's own area (McKenzie &
    // Bickle 1988; White & McKenzie 1989; Katz et al. 2003), preserving exact linearity for all
    // normal spreading rates (passive * dt <= 1) while bounding transient divergence spikes.
    const double passiveOpenArea = area * std::min(1.0, passive * dtYears) * (mantle::MantleDensity / petrology::BasaltDensity) * riftShare;
    const auto riftRidge = riftShare > 0.0
        ? decompressionSupply(passiveOpenArea, ridgePotential, surface, riftRoofM, 0.0, waterLookup, basaltFraction)
        : MeltSupply{};
    // McKenzie & Bickle (1988); White & McKenzie (1989): active plume decompression stops at
    // whichever is deeper — the conductive thermal lithosphere base or the overlying crustal Moho load —
    // preventing stationary plumes from decompressing mantle peridotite inside thickened basalt plateaus.
    const double plumeRoofM = std::max(lid, mohoDepthM);
    const auto plume = (buoyant > 0.0 && anomaly > 0.0)
        ? decompressionSupply(sweptArea * buoyant, potential, surface, plumeRoofM, anomaly, waterLookup, basaltFraction) : MeltSupply{};
    // Corner flow in the sub-arc mantle wedge draws ambient asthenosphere from
    // the back-arc side rather than the cold deep-slab anomaly beneath the trench
    // (Syracuse et al. 2010; Grove et al. 2012).
    const double wedgePotential = std::max(potential, planet.state.mantlePotentialKelvin);
    double wedgeThroughput = 0.0;
    const auto wedge = arcMelt(arc, wedgePotential, surface, lid, crustM, crustLoadKgM2,
                               surfaceOverburdenPa, basaltFraction, wedgeThroughput);
    const double wedgeSensible = mantle::SilicateHeatCapacity * std::max(0.0, wedge.potentialK - surface);
    const double wedgeHeat = petrology::BasaltDensity * wedge.volume * (mantle::SilicateFusionJkg + wedgeSensible);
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
            .arcDissolvedWaterM3 = arcDissolvedWater};
}

} // namespace derivean::sim
