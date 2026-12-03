// Cohesive lithospheric column load, Airy buoyancy, GPE and subduction sinking package (338 lines).
#include "sphere/fn/SphereColumnLoad.hpp"

#include "mantle/constant/Mantle.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/fn/CrustHydration.hpp"
#include "petrology/fn/MaficReaction.hpp"
#include "sphere/fn/SphereLid.hpp"
#include "mantle/fn/Mantle.hpp"
#include "ocean/fn/Marine.hpp"
#include "planet/type/Planet.hpp"
#include "isostasy/fn/SurfaceCut.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::sim {
namespace {

double basaltHydratedFraction(const planet::Planet& planet, std::size_t cell,
                              double basaltVolM3, bool& shallowHydration) {
    shallowHydration = false;
    if (planet.crust.alteredCrust.empty() || !(basaltVolM3 > 0.0)) return 0.0;
    const auto& alt = planet.crust.alteredCrust[cell];
    const double waterVol = alt.shallowWater + alt.buriedWater;
    if (!(waterVol > 0.0)) return 0.0;
    shallowHydration = alt.shallowWater > alt.buriedWater;
    // Grain-boundary metamorphic fluid catalyzes gabbro -> eclogite transformation once bulk
    // bound water reaches ~0.15 wt% (EclogiteCatalyticWaterFraction in MaficReaction.hpp;
    // Austrheim 1987; Rubie 1990; Ahrens & Schubert 1975, credits/planet.md).
    const double satMassKg = basaltVolM3 * petrology::BasaltDensity * petrology::EclogiteCatalyticWaterFraction;
    return satMassKg > 0.0 ? std::clamp((waterVol * physics::LiquidEquivalentDensity) / satMassKg, 0.0, 1.0) : 0.0;
}

// Perple_X MORB gabbro -> garnet granulite -> eclogite P-T densification (Davies et al. 2024;
// Morgan et al. 2025; Petersen et al. 2021; Ahrens & Schubert 1975; Green & Ringwood 1967;
// Ito & Kennedy 1971; Jull & Kelemen 2001, credits/planet.md): shares maficEffectiveDensityKgM3
// with SphereCrust.cpp so column density and foundering buoyancy stay strictly identical.
double buriedBasaltDensity(double midPressurePa, double midKelvin,
                           double hydratedFraction, bool shallowHydration) {
    return petrology::maficEffectiveDensityKgM3(midPressurePa, midKelvin, hydratedFraction, shallowHydration);
}

} // namespace

// Cloos (1993) Fig. 6 & Table 1 collisional-jam buoyancy balance against a mature
// oceanic plate (H_eq = 95 km, Stein & Stein 1992; h_bas = 7.1 km, White et al. 1992):
// juvenile arcs thinner than h_crit (~14.3 km today) scrape/accrete their felsic cover
// onto the overriding plate while their mafic basement subducts; thicker continental
// crust jams subduction cleanly without false-triggering on thin Archean lids.
double continentalJamThicknessM(double contrastK) {
    constexpr double RefOceanLidM = 95'000.0;
    constexpr double RefOceanBasaltM = 7'100.0;
    constexpr double RefOceanRootM = RefOceanLidM - RefOceanBasaltM;
    const double refThermalExcess = 0.5 * mantle::MantleDensity * petrology::LithosphereExpansion
        * std::max(0.0, contrastK) * (RefOceanRootM / RefOceanLidM) * RefOceanRootM;
    const double refEclogiteExcess = RefOceanBasaltM * (petrology::ResidualDensity - mantle::MantleDensity);
    return (refThermalExcess + refEclogiteExcess) / (mantle::MantleDensity - petrology::FelsicDensity);
}

double cratonShareAt(const planet::Planet& planet, std::size_t cell) {
    if (cell >= planet.crust.cratonKeel.size()) return 0.0;
    return std::clamp(double(planet.crust.cratonKeel[cell]), 0.0, 1.0);
}

double crustalRadiogenicProductionWm3(double radScale, double cratonShare) {
    // Jaupart & Mareschal (2015), Table 4 (credits/planet.md): bulk Archean cratonic shield
    // radiogenic heat production (0.42 uW/m³) vs non-cratonic continental crust (1.05 uW/m³).
    constexpr double ArcheanCratonRadiogenicWm3 = 0.42e-6;
    const double share = std::clamp(cratonShare, 0.0, 1.0);
    const double cratonRatio = ArcheanCratonRadiogenicWm3 / petrology::CrustalRadiogenicProductionWm3;
    return petrology::CrustalRadiogenicProductionWm3 * radScale * std::fma(share, cratonRatio - 1.0, 1.0);
}

double conductiveGeothermAt(double depthM, double lidM, double felsicM,
                            double surfaceK, double lidBaseK, double radProdWm3) {
    if (!(lidM > 0.0) || depthM >= lidM || !(lidBaseK > surfaceK)) return lidBaseK;
    if (!(depthM > 0.0)) return surfaceK;
    const double spanK = lidBaseK - surfaceK;
    if (!(felsicM > 0.0)) return std::fma(depthM / lidM, spanK, surfaceK);
    // Exact 1-D steady two-layer conduction (-k_f T'' = A on [0, h], -k_m T'' = 0 on [h, L];
    // Jaupart & Mareschal 2015, credits/planet.md) bounded above by the mantle adiabat lidBaseK.
    const double h = std::min(felsicM, lidM);
    const double rF = h / petrology::FelsicConductivity;
    const double rM = (lidM - h) / mantle::SilicateConductivity;
    const double rTot = rF + rM;
    const double radDeltaK = (radProdWm3 * h * h) / (2.0 * petrology::FelsicConductivity);
    if (depthM <= h) {
        const double qM = (spanK - radDeltaK) / rTot;
        const double t = surfaceK + (qM * depthM + radProdWm3 * (h * depthM - 0.5 * depthM * depthM)) / petrology::FelsicConductivity;
        return std::clamp(t, surfaceK, lidBaseK);
    }
    const double interfaceK = std::clamp(surfaceK + spanK * (rF / rTot) + radDeltaK * (rM / rTot),
                                         surfaceK, lidBaseK);
    const double share = (depthM - h) / (lidM - h);
    return std::fma(share, lidBaseK - interfaceK, interfaceK);
}

double crustalIsothermDepthM(double targetK, double lidM, double felsicM,
                             double surfaceK, double lidBaseK, double radProdWm3) {
    if (!(lidM > 0.0) || !(lidBaseK > surfaceK) || !(targetK > surfaceK)
        || !std::isfinite(felsicM) || !std::isfinite(radProdWm3)) return 0.0;
    if (targetK > lidBaseK) return lidM;
    const double h = std::min(std::max(0.0, felsicM), lidM);
    if (!(h > 0.0)) return lidM * std::clamp((targetK - surfaceK) / (lidBaseK - surfaceK), 0.0, 1.0);
    const double spanK = lidBaseK - surfaceK;
    const double rF = h / petrology::FelsicConductivity;
    const double rM = (lidM - h) / mantle::SilicateConductivity;
    const double rTot = rF + rM;
    const double radDeltaK = (radProdWm3 * h * h) / (2.0 * petrology::FelsicConductivity);
    const double qM = (spanK - radDeltaK) / rTot;
    const double b = qM + radProdWm3 * h;
    const double rhs = petrology::FelsicConductivity * (targetK - surfaceK);
    if (b > 0.0) {
        const double disc = b * b - 2.0 * radProdWm3 * rhs;
        if (disc >= 0.0) {
            const double z = (2.0 * rhs) / (b + std::sqrt(disc));
            if (z <= h) return std::max(0.0, z);
        }
    }
    const double interfaceK = std::clamp(surfaceK + spanK * (rF / rTot) + radDeltaK * (rM / rTot),
                                         surfaceK, lidBaseK);
    if (targetK <= interfaceK || interfaceK >= lidBaseK || lidM <= h) return h;
    const double share = std::clamp((targetK - interfaceK) / (lidBaseK - interfaceK), 0.0, 1.0);
    return std::fma(share, lidM - h, h);
}

double mantleRootDensityAnomalyKgM3(double meltDepletionPercent, double pressurePa) {
    if (!(meltDepletionPercent > 0.0)) return 0.0;
    // Schutt & Lesher (2006), §5.1 [20], credits/planet.md.
    // Divide by the fertile value at the same pressure to isolate chemistry from compressibility.
    const double pressure = std::clamp(pressurePa * 1.0e-9, 1.0, 7.0);
    const double meltPercent = std::min(35.0, meltDepletionPercent);
    const double fertile = 0.972 + pressure * (0.0479 + pressure *
                                  (-0.0221 + pressure * (0.00381 - 0.000221 * pressure)));
    return mantle::MantleDensity * meltPercent * (-2.80e-4 - 2.53e-5 * pressure) / fertile;
}

SphereColumnLoad sphereColumnLoadAt(const planet::Planet& planet, std::size_t cell) {
    const double lid = lithosphereDepthAt(planet, cell);
    double crust = 0.0, mass = 0.0, momentFromTop = 0.0, sinkingLid = 0.0;
    double buoyantDeficit = 0.0, buoyantDepthMoment = 0.0;
    SphereSinkingLoad sinking;
    const double inverseArea = 1.0 / planet.grid->area[cell];
    const auto addLayer = [&](double volume, double density, bool canSink) {
        const double thickness = volume * inverseArea;
        const double layerMass = thickness * density;
        momentFromTop += layerMass * (crust + 0.5 * thickness);
        const double attached = canSink ? std::clamp(lid - crust, 0.0, thickness) : 0.0;
        if (attached > 0.0) {
            sinkingLid += attached;
            // Subduction slab buoyancy compares against upper-mantle MantleDensity (3300 kg/m³),
            // matching SphereSlabPath.cpp.
            sinking.excessKgM2 += attached * (density - mantle::MantleDensity);
        }
        const double posDeficit = std::max(0.0, petrology::AsthenosphereDensity - density);
        if (posDeficit > 0.0) {
            const double deficitMass = thickness * posDeficit;
            buoyantDeficit += deficitMass;
            buoyantDepthMoment += deficitMass * (crust + 0.5 * thickness);
        }
        mass += layerMass;
        crust += thickness;
        return attached > 0.0 ? attached / thickness : 0.0;
    };
    static constexpr tectonics::MagmaticCrust EmptyMagma{};
    const auto& magma = planet.crust.magmaticCrust.empty() ? EmptyMagma : planet.crust.magmaticCrust[cell];
    // Follow the terrain and emplacement stack from the exposed surface.
    // Stored magma volume is solid-rock equivalent V_solid; molten silicate expands to
    // V_melt = V_solid / MoltenDensityFactor at density rho_solid * MoltenDensityFactor
    // (Stolper et al. 1981; Lange & Carmichael 1987, credits/planet.md), conserving 100%
    // of rock mass and lithostatic overburden pressure while expressing fusion buoyancy.
    // Only the part of a sinking layer above the Stefan front carries lid.
    constexpr double InvMoltenDensityFactor = 1.0 / petrology::MoltenDensityFactor;
    addLayer(magma.lava.volume * InvMoltenDensityFactor, petrology::BasaltDensity * petrology::MoltenDensityFactor, false);
    sinking.sedimentShare = addLayer(isostasy::sedimentVolume(planet, cell), petrology::SedimentDensity, true);
    const double surface = planet.climate.surfaceKelvin + planet.state.surfaceThermalResponse * planet.mantleTemp[cell];
    const double localMantleK = std::min(mantle::PrimordialSolidusK,
        planet.state.mantlePotentialKelvin + double(planet.mantleTemp[cell]));
    const double contrast = std::max(0.0, localMantleK - surface);
    const double felsicM = planet.crust.felsic[cell] * inverseArea;
    const double cratonDepletionShare = cratonShareAt(planet, cell);
    addLayer(planet.crust.felsic[cell], petrology::FelsicDensity, false);
    const double basaltRefM = planet.crust.basalt[cell] * inverseArea;
    const double midBasaltPressurePa = ocean::surfaceOverburden(planet, cell)
        + physics::Gravity * (mass + 0.5 * basaltRefM * petrology::BasaltDensity);
    double effBasaltDensity = petrology::BasaltDensity;
    if (midBasaltPressurePa > petrology::MaficGarnetOnsetPa && basaltRefM > 0.0) {
        bool shallowHydration = false;
        const double hydratedFraction = basaltHydratedFraction(planet, cell, planet.crust.basalt[cell], shallowHydration);
        const double radProdWm3 = felsicM > 0.0
            ? crustalRadiogenicProductionWm3(mantle::radiogenicHeatAt(planet.time), cratonDepletionShare) : 0.0;
        const double midBasaltK = conductiveGeothermAt(crust + 0.5 * basaltRefM, lid, felsicM,
                                                       surface, localMantleK, radProdWm3);
        effBasaltDensity = buriedBasaltDensity(midBasaltPressurePa, midBasaltK, hydratedFraction, shallowHydration);
    }
    const double compressedBasaltVol = planet.crust.basalt[cell] * (petrology::BasaltDensity / effBasaltDensity);
    sinking.basaltShare = addLayer(compressedBasaltVol, effBasaltDensity, true);
    const double attachedBasaltM = sinking.basaltShare * basaltRefM;
    const double basaltBaseM = crust, basaltBaseLoad = mass;
    addLayer(magma.felsic.volume * InvMoltenDensityFactor, petrology::FelsicDensity * petrology::MoltenDensityFactor, false);
    addLayer(magma.intrusion.volume * InvMoltenDensityFactor, petrology::BasaltDensity * petrology::MoltenDensityFactor, false);
    if (!planet.crust.alteredCrust.empty())
        sinking.residueShare = addLayer(isostasy::residueVolume(planet.crust.alteredCrust[cell].residue), petrology::ResidualDensity, true);

    const double moment = crust * mass - momentFromTop;
    const double root = std::max(0.0, lid - crust);
    // Integrate the excess density of the subcrustal mantle through the
    // Stefan lid's linear geotherm (Parsons & Sclater 1977; Lachenbruch & Morgan 1990).
    // Chemically depleted harzburgite across the full subcrustal cratonic root (Jordan 1978;
    // Poudjom Djomani et al. 2001; Lee 2003, credits/planet.md) is strongest beneath the Moho
    // and tapers with the thermal anomaly (1 - d/root) so it offsets cold-root density without
    // inverted stratigraphy, keeping rootMoment <= 0 for isopycnic keels (Fleitout & Froidevaux 1982).
    const double rootMidPressurePa = physics::Gravity * (mass + 0.5 * mantle::MantleDensity * root);
    const double depletionKgM3 = -mantleRootDensityAnomalyKgM3(petrology::CratonMaxDepletionPercent * cratonDepletionShare, rootMidPressurePa);
    // Airy compensation and GPE compare thermal contraction against hot AsthenosphereDensity (3200 kg/m³;
    // Lachenbruch & Morgan 1990), whereas sinking slab buoyancy compares all layers uniformly against
    // MantleDensity (3300 kg/m³; matching addLayer, SphereLid.cpp, and SphereSlabPath.cpp).
    const double thermalExcess = root > 0.0
        ? 0.5 * petrology::AsthenosphereDensity * petrology::LithosphereExpansion * contrast * (root / lid) * root
        : 0.0;
    const double depletionMass = std::min(thermalExcess, 0.5 * depletionKgM3 * root);
    const double excess = std::max(0.0, thermalExcess - depletionMass);
    mass += excess;
    const double sinkingThermalExcess = root > 0.0
        ? 0.5 * mantle::MantleDensity * petrology::LithosphereExpansion * contrast * (root / lid) * root
        : 0.0;
    const double sinkingDepletionMass = std::min(sinkingThermalExcess, 0.5 * depletionKgM3 * root);
    const double sinkingExcess = std::max(0.0, sinkingThermalExcess - sinkingDepletionMass);
    // Sinking package excess covers layers that actually subduct into upper mantle
    // (mafic crust, sediment, residue, cold mantle root; uniformly referenced to MantleDensity = 3300 kg/m³).
    const double felsicBuoyancy = felsicM * (petrology::FelsicDensity - mantle::MantleDensity);
    sinking.excessKgM2 += sinkingExcess;
    sinking.wholeColumnExcessKgM2 = sinking.excessKgM2 + felsicBuoyancy;
    sinking.thermalExcessKgM2 = sinkingExcess;
    // Deep subduction buoyancy of the sinking package after basalt transforms to
    // eclogite (~3490 kg/m³; Hacker et al. 2003, van Hunen & van den Berg 2008).
    // Mass-conserving phase contraction from effBasaltDensity -> ResidualDensity.
    const double eclogiteGain = attachedBasaltM * petrology::BasaltDensity * mantle::MantleDensity
        * (1.0 / effBasaltDensity - 1.0 / petrology::ResidualDensity);
    sinking.eclogiteExcessKgM2 = sinking.excessKgM2 + eclogiteGain;
    // Cloos (1993) Fig. 6 collisional-jam buoyancy balance, plus buoyant depleted cratonic
    // columns whose whole-column mass excess remains non-positive even after basalt eclogitization
    // (Jordan 1978; Lee et al. 2011, credits/planet.md).
    sinking.continental = (felsicM >= continentalJamThicknessM(contrast))
                        || (cratonDepletionShare > 0.0 && (sinking.wholeColumnExcessKgM2 + eclogiteGain) <= 0.0);

    // Under Airy compensation on hot asthenosphere (3200 kg/m³; Lachenbruch & Morgan 1990),
    // the uniform mantle contribution cancels. Both thermal excess and matching tapered
    // cratonic chemical depletion share the (1 - d/root) centroid at -root/3 below Moho.
    const double rise = crust - mass / petrology::AsthenosphereDensity;
    const double rootMoment = -root * excess / 3.0;
    const double potential = physics::Gravity * (moment - 0.5 * mass * mass / petrology::AsthenosphereDensity + rootMoment);
    // Positive crustal thickening restoring stiffness ∂G/∂ln(h_c) = 2 G_buoyant
    // = g (2 ∫ z Δρ⁺(z) dz - (∫ Δρ⁺ dz)² / ρ_a) (England & McKenzie 1982; Ghosh et al. 2009):
    // exact for any multi-layer buoyant crust, partition-invariant, guaranteed >= 0, and
    // C^0-continuous across density == AsthenosphereDensity (3200 kg/m³).
    const double restoringPotential = physics::Gravity * std::max(
        0.0, 2.0 * buoyantDepthMoment - (buoyantDeficit * buoyantDeficit) / petrology::AsthenosphereDensity);
    return {crust, rise, potential, restoringPotential, sinkingLid + root, basaltBaseM, basaltBaseLoad, effBasaltDensity, sinking};
}

SphereColumnLoad sphereSubductionColumnAt(const planet::Planet& planet, std::size_t cell, double lid) {
    double crust = 0.0, mass = 0.0, sinkingLid = 0.0;
    SphereSinkingLoad sinking;
    const double inverseArea = 1.0 / planet.grid->area[cell];
    const auto addLayer = [&](double volume, double density, bool canSink) {
        const double thickness = volume * inverseArea;
        const double layerMass = thickness * density;
        const double attached = canSink ? std::clamp(lid - crust, 0.0, thickness) : 0.0;
        if (attached > 0.0) {
            sinkingLid += attached;
            sinking.excessKgM2 += attached * (density - mantle::MantleDensity);
        }
        mass += layerMass;
        crust += thickness;
        return attached > 0.0 ? attached / thickness : 0.0;
    };
    static constexpr tectonics::MagmaticCrust EmptyMagma{};
    const auto& magma = planet.crust.magmaticCrust.empty() ? EmptyMagma : planet.crust.magmaticCrust[cell];
    constexpr double InvMoltenDensityFactor = 1.0 / petrology::MoltenDensityFactor;
    addLayer(magma.lava.volume * InvMoltenDensityFactor, petrology::BasaltDensity * petrology::MoltenDensityFactor, false);
    sinking.sedimentShare = addLayer(isostasy::sedimentVolume(planet, cell), petrology::SedimentDensity, true);
    const double surface = planet.climate.surfaceKelvin + planet.state.surfaceThermalResponse * planet.mantleTemp[cell];
    const double localMantleK = std::min(mantle::PrimordialSolidusK,
        planet.state.mantlePotentialKelvin + double(planet.mantleTemp[cell]));
    const double contrast = std::max(0.0, localMantleK - surface);
    const double felsicM = planet.crust.felsic[cell] * inverseArea;
    const double cratonDepletionShare = cratonShareAt(planet, cell);
    addLayer(planet.crust.felsic[cell], petrology::FelsicDensity, false);
    const double basaltRefM = planet.crust.basalt[cell] * inverseArea;
    const double midBasaltPressurePa = ocean::surfaceOverburden(planet, cell)
        + physics::Gravity * (mass + 0.5 * basaltRefM * petrology::BasaltDensity);
    double effBasaltDensity = petrology::BasaltDensity;
    if (midBasaltPressurePa > petrology::MaficGarnetOnsetPa && basaltRefM > 0.0) {
        bool shallowHydration = false;
        const double hydratedFraction = basaltHydratedFraction(planet, cell, planet.crust.basalt[cell], shallowHydration);
        const double radProdWm3 = felsicM > 0.0
            ? crustalRadiogenicProductionWm3(mantle::radiogenicHeatAt(planet.time), cratonDepletionShare) : 0.0;
        const double midBasaltK = conductiveGeothermAt(crust + 0.5 * basaltRefM, lid, felsicM,
                                                       surface, localMantleK, radProdWm3);
        effBasaltDensity = buriedBasaltDensity(midBasaltPressurePa, midBasaltK, hydratedFraction, shallowHydration);
    }
    const double compressedBasaltVol = planet.crust.basalt[cell] * (petrology::BasaltDensity / effBasaltDensity);
    sinking.basaltShare = addLayer(compressedBasaltVol, effBasaltDensity, true);
    const double attachedBasaltM = sinking.basaltShare * basaltRefM;
    const double basaltBaseM = crust, basaltBaseLoad = mass;
    addLayer(magma.felsic.volume * InvMoltenDensityFactor, petrology::FelsicDensity * petrology::MoltenDensityFactor, false);
    addLayer(magma.intrusion.volume * InvMoltenDensityFactor, petrology::BasaltDensity * petrology::MoltenDensityFactor, false);
    if (!planet.crust.alteredCrust.empty())
        sinking.residueShare = addLayer(isostasy::residueVolume(planet.crust.alteredCrust[cell].residue), petrology::ResidualDensity, true);

    const double root = std::max(0.0, lid - crust);
    const double thermalExcess = root > 0.0
        ? 0.5 * mantle::MantleDensity * petrology::LithosphereExpansion * contrast * (root / lid) * root
        : 0.0;
    const double rootMidPressurePa = physics::Gravity * (mass + 0.5 * mantle::MantleDensity * root);
    const double depletionKgM3 = -mantleRootDensityAnomalyKgM3(petrology::CratonMaxDepletionPercent * cratonDepletionShare, rootMidPressurePa);
    const double depletionMass = std::min(thermalExcess, 0.5 * depletionKgM3 * root);
    const double excess = std::max(0.0, thermalExcess - depletionMass);
    const double felsicBuoyancy = felsicM * (petrology::FelsicDensity - mantle::MantleDensity);
    sinking.excessKgM2 += excess;
    sinking.wholeColumnExcessKgM2 = sinking.excessKgM2 + felsicBuoyancy;
    sinking.thermalExcessKgM2 = excess;
    const double eclogiteGain = attachedBasaltM * petrology::BasaltDensity * mantle::MantleDensity
        * (1.0 / effBasaltDensity - 1.0 / petrology::ResidualDensity);
    sinking.eclogiteExcessKgM2 = sinking.excessKgM2 + eclogiteGain;
    // Cloos (1993) Fig. 6 collisional-jam buoyancy balance, plus buoyant depleted cratonic
    // columns whose whole-column mass excess remains non-positive even after basalt eclogitization
    // (Jordan 1978; Lee et al. 2011, credits/planet.md).
    sinking.continental = (felsicM >= continentalJamThicknessM(contrast))
                        || (cratonDepletionShare > 0.0 && (sinking.wholeColumnExcessKgM2 + eclogiteGain) <= 0.0);
    return {crust, 0.0, 0.0, 0.0, sinkingLid + root, basaltBaseM, basaltBaseLoad, effBasaltDensity, sinking};
}

} // namespace derivean::sim
