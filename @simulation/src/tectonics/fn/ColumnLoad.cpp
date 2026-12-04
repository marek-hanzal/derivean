#include "tectonics/fn/ColumnLoad.hpp"

#include "mantle/fn/Mantle.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/CrustHydration.hpp"
#include "petrology/fn/MaficReaction.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "planet/type/Planet.hpp"
#include "ocean/fn/Marine.hpp"
#include "isostasy/fn/SurfaceCut.hpp"
#include "tectonics/fn/LidCooling.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::tectonics {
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
// with CrustFoundering.cpp so column density and foundering buoyancy stay strictly identical.
double buriedBasaltDensity(double midPressurePa, double midKelvin,
                           double hydratedFraction, bool shallowHydration) {
    return petrology::maficEffectiveDensityKgM3(midPressurePa, midKelvin, hydratedFraction, shallowHydration);
}

} // namespace

ColumnLoad columnLoadAt(const planet::Planet& planet, std::size_t cell) {
    const double lid = lithosphereDepthAt(planet, cell);
    double crust = 0.0, mass = 0.0, momentFromTop = 0.0, sinkingLid = 0.0;
    double buoyantDeficit = 0.0, buoyantDepthMoment = 0.0;
    SinkingLoad sinking;
    const double inverseArea = 1.0 / planet.grid->area[cell];
    const auto addLayer = [&](double volume, double density, bool canSink) {
        const double thickness = volume * inverseArea;
        const double layerMass = thickness * density;
        momentFromTop += layerMass * (crust + 0.5 * thickness);
        const double attached = canSink ? std::clamp(lid - crust, 0.0, thickness) : 0.0;
        if (attached > 0.0) {
            sinkingLid += attached;
            // Subduction slab buoyancy compares against upper-mantle MantleDensity (3300 kg/m³),
            // matching SlabPathKinematics.cpp.
            sinking.excessKgM2 += attached * (density - petrology::MantleDensity);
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
    static constexpr MagmaticCrust EmptyMagma{};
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
    const double localMantleK = std::min(petrology::PrimordialSolidusK,
        planet.state.mantlePotentialKelvin + double(planet.mantleTemp[cell]));
    const double contrast = std::max(0.0, localMantleK - surface);
    const double felsicM = planet.crust.felsic[cell] * inverseArea;
    const double cratonDepletionShare = cratonShareAt(planet, cell);
    addLayer(planet.crust.felsic[cell], petrology::FelsicDensity, false);
    const double basaltRefM = planet.crust.basalt[cell] * inverseArea;
    const double midBasaltPressurePa = ocean::surfaceOverburden(planet.state.surfacePressurePa, planet.ocean, planet.grid->area, planet.topography.elevation, planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterLevel, cell)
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
    const double rootMidPressurePa = physics::Gravity * (mass + 0.5 * petrology::MantleDensity * root);
    const double depletionKgM3 = -mantleRootDensityAnomalyKgM3(petrology::CratonMaxDepletionPercent * cratonDepletionShare, rootMidPressurePa);
    // Airy compensation and GPE compare thermal contraction against hot AsthenosphereDensity (3200 kg/m³;
    // Lachenbruch & Morgan 1990), whereas sinking slab buoyancy compares all layers uniformly against
    // MantleDensity (3300 kg/m³; matching addLayer, LidCooling.cpp, and SlabPathKinematics.cpp).
    const double thermalExcess = root > 0.0
        ? 0.5 * petrology::AsthenosphereDensity * petrology::LithosphereExpansion * contrast * (root / lid) * root
        : 0.0;
    const double depletionMass = std::min(thermalExcess, 0.5 * depletionKgM3 * root);
    const double excess = std::max(0.0, thermalExcess - depletionMass);
    mass += excess;
    const double sinkingThermalExcess = root > 0.0
        ? 0.5 * petrology::MantleDensity * petrology::LithosphereExpansion * contrast * (root / lid) * root
        : 0.0;
    const double sinkingDepletionMass = std::min(sinkingThermalExcess, 0.5 * depletionKgM3 * root);
    const double sinkingExcess = std::max(0.0, sinkingThermalExcess - sinkingDepletionMass);
    // Sinking package excess covers layers that actually subduct into upper mantle
    // (mafic crust, sediment, residue, cold mantle root; uniformly referenced to MantleDensity = 3300 kg/m³).
    const double felsicBuoyancy = felsicM * (petrology::FelsicDensity - petrology::MantleDensity);
    sinking.excessKgM2 += sinkingExcess;
    sinking.wholeColumnExcessKgM2 = sinking.excessKgM2 + felsicBuoyancy;
    sinking.thermalExcessKgM2 = sinkingExcess;
    // Deep subduction buoyancy of the sinking package after basalt transforms to
    // eclogite (~3490 kg/m³; Hacker et al. 2003, van Hunen & van den Berg 2008).
    // Mass-conserving phase contraction from effBasaltDensity -> ResidualDensity.
    const double eclogiteGain = attachedBasaltM * petrology::BasaltDensity * petrology::MantleDensity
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

ColumnLoad subductionColumnAt(const planet::Planet& planet, std::size_t cell, double lid) {
    double crust = 0.0, mass = 0.0, sinkingLid = 0.0;
    SinkingLoad sinking;
    const double inverseArea = 1.0 / planet.grid->area[cell];
    const auto addLayer = [&](double volume, double density, bool canSink) {
        const double thickness = volume * inverseArea;
        const double layerMass = thickness * density;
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
    const auto& magma = planet.crust.magmaticCrust.empty() ? EmptyMagma : planet.crust.magmaticCrust[cell];
    constexpr double InvMoltenDensityFactor = 1.0 / petrology::MoltenDensityFactor;
    addLayer(magma.lava.volume * InvMoltenDensityFactor, petrology::BasaltDensity * petrology::MoltenDensityFactor, false);
    sinking.sedimentShare = addLayer(isostasy::sedimentVolume(planet, cell), petrology::SedimentDensity, true);
    const double surface = planet.climate.surfaceKelvin + planet.state.surfaceThermalResponse * planet.mantleTemp[cell];
    const double localMantleK = std::min(petrology::PrimordialSolidusK,
        planet.state.mantlePotentialKelvin + double(planet.mantleTemp[cell]));
    const double contrast = std::max(0.0, localMantleK - surface);
    const double felsicM = planet.crust.felsic[cell] * inverseArea;
    const double cratonDepletionShare = cratonShareAt(planet, cell);
    addLayer(planet.crust.felsic[cell], petrology::FelsicDensity, false);
    const double basaltRefM = planet.crust.basalt[cell] * inverseArea;
    const double midBasaltPressurePa = ocean::surfaceOverburden(planet.state.surfacePressurePa, planet.ocean, planet.grid->area, planet.topography.elevation, planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterLevel, cell)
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
        ? 0.5 * petrology::MantleDensity * petrology::LithosphereExpansion * contrast * (root / lid) * root
        : 0.0;
    const double rootMidPressurePa = physics::Gravity * (mass + 0.5 * petrology::MantleDensity * root);
    const double depletionKgM3 = -mantleRootDensityAnomalyKgM3(petrology::CratonMaxDepletionPercent * cratonDepletionShare, rootMidPressurePa);
    const double depletionMass = std::min(thermalExcess, 0.5 * depletionKgM3 * root);
    const double excess = std::max(0.0, thermalExcess - depletionMass);
    const double felsicBuoyancy = felsicM * (petrology::FelsicDensity - petrology::MantleDensity);
    sinking.excessKgM2 += excess;
    sinking.wholeColumnExcessKgM2 = sinking.excessKgM2 + felsicBuoyancy;
    sinking.thermalExcessKgM2 = excess;
    const double eclogiteGain = attachedBasaltM * petrology::BasaltDensity * petrology::MantleDensity
        * (1.0 / effBasaltDensity - 1.0 / petrology::ResidualDensity);
    sinking.eclogiteExcessKgM2 = sinking.excessKgM2 + eclogiteGain;
    // Cloos (1993) Fig. 6 collisional-jam buoyancy balance, plus buoyant depleted cratonic
    // columns whose whole-column mass excess remains non-positive even after basalt eclogitization
    // (Jordan 1978; Lee et al. 2011, credits/planet.md).
    sinking.continental = (felsicM >= continentalJamThicknessM(contrast))
                        || (cratonDepletionShare > 0.0 && (sinking.wholeColumnExcessKgM2 + eclogiteGain) <= 0.0);
    return {crust, 0.0, 0.0, 0.0, sinkingLid + root, basaltBaseM, basaltBaseLoad, effBasaltDensity, sinking};
}

} // namespace derivean::tectonics
