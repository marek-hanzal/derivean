#include "sphere/fn/SphereColumnLoad.hpp"

#include "hydrology/constant/Water.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/SphereLid.hpp"
#include "sphere/fn/SphereSurface.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <algorithm>

namespace derivean::sim {

double cratonShareAt(const SpherePlanet& planet, std::size_t cell) {
    if (!planet.cratonKeel.empty())
        return std::clamp(double(planet.cratonKeel[cell]), 0.0, 1.0);
    if (!planet.grid || planet.felsic.empty()) return 0.0;
    const double felsicM = planet.felsic[cell] / planet.grid->area[cell];
    return std::clamp((felsicM - 12'000.0) / 20'000.0, 0.0, 1.0);
}

SphereColumnLoad sphereColumnLoadAt(const SpherePlanet& planet, std::size_t cell) {
    const double lid = lithosphereDepthAt(planet, cell);
    double crust = 0.0, mass = 0.0, momentFromTop = 0.0, sinkingLid = 0.0;
    SphereSinkingLoad sinking;
    const double inverseArea = 1.0 / planet.grid->area[cell];
    const auto addLayer = [&](double volume, double density, bool canSink) {
        const double thickness = volume * inverseArea;
        const double layerMass = thickness * density;
        momentFromTop += layerMass * (crust + 0.5 * thickness);
        const double attached = canSink ? std::clamp(lid - crust, 0.0, thickness) : 0.0;
        if (attached > 0.0) {
            sinkingLid += attached;
            sinking.excessKgM2 += attached * (density - MantleDensity);
        }
        mass += layerMass;
        crust += thickness;
        return attached > 0.0 ? attached / thickness : 0.0;
    };
    static constexpr MagmaticCrust EmptyMagma{};
    const auto& magma = planet.magmaticCrust.empty() ? EmptyMagma : planet.magmaticCrust[cell];
    // Follow the terrain and emplacement stack from the exposed surface.
    // Molten silicate stocks are ~10% less dense than solid rock (Stolper et al. 1981).
    // Only the part of a sinking layer above the Stefan front carries lid.
    constexpr double MoltenDensityFactor = 0.90;
    addLayer(magma.lava.volume, BasaltDensity * MoltenDensityFactor, false);
    sinking.sedimentShare = addLayer(sedimentVolume(planet, cell), SedimentDensity, true);
    const double felsicM = planet.felsic[cell] * inverseArea;
    addLayer(planet.felsic[cell], FelsicDensity, false);
    const double basaltTop = crust;
    sinking.basaltShare = addLayer(planet.basalt[cell], BasaltDensity, true);
    const double attachedBasaltM = sinking.basaltShare * (planet.basalt[cell] * inverseArea);
    const double basaltBaseM = crust, basaltBaseLoad = mass;
    addLayer(magma.felsic.volume, FelsicDensity * MoltenDensityFactor, false);
    addLayer(magma.intrusion.volume, BasaltDensity * MoltenDensityFactor, false);
    if (!planet.alteredCrust.empty())
        sinking.residueShare = addLayer(residueVolume(planet.alteredCrust[cell].residue), ResidualDensity, true);

    const double moment = crust * mass - momentFromTop;
    const double root = std::max(0.0, lid - crust);
    const double surface = planet.surfaceKelvin + planet.state.surfaceThermalResponse * planet.mantleTemp[cell];
    const double localMantleK = std::min(PrimordialSolidusK,
        planet.state.mantlePotentialKelvin + double(planet.mantleTemp[cell]));
    const double contrast = std::max(0.0, localMantleK - surface);
    // Integrate the excess density of the subcrustal mantle through the
    // Stefan lid's linear geotherm (Parsons & Sclater 1977, credits/planet.md).
    // Chemically depleted harzburgite beneath advected cratonic keels offsets part
    // of its cold thermal density excess (isopycnic tectosphere; Jordan 1978),
    // with uniform depletion centred at R/2 vs linear thermal excess centred at R/3.
    const double cratonDepletionShare = cratonShareAt(planet, cell);
    const double thermalExcess = root > 0.0
        ? 0.5 * MantleDensity * LithosphereExpansion * contrast * (root / lid) * root
        : 0.0;
    constexpr double CratonDepletionKgM3 = 50.0; // ~1.5% compositional buoyancy, Jordan (1978)
    const double depletionMass = std::min(thermalExcess, cratonDepletionShare * CratonDepletionKgM3 * root);
    const double excess = std::max(0.0, thermalExcess - depletionMass);
    mass += excess;
    // Sinking package excess covers layers that actually subduct (mafic crust, sediment,
    // residue, cold mantle root). Whole-column excess also includes buoyant felsic crust
    // resistance to shallow underthrusting (Cloos 1993).
    const double felsicBuoyancy = felsicM * (FelsicDensity - MantleDensity);
    sinking.excessKgM2 += excess;
    sinking.wholeColumnExcessKgM2 = sinking.excessKgM2 + felsicBuoyancy;
    sinking.thermalExcessKgM2 = excess;
    // Deep subduction buoyancy of the sinking package after basalt transforms to
    // eclogite (~3490 kg/m³; Hacker et al. 2003, van Hunen & van den Berg 2008).
    // Felsic cover is scraped off onto the overriding plate (rock.continental blocks
    // buoyant continents >14 km felsic / mature cratons), so the deep slab excess
    // adds eclogiteGain to sinking.excessKgM2.
    (void)basaltTop;
    const double eclogiteGain = attachedBasaltM * MantleDensity * (1.0 - BasaltDensity / ResidualDensity);
    sinking.eclogiteExcessKgM2 = sinking.excessKgM2 + eclogiteGain;
    // Buoyant continental crust (> 14 km felsic or mature cratonized keel; Cloos 1993)
    // resists subduction, while thinner juvenile island arcs subduct their mafic basement.
    sinking.continental = felsicM > 14'000.0 || cratonDepletionShare > 0.35;

    // Under Airy compensation the uniform mantle contribution cancels.
    // Linear thermal excess is centred 2R/3 above base (-R/3 relative to crust);
    // uniform compositional depletion is centred at R/2 (+R/2 relative to crust).
    const double rise = crust - mass / MantleDensity;
    const double rootMoment = -root * thermalExcess / 3.0 + root * depletionMass * 0.5;
    const double potential = Gravity * (moment - 0.5 * mass * mass / MantleDensity + rootMoment);
    // Positive crustal thickening restoring stiffness ∂G/∂ln(h_c) = g Δρ_c h_c² (1 - Δρ_c/ρ_m)
    // (England & McKenzie 1982; Ghosh et al. 2009), kept strictly decoupled from any cratonic
    // keel GPE offset so mature 22-45 km continents resist compressional squishing physically.
    const double crustDeficit = std::max(0.0, MantleDensity * crust - (mass - excess));
    const double deltaRhoCrust = crust > 0.0 ? crustDeficit / crust : 0.0;
    const double restoringPotential = Gravity * deltaRhoCrust * crust * crust
        * std::max(0.0, 1.0 - deltaRhoCrust / MantleDensity);
    return {crust, rise, potential, restoringPotential, sinkingLid + root, basaltBaseM, basaltBaseLoad, sinking};
}

SphereColumnLoad sphereSubductionColumnAt(const SpherePlanet& planet, std::size_t cell, double lid) {
    double crust = 0.0, mass = 0.0, sinkingLid = 0.0;
    SphereSinkingLoad sinking;
    const double inverseArea = 1.0 / planet.grid->area[cell];
    const auto addLayer = [&](double volume, double density, bool canSink) {
        const double thickness = volume * inverseArea;
        const double layerMass = thickness * density;
        const double attached = canSink ? std::clamp(lid - crust, 0.0, thickness) : 0.0;
        if (attached > 0.0) {
            sinkingLid += attached;
            sinking.excessKgM2 += attached * (density - MantleDensity);
        }
        mass += layerMass;
        crust += thickness;
        return attached > 0.0 ? attached / thickness : 0.0;
    };
    static constexpr MagmaticCrust EmptyMagma{};
    const auto& magma = planet.magmaticCrust.empty() ? EmptyMagma : planet.magmaticCrust[cell];
    constexpr double MoltenDensityFactor = 0.90;
    addLayer(magma.lava.volume, BasaltDensity * MoltenDensityFactor, false);
    sinking.sedimentShare = addLayer(sedimentVolume(planet, cell), SedimentDensity, true);
    const double felsicM = planet.felsic[cell] * inverseArea;
    addLayer(planet.felsic[cell], FelsicDensity, false);
    sinking.basaltShare = addLayer(planet.basalt[cell], BasaltDensity, true);
    const double attachedBasaltM = sinking.basaltShare * (planet.basalt[cell] * inverseArea);
    const double basaltBaseM = crust, basaltBaseLoad = mass;
    addLayer(magma.felsic.volume, FelsicDensity * MoltenDensityFactor, false);
    addLayer(magma.intrusion.volume, BasaltDensity * MoltenDensityFactor, false);
    if (!planet.alteredCrust.empty())
        sinking.residueShare = addLayer(residueVolume(planet.alteredCrust[cell].residue), ResidualDensity, true);

    const double root = std::max(0.0, lid - crust);
    const double surface = planet.surfaceKelvin + planet.state.surfaceThermalResponse * planet.mantleTemp[cell];
    const double localMantleK = std::min(PrimordialSolidusK,
        planet.state.mantlePotentialKelvin + double(planet.mantleTemp[cell]));
    const double contrast = std::max(0.0, localMantleK - surface);
    const double cratonDepletionShare = cratonShareAt(planet, cell);
    const double thermalExcess = root > 0.0
        ? 0.5 * MantleDensity * LithosphereExpansion * contrast * (root / lid) * root
        : 0.0;
    constexpr double CratonDepletionKgM3 = 50.0;
    const double depletionMass = std::min(thermalExcess, cratonDepletionShare * CratonDepletionKgM3 * root);
    const double excess = std::max(0.0, thermalExcess - depletionMass);
    const double felsicBuoyancy = felsicM * (FelsicDensity - MantleDensity);
    sinking.excessKgM2 += excess;
    sinking.wholeColumnExcessKgM2 = sinking.excessKgM2 + felsicBuoyancy;
    sinking.thermalExcessKgM2 = excess;
    const double eclogiteGain = attachedBasaltM * MantleDensity * (1.0 - BasaltDensity / ResidualDensity);
    sinking.eclogiteExcessKgM2 = sinking.excessKgM2 + eclogiteGain;
    sinking.continental = felsicM > 14'000.0 || cratonDepletionShare > 0.35;
    return {crust, 0.0, 0.0, 0.0, sinkingLid + root, basaltBaseM, basaltBaseLoad, sinking};
}

} // namespace derivean::sim
