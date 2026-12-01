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
    // Only the part of a sinking layer above the Stefan front carries lid.
    addLayer(magma.lava.volume, BasaltDensity, false);
    sinking.sedimentShare = addLayer(sedimentVolume(planet, cell), SedimentDensity, true);
    const double felsicM = planet.felsic[cell] * inverseArea;
    addLayer(planet.felsic[cell], FelsicDensity, false);
    const double basaltTop = crust;
    sinking.basaltShare = addLayer(planet.basalt[cell], BasaltDensity, true);
    const double attachedBasaltM = sinking.basaltShare * (planet.basalt[cell] * inverseArea);
    const double basaltBaseM = crust, basaltBaseLoad = mass;
    addLayer(magma.felsic.volume, FelsicDensity, false);
    addLayer(magma.intrusion.volume, BasaltDensity, false);
    if (!planet.alteredCrust.empty())
        sinking.residueShare = addLayer(residueVolume(planet.alteredCrust[cell].residue), ResidualDensity, true);

    const double moment = crust * mass - momentFromTop;
    const double root = std::max(0.0, lid - crust);
    const double surface = planet.surfaceKelvin + planet.state.surfaceThermalResponse * planet.mantleTemp[cell];
    const double contrast = std::max(0.0, PrimordialSolidusK - surface);
    // Integrate the excess density of the subcrustal mantle through the
    // Stefan lid's linear geotherm (Parsons & Sclater 1977, credits/planet.md).
    // Chemically depleted harzburgite beneath mature cratonic shields (> 14 km felsic)
    // offsets part of its cold thermal density excess (isopycnic tectosphere; Jordan 1978).
    // The isopycnic keel dipole begins stabilizing growing proto-continents above 8 km
    // so buoyant arc terranes do not collapse gravitationally before collisional thickening.
    const double cratonDepletionShare = std::clamp((felsicM - 14'000.0) / 14'000.0, 0.0, 1.0);
    const double keelShare = std::clamp((felsicM - 8'000.0) / 14'000.0, 0.0, 1.0);
    const double thermalExcess = root > 0.0 ? 0.5 * MantleDensity * LithosphereExpansion * contrast * (root / lid) * root : 0.0;
    constexpr double CratonDepletionKgM3 = 50.0; // ~1.5% compositional buoyancy, Jordan (1978)
    const double excess = std::max(0.0, thermalExcess - cratonDepletionShare * CratonDepletionKgM3 * root);
    mass += excess;
    sinking.excessKgM2 += excess;
    sinking.thermalExcessKgM2 = excess;
    // Deep subduction buoyancy after basalt transforms to eclogite (~3490 kg/m³;
    // Hacker et al. 2003, van Hunen & van den Berg 2008). Thick felsic crust stays
    // positively buoyant even at high pressure (Cloos 1993) and resists subduction.
    (void)basaltTop;
    const double eclogiteGain = attachedBasaltM * MantleDensity * (1.0 - BasaltDensity / ResidualDensity);
    const double felsicBuoyancy = felsicM * (FelsicDensity - MantleDensity);
    sinking.eclogiteExcessKgM2 = sinking.excessKgM2 + eclogiteGain + felsicBuoyancy;
    // Buoyant continental crust (> 14 km felsic, typically ~30-35 km total crust
    // including mafic lower crust; Cloos 1993) resists subduction, while thinner
    // juvenile island arcs subduct their mafic basement and accrete onto margins.
    sinking.continental = felsicM > 14'000.0;

    // Under Airy compensation the uniform mantle contribution cancels.
    // The root's excess mass is centred 2R/3 above its base, giving -R/3
    // relative to the overlying column (Ghosh et al. 2009, eqs. 7–8).
    // A chemically depleted cratonic tectosphere (Jordan 1978; Fleitout & Froidevaux 1982)
    // has zero net mass anomaly (preserving Airy rise) while its shallow-depleted-over-deep-cold
    // density dipole lowers continental gravitational potential energy so 30-40 km shields
    // remain isopycnically neutral without blocking >50 km orogens.
    const double rise = crust - mass / MantleDensity;
    // Depleted harzburgite tectosphere forms coevally with continental crust extraction
    // (~7.5 km depleted mantle per km felsic crust, reaching ~205 km beneath mature
    // ~27 km felsic / ~38 km total cratonic shields; Jordan 1978; Lee et al. 2011).
    // For shallow compositional depletion balanced by deeper cold thermal densification
    // Δρ_net(z) = Δρ_comp * (2z/L - 1), the exact dipole integral lowers GPE by
    // (1/6) g Δρ_comp L² (Fleitout & Froidevaux 1982).
    const double keelSpan = std::min(205'000.0, 7.5 * felsicM);
    const double keelScale = keelShare * std::clamp(contrast / 1212.0, 0.0, 1.0);
    const double keelDipole = Gravity * (keelScale * CratonDepletionKgM3) * ((1.0 / 6.0) * keelSpan * keelSpan);
    const double basePotential = Gravity * (moment - 0.5 * mass * mass / MantleDensity - root * excess / 3.0);
    // An isopycnic cratonic keel offsets positive crustal GPE toward neutrality
    // without inverting continental pressure negative or altering oceanic ridge push.
    const double potential = basePotential - std::min(std::max(0.0, basePotential), keelDipole);
    return {crust, rise, potential, sinkingLid + root, basaltBaseM, basaltBaseLoad, sinking};
}

} // namespace derivean::sim
