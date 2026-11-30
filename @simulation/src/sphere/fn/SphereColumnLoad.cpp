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
    addLayer(planet.felsic[cell], FelsicDensity, false);
    sinking.basaltShare = addLayer(planet.basalt[cell], BasaltDensity, true);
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
    const double excess = root > 0.0 ? 0.5 * MantleDensity * LithosphereExpansion * contrast * (root / lid) * root : 0.0;
    mass += excess;
    sinking.excessKgM2 += excess;
    sinking.thermalExcessKgM2 = excess;

    // Under Airy compensation the uniform mantle contribution cancels.
    // The root's excess mass is centred 2R/3 above its base, giving -R/3
    // relative to the overlying column (Ghosh et al. 2009, eqs. 7–8).
    const double rise = crust - mass / MantleDensity;
    const double potential = Gravity * (moment - 0.5 * mass * mass / MantleDensity - root * excess / 3.0);
    return {crust, rise, potential, sinkingLid + root, basaltBaseM, basaltBaseLoad, sinking};
}

} // namespace derivean::sim
