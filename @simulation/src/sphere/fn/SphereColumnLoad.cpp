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
namespace {

// Pressure-dependent metamorphic density of retained mafic basement buried beneath
// continental felsic+sediment overburden (Green & Ringwood 1967; Christensen & Mooney 1995;
// Hacker et al. 2003, 2015, credits/planet.md): oceanic crust with zero felsic overburden
// stays at BasaltDensity (2990 kg/m³); mafic basement buried beneath continental crust
// (>0.25 GPa, ~9 km) densifies through mafic/garnet granulite to AsthenosphereDensity
// (3200 kg/m³) by 0.85 GPa (~30 km) and toward eclogite (3490 kg/m³) by 1.65 GPa,
// avoiding double-counting buoyant basalt beneath whole-crust FelsicDensity (2835 kg/m³).
double buriedBasaltDensity(double continentalOverburdenPa) {
    constexpr double GranuliteOnsetPa = 0.25e9;
    constexpr double GarnetGranulitePa = 0.85e9;
    constexpr double EclogiteFullPa = 1.65e9;
    if (continentalOverburdenPa <= GranuliteOnsetPa) return BasaltDensity;
    if (continentalOverburdenPa <= GarnetGranulitePa) {
        const double t = (continentalOverburdenPa - GranuliteOnsetPa) / (GarnetGranulitePa - GranuliteOnsetPa);
        return BasaltDensity + t * (AsthenosphereDensity - BasaltDensity);
    }
    const double t = std::min(1.0, (continentalOverburdenPa - GarnetGranulitePa) / (EclogiteFullPa - GarnetGranulitePa));
    return AsthenosphereDensity + t * (ResidualDensity - AsthenosphereDensity);
}

} // namespace

double cratonShareAt(const SpherePlanet& planet, std::size_t cell) {
    if (!planet.cratonKeel.empty())
        return std::clamp(double(planet.cratonKeel[cell]), 0.0, 1.0);
    if (!planet.grid || planet.felsic.empty()) return 0.0;
    const double felsicM = planet.felsic[cell] / planet.grid->area[cell];
    return std::clamp((felsicM - 18'000.0) / 16'000.0, 0.0, 1.0);
}

double mantleRootDensityAnomalyKgM3(double meltDepletionPercent, double pressurePa) {
    if (!(meltDepletionPercent > 0.0)) return 0.0;
    // Schutt & Lesher (2006), §5.1 [20], credits/planet.md.
    // Divide by the fertile value at the same pressure to isolate chemistry from compressibility.
    const double pressure = std::clamp(pressurePa * 1.0e-9, 1.0, 7.0);
    const double meltPercent = std::min(35.0, meltDepletionPercent);
    const double fertile = 0.972 + pressure * (0.0479 + pressure *
                                  (-0.0221 + pressure * (0.00381 - 0.000221 * pressure)));
    return MantleDensity * meltPercent * (-2.80e-4 - 2.53e-5 * pressure) / fertile;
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
            // Subduction slab buoyancy compares against upper-mantle MantleDensity (3300 kg/m³),
            // matching SphereSlabPath.cpp.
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
    const double basaltRefM = planet.basalt[cell] * inverseArea;
    const double contRamp = std::clamp(felsicM / 6'000.0, 0.0, 1.0);
    const double effBasaltDensity = buriedBasaltDensity(contRamp * Gravity * mass);
    const double compressedBasaltVol = planet.basalt[cell] * (BasaltDensity / effBasaltDensity);
    sinking.basaltShare = addLayer(compressedBasaltVol, effBasaltDensity, true);
    const double attachedBasaltM = sinking.basaltShare * basaltRefM;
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
    // Stefan lid's linear geotherm (Parsons & Sclater 1977; Lachenbruch & Morgan 1990).
    // Chemically depleted harzburgite beneath genuine cratonic shields offsets the extra
    // thermal cooling of deep cratonic keels (>110 km; Jordan 1978; Lee 2003; Poudjom
    // Djomani et al. 2001) so thick 160-240 km shields remain isopycnic with ~100 km
    // continental platforms without artificially uplifting thinner platforms or margins.
    const double cratonDepletionShare = cratonShareAt(planet, cell);
    const double thermalExcess = root > 0.0
        ? 0.5 * AsthenosphereDensity * LithosphereExpansion * contrast * (root / lid) * root
        : 0.0;
    constexpr double CratonKeelOnsetM = 110'000.0;
    const double deepKeelM = std::min(root, std::max(0.0, lid - CratonKeelOnsetM));
    const double deepKeelMidDepthBelowCrustM = root - 0.5 * deepKeelM;
    const double deepKeelMidPressurePa = Gravity * (mass + AsthenosphereDensity * deepKeelMidDepthBelowCrustM);
    const double depletionKgM3 = -mantleRootDensityAnomalyKgM3(30.0 * cratonDepletionShare, deepKeelMidPressurePa);
    const double depletionMass = std::min(0.65 * thermalExcess, depletionKgM3 * deepKeelM);
    const double excess = std::max(0.0, thermalExcess - depletionMass);
    mass += excess;
    // Sinking package excess covers layers that actually subduct into upper mantle
    // (mafic crust, sediment, residue, cold mantle root; MantleDensity = 3300 kg/m³).
    const double felsicBuoyancy = felsicM * (FelsicDensity - MantleDensity);
    sinking.excessKgM2 += excess;
    sinking.wholeColumnExcessKgM2 = sinking.excessKgM2 + felsicBuoyancy;
    sinking.thermalExcessKgM2 = excess;
    // Deep subduction buoyancy of the sinking package after basalt transforms to
    // eclogite (~3490 kg/m³; Hacker et al. 2003, van Hunen & van den Berg 2008).
    // Mass-conserving phase contraction from effBasaltDensity -> ResidualDensity.
    const double eclogiteGain = attachedBasaltM * BasaltDensity * MantleDensity
        * (1.0 / effBasaltDensity - 1.0 / ResidualDensity);
    sinking.eclogiteExcessKgM2 = sinking.excessKgM2 + eclogiteGain;
    // Buoyant continental crust (> 14 km felsic or mature cratonized keel; Cloos 1993)
    // resists subduction, while thinner juvenile island arcs subduct their mafic basement.
    sinking.continental = felsicM > 14'000.0 || cratonDepletionShare > 0.35;

    // Under Airy compensation on hot asthenosphere (3200 kg/m³; Lachenbruch & Morgan 1990),
    // the uniform mantle contribution cancels. Linear thermal excess is centred at -R/3
    // relative to crust base; uniform compositional depletion in the deep keel
    // [-root, -(root - deepKeelM)] is centred at -(root - 0.5 * deepKeelM).
    const double rise = crust - mass / AsthenosphereDensity;
    const double rootMoment = -root * thermalExcess / 3.0 + (root - 0.5 * deepKeelM) * depletionMass;
    const double potential = Gravity * (moment - 0.5 * mass * mass / AsthenosphereDensity + rootMoment);
    // Positive crustal thickening restoring stiffness ∂G/∂ln(h_c) = g Δρ_c h_c² (1 - Δρ_c/ρ_a)
    // (England & McKenzie 1982; Ghosh et al. 2009), decoupled from cratonic keel GPE offset.
    const double crustDeficit = std::max(0.0, AsthenosphereDensity * crust - (mass - excess));
    const double deltaRhoCrust = crust > 0.0 ? crustDeficit / crust : 0.0;
    const double restoringPotential = Gravity * deltaRhoCrust * crust * crust
        * std::max(0.0, 1.0 - deltaRhoCrust / AsthenosphereDensity);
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
    const double basaltRefM = planet.basalt[cell] * inverseArea;
    const double contRamp = std::clamp(felsicM / 6'000.0, 0.0, 1.0);
    const double effBasaltDensity = buriedBasaltDensity(contRamp * Gravity * mass);
    const double compressedBasaltVol = planet.basalt[cell] * (BasaltDensity / effBasaltDensity);
    sinking.basaltShare = addLayer(compressedBasaltVol, effBasaltDensity, true);
    const double attachedBasaltM = sinking.basaltShare * basaltRefM;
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
        ? 0.5 * AsthenosphereDensity * LithosphereExpansion * contrast * (root / lid) * root
        : 0.0;
    constexpr double CratonKeelOnsetM = 110'000.0;
    const double deepKeelM = std::min(root, std::max(0.0, lid - CratonKeelOnsetM));
    const double deepKeelMidDepthBelowCrustM = root - 0.5 * deepKeelM;
    const double deepKeelMidPressurePa = Gravity * (mass + AsthenosphereDensity * deepKeelMidDepthBelowCrustM);
    const double depletionKgM3 = -mantleRootDensityAnomalyKgM3(30.0 * cratonDepletionShare, deepKeelMidPressurePa);
    const double depletionMass = std::min(0.65 * thermalExcess, depletionKgM3 * deepKeelM);
    const double excess = std::max(0.0, thermalExcess - depletionMass);
    const double felsicBuoyancy = felsicM * (FelsicDensity - MantleDensity);
    sinking.excessKgM2 += excess;
    sinking.wholeColumnExcessKgM2 = sinking.excessKgM2 + felsicBuoyancy;
    sinking.thermalExcessKgM2 = excess;
    const double eclogiteGain = attachedBasaltM * BasaltDensity * MantleDensity
        * (1.0 / effBasaltDensity - 1.0 / ResidualDensity);
    sinking.eclogiteExcessKgM2 = sinking.excessKgM2 + eclogiteGain;
    sinking.continental = felsicM > 14'000.0 || cratonDepletionShare > 0.35;
    return {crust, 0.0, 0.0, 0.0, sinkingLid + root, basaltBaseM, basaltBaseLoad, sinking};
}

} // namespace derivean::sim
