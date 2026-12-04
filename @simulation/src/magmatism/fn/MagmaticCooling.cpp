#include "magmatism/fn/HeatPipes.hpp"
#include "magmatism/fn/HeatPipesInternal.hpp"

#include "core/fn/Approx.hpp"
#include "mantle/constant/Mantle.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/BasaltCarbonSolubility.hpp"
#include "petrology/fn/MagmaticWater.hpp"
#include "physics/constant/Earth.hpp"
#include "tectonics/type/CrustState.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::magmatism {

// Internal Rayleigh-Bénard Nusselt number for a crustal magma chamber or lava body
// (Priestley 1959; Marsh 1989; Turcotte & Schubert 2014): Nu = max(1, 0.089 * Ra^(1/3)).
double magmaChamberNusselt(double densityKgM3, double deltaTK, double thicknessM, double viscosityPaS) {
    if (!(thicknessM > 0.0) || !(deltaTK > 0.0) || !(viscosityPaS > 0.0)) return 1.0;
    const double ra = (densityKgM3 * physics::Gravity * MagmaThermalExpansion * deltaTK
                       * thicknessM * thicknessM * thicknessM)
                    / (mantle::SilicateThermalDiffusivity * viscosityPaS);
    return std::max(1.0, 0.089 * core::approx::cbrt(ra));
}

std::size_t buildColumnRoof(double roofM, double sedM, double felsicM, double basaltM,
                            double surfaceKelvin, double lidBaseKelvin,
                            std::array<petrology::DikeRoofLayer, 4>& layers) {
    if (!(roofM > 0.0)) return 0;
    std::size_t count = 0;
    double cursor = 0.0;
    const auto push = [&](double rawThickness, double density) {
        const double thick = std::min(rawThickness, roofM - cursor);
        if (!(thick > 0.0)) return;
        const double mid = (cursor + 0.5 * thick) / roofM;
        layers[count++] = {thick, density, std::fma(std::clamp(mid, 0.0, 1.0), lidBaseKelvin - surfaceKelvin, surfaceKelvin)};
        cursor += thick;
    };
    push(sedM, petrology::SedimentDensity);
    push(felsicM, petrology::FelsicDensity);
    push(basaltM, petrology::BasaltDensity);
    push(roofM - cursor, petrology::MantleDensity);
    return count;
}

tectonics::MagmaticStock coolStock(tectonics::MagmaticStock& stock, const tectonics::MagmaticStock& incoming,
                                   double depth, double surfaceKelvin, double seconds,
                                   double solidus, double quenchFactor) {
    if (stock.volume <= 0.0 && incoming.volume <= 0.0) {
        stock.water += incoming.water;
        stock.carbonMol += incoming.carbonMol;
        return {};
    }
    // First conductive mode of a layer cooled through its upper face. The
    // Stefan number reduces the rate to pay the silicate latent heat.
    // Submarine / ocean-edge hydrothermal cracking accelerates lava quenching (Lister 1974).
    const double sensible = petrology::SilicateHeatCapacity * std::max(0.0, solidus - surfaceKelvin);
    const double stefan = sensible / (sensible + petrology::SilicateFusionJkg);
    const double mode = std::numbers::pi / (2.0 * depth);
    const double interval = stefan > 0.0
        ? seconds * mantle::SilicateThermalDiffusivity * std::max(1.0, quenchFactor) * stefan * mode * mode
        : 0.0;
    const double cooled = interval > 0.0 ? -core::approx::expm1(-interval) : 0.0;
    // An eruption supplies melt throughout the interval. Integrate uniform
    // input into the decaying stock so it cools for less time than old melt.
    const double arrivingLiquid = interval > 0.0 ? std::min(1.0, cooled / interval) : 1.0;
    const tectonics::MagmaticStock solid{cooled * stock.volume + (1.0 - arrivingLiquid) * incoming.volume,
                                         cooled * stock.enthalpy + (1.0 - arrivingLiquid) * incoming.enthalpy};
    stock = {(1.0 - cooled) * stock.volume + arrivingLiquid * incoming.volume,
             (1.0 - cooled) * stock.enthalpy + arrivingLiquid * incoming.enthalpy,
             stock.water + incoming.water,
             stock.carbonMol + incoming.carbonMol};
    return solid;
}

double exsolveWater(tectonics::MagmaticStock& melt, tectonics::MagmaticStock& crystals,
                    double pressure, double density, double partition, bool silicic) {
    if (melt.water <= 0.0) return 0.0;
    const auto water = petrology::partitionMagmaticWater(melt.water, melt.volume * density, crystals.volume * density,
                                                         pressure, partition, silicic);
    melt.water = water.melt;
    crystals.water = water.rock;
    return water.fluid;
}

double exsolveCarbon(tectonics::MagmaticStock& melt, double pressurePa, double densityKgM3) {
    if (!(melt.carbonMol > 0.0)) return 0.0;
    // CO2 is strongly incompatible in silicate crystals (D ~ 5.5e-4; Rosenthal et al. 2015),
    // so crystallization concentrates dissolved CO2 past pressure-dependent melt saturation
    // (Dixon et al. 1995; Dasgupta & Hirschmann 2010) and exsolves the excess conservatively.
    const double capacity = melt.volume > 0.0
        ? melt.volume * densityKgM3 * petrology::basaltCarbonCapacityMolPerKg(pressurePa)
        : 0.0;
    const double released = std::max(0.0, melt.carbonMol - capacity);
    melt.carbonMol -= released;
    return released;
}

tectonics::MagmaticStock remeltBasalt(const tectonics::MagmaticStock& cooling, double layerVolume, double surfaceKelvin) {
    // Heat below the solidus leaves through the lid. Superheat above it can
    // melt the neighbouring host. Charge the new melt's full enthalpy above
    // the same surface reference as the arriving magma.
    const double rockEnthalpy = petrology::BasaltDensity * (petrology::SilicateFusionJkg
        + petrology::SilicateHeatCapacity * std::max(0.0, petrology::PrimordialSolidusK - surfaceKelvin));
    const double superheat = std::max(0.0, cooling.enthalpy - cooling.volume * rockEnthalpy);
    const double melted = std::min(layerVolume, superheat / rockEnthalpy);
    return {melted, melted * rockEnthalpy};
}

double magmaticCrustCarbonMol(const tectonics::CrustState& crust) {
    double total = 0.0;
    for (const auto& m : crust.magmaticCrust)
        total += m.intrusion.carbonMol + m.lava.carbonMol + m.felsic.carbonMol;
    return total;
}

} // namespace derivean::magmatism
