#include "sphere/fn/SphereMeltSupply.hpp"

#include "core/fn/Exact.hpp"
#include "hydrology/constant/Water.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/fn/ArcPetrology.hpp"
#include "sphere/fn/MagmaticWater.hpp"
#include "sphere/fn/MantleMelting.hpp"
#include "sphere/fn/PlanetCarbon.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/SphereMantle.hpp"

#include <algorithm>

namespace derivean::sim {
namespace {

struct ArcMelt {
    double volume{};
    double potentialK{};
};

MeltSupply decompressionSupply(double sweptArea, double potentialKelvin, double surfaceKelvin,
                                double lidM, double plumeExcessK = 0.0) {
    if (sweptArea <= 0.0) return {};
    const bool active = plumeExcessK > 0.0;
    const auto column = decompressionMelting(potentialKelvin, lidM, active ? 1.0 : 0.0);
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

ArcMelt arcMelt(ArcSupply arc, double potentialKelvin, double surfaceKelvin, double lidM) {
    if (arc.water <= 0.0 || arc.basalt <= 0.0) return {};
    // Use the representative slab depth beneath the arc.
    constexpr double pressure = MantleDensity * Gravity * ArcDepthM;
    static const double adiabaticFactor = exact::exp(SilicateExpansion * Gravity * ArcDepthM / SilicateHeatCapacity);
    const double kelvin = std::lerp(surfaceKelvin, potentialKelvin * adiabaticFactor, std::min(1.0, ArcDepthM / lidM));
    // Use the drained slab's rock mass as the wedge throughput scale. The
    // magma itself is drawn from the mantle. The fluid passes through the
    // wedge once and continues to the surface.
    const double waterFraction = arc.water * LiquidEquivalentDensity / (arc.basalt * BasaltDensity);
    return {arc.basalt * hydrousMantleMeltEnhancement(pressure, kelvin, waterFraction), kelvin / adiabaticFactor};
}

} // namespace

MeltSupply mantleMeltSupply(const SpherePlanet& planet, int cell, ArcSupply arc, double dtYears) {
    const double lid = planet.solidLid[cell];
    if (lid <= 0.0) return {};
    const auto& mantle = planet.mantle;
    const auto& sample = (*planet.mantleCellSamples)[cell];
    const double mantleDivergence = interpolateMantle(sample, mantle.divergence);
    // Passive ridge melt draws through opening solid faces. The signed mean
    // retains opposing mantle flow, and actual opening bounds ridge supply.
    // McKenzie & Bickle (1988), credits/planet.md.
    const double lidRate = planet.divergence[cell];
    const double opening = std::max(0.0, lidRate);
    const double passive = std::clamp(0.5 * (lidRate + mantleDivergence), 0.0, opening);
    // A buoyant plume can rise beneath an intact lid. The remaining mantle
    // divergence rises through the same column with zero relative motion at
    // the lid and linear shear below. Conrad & Behn (2010), Raddick et al.
    // (2002), credits/planet.md. The shared mantle flow enters once.
    const double buoyant = std::max(0.0, mantleDivergence - opening);
    if (passive <= 0.0 && buoyant <= 0.0 && arc.water <= 0.0) return {};
    const double anomaly = interpolateMantle(sample, mantle.temp);
    const double potential = planet.state.mantlePotentialKelvin + anomaly;
    const double surface = planet.surfaceKelvin + planet.state.surfaceThermalResponse * anomaly;
    // Radial source volumes are in metres per unit divergence. Convert the
    // mass through each source column to basalt-equivalent volume.
    const double sweptArea = planet.grid->area[cell] * dtYears * (MantleDensity / BasaltDensity);
    const auto ridge = decompressionSupply(sweptArea * passive, potential, surface, lid);
    const auto plume = anomaly > 0.0
        ? decompressionSupply(sweptArea * buoyant, potential, surface, lid, anomaly) : MeltSupply{};
    const auto wedge = arcMelt(arc, potential, surface, lid);
    const double wedgeSensible = SilicateHeatCapacity * std::max(0.0, wedge.potentialK - surface);
    const double wedgeHeat = BasaltDensity * wedge.volume * (SilicateFusionJkg + wedgeSensible);
    const double wedgeFraction = arc.basalt > 0.0 ? wedge.volume / arc.basalt : 0.0;
    return {.magma = {ridge.magma.volume + plume.magma.volume + wedge.volume,
                      ridge.magma.enthalpy + plume.magma.enthalpy + wedgeHeat},
            .arcVolume = wedge.volume,
            .waterSourceVolume = ridge.waterSourceVolume + plume.waterSourceVolume
                               + arc.basalt * batchMeltWaterFraction(wedgeFraction),
            .carbonSourceVolume = ridge.carbonSourceVolume + plume.carbonSourceVolume
                                + arc.basalt * batchMeltCarbonFraction(wedgeFraction),
            .buoyantVolume = plume.magma.volume};
}

} // namespace derivean::sim
