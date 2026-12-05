#include "magmatism/fn/MeltSupplyInternal.hpp"

#include "core/fn/Exact.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/ArcPetrology.hpp"
#include "petrology/fn/ArcWedge.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::magmatism {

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
        // DeRivean's curved-slab modeling choice maps the trench-to-arc chord dip (arc.dipLengthMYears /
        // activeLengthMYears, baseline 23.73 deg from Syracuse & Abers 2006 median arc depth/offset)
        // to the steeper sub-arc circular-arc tangent dip delta_wedge = min(72 deg, 2 * chordDip)
        // (bounded by Lallemand et al. 2005 Table 1 upper-mantle dip limits). In England & Wilkins
        // (2004) §3.2 and Eq. A47, radial distance r is measured from the mantle-wedge corner at the
        // base of the overriding plate (z = roofM), so r = apertureM / sin(wedgeDipRad).
        const double chordDipRad = arc.dipLengthMYears > 0.0
            ? std::clamp(arc.dipLengthMYears / arc.activeLengthMYears,
                         petrology::SlabMinDipRad, petrology::SlabMaxDipRad)
            : petrology::SlabDefaultDipRad;
        const double wedgeDipRad = petrology::subArcWedgeDipRad(chordDipRad);
        const double wedgeCornerDistanceM = apertureM / core::exact::sin(wedgeDipRad);
        const petrology::ArcCornerFlow flow = petrology::arcCornerFlow(
            apertureM, arc.sweptAreaM2, arc.activeLengthMYears, wedgeDipRad, wedgeCornerDistanceM);
        if (flow.solidM3 <= 0.0) return {};
        const double sourceKg = petrology::MantleDensity * flow.solidM3;
        const double coreDepthM = roofM + flow.coreDepthM;
        const double pressurePa = surfaceOverburdenPa
            + physics::Gravity * (crustLoadKgM2 + petrology::MantleDensity * std::max(0.0, coreDepthM - crustM));
        const double adiabaticFactor = core::exact::exp(petrology::SilicateExpansion * physics::Gravity * coreDepthM / petrology::SilicateHeatCapacity);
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
        + physics::Gravity * (crustLoadKgM2 + petrology::MantleDensity * std::max(0.0, coreDepthM - crustM));
    const double adiabaticFactor = core::exact::exp(petrology::SilicateExpansion * physics::Gravity * coreDepthM / petrology::SilicateHeatCapacity);
    const double kelvin = potentialKelvin * adiabaticFactor;
    const double sweptAreaM2 = arc.basalt / StandardOceanicCrustM;
    const double sourceKg = petrology::MantleDensity * sweptAreaM2 * apertureM;
    if (sourceKg <= 0.0) return {};
    const double wedgeVolume = sourceKg / petrology::BasaltDensity;
    wedgeVolumeOut = wedgeVolume;
    const double waterFraction = waterMassKg / (sourceKg + waterMassKg);
    return {wedgeVolume * petrology::hydrousMantleMeltEnhancement(pressurePa, kelvin, waterFraction, basaltFraction),
            kelvin / adiabaticFactor};
}

} // namespace derivean::magmatism
