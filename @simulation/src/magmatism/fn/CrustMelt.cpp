#include "magmatism/fn/CrustMelt.hpp"

#include "core/fn/Exact.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/CrustHydration.hpp"
#include "petrology/fn/CrustPetrology.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/type/CrustState.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::magmatism {
namespace {

// Deterministic exact::erfc lookup table on [0, 6] (erfc(6) < 2.2e-17).
double fastErfc(double x) {
    if (x <= 0.0) return 1.0;
    if (x >= 6.0) return 0.0;
    constexpr int Steps = 1024;
    constexpr double Scale = Steps / 6.0;
    static const auto table = [] {
        std::array<double, Steps + 1> t{};
        for (int i = 0; i <= Steps; ++i) t[std::size_t(i)] = core::exact::erfc(double(i) * (6.0 / Steps));
        return t;
    }();
    const double pos = x * Scale;
    const std::size_t i = std::min(std::size_t(pos), std::size_t(Steps - 1));
    return std::lerp(table[i], table[i + 1], pos - double(i));
}

} // namespace

CrustMeltTransfer meltHydratedCrust(tectonics::CrustState& crust, std::span<const double> cellArea,
                                    const rheology::LidState& lid, double lithosphereM, std::size_t i,
                                    const tectonics::MagmaticStock& cooling, BasaltContact contact,
                                    double diffusionM, double surfaceK, double mantleK) {
    if (crust.alteredCrust.empty() || cooling.volume <= 0.0 || cooling.enthalpy <= 0.0) return {};
    auto& altered = crust.alteredCrust[i];
    const double basalt = crust.basalt[i];
    const double area = cellArea[i];
    // Integrate the Carslaw-Jaeger thermal pulse out to 3*diffusionM (erfc(1.5) = 0.034,
    // capturing >96% of conductive heat transfer instead of truncating at 1*diffusionM).
    const double reach = std::min({contact.depthM - contact.topM, 3.0 * diffusionM - contact.gapM, basalt / area});
    if (altered.buriedWater <= 0.0 || reach <= 0.0) return {};

    const double contactPressure = contact.surfacePressurePa
        + physics::Gravity * (contact.overburdenKgM2 + petrology::BasaltDensity * (contact.depthM - contact.topM));
    if (contactPressure < 0.72e9) return {};

    // Start from the lithosphere's conductive profile. Resolve the contact
    // into a few slices from the intrusion to the edge of the diffusion layer
    // (Carslaw & Jaeger 1959, credits/planet.md). The hottest slice can leave
    // the felsic field even while cooler hydrated material beside it melts.
    const double depth = tectonics::lithosphereDepthAt(lid, lithosphereM, i);
    if (depth <= 0.0) return {};
    // The base of the conductive Stefan lid sits at PrimordialSolidusK (or cooler
    // if the mantle itself is below solidus), matching LidCooling and LidStrength.
    const double rootKelvin = std::min(petrology::PrimordialSolidusK, std::max(surfaceK, mantleK));
    const double intrusionKelvin = std::clamp(
        surfaceK + std::max(0.0, cooling.enthalpy / (petrology::BasaltDensity * cooling.volume) - petrology::SilicateFusionJkg) / petrology::SilicateHeatCapacity,
        surfaceK, 2200.0);
    // Treat the coarse host as a mix of hydrated and dry basalt parcels.
    // Only the rock supplied by the bound-water inventory enters the reaction.
    const double waterPerM3 = petrology::BasaltDensity * petrology::HydratedBasaltWaterFraction / physics::LiquidEquivalentDensity;
    const double buriedHost = std::max(0.0, basalt - petrology::CrustHydrationDepthM * area);
    if (buriedHost <= 0.0) return {};
    const double hydrated = std::min(1.0, altered.buriedWater / (waterPerM3 * buriedHost));
    const double contactHostK = std::lerp(surfaceK, rootKelvin, std::clamp(contact.depthM / depth, 0.0, 1.0));
    const double availableEnthalpy = std::min(
        cooling.enthalpy,
        petrology::BasaltDensity * cooling.volume * (petrology::SilicateFusionJkg + petrology::SilicateHeatCapacity * std::max(0.0, intrusionKelvin - contactHostK)));
    if (availableEnthalpy <= 0.0) return {};

    constexpr int Slices = 12;
    const double sliceDepth = reach / Slices;
    double felsicMass = 0.0, meltEnergy = 0.0, hostEnergy = 0.0;
    for (int slice = 0; slice < Slices; ++slice) {
        const double sliceBottom = contact.depthM - slice * sliceDepth;
        const double depthBelowCirculation = std::clamp(sliceBottom - contact.topM - petrology::CrustHydrationDepthM, 0.0, sliceDepth);
        if (depthBelowCirculation <= 0.0) continue;
        const double distance = slice * sliceDepth + 0.5 * depthBelowCirculation;
        const double hostK = std::lerp(surfaceK, rootKelvin, std::clamp((contact.depthM - distance) / depth, 0.0, 1.0));
        if (intrusionKelvin <= hostK) continue;
        const double slicePressure = contactPressure - physics::Gravity * petrology::BasaltDensity * distance;
        if (slicePressure < 0.72e9) continue;
        // Two semi-infinite half-spaces in thermal contact equilibrate at the midpoint
        // temperature T_host + 0.5*(T_intrusion - T_host)*erfc(x / 2*sqrt(kappa*t))
        // (Carslaw & Jaeger 1959, §2.4, Eq. 14).
        const double attenuation = 0.5 * fastErfc((contact.gapM + distance) / (2.0 * diffusionM));
        const double heatedK = hostK + (intrusionKelvin - hostK) * attenuation;
        if (heatedK <= 973.15) continue;
        const auto melt = petrology::crustMelt(slicePressure, heatedK, petrology::HydratedBasaltWaterFraction);
        if (melt.felsicMassFraction <= 0.0) continue;
        const double totalSliceMass = depthBelowCirculation * area * petrology::BasaltDensity;
        const double sliceMass = totalSliceMass * hydrated;
        const double product = sliceMass * melt.felsicMassFraction;
        // Charge only the thermal increment (heatedK - hostK) plus fusion heat drawn from the
        // intrusion, and include the sensible heat absorbed by all rock (dry + hydrated) in
        // the thermal aureole while bounding heat transfer by Second-Law availableEnthalpy.
        meltEnergy += product * (petrology::SilicateFusionJkg + petrology::SilicateHeatCapacity * (heatedK - hostK));
        hostEnergy += (totalSliceMass - product) * petrology::SilicateHeatCapacity * (heatedK - hostK);
        felsicMass += product;
    }
    const double energy = meltEnergy + hostEnergy;
    if (energy <= 0.0) return {};

    const double share = std::min(1.0, availableEnthalpy / energy);
    const double madeMass = felsicMass * share;
    // Jain et al. (2019), Eq. 23, credits/planet.md. A product mass m
    // depletes m times (1 / yield - 1) as residue, leaving the rest fertile.
    const double reactedVolume = madeMass / (petrology::BasaltDensity * petrology::MaximumFelsicMelt);
    const double released = std::min(altered.buriedWater, reactedVolume * waterPerM3);
    crust.basalt[i] -= reactedVolume;
    altered.residue += reactedVolume - madeMass / petrology::BasaltDensity;
    altered.buriedWater -= released;
    const double carried = std::min(cooling.enthalpy, meltEnergy * share);
    const double conducted = std::min(cooling.enthalpy - carried, hostEnergy * share);
    return {{madeMass / petrology::FelsicDensity, carried}, conducted, released};
}

} // namespace derivean::magmatism
