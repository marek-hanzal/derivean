#include "tectonics/fn/CrustInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "mantle/constant/Mantle.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "physics/constant/Earth.hpp"
#include "planet/type/Planet.hpp"
#include "rheology/fn/LidStrength.hpp"
#include "isostasy/fn/SurfaceCut.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/LidCooling.hpp"

#include <algorithm>
#include <numbers>

namespace derivean::tectonics {

void evolveCratonKeelAndLid(planet::Planet& planet, std::size_t idx, const ColumnLoad& column,
                            double area, double rigidDepth, double remelted, double founderedBasalt,
                            double founderedResidue, double mTemp, double ambientK, double surfaceK,
                            double lidBaseK, const CrustExchangeContext& ctx, CrustExchangeBlockResult& res) {
    const double felsicM = planet.crust.felsic[idx] / area;
    const double contrastK = std::max(0.0, lidBaseK - surfaceK);
    if (!planet.crust.cratonKeel.empty()) {
        // Physical thermal-compositional craton keel maturation & convective/plume erosion
        // (Jordan 1978; Cloos 1993; Stein & Stein 1992; Christensen & Mooney 1995; Lee et al. 2011;
        // Turcotte & Schubert 2014; Davies 1994; Sleep 1994; Houseman & Molnar 1997).
        const double jamM = continentalJamThicknessM(contrastK);
        const double coreFactor = std::clamp(
            (felsicM - jamM) / std::max(1.0, ContinentalShieldCrustM - jamM), 0.0, 1.0);
        const double coldFactor = std::clamp(
            (rigidDepth - OceanicEquilibriumLidM) / (CratonTectosphereDepthM - OceanicEquilibriumLidM), 0.0, 1.0);
        const double targetKeel = coreFactor * coldFactor;
        double keel = std::clamp(double(planet.crust.cratonKeel[idx]), 0.0, 1.0);
        if (targetKeel > keel && rigidDepth > 0.0) {
            const double condTauSec = (rigidDepth * rigidDepth)
                / (std::numbers::pi * std::numbers::pi * mantle::SilicateThermalDiffusivity);
            keel += (targetKeel - keel) * (-core::approx::expm1(-ctx.seconds / std::max(1.0, condTauSec)));
        } else if (targetKeel < keel) {
            double erodeRateSec = 0.0;
            const double thermalExcessK = std::max(mTemp - mantle::MantlePlumeExcessK, ambientK - petrology::PrimordialSolidusK);
            if (thermalExcessK > 0.0) {
                constexpr double PlumeBoundaryM = 5'000.0;
                const double viscScale = std::max(0.05, core::approx::cbrt(mantle::mantleSolidViscosityRatio(ambientK)));
                erodeRateSec += (2.0 * mantle::SilicateThermalDiffusivity * thermalExcessK)
                    / (PlumeBoundaryM * viscScale * std::max(50.0, contrastK)
                       * std::max(OceanicEquilibriumLidM, rigidDepth));
            }
            if (rigidDepth < OceanicEquilibriumLidM || felsicM < jamM) {
                const double rootM = std::max(0.0, rigidDepth - column.crustM);
                if (rootM > 0.0) {
                    constexpr double ViscousRtPrefactor = 0.15;
                    const double keelVisc = rheology::lidRootViscosity(keel) * mantle::mantleSolidViscosityRatio(ambientK);
                    erodeRateSec += ViscousRtPrefactor * petrology::MantleDensity * petrology::LithosphereExpansion
                        * contrastK * physics::Gravity * rootM / std::max(1.0, keelVisc);
                } else {
                    const double thinH = std::max(1'000.0, rigidDepth);
                    erodeRateSec += (std::numbers::pi * std::numbers::pi * mantle::SilicateThermalDiffusivity)
                        / (thinH * thinH);
                }
            }
            if (erodeRateSec > 0.0)
                keel += (targetKeel - keel) * (-core::approx::expm1(-ctx.seconds * erodeRateSec));
        }
        planet.crust.cratonKeel[idx] = float(std::clamp(keel, 0.0, 1.0));
    }
    const double postCratonShare = cratonShareAt(planet, idx);
    if (ctx.hasLid) {
        const double compressedRemovedBasaltM = ((remelted + founderedBasalt)
            * (petrology::BasaltDensity / column.basaltDensityKgM3)) / area;
        const double crustM = std::max(0.0, column.crustM - compressedRemovedBasaltM
            - isostasy::residueVolume(founderedResidue) / area);
        const double rootM = std::max(0.0, rigidDepth - crustM);
        const double depletedRootShare = rootM > 0.0
            ? std::clamp((CratonTectosphereDepthM - crustM) / rootM, 0.0, 1.0)
            : 1.0;
        const double deepCraton = postCratonShare * depletedRootShare;
        const double rootMidPressurePa = physics::Gravity * (crustM * petrology::FelsicDensity + 0.5 * petrology::MantleDensity * rootM);
        const double chemicalDensityKgM3 = 0.5 * mantleRootDensityAnomalyKgM3(petrology::CratonMaxDepletionPercent * deepCraton, rootMidPressurePa);
        const double lidVisc = rheology::lidRootViscosity(deepCraton) * mantle::mantleSolidViscosityRatio(ambientK);
        const double drippedLid = unstableLidAfter(rigidDepth, crustM, contrastK, lidVisc, ctx.seconds, chemicalDensityKgM3);
        planet.lid.solidLid[idx] = float(std::min(drippedLid, petrology::MaxLithosphereDepthM));
        res.lidVolume += area * planet.lid.solidLid[idx];
        res.surfaceArea += area;
    }
    const std::size_t n = std::size_t(planet.grid->cells);
    const bool hasSupport = ctx.hasLid ? planet.lid.solidLid[idx] > 0.0f : planet.crust.basalt[idx] + planet.crust.felsic[idx] > 0.0;
    if (!hasSupport) {
        planet.tectonics.damage[idx] = 0.0f;
        if (planet.tectonics.faultPlasticSlipM.size() == n) planet.tectonics.faultPlasticSlipM[idx] = 0.0f;
        if (!planet.crust.cratonKeel.empty()) planet.crust.cratonKeel[idx] = 0.0f;
    }
    constexpr double TectonicRefStrainPerYear = 1.0e-15 * astronomy::JulianYear;
    const double jamThicknessM = continentalJamThicknessM(std::max(0.0, lidBaseK - surfaceK));
    if (planet.crust.magmaShare[idx] > float(mantle::CriticalMeltFraction)) planet.crust.basement[idx] = petrology::Basement::Primordial;
    else if (planet.crust.basement[idx] == petrology::Basement::Arc && planet.crust.meltTime[idx] == float(planet.time)) return;
    else if (felsicM >= jamThicknessM && planet.lid.divergence[idx] < -TectonicRefStrainPerYear)
        planet.crust.basement[idx] = petrology::Basement::Orogen;
    else
        planet.crust.basement[idx] = (felsicM >= jamThicknessM || postCratonShare > 0.0)
            ? petrology::Basement::Craton : petrology::Basement::Oceanic;
}

} // namespace derivean::tectonics
