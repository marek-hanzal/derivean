#include "tectonics/fn/CrustInternal.hpp"
#include "tectonics/fn/StructuralFabric.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "grid/type/IcoGrid.hpp"
#include "mantle/constant/Mantle.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "physics/constant/Earth.hpp"
#include "rheology/fn/LidStrength.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/type/CrustState.hpp"
#include "tectonics/type/TectonicsState.hpp"

#include <algorithm>
#include <numbers>

namespace derivean::tectonics {

void evolveCratonKeelAndLid(const CrustExchangeInput& in, std::size_t idx, const ColumnLoad& column,
                            double area, double rigidDepth, double remelted, double founderedBasalt,
                            double founderedResidue, double mTemp, double ambientK, double surfaceK,
                            double lidBaseK, const CrustExchangeContext& ctx, CrustExchangeBlockResult& res) {
    const double felsicM = in.crust.felsic[idx] / area;
    const double contrastK = std::max(0.0, lidBaseK - surfaceK);
    constexpr double TectonicRefStrainPerYear = 1.0e-15 * astronomy::JulianYear;
    const bool activelyDeforming = (!in.lid.divergence.empty() && std::abs(double(in.lid.divergence[idx])) > TectonicRefStrainPerYear)
        || (!in.lid.shearRate.empty() && double(in.lid.shearRate[idx]) > TectonicRefStrainPerYear);
    if (!in.crust.cratonKeel.empty()) {
        // Physical thermal-compositional craton keel maturation & convective/plume erosion
        // (Jordan 1978; Cloos 1993; Stein & Stein 1992; Christensen & Mooney 1995; Lee et al. 2011;
        // Turcotte & Schubert 2014; Davies 1994; Sleep 1994; Houseman & Molnar 1997).
        // Cratonic keels stabilize in tectonically quiescent shields, not actively deforming belts.
        const double jamM = continentalJamThicknessM(contrastK);
        const double coreFactor = std::clamp(
            (felsicM - jamM) / std::max(1.0, ContinentalShieldCrustM - jamM), 0.0, 1.0);
        const double coldFactor = std::clamp(
            (rigidDepth - OceanicEquilibriumLidM) / (CratonTectosphereDepthM - OceanicEquilibriumLidM), 0.0, 1.0);
        const double targetKeel = coreFactor * coldFactor;
        double keel = std::clamp(double(in.crust.cratonKeel[idx]), 0.0, 1.0);
        if (targetKeel > keel && rigidDepth > 0.0 && !activelyDeforming) {
            const double condTauSec = (rigidDepth * rigidDepth)
                / (std::numbers::pi * std::numbers::pi * mantle::SilicateThermalDiffusivity);
            keel += (targetKeel - keel) * (-core::approx::expm1(-ctx.seconds / std::max(1.0, condTauSec)));
        } else if (targetKeel < keel) {
            double erodeRateSec = 0.0;
            // Only genuine lateral mantle plumes (mTemp > +80 K; Davies 1994; Sleep 1994) thermally
            // erode cratonic keels; secular Archean Tp > 1500 K already acts via mantleSolidViscosityRatio.
            const double thermalExcessK = std::max(0.0, mTemp - mantle::MantlePlumeExcessK);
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
        in.crust.cratonKeel[idx] = float(std::clamp(keel, 0.0, 1.0));
    }
    const double postCratonShare = cratonShareAt(in.crust, idx);
    if (ctx.hasLid) {
        const double compressedRemovedBasaltM = ((remelted + founderedBasalt)
            * (petrology::BasaltDensity / column.basaltDensityKgM3)) / area;
        const double crustM = std::max(0.0, column.crustM - compressedRemovedBasaltM
            - residueVolume(founderedResidue) / area);
        const double rootM = std::max(0.0, rigidDepth - crustM);
        const double depletedRootShare = rootM > 0.0
            ? std::clamp((CratonTectosphereDepthM - crustM) / rootM, 0.0, 1.0)
            : 1.0;
        const double deepCraton = postCratonShare * depletedRootShare;
        // Subcrustal harzburgitic craton root stays buoyant and stable beneath intracratonic
        // mafic-underplate sag basins (Baird et al. 1995; Kaminski & Jaupart 2000; Sleep 2009);
        // evaluate root mid-pressure using the true crustal overburden (compacted sediment + crust).
        const double residueM = !in.crust.alteredCrust.empty()
            ? residueVolume(in.crust.alteredCrust[idx].residue) / area : 0.0;
        const double crustLoadKgM2 = std::max(0.0,
            column.basaltBaseLoadKgM2 - (remelted + founderedBasalt) * petrology::BasaltDensity / area
            + residueM * petrology::ResidualDensity);
        const double rootMidPressurePa = physics::Gravity * (crustLoadKgM2 + 0.5 * petrology::MantleDensity * rootM);
        const double chemicalDensityKgM3 = 0.5 * mantleRootDensityAnomalyKgM3(petrology::CratonMaxDepletionPercent * deepCraton, rootMidPressurePa);
        const double lidVisc = rheology::lidRootViscosity(deepCraton) * mantle::mantleSolidViscosityRatio(ambientK);
        const double drippedLid = unstableLidAfter(rigidDepth, crustM, contrastK, lidVisc, ctx.seconds, chemicalDensityKgM3);
        in.lid.solidLid[idx] = float(std::min(drippedLid, petrology::MaxLithosphereDepthM));
        res.lidVolume += area * in.lid.solidLid[idx];
        res.surfaceArea += area;
    }
    const std::size_t n = std::size_t(in.grid.cells);
    const bool hasSupport = ctx.hasLid ? in.lid.solidLid[idx] > 0.0f : in.crust.basalt[idx] + in.crust.felsic[idx] > 0.0;
    if (!hasSupport) {
        in.tectonics.damage[idx] = 0.0f;
        if (in.tectonics.faultPlasticSlipM.size() == n) in.tectonics.faultPlasticSlipM[idx] = 0.0f;
        if (!in.crust.cratonKeel.empty()) in.crust.cratonKeel[idx] = 0.0f;
    }
    const double jamThicknessM = continentalJamThicknessM(std::max(0.0, lidBaseK - surfaceK));
    if (in.crust.magmaShare[idx] > float(mantle::CriticalMeltFraction)) in.crust.basement[idx] = petrology::Basement::Primordial;
    else if (in.crust.basement[idx] == petrology::Basement::Arc && in.crust.meltTime[idx] == float(in.ageYears)) return;
    else if (felsicM >= jamThicknessM && in.lid.divergence[idx] < -TectonicRefStrainPerYear)
        in.crust.basement[idx] = petrology::Basement::Orogen;
    else if (postCratonShare > CratonStabilityKeelThreshold)
        in.crust.basement[idx] = petrology::Basement::Craton;
    else
        in.crust.basement[idx] = felsicM >= jamThicknessM ? petrology::Basement::Arc : petrology::Basement::Oceanic;
}

} // namespace derivean::tectonics
