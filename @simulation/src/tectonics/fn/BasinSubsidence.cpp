#include "tectonics/fn/BasinSubsidence.hpp"

#include "core/fn/Approx.hpp"
#include "core/service/Workers.hpp"
#include "grid/type/IcoGrid.hpp"
#include "mantle/constant/Mantle.hpp"
#include "ocean/fn/Marine.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/MaficReaction.hpp"
#include "petrology/fn/SedimentCompaction.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/type/CrustState.hpp"
#include "tectonics/type/TectonicsState.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <vector>

namespace derivean::tectonics {
namespace {

// Green & Ringwood (1967) / Ito & Kennedy (1971) garnet-in onset (~0.85 GPa; Baird et al. 1995).
constexpr double GreenRingwoodGarnetInPa = 0.85e9;
// Mann et al. (1983) Fig. 10 characteristic ~3:1 releasing-bend pull-apart step-over aspect ratio.
constexpr double PullApartStepOverFactor = 3.0;
constexpr double MaxPullApartStepStretch = 0.35;

void stepPullApartSubsidence(const CrustExchangeInput& in, double dtYears) {
    const grid::IcoGrid& grid = in.grid;
    const std::size_t n = std::size_t(grid.cells);
    if (in.lid.shearRate.size() != n || in.lid.divergence.size() != n || in.lid.solidLid.size() != n) return;
    struct PullApartScratch { std::vector<double> intensity, dFelsic, dBasalt, dResidue, dGranulite, dShallowW, dBuriedW; };
    static thread_local PullApartScratch tlsPa;
    tlsPa.intensity.assign(n, 0.0);
    bool anyActive = false;
    // Mann et al. (1983); Wakabayashi et al. (2004): releasing-bend pull-apart basins localize
    // on continental strike-slip belts or mature fault-damaged transforms (damage > 0.25),
    // not undamaged intact oceanic plate interiors behind oblique trenches.
    constexpr double ContinentalPullApartFelsicM = 8'000.0;
    constexpr double OceanicTransformDamageMin = 0.25;
    const bool hasDamage = in.tectonics.damage.size() == n;
    for (std::size_t i = 0; i < n; ++i) {
        if (!(in.lid.solidLid[i] > 0.0f)) continue;
        const double felM = in.crust.felsic.size() == n ? (in.crust.felsic[i] / grid.area[i]) : 0.0;
        const double dmg = hasDamage ? double(in.tectonics.damage[i]) : 0.0;
        if (felM < ContinentalPullApartFelsicM && dmg <= OceanicTransformDamageMin) continue;
        const double val = transtensionIntensity(double(in.lid.shearRate[i]), double(in.lid.divergence[i]));
        tlsPa.intensity[i] = val;
        anyActive |= val > 0.0;
    }
    if (!anyActive) return;

    const bool hasFelsic = in.crust.felsic.size() == n, hasBasalt = in.crust.basalt.size() == n;
    const bool hasAltered = in.crust.alteredCrust.size() == n;
    if (hasFelsic) tlsPa.dFelsic.assign(n, 0.0);
    if (hasBasalt) tlsPa.dBasalt.assign(n, 0.0);
    if (hasAltered) {
        tlsPa.dResidue.assign(n, 0.0); tlsPa.dGranulite.assign(n, 0.0);
        tlsPa.dShallowW.assign(n, 0.0); tlsPa.dBuriedW.assign(n, 0.0);
    }

    for (std::size_t i = 0; i < n; ++i) {
        const double intensity = tlsPa.intensity[i];
        if (!(intensity > 0.0)) continue;
        const double lidM = double(in.lid.solidLid[i]);
        const double stretchFrac = std::min(
            MaxPullApartStepStretch, -core::approx::expm1(-PullApartStepOverFactor * intensity * double(in.lid.divergence[i]) * dtYears));
        if (!(stretchFrac > 0.0)) continue;

        in.lid.solidLid[i] = float(std::max(0.0, lidM * (1.0 - stretchFrac)));

        const uint8_t deg = grid.degree[i];
        double shoulderWeight = 0.0, fallbackWeight = 0.0;
        for (uint8_t k = 0; k < deg; ++k) {
            const std::size_t nb = std::size_t(grid.neighbors[i][k]);
            if (!(in.lid.solidLid[nb] > 0.0f)) continue;
            const double w = grid.edges[std::size_t(grid.cellEdges[i][k])].length;
            fallbackWeight += w;
            if (tlsPa.intensity[nb] < intensity) shoulderWeight += w;
        }
        const bool preferShoulder = shoulderWeight > 0.0;
        const double totalWeight = preferShoulder ? shoulderWeight : fallbackWeight;
        if (!(totalWeight > 0.0)) continue;

        const double felOut = hasFelsic ? in.crust.felsic[i] * stretchFrac : 0.0;
        const double basOut = hasBasalt ? in.crust.basalt[i] * stretchFrac : 0.0;
        const double resOut = hasAltered ? in.crust.alteredCrust[i].residue * stretchFrac : 0.0;
        const double grnOut = hasAltered ? in.crust.alteredCrust[i].granulite * stretchFrac : 0.0;
        const double shwOut = hasAltered ? in.crust.alteredCrust[i].shallowWater * stretchFrac : 0.0;
        const double burOut = hasAltered ? in.crust.alteredCrust[i].buriedWater * stretchFrac : 0.0;
        for (uint8_t k = 0; k < deg; ++k) {
            const std::size_t nb = std::size_t(grid.neighbors[i][k]);
            if (!(in.lid.solidLid[nb] > 0.0f) || (preferShoulder && !(tlsPa.intensity[nb] < intensity))) continue;
            const double frac = grid.edges[std::size_t(grid.cellEdges[i][k])].length / totalWeight;
            if (felOut > 0.0) { const double x = felOut * frac; tlsPa.dFelsic[i] -= x; tlsPa.dFelsic[nb] += x; }
            if (basOut > 0.0) { const double x = basOut * frac; tlsPa.dBasalt[i] -= x; tlsPa.dBasalt[nb] += x; }
            if (resOut > 0.0) { const double x = resOut * frac; tlsPa.dResidue[i] -= x; tlsPa.dResidue[nb] += x; }
            if (grnOut > 0.0) { const double x = grnOut * frac; tlsPa.dGranulite[i] -= x; tlsPa.dGranulite[nb] += x; }
            if (shwOut > 0.0) { const double x = shwOut * frac; tlsPa.dShallowW[i] -= x; tlsPa.dShallowW[nb] += x; }
            if (burOut > 0.0) { const double x = burOut * frac; tlsPa.dBuriedW[i] -= x; tlsPa.dBuriedW[nb] += x; }
        }
    }

    double lidVol = 0.0, areaSum = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        if (hasFelsic) in.crust.felsic[i] = std::max(0.0, in.crust.felsic[i] + tlsPa.dFelsic[i]);
        if (hasBasalt) in.crust.basalt[i] = std::max(0.0, in.crust.basalt[i] + tlsPa.dBasalt[i]);
        if (hasAltered) {
            in.crust.alteredCrust[i].residue = std::max(0.0, in.crust.alteredCrust[i].residue + tlsPa.dResidue[i]);
            in.crust.alteredCrust[i].granulite = std::max(0.0, in.crust.alteredCrust[i].granulite + tlsPa.dGranulite[i]);
            in.crust.alteredCrust[i].shallowWater = std::max(0.0, in.crust.alteredCrust[i].shallowWater + tlsPa.dShallowW[i]);
            in.crust.alteredCrust[i].buriedWater = std::max(0.0, in.crust.alteredCrust[i].buriedWater + tlsPa.dBuriedW[i]);
        }
        lidVol += grid.area[i] * double(in.lid.solidLid[i]);
        areaSum += grid.area[i];
    }
    if (areaSum > 0.0) in.lithosphereM = lidVol / areaSum;
}

void stepIntracratonicSag(const CrustExchangeInput& in, double seconds, double radScale, core::Workers* workers) {
    const grid::IcoGrid& grid = in.grid;
    const std::size_t n = std::size_t(grid.cells);
    if (in.crust.cratonKeel.size() != n || in.crust.felsic.size() != n || in.crust.basalt.size() != n)
        return;

    const bool hasAltered = in.crust.alteredCrust.size() == n, hasMantleTemp = in.mantleTemp.size() == n;
    const bool hasMeltTime = in.crust.meltTime.size() == n, hasSed = in.crust.sediment.size() == n;
    const bool hasBasSed = in.crust.basaltSediment.size() == n, hasElev = in.elevation.size() == n;

    static thread_local std::vector<double> tlsDeltaResidue;
    auto& deltaResidue = tlsDeltaResidue;
    deltaResidue.assign(n, 0.0);

    const auto evalSag = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const std::size_t idx = std::size_t(i);
            const double craton = cratonShareAt(in.crust, idx);
            if (!(craton > IntracratonicSagMinKeel)) continue;
            const double area = grid.area[idx];
            const double felsicM = in.crust.felsic[idx] / area;
            const double basaltVol = in.crust.basalt[idx];
            const double lidM = lithosphereDepthAt(in.lid, in.lithosphereM, idx);
            if (!(felsicM > IntracratonicSagMinFelsicM) || !(basaltVol > 0.0) || !(lidM > 0.0)) continue;

            const double felSedM = hasSed ? in.crust.sediment[idx] / area : 0.0;
            const double basSedM = hasBasSed ? in.crust.basaltSediment[idx] / area : 0.0;
            double sedM = 0.0, sedMassKgM2 = 0.0;
            if (felSedM + basSedM > 0.0) {
                const auto comp = petrology::compactSedimentColumn(felSedM, basSedM, 0.0);
                sedM = comp.compactedThicknessM;
                const double poreW = (hasAltered && area > 0.0)
                    ? std::min(in.crust.alteredCrust[idx].sedimentPoreWater, comp.poreHeightM * area) / area
                    : 0.0;
                sedMassKgM2 = comp.solidMassKgM2 + poreW * physics::LiquidEquivalentDensity;
            }
            const double existingGranulite = hasAltered ? in.crust.alteredCrust[idx].granulite : 0.0;
            const double totalMaficM = (basaltVol + existingGranulite) / area;
            const double basaltBotM = sedM + felsicM + totalMaficM;
            const double surfPa = hasElev
                ? ocean::surfaceOverburden(in.surfacePressurePa, in.ocean, grid.area, in.elevation,
                                           in.freshwaterCellM3, in.freshwaterLevel, idx)
                : in.surfacePressurePa;
            const double basaltTopPa = surfPa + physics::Gravity * (sedMassKgM2 + felsicM * petrology::FelsicDensity);
            const double mohoPa = basaltTopPa + physics::Gravity * totalMaficM * petrology::BasaltDensity;
            if (!(mohoPa > GreenRingwoodGarnetInPa)) continue;

            const double mTemp = hasMantleTemp ? double(in.mantleTemp[idx]) : 0.0;
            const double ambientK = in.mantlePotentialKelvin + mTemp;
            const double surfaceK = in.surfaceKelvin + in.surfaceThermalResponse * mTemp;
            const double lidBaseK = std::min(petrology::PrimordialSolidusK, std::max(surfaceK, ambientK));
            double mohoK = conductiveGeothermAt(
                basaltBotM, lidM, felsicM, surfaceK, lidBaseK, crustalRadiogenicProductionWm3(radScale, craton));
            // Transient mafic-sill underplating / failed-rift thermal decay on the lithospheric
            // diffusion timescale L^2 / (pi^2 * kappa) (~70-130 Myr; Kaminski & Jaupart 2000; Sleep 2009).
            const double sagScaleM = std::max(basaltBotM, lidM);
            const double tauLithSec = (sagScaleM * sagScaleM)
                / (std::numbers::pi * std::numbers::pi * mantle::SilicateThermalDiffusivity);
            if (hasMeltTime && in.crust.meltTime[idx] > 0.0f && in.ageYears >= double(in.crust.meltTime[idx])) {
                const double elapsedSec = (in.ageYears - double(in.crust.meltTime[idx])) * astronomy::JulianYear;
                mohoK = std::min(lidBaseK, mohoK + std::max(0.0, lidBaseK - mohoK)
                    * core::approx::exp(-elapsedSec / std::max(1.0, tauLithSec)));
            }

            double hydFrac = 0.0;
            bool shallowHyd = false;
            if (hasAltered) {
                const auto& alt = in.crust.alteredCrust[idx];
                const double waterVol = alt.shallowWater + alt.buriedWater;
                shallowHyd = alt.shallowWater > alt.buriedWater;
                const double satMassKg = basaltVol * petrology::BasaltDensity * petrology::EclogiteCatalyticWaterFraction;
                if (waterVol > 0.0 && satMassKg > 0.0)
                    hydFrac = std::clamp((waterVol * physics::LiquidEquivalentDensity) / satMassKg, 0.0, 1.0);
            }
            const double rxn = petrology::maficReactionFraction(mohoPa, mohoK, hydFrac, shallowHyd);
            if (!(rxn > 0.0)) continue;

            // Depth-averaged gabbro -> garnet granulite (~3200 kg/m^3; Ito & Kennedy 1971; Green &
            // Ringwood 1967; Baird et al. 1995), stored separately from foundering eclogite residue.
            const double dp = mohoPa - basaltTopPa;
            const double rEnd = GreenRingwoodGarnetInPa + petrology::MaficGarnetRampPa;
            const double rA = std::clamp(basaltTopPa, GreenRingwoodGarnetInPa, rEnd), rB = std::clamp(mohoPa, GreenRingwoodGarnetInPa, rEnd);
            const double rArea = rB > rA ? 0.5 * ((rA + rB) - 2.0 * GreenRingwoodGarnetInPa) / petrology::MaficGarnetRampPa * (rB - rA) : 0.0;
            const double avgGarnetRamp = dp > 0.0 ? std::clamp((rArea + std::max(0.0, mohoPa - std::max(basaltTopPa, rEnd))) / dp, 0.0, 1.0) : 0.0;
            const double targetGranulite = rxn * avgGarnetRamp * (basaltVol + existingGranulite);
            if (!(targetGranulite > existingGranulite)) continue;

            // Lower-crustal metamorphic densification timescale 4*h_c^2 / (pi^2*kappa) (~20-30 Myr; Baird et al. 1995; Kaminski & Jaupart 2000).
            const double tauMetaSec = (4.0 * basaltBotM * basaltBotM) / (std::numbers::pi * std::numbers::pi * mantle::SilicateThermalDiffusivity);
            deltaResidue[idx] = std::min(basaltVol, (targetGranulite - existingGranulite) * (-core::approx::expm1(-seconds / std::max(1.0, tauMetaSec))));
        }
    };
    if (workers && grid.cells >= 1024) workers->parallelFor(grid.cells, evalSag, 256);
    else evalSag(0, grid.cells);

    if (std::none_of(deltaResidue.begin(), deltaResidue.end(), [](double d) { return d > 0.0; })) return;
    if (in.crust.alteredCrust.empty()) in.crust.alteredCrust.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
        const double d = deltaResidue[i];
        if (!(d > 0.0)) continue;
        in.crust.basalt[i] -= d;
        in.crust.alteredCrust[i].granulite += d;
    }
}

} // namespace

double transtensionIntensity(double shearRate, double divergence) {
    if (!std::isfinite(shearRate) || !std::isfinite(divergence)) return 0.0;
    if (!(shearRate > TranstensionShearThreshold) || !(divergence > 0.0) || !(shearRate > divergence))
        return 0.0;
    const double shearExcess = shearRate - TranstensionShearThreshold;
    const double shearFactor = shearExcess / (shearExcess + TranstensionShearThreshold);
    return std::clamp(shearFactor * (divergence / shearRate), 0.0, 1.0);
}

void stepBasinSubsidence(const CrustExchangeInput& in, double dtYears, double seconds,
                         double radScale, core::Workers* workers) {
    if (!(dtYears > 0.0) || !(seconds > 0.0) || in.grid.cells <= 0) return;
    stepPullApartSubsidence(in, dtYears);
    stepIntracratonicSag(in, seconds, radScale, workers);
}

} // namespace derivean::tectonics
