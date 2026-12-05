#include "volcanism/fn/VolcanicFlowInternal.hpp"

#include "chemistry/constant/MolarMass.hpp"
#include "geometry/constant/Sphere.hpp"
#include "petrology/fn/MeltHeat.hpp"
#include "physics/constant/Earth.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::volcanism {
namespace {

constexpr double DenseRockKgM3 = 2600.0;
constexpr double ReferenceAmbientK = 288.0;
constexpr double MaxEruptedMeltK = 2200.0;
constexpr double PlanetAreaM2 = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
constexpr double CarbonMolPerBar = 1.0e5 * PlanetAreaM2 / (physics::Gravity * chemistry::CarbonDioxideMolarKg);
constexpr double AshHistoryRetentionSec = 7.0 * 86400.0;

} // namespace

// Conservatively debit emitted dense-rock volcanic volume (lava + pyroclast + proximal + ash)
// together with proportional enthalpy, H2O, and dissolved CO2 from local ctx.crust.magmaticCrust
// (or deep mantle feeder ledger) into ctx.liveVolcanic* without stranding volatiles in empty chambers.
VolcanicDebit debitVolcanicEmission(VolcanicFlowContext& ctx, int32_t siteCell, bool silicic, double totalM3) {
    if (!(totalM3 > 0.0) || !ctx.grid || siteCell < 0) return {};
    const size_t n = size_t(ctx.grid->cells);
    const size_t i = size_t(siteCell);
    if (i >= n) return {};

    VolcanicDebit debit;
    auto takeStock = [&](tectonics::MagmaticStock& stock, double wanted) {
        if (!(wanted > 0.0) || !(stock.volume > 0.0)) return 0.0;
        const double taken = std::min(stock.volume, wanted);
        const bool drainAll = taken >= stock.volume;
        const double frac = drainAll ? 1.0 : taken / stock.volume;
        const double takenE = drainAll ? stock.enthalpy : stock.enthalpy * frac;
        const double takenW = drainAll ? stock.water : stock.water * frac;
        const double takenC = drainAll ? stock.carbonMol : stock.carbonMol * frac;
        stock.volume = drainAll ? 0.0 : std::max(0.0, stock.volume - taken);
        stock.enthalpy = drainAll ? 0.0 : std::max(0.0, stock.enthalpy - takenE);
        stock.water = drainAll ? 0.0 : std::max(0.0, stock.water - takenW);
        stock.carbonMol = drainAll ? 0.0 : std::max(0.0, stock.carbonMol - takenC);
        debit.chamberM3 += taken;
        debit.chamberEnthalpyJ += takenE;
        debit.waterM3 += takenW;
        debit.carbonMol += takenC;
        if (takenW > 0.0) {
            // Exsolved volcanic steam enters the atmospheric vapour residual directly.
            const double debited = std::min(ctx.magmaticWater, takenW);
            ctx.magmaticWater -= debited;
        }
        return taken;
    };

    double remaining = totalM3;
    if (ctx.crust.magmaticCrust.size() == n) {
        auto& mc = ctx.crust.magmaticCrust[i];
        if (silicic) {
            const double fromFelsic = takeStock(mc.felsic, remaining);
            debit.felsicM3 += fromFelsic;
            remaining -= fromFelsic;
        } else {
            const double fromLava = takeStock(mc.lava, remaining);
            debit.basaltM3 += fromLava;
            remaining -= fromLava;
            const double fromInt = takeStock(mc.intrusion, remaining);
            debit.basaltM3 += fromInt;
            remaining -= fromInt;
        }
    }
    if (remaining > 0.0) {
        if (silicic && ctx.interiorFelsic > 0.0) {
            const double takeF = std::min(ctx.interiorFelsic, remaining);
            ctx.interiorFelsic -= takeF;
            debit.felsicM3 += takeF;
            debit.feederM3 += takeF;
            remaining -= takeF;
        }
        if (remaining > 0.0 && ctx.interiorBasalt > 0.0) {
            const double takeB = std::min(ctx.interiorBasalt, remaining);
            ctx.interiorBasalt -= takeB;
            debit.basaltM3 += takeB;
            debit.feederM3 += takeB;
            remaining -= takeB;
        }
    }
    if (debit.carbonMol > 0.0) {
        if (ctx.co2Bar) *ctx.co2Bar += debit.carbonMol / CarbonMolPerBar;
        if (ctx.outgassedCarbonMol) *ctx.outgassedCarbonMol += debit.carbonMol;
    }
    ctx.liveVolcanicFelsic += debit.felsicM3;
    ctx.liveVolcanicBasalt += debit.basaltM3;
    return debit;
}

double eruptedMeltTemperatureK(const VolcanicDebit& debit, double silicaMassFraction, double nominalKelvin,
                               double& totalEnthalpyOut) {
    const double sourced = debit.total();
    if (!(sourced > 0.0)) {
        totalEnthalpyOut = 0.0;
        return nominalKelvin;
    }
    const double solidus = volcanicLavaSolidus(silicaMassFraction);
    const double refH = petrology::meltEnthalpy(ReferenceAmbientK, solidus);
    const double feederH = debit.feederM3 * DenseRockKgM3
        * std::max(0.0, petrology::meltEnthalpy(nominalKelvin, solidus) - refH);
    totalEnthalpyOut = debit.chamberEnthalpyJ + feederH;
    if (!(debit.chamberM3 > 0.0)) return nominalKelvin;
    const double specificH = refH + totalEnthalpyOut / (sourced * DenseRockKgM3);
    return std::clamp(petrology::temperatureOfMelt(specificH, solidus), ReferenceAmbientK, MaxEruptedMeltK);
}

void recordDebitedAsh(VolcanicFlowState& state, uint64_t eventId, double from, double to, double massKg,
                      double scale, double temperatureK, double heatWatts, double vapourKgS) {
    if (!(to > from)) return;
    for (auto it = state.ashDebits.rbegin(); it != state.ashDebits.rend(); ++it) {
        if (it->eventId != eventId) continue;
        if (it->toSeconds == from && it->scale == scale && it->temperatureK == temperatureK
            && it->heatWatts == heatWatts && it->vapourKgS == vapourKgS) {
            it->toSeconds = to;
            it->massKg += massKg;
            return;
        }
        break;
    }
    state.ashDebits.push_back({eventId, from, to, massKg, scale, temperatureK, heatWatts, vapourKgS});
    if (state.ashDebits.size() > 256) {
        const double cutoff = to - AshHistoryRetentionSec;
        std::erase_if(state.ashDebits, [cutoff](const VolcanicDebitedAsh& entry) { return entry.toSeconds < cutoff; });
    }
}

} // namespace derivean::volcanism
