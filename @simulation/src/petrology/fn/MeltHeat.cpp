#include "petrology/fn/MeltHeat.hpp"

#include "core/fn/Exact.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::petrology {
namespace {

constexpr double Density = 2600.0;
constexpr double SpecificHeat = 1100.0;
constexpr double Conductivity = 2.0;
constexpr double LatentCrystallization = 360'000.0;
constexpr double CrystallizationInterval = 190.0;
constexpr double MeltingHeatOfIce = 333'550.0; // J/kg latent heat of fusion of ice at 273.15 K
constexpr double StefanBoltzmann = 5.670374419e-8; // W/(m² K⁴), CODATA 2018 exact
constexpr double IceDensity = 917.0;

double enthalpy(double kelvin, double solidus) {
    return SpecificHeat * kelvin + LatentCrystallization * std::clamp((kelvin - solidus) / CrystallizationInterval, 0.0, 1.0);
}

double temperature(double h, double solidus) {
    const double latentOnset = SpecificHeat * solidus;
    const double latentEnd = latentOnset + SpecificHeat * CrystallizationInterval + LatentCrystallization;
    if (h <= latentOnset) return h / SpecificHeat;
    if (h >= latentEnd) return (h - LatentCrystallization) / SpecificHeat;
    return solidus + (h - latentOnset) / (SpecificHeat + LatentCrystallization / CrystallizationInterval);
}

double boundary(double& h, double mass, double solidus, double ambient, double htc, double dt, double maxJ,
                double* usedSeconds = nullptr) {
    const double kelvin = temperature(h, solidus);
    if (kelvin <= ambient || htc <= 0.0 || maxJ <= 0.0) return 0.0;
    const double available = mass * (h - enthalpy(ambient, solidus));
    const double rate = htc * (kelvin - ambient) / available;
    const double limit = available * (1.0 - core::exact::exp(-dt * rate));
    const double transfer = std::min(maxJ, limit);
    if (usedSeconds) *usedSeconds = transfer < limit ? -core::exact::log1p(-transfer / available) / rate : dt;
    h -= transfer / mass;
    return transfer;
}

void conduct(double& a, double& b, double ma, double mb, double solidus, double htc, double dt) {
    const double deltaK = temperature(a, solidus) - temperature(b, solidus);
    if (std::abs(deltaK) < 1e-8) return;
    const double equalizingJ = (a - b) * (ma * mb / (ma + mb));
    const double rate = htc * deltaK / equalizingJ;
    const double transfer = equalizingJ * (1.0 - core::exact::exp(-dt * rate));
    a -= transfer / ma;
    b += transfer / mb;
}

} // namespace

double meltEnthalpy(double kelvin, double solidus) { return enthalpy(kelvin, solidus); }

double temperatureOfMelt(double h, double solidus) { return temperature(h, solidus); }

double meltSkinDepth(double depth) { return std::min(0.25 * depth, 0.012); }

MeltHeatResult coolMelt(MeltHeat heat, double depth, double solidus, const MeltContact& contact, double dt) {
    if (!(depth > 0.0 && dt > 0.0 && heat.coreKelvin > 0.0)) return {heat};
    if (heat.surfaceKelvin <= 0.0) heat.surfaceKelvin = heat.coreKelvin;
    if (heat.baseKelvin <= 0.0) heat.baseKelvin = heat.coreKelvin;
    // Cell centres integrate sensible and latent energy per unit area. In thick flows the
    // outer nodes resolve a thin skin, leaving an insulating distance to the hot core.
    const double skin = meltSkinDepth(depth);
    const double interior = depth - 2.0 * skin;
    const double skinMass = skin * Density;
    const double coreMass = interior * Density;
    double top = enthalpy(heat.surfaceKelvin, solidus);
    double core = enthalpy(heat.coreKelvin, solidus);
    double bottom = enthalpy(heat.baseKelvin, solidus);

    // Keszthelyi et al. (2003) and Harris et al. (2007), credits/volcanism.md.
    // Radiation and wind exchange share the top node. Rain supplies a finite water flux.
    const double air = std::max(180.0, contact.airKelvin);
    const double wet = std::clamp(contact.waterDepthM / std::max(0.08, depth), 0.0, 1.0);
    const double waterKelvin = std::clamp(contact.groundKelvin, 273.15, 330.0);
    const double iceJPerM = IceDensity * (MeltingHeatOfIce + 2100.0 * std::max(0.0, 273.15 - contact.groundKelvin));
    double iceEnergy = std::max(0.0, contact.iceDepthM) * iceJPerM;
    const double age = std::max(heat.exposureSeconds + 0.5 * dt, 1.0);
    const double groundResistance = std::sqrt(std::numbers::pi * age / (Conductivity * Density * SpecificHeat));
    const double dryConductance = 1.0 / (groundResistance + contact.insulationM / Conductivity + skin / (2.0 * Conductivity));
    MeltHeatResult out;
    const auto outer = [&](double seconds) {
        // Substep nonlinear T^4 Stefan-Boltzmann cooling when skin is hot and step > 2 s
        // so h_rad tracks rapid crust quenching instead of freezing at initial T_0^3.
        const int substeps = (temperature(top, solidus) > 600.0 && seconds > 2.0)
            ? std::clamp(int(std::ceil(seconds / 2.0)), 1, 16) : 1;
        const double subDt = seconds / double(substeps);
        constexpr double unbounded = 1e30;
        for (int sub = 0; sub < substeps; ++sub) {
            const double topK = temperature(top, solidus);
            const double radiation = 0.98 * StefanBoltzmann * (topK + air) * (topK * topK + air * air);
            const double convection = 5.0 + 13.0 * std::sqrt(std::max(0.0, contact.windMps));
            const double rainKgM2S = std::max(0.0, contact.rainMps) * 1000.0;
            const double boiling = std::clamp((topK - 373.15) / 120.0, 0.0, 1.0);
            // Cap sensible heating of liquid rain at T_boil (373.15 K) before vaporization
            // (eliminating the 2.64x over-cooling bug at molten lava temperatures).
            const double rainHeatDelta = std::max(0.0, std::min(topK, 373.15) - air);
            const double rain = topK > air
                ? rainKgM2S * (4184.0 * rainHeatDelta + boiling * 2.26e6) / std::max(topK - air, 1.0)
                : 0.0;
            boundary(top, skinMass, solidus, air, (radiation + convection + rain) * (1.0 - wet), subDt, unbounded);
            boundary(top, skinMass, solidus, waterKelvin, 380.0 * wet, subDt, unbounded);

            // Oddsson et al. (2016), credits/volcanism.md: steam at the water/ice boundary limits exchange.
            // Finite ice consumes melting enthalpy and can expose rock later in the same step; once the
            // lava base cools to <= 273.15 K on sub-freezing ice, conduct directly into the frozen ice.
            double iceSeconds = 0.0;
            if (iceEnergy > 0.0) {
                const double meltJ = boundary(bottom, skinMass, solidus, 273.15, 90.0, subDt, iceEnergy, &iceSeconds);
                iceEnergy -= meltJ;
                out.iceMeltM += meltJ / iceJPerM;
                const double remDt = std::max(0.0, subDt - iceSeconds);
                if (iceEnergy > 0.0) {
                    if (remDt > 0.0 && temperature(bottom, solidus) <= 273.15 && contact.groundKelvin < 273.15) {
                        out.groundHeatJm2 += boundary(bottom, skinMass, solidus, std::max(180.0, contact.groundKelvin),
                                                     dryConductance * (1.0 - wet), remDt, unbounded);
                    }
                    continue;
                }
            }
            const double remDt = std::max(0.0, subDt - iceSeconds);
            if (remDt > 0.0) {
                out.groundHeatJm2 += boundary(bottom, skinMass, solidus, std::max(180.0, contact.groundKelvin),
                                             dryConductance * (1.0 - wet), remDt, unbounded);
                boundary(bottom, skinMass, solidus, waterKelvin, 380.0 * wet, remDt, unbounded);
            }
        }
    };
    outer(0.5 * dt);
    const double conduction = Conductivity / (0.5 * (skin + interior));
    conduct(top, core, skinMass, coreMass, solidus, conduction, 0.5 * dt);
    conduct(core, bottom, coreMass, skinMass, solidus, conduction, dt);
    conduct(top, core, skinMass, coreMass, solidus, conduction, 0.5 * dt);
    outer(0.5 * dt);
    out.heat = {temperature(top, solidus), temperature(core, solidus), temperature(bottom, solidus), heat.exposureSeconds + dt};
    return out;
}

double meltCrustDepth(double seconds) {
    // Stefan front with the diffusivity and Stefan parameter of Harris et al. (2007).
    return 2.0 * 0.421 * std::sqrt(0.7e-6 * std::max(0.0, seconds));
}

} // namespace derivean::petrology
