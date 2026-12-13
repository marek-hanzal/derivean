#pragma once

#include "SimulationTestSupport.hpp"
#include "magma-transport/fn/TraceMagma.hpp"
#include "world-balance/fn/Quantities.hpp"

#include <cmath>
#include <format>
#include <numbers>

namespace derivean::simulation::test::magmaTraceReference {

// S13 cc0d2ae7, seed 42, opening of the last interval at 144115188075855872 s.
// Marker 9765 in 42-direct-opening.csv. The survey already exports the full
// mouth (twice halfMouthMeters). The tip preserves the semi-elliptical area.
inline constexpr planet::MagmaContact contact{
    .markerIndex = 9765,
    .cellIndex = 9765,
    .direction = {0.021710196899854078, -0.038077728973881154, -0.9990389151112989},
    .sourceHeightMeters = -76225.205365410075,
    .outletHeightMeters = 56.544844853712867,
    .mouthWidthMeters = 2.9219260004884235,
    .halfLengthMeters = 25.72172191098548,
    .tipLengthMeters = 11.03985752535516,
};

// 42-direct-columns.csv, cell 9765. Subtract outgoing counts from the
// opening layer 2 mass and mixed energy before projecting either to SI.
// The 1→2 transfer independently limits supply. Undo the radial scaling of
// the measured 55 321 281 519.113922 m² contact by multiplying by (R / r)².
inline constexpr world::QuantityCount block = 1'000'000'000'000'000'000;
inline constexpr world::MagmaAmount resident{
    44'074'893'772'757'615 * block + 490'229'576'722'131'329,
    614'973'661'566'466'131 * block + 920'488'377'826'700'925,
};

inline constexpr planet::MagmaFeed feed{
    .source = {resident, 3257.6754187737483, 1., 1773.597459947919},
    .host = {.shearModulusPascals = 29.2e9, .tensileStrengthPascals = 1.1e6},
    .hostTemperatureKelvin = 292.40403213415055,
    .pressurePascals = 3252694914.3797684,
    .densityKilogramsPerCubicMeter = 4451.5125158031597,
    .hostDensityKilogramsPerCubicMeter = 4354.7957452424707,
    .gravityMetersPerSecondSquared = 9.777782812749871,
    .conductivityWattsPerMeterKelvin = 4.451512515803159,
    .upwellingKilograms = 1.0961512431693947e18,
    .collectingAreaSquareMeters = 56669195576.28886,
    .seconds = 39'928'724'144'128.,
};

// Synthetic 2.5 GPa source. Hirschmann (2000), Table 2 and Nikolaou et al.
// (2019), A4 give 1693.93023125–2105.9045 K. At the midpoint the liquid
// carries 2299917.365625 = 735973557/320 J/kg. Each count is 2^-50 kg or 2^-32 J.
inline constexpr planet::MagmaFeed halfMeltFeed() {
    auto shared = feed;
    constexpr world::QuantityCount mass = world::UnsignedCount{320} << 106u;
    constexpr world::QuantityCount energy = world::UnsignedCount{735'973'557} << 88u;
    shared.source = {{mass, energy}, 1899.917365625, 0.5, 1693.93023125};
    shared.pressurePascals = 2.5e9;
    shared.collectingAreaSquareMeters = 0x1p36;
    shared.upwellingKilograms = 80.;
    return shared;
}

// Flat host at the control density and gravity. Depth = pressure / (ρ g).
inline constexpr planet::MagmaContact narrow{
    .markerIndex = contact.markerIndex,
    .cellIndex = contact.cellIndex,
    .direction = contact.direction,
    .sourceHeightMeters = -58712.67023265878,
    .mouthWidthMeters = 0.0625,
    .halfLengthMeters = 640.,
    .tipLengthMeters = 256.,
};

// 64 m² / 2^36 m² of 40 kg gives 320 × 2^17 mass counts before the delay
// (355 s costs < 0.001 count). Each batch costs 735973557/2 energy counts.
// Round the sum once, ties to even. Half-count tolerances require exact equality.
inline void checkReservedCounts(int& failures, world::MagmaAmount amount, double expectedEnergy) {
    requireSimulationNear(failures, "2.5 GPa, half melt, 64 m²", world::wholeUnits(amount.mass), 41'943'040., 0.5,
                          "mass counts");
    requireSimulationNear(failures, "Cumulative energy rounding", world::wholeUnits(amount.internalEnergy),
                          expectedEnergy, 0.5, "energy counts");
}

inline void checkMechanicalBalance(int& failures, const planet::MagmaPath& path) {
    requireSimulationCondition(failures,
                               path.direction == contact.direction && path.cellIndex == contact.cellIndex &&
                                   path.markerIndex == contact.markerIndex &&
                                   path.sourceHeightMeters == contact.sourceHeightMeters &&
                                   path.outletHeightMeters == contact.outletHeightMeters &&
                                   path.mouthWidthMeters == contact.mouthWidthMeters &&
                                   path.sourceTemperatureKelvin == feed.source.temperatureKelvin &&
                                   path.hostTemperatureKelvin == feed.hostTemperatureKelvin &&
                                   path.upwellingKilograms == feed.upwellingKilograms,
                               "42/9765 keeps the opening ray, elevations, temperatures and supply");

    // 55-digit reference, with mass counts / 2^50 and energy counts / 2^32.
    // Require the nearest double (half of one 8192 kg spacing). All tolerances
    // below cover numerical projections and arithmetic only.
    requireSimulationNear(failures, "42/9765 retained liquid", path.availableMeltKilograms, 3.914636949953875e19, 4096.,
                          "kg");
    // Integrate the S13 semi-ellipse. Recover radius from the zero lower
    // stress intensity, then volume from Davis et al. (2020), §2.2 (1–5).
    // Allow 5e-14 relative for the binary64 projections and inverse products.
    constexpr double area = std::numbers::pi / 2. * contact.halfLengthMeters * contact.mouthWidthMeters;
    requireSimulationNear(failures, "42/9765 footprint", planet::magmaFootprintSquareMeters(contact), area, 1.e-11,
                          "m²");
    auto tapered = contact;
    tapered.mouthWidthMeters = 2.;
    tapered.halfLengthMeters = 10.;
    tapered.tipLengthMeters = 4.;
    requireSimulationNear(failures, "12 m rectangular throat and two triangular tips",
                          planet::magmaFootprintSquareMeters(tapered), 32., 1.e-13, "m²");
    constexpr double gradient = 2926.309606125202; // 42/9765 buoyant weight difference in Pa/m.
    const double radius = 1.5 * path.pressureHeadPascals / gradient;
    const double compliance = 2. * radius * radius * radius / feed.host.shearModulusPascals;
    requireSimulationNear(failures, "42/9765 projected liquid before withdrawal", compliance * path.pressureHeadPascals,
                          18'320'021.24715833, 9.e-7, "m³");
    const double openVolume = std::numbers::pi * radius * radius * path.feederWidthMeters;
    requireSimulationNear(failures, "42/9765 recover pressure from aperture",
                          openVolume / compliance + feed.host.tensileStrengthPascals, path.pressureHeadPascals, 3.e-7,
                          "Pa");

    // Check the predicted velocity against both losses in Wilson & Head (1981), (1–3,11).
    constexpr double viscosityPascalSeconds = 0.010179186067558419;
    const double massFlux = feed.densityKilogramsPerCubicMeter * path.velocityMetersPerSecond;
    const double reynoldsNumber = massFlux * path.feederWidthMeters / viscosityPascalSeconds;
    const double drag =
        (24. / reynoldsNumber + 0.01) * massFlux * path.velocityMetersPerSecond / (2. * path.feederWidthMeters);
    requireSimulationNear(failures, "42/9765 pressure loss", drag, gradient, 1.e-10, "Pa/m");
    requireSimulationNear(failures, "42/9765 exposed floor", path.riseMeters, 76281.75021026368, 1.e-9, "m");
    requireSimulationNear(failures, "42/9765 transit", path.travelSeconds, 10324.293947126874, 5.e-10, "s");
    requireSimulationNear(failures, "42/9765 constant-speed rise", path.travelSeconds * path.velocityMetersPerSecond,
                          path.riseMeters, 1.e-9, "m");
}

// Delaney (1986), equations 5–7 and 12, equal properties and the game's
// secant capacity in J/(kg K). Dividing conductivity by ρ times this
// capacity gives m²/s. The width in the integral is the full aperture.
// The two diffusing edges contribute equally to the mean over the original
// liquid sheet. Integrate the single-edge profile by composite Simpson
// quadrature (DLMF 3.5.7–8) instead of evaluating the closed mean.
inline double meanEnergyJoulesPerKilogram(double widthMeters, double seconds, int panels) {
    constexpr double temperatureDifference = feed.source.temperatureKelvin - feed.hostTemperatureKelvin;
    constexpr double capacity = 1000. + 400000. / temperatureDifference;
    constexpr double diffusivity =
        feed.conductivityWattsPerMeterKelvin / (feed.densityKilogramsPerCubicMeter * capacity);
    const double diffusionLengthMeters = std::sqrt(4. * diffusivity * seconds);
    const auto profile = [&](int index) {
        return std::erf((widthMeters * index / panels) / diffusionLengthMeters);
    };
    double sum = profile(panels);
    for (int index = 1; index < panels; ++index) {
        sum += (index % 2 ? 4. : 2.) * profile(index);
    }
    return 1000. * feed.hostTemperatureKelvin + capacity * temperatureDifference * sum / (3. * panels);
}

// Independent heat integral and phase balance at the lip. The 55-digit
// reference energies use the positive speed solving the pressure balance
// and the complete transit, independent of both reported path measurements.
inline void checkCooling(int& failures, const char* scenario, const planet::MagmaPath& path,
                         double expectedJoulesPerKilogram, double conductivityRatio = 1.) {
    const auto [extracted, delivered] = path.transfer;
    if (delivered.mass <= 0 || extracted.mass < delivered.mass) {
        requireSimulationCondition(failures, false,
                                   std::format("{} requires a liquid delivery within the debit", scenario).c_str());
        return;
    }
    const double fraction = world::wholeUnits(delivered.mass) / world::wholeUnits(extracted.mass);
    const double liquid = world::specificEnergyJoulesPerKilogram(delivered.internalEnergy, delivered.mass);
    const double seconds = path.travelSeconds * conductivityRatio;
    const double coarse = meanEnergyJoulesPerKilogram(path.feederWidthMeters, seconds, 512);
    const double fine = meanEnergyJoulesPerKilogram(path.feederWidthMeters, seconds, 1024);
    // The largest 512 to 1024 panel change is below 2.5e-5 J/kg for the doubled mouth.
    requireSimulationNear(failures, std::format("{}, sheet quadrature 512 vs 1024", scenario).c_str(), coarse, fine,
                          1.e-4, "J/kg");
    requireSimulationNear(failures, std::format("{}, full passage at the reference speed", scenario).c_str(), fine,
                          expectedJoulesPerKilogram, 1.e-4, "J/kg");
    // At 0 Pa both phases retain the same cT. Only the liquid carries latent heat.
    requireSimulationNear(failures, std::format("{}, heat left in both phases", scenario).c_str(),
                          liquid - 400000. * (1. - fraction), fine, 1.e-4, "J/kg");
}

// Synthetic 10 GPa column with five times the collecting area. Vary pressure
// independently of thickness. A moving sheet would freeze near
// 33 005 m then remelt at 60 126 m. Check both signs independently of the stop.
inline void checkFrozenInterval(int& failures, const planet::MagmaPath& path) {
    constexpr double distanceMeters = contact.outletHeightMeters - contact.sourceHeightMeters;
    const double seconds = distanceMeters / path.velocityMetersPerSecond;
    const auto energy = [&](double fraction) {
        return meanEnergyJoulesPerKilogram(path.feederWidthMeters, fraction * seconds, 1024);
    };
    // Herzberg et al. (2000), paragraph 1, at 5 GPa. Hirschmann (2000), Table 2, at 0 Pa.
    requireSimulationNear(failures, "5 GPa midpoint below solidus", energy(0.5) - 1958330.7858492992,
                          -41673.00313234605, 1.e-4, "J/kg");
    requireSimulationNear(failures, "Hypothetical 0 Pa arrival above solidus", energy(1.) - 1393810.61,
                          129431.56962953442, 1.e-4, "J/kg");
}

} // namespace derivean::simulation::test::magmaTraceReference
