#pragma once

#include "SimulationTestSupport.hpp"
#include "magma-transport/fn/TraceMagma.hpp"

#include <cmath>
#include <numbers>

namespace derivean::simulation::test::magmaTraceReference {

// S13 cc0d2ae7, seed 42, opening of the last interval at 144115188075855872 s.
// Marker 9765. The archived mouth is a half-width. Undo the radial area scaling
// of the measured contact (55 321 281 519.113922 m²) for the reference sphere.
inline constexpr planet::MagmaContact contact{
    .markerIndex = 9765,
    .cellIndex = 9765,
    .direction = {0.021710196899854078, -0.038077728973881154, -0.9990389151112989},
    .sourceHeightMeters = -76225.205365410075,
    .outletHeightMeters = 56.544844853712867,
    .mouthWidthMeters = 5.843852000976847,
    .halfLengthMeters = 25.72172191098548,
    .tipLengthMeters = 11.03985752535516,
};

// Mixed opening stock less accepted face withdrawals. No incoming mass or
// energy. The 1→2 transfer independently limits how much of this stock can rise.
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
                          36'640'042.49431666, 1.8e-6, "m³");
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
    requireSimulationNear(failures, "42/9765 transit", path.travelSeconds * path.velocityMetersPerSecond,
                          path.riseMeters, 1.e-9, "m");
}

// Delaney (1986), pp. 8–9, equal properties, with the game's secant capacity.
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

} // namespace derivean::simulation::test::magmaTraceReference
